"""Pass 8 checked scalar lowering. No text recovery or unchecked fallback."""
from __future__ import annotations

from dataclasses import dataclass
from textwrap import indent

from ir_types import (
    ArithmeticSite, BaseType, BinOp, Call, CondExpr, CondJumpTerm, JumpTerm,
    LetStmt, Lit, MIRFunc, ReturnTerm, UnaryOp, UnknownExpr, Var,
)
from pass8_codegen import emit_lit, emit_var_name

SIGNED = {BaseType.INT32: 32, BaseType.INT64: 64}
UNSIGNED = {BaseType.UINT32, BaseType.UINT64}
OPS = {"+": "add", "-": "sub", "*": "mul", "neg": "neg", "/": "div", "%": "rem"}


@dataclass
class Value:
    text: str
    literal: int | None = None


def _constant(op, args, width):
    """Conservative folding eligibility only. Lean checks each actual computation."""
    if any(x.literal is None for x in args):
        return None
    a = args[0].literal
    if op == "neg":
        result = -a
    else:
        b = args[1].literal
        if op in ("/", "%"):
            if not b or (a == -(1 << (width - 1)) and b == -1):
                return None
            q = (abs(a) // abs(b)) * (-1 if (a < 0) != (b < 0) else 1)
            result = q if op == "/" else a - b * q
        else:
            result = {"+": a + b, "-": a - b, "*": a * b}[op]
    return result if -(1 << (width - 1)) <= result < 1 << (width - 1) else None


def _with_bindings(lines, tail):
    if not lines:
        return tail
    return "do\n" + indent("\n".join([*lines, tail]), "  ")


class CheckedEmitter:
    """Lower a tree of basic blocks. Joins with live phis and loops need proofs."""

    def __init__(self, func: MIRFunc, *, overflow_throw=False):
        self.overflow_throw = overflow_throw
        self.func = func
        self.used: set[ArithmeticSite] = set()
        self.visited: set[int] = set()
        self.counter = 0

    def bind(self, lines, action):
        # This prefix is reserved below, including for SSA versions.
        name = f"__checked_{self.counter}"
        self.counter += 1
        lines.append(f"let {name} ← {action}")
        return Value(name)

    def branch(self, expr):
        bindings = []
        val = self.expr(expr, bindings)
        return _with_bindings(bindings, f"pure {val.text}")

    def expr(self, e, lines):
        if isinstance(e, Var):
            if e.name.startswith("__checked_") or e.name == "__default_init__":
                raise ValueError(f"invalid checked variable: {e.name}")
            return Value(emit_var_name(e))
        if isinstance(e, Lit):
            if e.ty == BaseType.BOOL and isinstance(e.value, bool):
                return Value(emit_lit(e))
            if (e.ty not in SIGNED and e.ty not in UNSIGNED) or type(e.value) is not int:
                raise ValueError(f"unsupported literal: {e}")
            if e.ty in SIGNED and not -(1 << (SIGNED[e.ty] - 1)) <= e.value < 1 << (SIGNED[e.ty] - 1):
                raise ValueError(f"unrepresentable literal: {e}")
            if e.ty in UNSIGNED and not 0 <= e.value < 1 << (32 if e.ty == BaseType.UINT32 else 64):
                raise ValueError(f"unrepresentable literal: {e}")
            return Value(emit_lit(e), e.value)
        if isinstance(e, Call) and e.callee in ("min", "max") and len(e.args) == 2:
            a, b = [self.expr(arg, lines) for arg in e.args]
            return Value(f"({e.callee} {a.text} {b.text})")
        if isinstance(e, CondExpr):
            cond = self.expr(e.cond, lines)
            yes, no = self.branch(e.then_e), self.branch(e.else_e)
            return self.bind(lines, f"if {cond.text} then\n{indent(yes, '  ')}\nelse\n{indent(no, '  ')}")
        if not isinstance(e, (UnaryOp, BinOp)):
            raise ValueError(f"unsupported checked expression: {e}")
        unary = isinstance(e, UnaryOp)
        op = "neg" if unary and e.op == "-" else e.op
        if not unary and op in ("&&", "||"):
            if e.lhs.ty != BaseType.BOOL or e.rhs.ty != BaseType.BOOL:
                raise ValueError("unsupported logical conversion")
            left = self.expr(e.lhs, lines)
            nested = []
            right = self.expr(e.rhs, nested)
            if not nested:
                return Value(f"({left.text} {op} {right.text})")
            run = _with_bindings(nested, f"pure {right.text}")
            yes, no = (run, "pure false") if op == "&&" else ("pure true", run)
            return self.bind(lines, f"if {left.text} then\n{indent(yes, '  ')}\nelse\n{indent(no, '  ')}")
        operands = [e.operand] if unary else [e.lhs, e.rhs]
        args = [self.expr(arg, lines) for arg in operands]
        if e.site is not None:
            site = e.site
            if (site.owner != self.func.lean_name or site in self.used or
                    site.ty != e.ty or site.op != op or op not in OPS or
                    e.ty not in SIGNED or any(arg.ty != site.ty for arg in operands)):
                raise ValueError(f"mismatched or repeated arithmetic site: {site}")
            self.used.add(site)
            width = SIGNED[site.ty]
            action = f"CheckedInt.{OPS[op]}{width} " + " ".join(v.text for v in args)
            result = _constant(op, args, width)
            if result is not None:
                return Value(f"(CheckedInt.constant ({action}) (by decide))", result)
            return self.bind(lines, action)
        if op in OPS and (e.ty not in UNSIGNED or op in ("/", "%")):
            raise ValueError(f"missing check for {op}: {e}")
        if unary and op in ("!", "neg"):
            return Value(f"({e.op} {args[0].text})")
        if not unary and op in ("+", "-", "*", "==", "!=", "<", "<=", ">", ">="):
            operator = f"{args[0].text} {op} {args[1].text}"
            if op in ("<", "<=", ">", ">="):
                return Value(f"(decide ({operator}))")
            return Value(f"({operator})")
        raise ValueError(f"unsupported checked operator: {op}")

    def block(self, index):
        if index in self.visited:
            raise ValueError(f"unsupported join or cycle at block {index}")
        self.visited.add(index)
        block = self.func.cfg.blocks[index]
        lines = []
        for stmt in block.stmts:
            if not isinstance(stmt, LetStmt):
                raise ValueError(f"unhandled checked statement: {stmt}")
            if isinstance(stmt.value, UnknownExpr) and stmt.value.kind == "CXXThrowExpr":
                # The caller checks the thrown type and constructor against the AST.
                if not self.overflow_throw or stmt is not block.stmts[-1]:
                    raise ValueError("unverified throw or statement after throw")
                return _with_bindings(lines, ".error .arithmeticOverflow")
            val = self.expr(stmt.value, lines)
            lines.append(f"let {self.expr(stmt.var, lines).text} := {val.text}")
        term = block.terminator
        if isinstance(term, JumpTerm):
            result = self.block(term.target)
        elif isinstance(term, ReturnTerm):
            val = self.expr(term.value, lines)
            result = f".ok {val.text}"
        elif isinstance(term, CondJumpTerm):
            cond = self.expr(term.cond, lines)
            yes, no = self.block(term.then_bb), self.block(term.else_bb)
            result = f"if {cond.text} then\n{indent(yes, '  ')}\nelse\n{indent(no, '  ')}"
        else:
            raise ValueError(f"unsupported checked terminator: {term}")
        return _with_bindings(lines, result)

    def emit(self):
        f = self.func
        if f.checked_sites is None or f.requires or f.aux_defs or f.cfg is None:
            raise ValueError(f"{f.lean_name}: unsupported or unchecked scalar function")
        result = self.block(f.cfg.entry)
        if (self.used != set(f.checked_sites) or len(self.used) != len(f.checked_sites)
                or self.visited != set(f.cfg.blocks)):
            raise ValueError(f"{f.lean_name}: incomplete checked lowering")
        return result
