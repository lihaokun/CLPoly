"""Checked expressions in structured CFGs, including joins and lifted calls."""
from collections import Counter
from dataclasses import fields, is_dataclass
import re

from ir_types import (
    ArrayAccess, BaseType, BinOp, Call, Cast, CondExpr, FuncType, NamedType,
    RequireStmt, StdMapType, UnaryOp, Var,
)
from pass5_operator_resolve import execution_sites
from pass8_checked import OPS, SIGNED
from pass8_codegen import HENSEL_COUNTER, _paren, emit_type, emit_expr

# These definitions compute only pure terms or have proof-carrying emitters.
PURE = {HENSEL_COUNTER, "_loop___upoly_powmod_0", "__upoly_mod"}
EXTERNAL = {"__hensel_midpoint": 2, "__vanhoeij_full_precision": 2, "__vanhoeij_next_precision": 2,
            "__vanhoeij_try_recombine": 3}


def arity_table(funcs):
    return {**EXTERNAL, **{f.lean_name: len(f.params) for f in funcs if f.base_name not in PURE}}


def result_type(ty):
    if isinstance(ty, FuncType):
        parts = [_paren(result_type(p)) for p in ty.params] or ["Unit"]
        return " → ".join(parts + [f"RawExec ({emit_type(ty.ret)})"])
    return emit_type(ty)


def bind_call(e, ctx, name, call):
    if isinstance(e.callee, Var):
        return f"(← {call})" if e.args else f"(← {call} ())"
    if name in ctx.arities:
        if len(e.args) == ctx.arities[name]:
            if isinstance(e.ty, FuncType) and not e.ty.params:
                return f"(fun _ : Unit => {call})"
            return f"(← {call})"
        if not name.startswith("_lambda_") or len(e.args) > ctx.arities[name]:
            raise ValueError(f"arity mismatch for {name}")
    return call


def checked_expr(e, ctx):
    def expr(x):
        return emit_expr(x, ctx)

    def arg(x):
        return _paren(expr(x))

    def branch(test, yes, no):
        # Nested binds in a Lean term float to the nearest 'do'. Each branch
        # therefore needs its own scope, even when the outer term is pure.
        return f"(← if {test} then (do pure ({yes})) else (do pure ({no})))"

    if isinstance(e, Cast) and e.target_ty == BaseType.INT32 and e.source_ty in (
            BaseType.FLOAT, BaseType.UINT32):
        raise ValueError("unsupported RawExec conversion to Int32")
    if isinstance(e, CondExpr):
        return branch(expr(e.cond), expr(e.then_e), expr(e.else_e))
    if isinstance(e, (BinOp, UnaryOp)):
        unary = isinstance(e, UnaryOp)
        op = "neg" if unary and e.op == "-" else e.op
        if op in ("<<", ">>", "<<<", ">>>", "<<=", ">>="):
            # The ZZ overload shifts an unbounded integer by a Nat. It
            # does not use the built-in machine shift or its width rules.
            if not (op == "<<" and e.ty == getattr(e.lhs, "ty", None) == NamedType("ZZ")
                    and getattr(e.rhs, "ty", None) == BaseType.NAT):
                raise ValueError("unsupported RawExec shift")
        if e.site is not None:
            if e.site.op != op or e.site.ty != e.ty or e.ty not in SIGNED or op not in OPS:
                raise ValueError(f"invalid signed operation {e.site}")
            args = [e.operand] if unary else [e.lhs, e.rhs]
            return f"(← CheckedInt.{OPS[op]}{SIGNED[e.ty]} {' '.join(map(arg, args))})"
        if not unary and op == "&&":
            return branch(expr(e.lhs), f"({expr(e.rhs)} : Bool)", "false")
        if not unary and op == "||":
            return branch(expr(e.lhs), "true", f"({expr(e.rhs)} : Bool)")
        if op in OPS and e.ty in SIGNED:
            raise ValueError(f"untagged signed operation {e}")
        if op in ("/", "%"):
            domain = getattr(e.rhs, "ty", None)
            if domain in (BaseType.NAT, BaseType.UINT32, BaseType.UINT64, BaseType.UINT128,
                          BaseType.INT32, BaseType.INT64, NamedType("ZZ"), NamedType("QQ"),
                          NamedType("Zp")):
                return f"({expr(e.lhs)} {op} (← CheckedOps.nonzero {arg(e.rhs)}))"
            if domain not in (BaseType.FLOAT, NamedType("MvPolyZZ")):
                raise ValueError(f"unresolved divisor domain: {domain}")
    if isinstance(e, ArrayAccess):
        arr = arg(e.arr)
        if isinstance(getattr(e.arr, "ty", None), StdMapType):
            arr = f"(List.toArray {arr})"
        return f"(← CheckedOps.get {arr} (← CheckedOps.asNat {arg(e.idx)}))"
    if not isinstance(e, Call) or not isinstance(e.callee, str):
        return None
    name = e.callee
    if name == "Array.pop":
        raise ValueError("unsupported RawExec pop_back")
    if name.startswith(("__cast__Float.toInt32", "__cast__UInt32.toInt32")):
        raise ValueError("unsupported RawExec conversion to Int32")
    if name.startswith("__checked_cast_"):
        x, = e.args
        if name == "__checked_cast_nonneg":
            return f"(← CheckedOps.asNat {arg(x)})"
        width = {"__checked_cast_fits_int32": 32, "__checked_cast_fits_int64": 64}[name]
        return f"(← CheckedInt.narrow{width} (CheckedOps.value {arg(x)}))"
    if name == "__iterator_succ":
        x, = e.args
        return f"(← CheckedInt.add64 {arg(x)} (1 : Int64))"
    if name == "Array.set!":
        a, i, x = e.args
        return f"(← CheckedOps.set {arg(a)} (← CheckedOps.asNat {arg(i)}) {arg(x)}).val"
    if name.endswith((".head!", ".front!")):
        a, = e.args
        return f"(← CheckedOps.get {arg(a)} 0)"
    if name.endswith((".back!", ".getLast!")):
        a, = e.args
        return f"(← CheckedOps.last {arg(a)})"
    if name == "Array.sort":
        xs, lt = e.args
        return f"(← CheckedOps.sort {arg(xs)} {arg(lt)})"
    if name in ("Array.filter'", "Array.filterMap'", "StdMap.filter"):
        xs, pred = e.args
        if name == "StdMap.filter":
            return f"(← List.filterM {arg(pred)} {arg(xs)})"
        method = "filterM" if name == "Array.filter'" else "filterMapM"
        return f"(← Array.{method} {arg(pred)} {arg(xs)})"
    return None

def verify_fragment(func, text):
    """Independently count emitted operations, including synthetic iterator steps."""
    if re.search(r"--\s*require\b|@cpp2lean_|\b(?:sorry|admit)\b|panic!|\]!|\.(?:set|front|back|head|getLast)!|__checked_cast_|\\b(?:Array\\.pop|(?:UInt32|Float)\\.toInt32)\\b", text):
        raise ValueError(f"{func.lean_name}: unchecked output")
    expected = Counter()
    for site in execution_sites(func.cfg):
        name = OPS[site.op] + str(SIGNED[site.ty])
        if func.base_name == HENSEL_COUNTER:
            name = "increment32"
        expected[name] += 1

    primitives = Counter()

    def visit(x):
        if (isinstance(x, BinOp) and x.op in ("/", "%") and x.site is None
                and func.base_name != "_loop___upoly_powmod_0"
                and getattr(x.rhs, "ty", None) not in (BaseType.FLOAT, NamedType("MvPolyZZ"))):
            primitives["nonzero"] += 1
        if isinstance(x, ArrayAccess):
            primitives["get"] += 1
            primitives["asNat"] += 1
        if isinstance(x, Call) and isinstance(x.callee, str):
            if x.callee == "__iterator_succ":
                expected["add64"] += 1
            elif x.callee == "Array.set!":
                primitives["set"] += 1
                primitives["asNat"] += 1
            elif x.callee == "__checked_cast_nonneg":
                primitives["asNat"] += 1
            elif x.callee.endswith((".head!", ".front!")):
                primitives["get"] += 1
            elif x.callee.endswith((".back!", ".getLast!")):
                primitives["last"] += 1
            elif x.callee == "__checked_cast_fits_int32":
                expected["narrow32"] += 1
            elif x.callee == "__checked_cast_fits_int64":
                expected["narrow64"] += 1
        if isinstance(x, RequireStmt) and x.source in ("assert", "uniform_int_distribution"):
            primitives["assertionFailure" if x.source == "assert" else "arithmeticDomain"] += 1
        if isinstance(x, RequireStmt) and x.source != "assert":
            return
        if is_dataclass(x):
            for f in fields(x):
                visit(getattr(x, f.name))
        elif isinstance(x, (list, tuple)):
            for y in x:
                visit(y)
        elif isinstance(x, dict):
            for y in x.values():
                visit(y)
    visit(func.cfg)
    actual = Counter(re.findall(r"\bCheckedInt\.((?:add|sub|mul|neg|div|rem|increment|narrow)(?:32|64))\b", text))
    if actual != expected:
        raise ValueError(f"{func.lean_name}: checked operations {actual} expected {expected}")
    guards = Counter(re.findall(r"\bCheckedOps\.(get|set|last|asNat|nonzero)\b", text))
    guards.update(re.findall(r"throw RawFault\.(assertionFailure|arithmeticDomain)\b", text))
    if guards != primitives:
        raise ValueError(f"{func.lean_name}: checked accesses {guards} expected {primitives}")
