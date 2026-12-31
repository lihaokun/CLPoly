"""Bind the checked binomial computations to the typed Pass 7 operands."""
from ir_types import (
    ArithmeticSite, BaseType, BinOp, Call, CondJumpTerm, JumpTerm, LetStmt, Lit,
    NamedType, PhiStmt, RequireStmt, ReturnTerm, TailCallTerm, UnaryOp, Var,
)
from pass8_counters import Blocks, integer, require, ZZ

I64, BOOL = BaseType.INT64, BaseType.BOOL


def verify_bound(root):
    def op(index, operator, lhs, rhs):
        return BinOp(operator, lhs, rhs, I64,
                     ArithmeticSite(root.lean_name, index, operator, I64))

    blocks = Blocks(root)
    if root.base_name == "__mignotte_bound":
        entry = blocks.take(root.cfg.entry, ReturnTerm, RequireStmt, *([LetStmt] * 4))
        blocks.finish()
        check, degree, binomial, _, _ = entry.stmts
        n, f = Var("n", 1, I64), Var("f", 0, NamedType("SparsePolyZZ"))
        require(check.source == "assert"
                and check.cond == UnaryOp("!", Call("Array.isEmpty", [f]), BOOL)
                and degree.var == n and degree.value == Call("get_deg", [f], I64)
                and binomial.value == Call("__binomial", [n, op(0, "/", n, Lit(2, I64))], ZZ),
                "Mignotte nonempty input or midpoint")
        return

    require(root.base_name == "__binomial" and len(root.aux_defs) == 1, "binomial signature")
    n, k = Var("n", 0, I64), Var("k", 0, I64)
    zero, one = Lit(0, I64), Lit(1, I64)
    guard = blocks.take(root.cfg.entry, CondJumpTerm).terminator
    require(guard.cond == BinOp("||", BinOp("<", k, zero, BOOL), BinOp(">", k, n, BOOL), BOOL),
            "binomial input bounds")
    blocks.take(guard.then_bb, ReturnTerm)
    edge = blocks.take(guard.else_bb, JumpTerm)
    base = blocks.take(edge.terminator.target, CondJumpTerm).terminator
    require(base.cond == BinOp("||", BinOp("==", k, zero, BOOL), BinOp("==", k, n, BOOL), BOOL),
            "binomial base cases")
    blocks.take(base.then_bb, ReturnTerm)
    edge = blocks.take(base.else_bb, JumpTerm)
    branch = blocks.take(edge.terminator.target, CondJumpTerm).terminator
    update = blocks.take(branch.then_bb, JumpTerm, LetStmt)
    keep = blocks.take(branch.else_bb, JumpTerm)
    merge = blocks.take(update.terminator.target, JumpTerm, PhiStmt, LetStmt, LetStmt)
    phi, init, start = merge.stmts
    limit, i = Var("k", 2, I64), Var("i", 2, I64)
    require(branch.cond == BinOp(">", k, op(0, "-", n, k), BOOL)
            and update.stmts[0].value == op(1, "-", n, k)
            and keep.terminator.target == merge.bb_id and phi.target == limit
            and phi.sources == {keep.bb_id: k, update.bb_id: update.stmts[0].var}
            and start.value == zero, "binomial symmetry or initial value")
    loop, = root.aux_defs
    invoke = blocks.take(merge.terminator.target, JumpTerm, LetStmt, LetStmt)
    call = invoke.stmts[0].value
    require(isinstance(call, Call) and call.callee == loop.base_name
            and call.args == [start.var, init.var, limit, n], "binomial initial arguments")
    blocks.take(invoke.terminator.target, ReturnTerm)
    blocks.finish()

    blocks = Blocks(loop)
    test = blocks.take(loop.cfg.entry, CondJumpTerm).terminator
    body = blocks.take(test.then_bb, JumpTerm, LetStmt, RequireStmt, LetStmt)
    latch = blocks.take(body.terminator.target, TailCallTerm, LetStmt)
    blocks.take(test.else_bb, ReturnTerm)
    blocks.finish()
    mul, check, div = body.stmts
    step, = latch.stmts
    divisor = integer(op(4, "+", i, one))
    require(test.cond == BinOp("<", i, limit, BOOL)
            and mul.value == BinOp("*", Var("result", 2, ZZ), integer(op(3, "-", n, i)), ZZ)
            and check.source == "UB-1 div_by_zero"
            and check.cond == BinOp("!=", divisor, Lit(0, ZZ), BOOL)
            and div.value == BinOp("/", mul.var, divisor, ZZ)
            and step.value == op(2, "+", i, one)
            and latch.terminator == TailCallTerm(loop.base_name, [step.var, div.var, limit, n]),
            "binomial step or divisor")
