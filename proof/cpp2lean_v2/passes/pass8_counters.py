"""Total lowering for loops with proof-carrying signed steps."""
from class_map import CHECKED_COUNTERS
from ir_types import (
    ArithmeticSite, ArrayAccess, BaseType, BinOp, Call, Cast, CondJumpTerm, FieldAccess, JumpTerm,
    LetStmt, Lit, NamedType, PairType, PhiStmt, RequireStmt, ReturnTerm, TailCallTerm, TupleExpr,
    UnaryOp, UnknownExpr, UnknownType, Var,
)
from pass8_codegen import EmitCtx, emit_expr, emit_params, emit_terminator, emit_type, emit_var_name

I32, U64, ZZ = BaseType.INT32, BaseType.UINT64, NamedType("ZZ")
HENSEL = CHECKED_COUNTERS["__hensel_lift"][1]
FULL = CHECKED_COUNTERS["__vanhoeij_full_precision"][1]
DIAGONAL = CHECKED_COUNTERS["__vanhoeij_try_recombine"][1]


def require(ok, detail):
    if not ok:
        raise ValueError(f"unsupported signed counter: {detail}")


def expr(node):
    return emit_expr(node, EmitCtx())


def integer(node):
    return Call("__ctor__(({a0}) : Int)", [node], ZZ)


class Blocks:
    """Consume each block once, following terminators rather than block IDs."""
    def __init__(self, func):
        require(func.cfg is not None and not func.requires, func.lean_name)
        self.remaining = dict(func.cfg.blocks)

    def take(self, index, term, *stmts):
        b = self.remaining.pop(index, None)
        require(b is not None and b.bb_id == index and isinstance(b.terminator, term)
                and tuple(map(type, b.stmts)) == stmts, f"block {index}")
        return b

    def finish(self):
        require(not self.remaining, f"unhandled blocks {sorted(self.remaining)}")


def verify_step(loop, stmt, counter):
    """A proof for any other SSA value cannot justify this addition."""
    site = ArithmeticSite(loop.base_name, 0, "+", I32)
    require(stmt.ty == stmt.var.ty == I32 and stmt.var.name == counter.name
            and stmt.var != counter
            and stmt.value == BinOp("+", counter, Lit(1, I32), I32, site),
            f"{loop.lean_name} signed unit step")


def increment(loop, stmt, counter, proof):
    verify_step(loop, stmt, counter)
    return f"(CheckedInt.increment32 {expr(stmt.value.lhs)} {proof}).val"


def power_update(stmt, power, p):
    require(stmt.ty == stmt.var.ty == ZZ and stmt.var.name == power.name
            and stmt.var != power and stmt.value == BinOp("*", power, integer(p), ZZ),
            "power update")
    return expr(stmt.value)


def loop_args(loop, name, args, result):
    require(loop.base_name == name and not loop.aux_defs
            and loop.ret_ty == PairType(BaseType.INT64, result)
            and [(p.name, p.ty) for p in loop.params] == [(v.lean_name(), v.ty) for v in args],
            f"{name} parameters")


def emit_hensel(loop):
    i, target = Var("i", 2, I32), Var("target", 4, ZZ)
    limit, p = Var("a_target", 0, I32), Var("p", 0, U64)
    loop_args(loop, HENSEL, [i, target, limit, p], ZZ)
    blocks = Blocks(loop)
    guard = blocks.take(loop.cfg.entry, CondJumpTerm).terminator
    require(guard.cond == BinOp("<", i, limit, BaseType.BOOL), "Hensel guard")
    body = blocks.take(guard.then_bb, JumpTerm, LetStmt)
    latch = blocks.take(body.terminator.target, TailCallTerm, LetStmt)
    done = blocks.take(guard.else_bb, ReturnTerm)
    blocks.finish()
    mul, step = body.stmts[0], latch.stmts[0]
    require(latch.terminator == TailCallTerm(HENSEL, [step.var, mul.var, limit, p]),
            "Hensel back edge")
    require(done.terminator.value == TupleExpr([Lit(0, BaseType.INT64), target]), "Hensel exit")
    power = power_update(mul, target, p)
    succ = increment(loop, step, i, f"(CheckedInt.notMax_of_lt {expr(i)} {expr(limit)} hmore)")
    inner = EmitCtx(indent=2)
    return f"""def {loop.lean_name} {emit_params(loop.params)} : {emit_type(loop.ret_ty)} :=
  if hmore : {expr(guard.cond)} then
    let {emit_var_name(mul.var)} : ZZ := {power}
    let {emit_var_name(step.var)} : Int32 := {succ}
{emit_terminator(latch.terminator, latch.bb_id, inner)}
  else
{emit_terminator(done.terminator, done.bb_id, inner)}
termination_by ({expr(limit)}.toInt - {expr(i)}.toInt).toNat
decreasing_by
  simp only [{expr(step.var)}, CheckedInt.increment32_exact]
  have hlt := Int32.lt_iff_toInt_lt.mp hmore
  omega"""


def full_entry(root, loop, p, target):
    require(root.base_name == "__vanhoeij_full_precision" and root.ret_ty == I32
            and [(a.name, a.ty) for a in root.params] == [("p", U64), ("target", ZZ)],
            "full precision signature")
    blocks = Blocks(root)
    start = blocks.take(root.cfg.entry, JumpTerm, RequireStmt, LetStmt, LetStmt)
    call = blocks.take(start.terminator.target, JumpTerm, LetStmt, LetStmt)
    done = blocks.take(call.terminator.target, ReturnTerm)
    blocks.finish()
    req, initial, power = start.stmts
    require(req.source == "assert" and req.cond == BinOp(">=", p, Lit(2, U64), BaseType.BOOL),
            "prime lower bound")
    require(initial.ty == I32 and initial.value == Lit(0, I32) and power.ty == ZZ
            and power.value == integer(Lit(1, I32)), "initial values")
    invoke, result = call.stmts
    require(invoke.value == Call(loop.base_name, [power.var, initial.var, p, target], loop.ret_ty)
            and result.value == FieldAccess(invoke.var, "snd", I32)
            and done.terminator.value == result.var, "precision invocation")
    return expr(power.value), expr(initial.value)


def emit_full(root, name):
    """Both Pass 8 and Strict use the source guard, throw edge and recursive state."""
    require(len(root.aux_defs) == 1, "precision loop count")
    loop = root.aux_defs[0]
    pa, exponent = Var("pa", 2, ZZ), Var("exponent", 2, I32)
    p, target = Var("p", 0, U64), Var("target", 0, ZZ)
    loop_args(loop, FULL, [pa, exponent, p, target], I32)
    start, zero = full_entry(root, loop, p, target)
    blocks = Blocks(loop)
    guard = blocks.take(loop.cfg.entry, CondJumpTerm).terminator
    require(guard.cond == BinOp("<=", pa, target, BaseType.BOOL), "power guard")
    done = blocks.take(guard.else_bb, ReturnTerm)
    require(done.terminator.value == TupleExpr([Lit(0, BaseType.INT64), exponent]), "exponent exit")
    branch = blocks.take(guard.then_bb, CondJumpTerm).terminator
    require(branch.cond == BinOp("==", exponent, Lit(2147483647, I32), BaseType.BOOL),
            "overflow guard")
    error = blocks.take(branch.then_bb, JumpTerm, LetStmt)
    ok = blocks.take(branch.else_bb, JumpTerm)
    throw = error.stmts[0].value
    # The caller checks the exception constructor against Clang before lowering.
    require(isinstance(throw, UnknownExpr) and throw.kind == "CXXThrowExpr"
            and error.terminator == ok.terminator, "overflow throw")
    body = blocks.take(ok.terminator.target, TailCallTerm, LetStmt, LetStmt)
    blocks.finish()
    mul, step = body.stmts
    require(body.terminator == TailCallTerm(FULL, [mul.var, step.var, p, target]),
            "full precision back edge")
    power = power_update(mul, pa, p)
    succ = increment(loop, step, exponent, "hmax")
    x, e = expr(pa), expr(exponent)
    return f"""def {name}Loop (p : UInt64) (hp : 2 ≤ p.toNat) (target {x} : ZZ)
    (hpa : 0 < {x}) ({e} : Int32) : RawExec Int32 :=
  if hcontinue : {x} ≤ target then
    if hmax : {expr(branch.cond.lhs)} = {expr(branch.cond.rhs)} then .error .arithmeticOverflow
    else {name}Loop p hp target {power}
      (Int.mul_pos hpa (by omega)) {succ}
  else .ok {expr(done.terminator.value.elems[1])}
termination_by (target + 1 - {x}).toNat
decreasing_by
  have hpInt : (2 : Int) ≤ p.toNat := by exact_mod_cast hp
  have hd := Int.mul_le_mul_of_nonneg_left (c := {x}) hpInt (Int.le_of_lt hpa)
  change {x} * 2 ≤ {x} * (p.toNat : Int) at hd
  simp only [ZZ] at *
  rw [Int.toNat_lt_toNat (by omega : (0 : Int) < target + 1 - {x})]
  omega

def {name} (p : UInt64) (target : ZZ) : RawExec Int32 :=
  if hp : 2 ≤ p.toNat then {name}Loop p hp target {start} (by decide) {zero}
  else .error .assertionFailure"""

def emit_diagonal(loop):
    """The source row and column must be the same guarded Int32 SSA value."""
    i, stop = Var("i", 2, I32), Var("r", 1, I32)
    matrix = Var("matrix", 2, NamedType("LLLMatrix"))
    scale = Var("scale", 1, ZZ)
    loop_args(loop, DIAGONAL, [i, matrix, stop, scale], matrix.ty)
    blocks = Blocks(loop)
    head = blocks.take(loop.cfg.entry, CondJumpTerm).terminator
    require(head.cond == BinOp("<", i, stop, BaseType.BOOL), "diagonal guard")
    body = blocks.take(head.then_bb, JumpTerm, RequireStmt, RequireStmt,
                       RequireStmt, RequireStmt, LetStmt)
    proof = RequireStmt(BinOp(">=", i, Lit(0, I32), BaseType.BOOL),
                        "h_nonneg", "UB cast: nonneg")
    word = Call("__cast__({x}).toInt64.toUInt64", [i], U64)

    def bounds(array):
        size = Call("Array.size", [array], BaseType.NAT)
        return RequireStmt(BinOp("<", word, size, BaseType.BOOL),
                           "h_in_bounds", "UB-2 array_oob")

    require(body.stmts[:-1] == [proof, proof, bounds(matrix), bounds(ArrayAccess(matrix, word))],
            "diagonal index projection")
    update = body.stmts[-1]
    idx = Cast(word, U64, BaseType.NAT, "IntegralCast")
    row = Call("Array.set!", [ArrayAccess(matrix, word), idx, scale], UnknownType(""))
    require(update.value == Call("Array.set!", [matrix, idx, row], UnknownType("")),
            "diagonal assignment")
    latch = blocks.take(body.terminator.target, TailCallTerm, LetStmt)
    step, = latch.stmts
    verify_step(loop, step, i)
    require(latch.terminator == TailCallTerm(DIAGONAL, [step.var, update.var, stop, scale]),
            "diagonal back edge")
    done = blocks.take(head.else_bb, ReturnTerm)
    require(done.terminator.value == TupleExpr([Lit(0, BaseType.INT64), matrix]), "diagonal exit")
    blocks.finish()
    return """def diagonalNext (index : Nat) (h : index + 1 < 2 ^ 31) :
    {j : Nat // j = index + 1 ∧ j < 2 ^ 31} :=
  let i := Int32.ofNat index
  have he : i.toInt = index := Int32.toInt_ofNat_of_lt (by omega)
  have hm : i ≠ 2147483647 := by
    intro hmax
    rw [hmax] at he
    change (2147483647 : Int) = index at he
    omega
  let j := CheckedInt.increment32 i hm
  have hj := j.property
  ⟨j.val.toInt.toNat, by omega⟩

def diagonalRun (scale : ZZ) (stop index : Nat) (matrix : StrictRecombine.LLLMatrix)
    (limit : stop < 2 ^ 31) : RawExec StrictRecombine.LLLMatrix :=
  if hindex : index < stop then
    if hr : index < matrix.size then
      if hc : index < matrix[index].size then
        diagonalRun scale stop (diagonalNext index (by omega)).val
          (matrix.set index (matrix[index].set index scale)) limit
      else .error (.outOfBounds 1 index)
    else .error (.outOfBounds 0 index)
  else .ok matrix
termination_by stop - index
decreasing_by
  rw [(diagonalNext index (by omega)).property.1]
  omega"""


def verify_random(root):
    """Check both signed subtractions and the control edges supplying their proofs."""
    i64 = BaseType.INT64
    name = "_loop___upoly_random_0"
    require(root.base_name == "__upoly_random" and len(root.aux_defs) == 1,
            "random entry")
    loop, = root.aux_defs
    require(loop.base_name == name and not loop.aux_defs, "random loop")
    zero = Lit(0, i64)
    degree, p = Var("max_deg", 0, i64), Var("p", 0, U64)
    rng, poly = NamedType("Rng"), NamedType("SparsePolyZp")
    d = Var("d", 2, i64)

    def decrement(stmt, operand, index):
        site = ArithmeticSite(root.lean_name, index, "-", i64)
        require(stmt.var == Var("d", 1 + 2 * index, i64) and stmt.ty == i64
                and stmt.value == BinOp("-", operand, Lit(1, i64), i64, site),
                "random signed decrement")

    entry = Blocks(root)
    head = entry.take(root.cfg.entry, CondJumpTerm, RequireStmt, LetStmt, LetStmt)
    guard = head.terminator
    check, dist, empty = head.stmts
    require(check.source == "uniform_int_distribution"
            and check.cond == BinOp(">", p, Lit(0, U64), BaseType.BOOL)
            and dist.value == p and empty.value == Call("__ctor__SparsePolyZp.empty", [], poly)
            and guard.cond == BinOp("<=", degree, zero, BaseType.BOOL), "random degree guard")
    early = entry.take(guard.then_bb, ReturnTerm)
    require(early.terminator.value == TupleExpr([empty.var, Var("rng", 0)]), "random empty state")
    start = entry.take(guard.else_bb, JumpTerm)
    init = entry.take(start.terminator.target, JumpTerm, LetStmt)
    first, = init.stmts
    decrement(first, degree, 0)
    call = entry.take(init.terminator.target, JumpTerm, LetStmt, LetStmt, LetStmt)
    result, value, state = call.stmts
    require(result.value == Call(name, [Var("rng", 0, rng), first.var, empty.var, dist.var, p],
                                 result.ty), "random initial cursor")
    done = entry.take(call.terminator.target, ReturnTerm)
    require(state.var == Var("rng", 1, rng) and
            done.terminator.value == TupleExpr([value.var, Var("rng", 1)]), "random loop result")
    entry.finish()

    blocks = Blocks(loop)
    test = blocks.take(loop.cfg.entry, CondJumpTerm).terminator
    require(test.cond == BinOp(">=", d, zero, BaseType.BOOL), "random cursor guard")
    stop = blocks.take(test.else_bb, ReturnTerm)
    acc, current = Var("result", 2, poly), Var("rng", 1, rng)
    require(stop.terminator.value == TupleExpr([zero, acc, current]), "random stop")
    draw = blocks.take(test.then_bb, CondJumpTerm, LetStmt, LetStmt, LetStmt)
    pair, advanced, coeff = draw.stmts
    require(pair.value == Call("edfDrawBelow", [current, dist.var], U64)
            and advanced.value == FieldAccess(pair.var, "snd", rng)
            and coeff.value == FieldAccess(pair.var, "fst", U64)
            and draw.terminator.cond == BinOp("!=", coeff.var, Lit(0, U64), BaseType.BOOL),
            "random draw")
    push = blocks.take(draw.terminator.then_bb, JumpTerm, LetStmt)
    skip = blocks.take(draw.terminator.else_bb, JumpTerm)
    join = blocks.take(push.terminator.target, JumpTerm, PhiStmt)
    phi, = join.stmts
    require(skip.terminator.target == join.bb_id
            and phi.sources == {push.bb_id: push.stmts[0].var, skip.bb_id: acc},
            "random coefficient join")
    latch = blocks.take(join.terminator.target, TailCallTerm, LetStmt)
    step, = latch.stmts
    decrement(step, d, 1)
    require(latch.terminator == TailCallTerm(name, [advanced.var, step.var, phi.target,
                                                    dist.var, p]), "random back edge")
    blocks.finish()
    return loop, f"bb_{join.bb_id}"


def verify_tree(root):
    """Validate the types and SSA operands consumed by the interval proofs."""
    from pass5_operator_resolve import execution_nodes, verify_execution_sites
    verify_execution_sites(root)
    one = Lit(1, I32)
    start, mid, stop = Var("start", 0, I32), Var("mid", 1, I32), Var("end", 0, I32)
    expected = []

    def register(op, *args):
        site = ArithmeticSite(root.lean_name, len(expected), op, I32)
        if op == "neg":
            expected.append(UnaryOp("-", one, I32, site))
        else:
            expected.append(BinOp(op, *args, I32, site))

    if root.base_name == "__hensel_tree_build_recursive":
        require(len(root.aux_defs) == 2, "tree product loops")
        register("-", stop, start)
        for loop, lo, hi, version in zip(root.aux_defs, [start, mid], [mid, stop], [2, 5]):
            index = Var("i", version, I32)
            register("+", lo, one)
            register("+", index, one)
            guard = loop.cfg.blocks[loop.cfg.entry].terminator
            require(isinstance(guard, CondJumpTerm)
                    and guard.cond == BinOp("<", index, hi, BaseType.BOOL), "tree loop guard")
            edges = [b for b in loop.cfg.blocks.values() if isinstance(b.terminator, TailCallTerm)]
            require(len(edges) == 1 and len(edges[0].stmts) == 1, "tree back edge")
            latch = edges[0]
            step, = latch.stmts
            require(isinstance(step, LetStmt) and step.value == expected[-1]
                    and step.var == Var("i", version + 1, I32)
                    and latch.terminator.target_func == loop.base_name
                    and latch.terminator.args.count(step.var) == 1
                    and latch.terminator.args.count(hi) == 1, "tree successor")
        for hi, lo in ((mid, start), (stop, mid)):
            register("-", hi, lo)
            register("neg")
    else:
        require(root.base_name in {"__hensel_extract_factors", "__hensel_lift_recursive"},
                "unknown tree consumer")
        register("neg")
        register("neg")
    actual = sorted(execution_nodes(root), key=lambda node: node.site.index)
    require(actual == expected, "signed tree operand or sentinel")
