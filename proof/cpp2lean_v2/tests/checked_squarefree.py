"""Transfer the pth-root checks to the live term and raw recursive calls."""
from textwrap import indent

from checked_ddf import edit
from ir_types import (BaseType, BinOp, Call, FieldAccess, Lit, NamedType,
                      PairType, RequireStmt, UnaryOp, Var)


def verify_asserts(root, sqf):
    def checks(fn):
        return [(i, s.cond) for bb in fn.cfg.blocks.values()
                for i, s in enumerate(bb.stmts)
                if isinstance(s, RequireStmt) and s.source == "assert"]
    u, b = BaseType.UINT64, BaseType.BOOL
    mono = NamedType("UMonomial")
    term = Var("term", 1, PairType(mono, NamedType("Zp")))
    degree = FieldAccess(FieldAccess(term, "first", mono), "deg", BaseType.INT64)
    cast = Call("__cast__({x}).toUInt64", [degree], u)
    remainder = BinOp("%", cast, Var("p", 1, u), u)
    loop, = root.aux_defs
    if checks(loop) != [(3, BinOp("==", remainder, Lit(0, u), b))]:
        raise ValueError("unexpected pth-root assertion")
    head = Var("f", 0, NamedType("SparsePolyZp"))
    if checks(sqf) != [(0, UnaryOp("!", Call("Array.isEmpty", [head], None), b))]:
        raise ValueError("unexpected SQF assertion")


def guard_root(loop, entry):
    pair = "(Int64 × SparsePolyZp)"
    loop = edit(loop, f" : {pair} :=", f" : RawExec {pair} :=")
    loop = edit(loop, "if (__rangefor_idx_0_2 <", "if live : (__rangefor_idx_0_2 <")
    loop = edit(loop, "__rangefor_cont_0_1[(__rangefor_idx_0_2)]!",
                "__rangefor_cont_0_1[__rangefor_idx_0_2]'live")
    before, after = loop.split("""    @cpp2lean_require (h_nonneg): (term_1.fst.deg >= (0 : Int64))
    @cpp2lean_require (h_nonzero): (p_1 != (0 : UInt64))
    @cpp2lean_assert ((((term_1.fst.deg).toUInt64) % p_1) == (0 : UInt64))
    @cpp2lean_require (h_nonneg): (term_1.fst.deg >= (0 : Int64))
    @cpp2lean_require (h_fits_int64): ((((term_1.fst.deg).toUInt64) / p_1) <= (9223372036854775807 : UInt64))
    @cpp2lean_require (h_nonzero): (p_1 != (0 : UInt64))
""")
    call, end = after.split("  else\n    ((0 : Int64), g_2)")
    call = edit(call, "((((term_1.fst.deg).toUInt64) / p_1)).toInt64", "quotient.toInt64")
    loop = before + """    if p_1 = 0 then .error .arithmeticDomain
    else if term_1.fst.deg < 2 ^ 63 then
      if term_1.fst.deg.toUInt64 % p_1 = 0 then
        let quotient := term_1.fst.deg.toUInt64 / p_1
        if quotient.toNat < 2 ^ 63 then
""" + indent(call, "      ") + """        else .error .arithmeticOverflow
      else .error .assertionFailure
    else .error .arithmeticOverflow
  else
    .ok ((0 : Int64), g_2)""" + end
    entry = edit(entry, " : SparsePolyZp :=\n  @cpp2lean_require (h_nonempty): (! (Array.isEmpty f))\n",
                 " : RawExec SparsePolyZp :=\n")
    entry = edit(entry, "(SparsePolyZp.front! f)", "(f[0]'live)")
    header, body = entry.split(" :=\n", 1)
    var = "__loop_ret___extract_pth_root_0_1"
    body = edit(body, f"let {var} : {pair} := ", "match ")
    body = edit(body, f"\n  let g_2 : SparsePolyZp := {var}.snd\n  g_2",
                f" with\n  | .ok {var} => .ok {var}.snd\n  | .error fault => .error fault")
    return loop, header + " :=\n  if live : 0 < f.size then\n" + indent(body, "  ") + "\n  else .error .assertionFailure"


def checked_step(step):
    step = edit(step, "  @cpp2lean_assert (! (Array.isEmpty f))\n", "")
    step = edit(step, "  @cpp2lean_require (h_nonempty): (! (Array.isEmpty f))\n", "")
    step = edit(step, "(SparsePolyZp.front! f)", "(f[0]'(ops.entryLive f state.valid))")
    for n, ref, arg, indent_by in [(1, 0, "f", 4), (3, 2, "c_2", 8)]:
        pad = " " * indent_by
        step = edit(step, pad + f"let g_{n} : SparsePolyZp := (__extract_pth_root_ir {arg})\n"
                    + pad + f"let __refret_{ref}_1 : (Zp × SparsePolyZp) := (Generated.StrictDDF.__upoly_make_monic_ir g_{n})\n"
                    + pad + f"let g_{n+1} : SparsePolyZp := __refret_{ref}_1.snd\n", "")
        step = edit(step, f".descend ⟨g_{n+1}, hstep.1⟩ hstep.2",
                    f".descend ⟨pass8RootMonic {arg} hstep.choose, hstep.choose_spec.1⟩ hstep.choose_spec.2")
    return step
