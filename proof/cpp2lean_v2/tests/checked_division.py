"""Proof parameters for the open, finite-run modular division CFG."""
import re
from pathlib import Path

from ir_types import (ArithmeticSite, ArrayAccess, BaseType, BinOp, Call, FieldAccess,
                      NamedType, RequireStmt, UnaryOp, Var)
from pass5_operator_resolve import execution_nodes, verify_execution_sites


def verify_division(root):
    verify_execution_sites(root)
    steps = sorted(execution_nodes(root), key=lambda s: s.site.index)
    i64 = BaseType.INT64
    if (root.base_name != "__upoly_divmod_mod" or len(steps) != 3
            or any(not isinstance(node, BinOp) or
                   node.site != ArithmeticSite(root.lean_name, idx, op, i64)
                   for idx, (node, op) in enumerate(zip(steps, "-++")))):
        raise ValueError("unexpected signed division steps")
    diff, first, other = steps
    poly = NamedType("SparsePolyZZ")
    g = Var("g", 0, poly)
    term = ArrayAccess(g, Var("__iter_idx_g_it", 3, i64), None)
    degree = FieldAccess(FieldAccess(term, "first", NamedType("UMonomial")), "deg", i64)
    checks = [(i, s.cond) for i, s in enumerate(root.cfg.blocks[0].stmts)
              if isinstance(s, RequireStmt) and s.source == "assert"]
    if checks != [(0, UnaryOp("!", Call("Array.isEmpty", [g], None), BaseType.BOOL)),
                  (9, Var("ok", 1, BaseType.BOOL))]:
        raise ValueError("unexpected signed division assertions")
    if (diff.lhs != Call("get_deg", [Var("r", 3, poly)], i64) or first.lhs != degree
            or diff.rhs != Var("deg_g", 1, i64)
            or first.lhs != other.lhs or first.rhs != other.rhs
            or first.rhs != Var("d", 1, i64)):
        raise ValueError("unexpected signed division operands")


def edit(text, before, after, count=1):
    if text.count(before) != count:
        raise ValueError(f"unexpected division input at {before!r}")
    return text.replace(before, after)


def guard_merge(text):
    gi, ri = "__iter_idx_g_it_3", "__iter_idx_r_it_3"
    text = edit(text, "(r_3 : SparsePolyZZ) : α :=",
                f"(r_3 : SparsePolyZZ)\n    (safe : MergeSafe r_3 g m d_1 {ri} {gi}) : α :=")
    # The continuation for each consumed iterator is called with the
    # guard that justified its corresponding lookup. Capture the SSA values
    # from the loop header so the guard cannot be applied to another index.
    for bb, arms in [(16, "r"), (22, "g"), (28, "r"), (34, "g"), (37, "rg")]:
        params, args = [], []
        for arm in arms:
            i, a = (ri, "r_3") if arm == "r" else (gi, "g")
            params.append(f"(h{arm} : {i} < {a}.size)")
            args.append(f"h{arm}")
        name = f"bb_{bb}"
        values = " ".join(ri if a == "r" else gi for a in arms)
        text = edit(text, f"let {name} := fun {values} ",
                    f"let {name} := fun {' '.join(params)} ")
        text = edit(text, f"{name} {values} ", f"{name} {' '.join(args)} ", 2)
    for i, a, arm in [(ri, "r_3", "r"), (gi, "g", "g")]:
        # The ordinary BB parameters shadow the header's arrays. Remove
        # just those invariant array arguments at these continuations.
        for bb in ([16, 28, 37] if arm == "r" else [22, 34]):
            old = "coeff_2 d_1 g m r_3 "
            lines = []
            for line in text.splitlines():
                if f"bb_{bb} " in line:
                    line = edit(line, old, "coeff_2 d_1 m ")
                lines.append(line)
            text = "\n".join(lines)
        text = edit(text, f"({i} + (1 : Int64))",
                    f"(advance {i} {a}.size h{arm}).val", 3)
        for n in (4, 5, 6):
            text = edit(text, f"let __iter_idx_{arm}_it_{n} : Int64 :=",
                        f"let __iter_idx_{arm}_it_{n} : Nat :=")
    text = edit(text, f"if (({ri} < (Array.size r_3)) || ({gi} < (Array.size g))) then",
                f"if hmore : {ri} < r_3.size ∨ {gi} < g.size then")
    text = edit(text, f"if ({gi} >= (Array.size g)) then",
                f"if hgend : {gi} ≥ g.size then\n"
                f"      have hr := rightExhausted _ _ _ _ hmore hgend")
    text = edit(text, f"if ({ri} >= (Array.size r_3)) then",
                f"have hg := belowEnd {gi} _ hgend\n"
                f"      if hrend : {ri} ≥ r_3.size then")
    text = edit(text, "let deg_r_1 : Int64 :=",
                f"have hr := belowEnd {ri} _ hrend\n        let deg_r_1 : Int64 :=")
    ga = f"(g[({gi}).toNatClampNeg]!)"
    ra = f"(r_3[({ri}).toNatClampNeg]!)"
    text = edit(text, f"({ga}.fst.deg + d_1)",
                f"(safeShift {ga}.fst.deg d_1 safe.shift (by rw [safeRead_eq]; exact safe.shifted)).val", 2)
    text = edit(text, f": Int64 := {ra}.fst.deg",
                f": Int64 := (safeDegree {ra}.fst.deg (by rw [safeRead_eq]; exact safe.rDegree)).val")
    text = edit(text, f"(((coeff_2 * {ga}.snd) % m) % m)",
                f"(modTwice (coeff_2 * {ga}.snd) m safe.modulus)", 2)
    text = edit(text, ga, f"(safeRead g {gi} hg)", 5)
    text = edit(text, ra, f"(safeRead r_3 {ri} hr)", 7)
    for n in range(1, 10, 2):
        text = edit(text, f"(ZZ.fdiv_r c_{n} c_{n} m)",
                    f"(reduceCoeff c_{n} c_{n} m safe.modulus)")
    text, consumed = re.subn(r"^ +@cpp2lean_require \(h_nonzero\): \(m != 0\)\n", "", text, flags=re.M)
    if consumed != 4:
        raise ValueError("expected two reductions on each divisor-only arm")
    return text


def guard_outer(text):
    text = edit(text, "(lc_inv_2 m : ZZ) : α :=",
                "(lc_inv_2 m : ZZ) (hm : m ≠ 0) (hg : 0 ≤ deg_g_1.toInt) : α :=")
    text = edit(text, "if ((! (Array.isEmpty r_3)) &&", "if hactive : ((! (Array.isEmpty r_3)) &&")
    text = edit(text, "let d_1 : Int64 := ((get_deg r_3) - deg_g_1)",
                "have hr := activeHead r_3 deg_g_1 hactive\n"
                "    let d_1 : Int64 := (CheckedInt.difference64 (get_deg r_3) deg_g_1 hg hr.2).val")
    text = edit(text, "    @cpp2lean_require (h_nonempty): (! (Array.isEmpty r_3))\n", "")
    text = edit(text, "(SparsePolyZZ.front! r_3)", "(liveHead r_3 hr.1)")
    text = edit(text, "(ZZ.fdiv_r coeff_1 coeff_1 m)", "(reduceCoeff coeff_1 coeff_1 m hm)")
    for letter in ("g", "r"):
        i = f"__iter_idx_{letter}_it_1"
        # C++ iterator positions, no machine-word addition.
        j = f"__iter_idx_{letter}_it_2"
        text = edit(text, f"let {i} : Int64 := (0 : Int64)", f"let {i} : Nat := 0")
        text = edit(text, f"let {j} : Int64 := ({i} + (1 : Int64))", f"let {j} : Nat := {i} + 1")
    return text


def guard_entry(text, coeff):
    text = edit(text, "(f g : SparsePolyZZ) (m : ZZ) : α :=",
                "(f g : SparsePolyZZ) (m : ZZ)\n    (hg : 0 < g.size) (hm : m ≠ 0)\n"
                "    (_invert : (ZZ.invert 0 g[0]!.2 m).1 = true) : α :=")
    text = edit(text, "  @cpp2lean_assert (! (Array.isEmpty g))\n", "")
    text = edit(text, "  @cpp2lean_assert ok_1\n", "")
    text = edit(text, "  @cpp2lean_require (h_nonempty): (! (Array.isEmpty g))\n", "")
    text = edit(text, "(SparsePolyZZ.front! g)", "(liveHead g hg)")
    text = edit(text, "__upoly_mod_coeff_upoly_ir r_1 m)", "__upoly_mod_coeff_upoly_ir r_1 m hm)")
    coeff = edit(coeff, "(m : ZZ) (__x :", "(m : ZZ) (hm : m ≠ 0) (__x :")
    coeff = edit(coeff, "(ZZ.fdiv_r __x.snd __x.snd m)", "(reduceCoeff __x.snd __x.snd m hm)")
    coeff = edit(coeff, "(m : ZZ) : SparsePolyZZ :=", "(m : ZZ) (hm : m ≠ 0) : SparsePolyZZ :=")
    coeff = edit(coeff, "filt1_ir m)", "filt1_ir m hm)")
    return text, coeff


def checked_bodies(merge, outer, entry, coeff):
    guards = (Path(__file__).parent / "fixtures" / "divmod_guards.lean.in").read_text()
    entry, coeff = guard_entry(entry, coeff)
    merge, outer = guard_merge(merge), guard_outer(outer)
    for body in (merge, outer, entry, coeff):
        if "@cpp2lean_require" in body or "@cpp2lean_assert" in body:
            raise ValueError("unconsumed division requirement")
    return guards.rstrip(), merge, outer, entry, coeff
