"""Generate the strict, well-founded L1 control flow for C++ ``__factor_Zp``.

The generated entry preserves the source make-monic/SQF/DDF/EDF call order
and all three nested range-for loops.  Component implementations are supplied
as ``RawExec`` operations, so this artifact cannot dispatch to an L2 model.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

from build_pass8_corpus import AST_CACHE, verify_aggregate_sources, lower_to_mir
from pass8_codegen import emit_template


OUT = (
    Path(__file__).resolve().parents[2]
    / "lean"
    / "CLPoly"
    / "Generated"
    / "StrictFactorZp.lean"
)


def edit(source: str, before: str, after: str) -> str:
    if source.count(before) != 1:
        raise ValueError(f"expected one Pass 8 FactorZp fragment: {before!r}")
    return source.replace(before, after, 1)


def checked_range_loop(body, n, item):
    arr, idx = f"__rangefor_cont_{n}_2", f"__rangefor_idx_{n}_2"
    guard = f"({idx} < (Array.size {arr}))"
    body = edit(body, f"if {guard} then", f"if live : {guard} then")
    body = edit(body, f"{arr}[({idx})]!", f"{arr}[{idx}]'live")
    return edit(body, f"Array.set! {arr} {idx} {item}", f"Array.set {arr} {idx} {item} live")


def lift_call(source: str, binding: str, before: str, after: str) -> str:
    """Run the emitted let RHS through RawExec, preserving its continuation."""
    lines = source.splitlines()
    pattern = rf"^( +)let {binding} : .+ := \({re.escape(before)}\)$"
    [(idx, match)] = [(idx, match) for idx, line in enumerate(lines)
                      if (match := re.fullmatch(pattern, line))]
    indent = match[1]
    end = idx + 1
    while end < len(lines) and lines[end].startswith(indent) and lines[end] != indent + "else":
        end += 1
    return "\n".join(lines[:idx] + [
        f"{indent}match {after} with",
        f"{indent}| .error fault => .error fault",
        f"{indent}| .ok {binding} =>",
        *("  " + line for line in lines[idx + 1:end]),
    ] + lines[end:])


def lower_middle(source: str) -> str:
    _, body = source.split("\n", 1)
    body = edit(body, "((0 : Int64), __rangefor_cont_1_2, result_3, rng_3)", ".ok (result_3, rng_3)")
    body = edit(body, "let rng_4 : Rng", "let rng_4 : State")
    body = edit(body, "_loop___factor_Zp_1_ir __rangefor_idx_1_3 __rangefor_cont_1_3 rng_4 result_4 sj_ej_1",
                "_loop___factor_Zp_1_raw_ir ops __rangefor_cont_1_3 multiplicity __rangefor_idx_1_3 rng_4 result_4")
    body = edit(body, " result_3 sj_ej_1)", " result_3 (#[], multiplicity))")
    body = lift_call(body, "__refret_1_1", "__edf_Zp_ir factors_k_1 gk_dk_1.fst gk_dk_1.snd rng_3",
                     "ops.edf factors_k_1 gk_dk_1.fst gk_dk_1.snd rng_3")
    return """def _loop___factor_Zp_1_raw_ir {State : Type} (ops : FactorZpRawOps State)
    (__rangefor_cont_1_2 : Array (SparsePolyZp × UInt64)) (multiplicity : UInt64)
    (__rangefor_idx_1_2 : Nat) (rng_3 : State) (result_3 : Array (SparsePolyZp × UInt64)) :
    RawExec (Array (SparsePolyZp × UInt64) × State) :=
""" + body + "\ndecreasing_by simp only [Array.size_set]; omega"


def lower_outer(source: str) -> str:
    _, body = source.split("\n", 1)
    body = edit(body, "((0 : Int64), __rangefor_cont_0_2, result_2)", ".ok result_2")
    body = edit(body, "    let __rangefor_cont_1_2 : Array (SparsePolyZp × UInt64) := __loop_ret___factor_Zp_1_1.2.1\n", "")
    body = edit(body, "    let _ddf_2 : Array (SparsePolyZp × UInt64) := __rangefor_cont_1_2\n", "")
    body = edit(body, "__loop_ret___factor_Zp_1_1.2.2.1", "__loop_ret___factor_Zp_1_1.1")
    body = edit(body, "let rng_3 : Rng := __loop_ret___factor_Zp_1_1.2.2.2", "let rng_3 : State := __loop_ret___factor_Zp_1_1.2")
    body = edit(body, "_loop___factor_Zp_2_ir __rangefor_idx_0_3 __rangefor_cont_0_3 rng_3 result_3",
                "_loop___factor_Zp_2_raw_ir ops __rangefor_cont_0_3 __rangefor_idx_0_3 rng_3 result_3")
    body = lift_call(body, "__loop_ret___factor_Zp_1_1",
                    "_loop___factor_Zp_1_ir __rangefor_idx_1_1 __rangefor_cont_1_1 rng_2 result_2 sj_ej_1",
                    "_loop___factor_Zp_1_raw_ir ops __rangefor_cont_1_1 sj_ej_1.snd __rangefor_idx_1_1 rng_2 result_2")
    body = lift_call(body, "ddf_1", "__ddf_Zp_ir sj_ej_1.fst", "ops.ddf sj_ej_1.fst")
    return """def _loop___factor_Zp_2_raw_ir {State : Type} (ops : FactorZpRawOps State)
    (__rangefor_cont_0_2 : Array (SparsePolyZp × UInt64)) (__rangefor_idx_0_2 : Nat)
    (rng_2 : State) (result_2 : Array (SparsePolyZp × UInt64)) :
    RawExec (Array (SparsePolyZp × UInt64)) :=
""" + body + "\ndecreasing_by simp only [Array.size_set]; omega"


def lower_entry(source: str) -> str:
    _, body = source.split("\n", 1)
    body = edit(body, "  @cpp2lean_assert (! (Array.isEmpty f))\n"
        "  @cpp2lean_require (h_nonempty): (! (Array.isEmpty f))\n", "")
    body = edit(body, "(((SparsePolyZp.front! f).snd, (#[])))", ".ok ((f[0]'live).snd, #[])")
    body = edit(body, "    @cpp2lean_require (h_nonempty): (! (Array.isEmpty f))\n", "")
    body = edit(body, "(SparsePolyZp.front! f)", "(f[0]'live)")
    # The caller supplies the initial state at the approved abstract RNG boundary.
    body = edit(body, "let rng_1 : Rng := (Rng.mk (42 : Int32))", "let rng_1 : State := initialRng")
    body = edit(body, "    let __rangefor_cont_0_2 : Array (SparsePolyZp × UInt64) := __loop_ret___factor_Zp_2_1.2.1\n", "")
    body = edit(body, "    let _sqf_2 : Array (SparsePolyZp × UInt64) := __rangefor_cont_0_2\n", "")
    body = edit(body, "    let result_2 : Array (SparsePolyZp × UInt64) := __loop_ret___factor_Zp_2_1.2.2\n", "")
    body = edit(body, "((lc_1, (id result_6)))", ".ok (lc_1, id result_6)")
    body = lift_call(body, "__loop_ret___factor_Zp_2_1",
                    "_loop___factor_Zp_2_ir __rangefor_idx_0_1 __rangefor_cont_0_1 rng_1 result_1",
                    "_loop___factor_Zp_2_raw_ir ops __rangefor_cont_0_1 __rangefor_idx_0_1 rng_1 result_1")
    body = edit(body, "| .ok __loop_ret___factor_Zp_2_1 =>", "| .ok result_2 =>")
    body = lift_call(body, "sqf_1", "__squarefree_Zp_ir f_1", "ops.squarefree f_1")
    body = lift_call(body, "__refret_0_1", "__upoly_make_monic_ir f", "ops.makeMonic f")
    return """def __factor_Zp_raw_ir {State : Type} (ops : FactorZpRawOps State)
    (initialRng : State) (f : SparsePolyZp) : RawExec (Zp × Array (SparsePolyZp × UInt64)) :=
  if live : 0 < f.size then
""" + "\n".join("  " + line for line in body.splitlines()) + "\n  else .error .assertionFailure"


def pass8_parts(ast):
    from checked_ddf import verify_heads
    root = lower_to_mir(ast)
    verify_heads([root])
    parts = {f.base_name: emit_template(f) for f in (*root.aux_defs, root)}
    if set(parts) != {"_lambda___factor_Zp_1", "_loop___factor_Zp_0",
                      "_loop___factor_Zp_1", "_loop___factor_Zp_2", "__factor_Zp"}:
        raise ValueError("unexpected Pass 8 FactorZp call closure")
    return parts


def generate_strict_factor_zp(parts: dict[str, str]) -> str:
    prefix = r'''-- Auto-generated strict raw C++ control flow for `__factor_Zp`.
import CLPoly.Generated.StrictSquarefreeZp
import CLPoly.Generated.StrictDDF
import CLPoly.Generated.StrictEDF

set_option autoImplicit false

namespace Generated.StrictFactorZp

/-- The concrete callees of the C++ `__factor_Zp` entry.  Every field is an
effectful L1 execution; no L2 polynomial algorithm occurs in this interface. -/
structure FactorZpRawOps (State : Type) where
  makeMonic : SparsePolyZp → RawExec (Zp × SparsePolyZp)
  squarefree : SparsePolyZp → RawExec (Array (SparsePolyZp × UInt64))
  ddf : SparsePolyZp → RawExec (Array (SparsePolyZp × UInt64))
  edf : Array SparsePolyZp → SparsePolyZp → UInt64 → State →
    RawExec (Array SparsePolyZp × State)
'''

    comparator = parts["_lambda___factor_Zp_1"].removeprefix("partial ")
    loop = checked_range_loop(parts["_loop___factor_Zp_0"], 2, "hi_1")
    return prefix + '\n' + comparator + '\n\n' + loop + r'''

/-- Project the accumulator. The Pass 8 loop reads only the multiplicity
from its final pair parameter. -/
def _loop___factor_Zp_0_raw_ir (factors : Array SparsePolyZp)
    (multiplicity : UInt64) (index : Nat)
    (result : Array (SparsePolyZp × UInt64)) :
    Array (SparsePolyZp × UInt64) :=
  (_loop___factor_Zp_0_ir index factors result (#[], multiplicity)).2.2

''' + "\n\n".join((
        checked_range_loop(lower_middle(parts["_loop___factor_Zp_1"]), 1, "gk_dk_1"),
        checked_range_loop(lower_outer(parts["_loop___factor_Zp_2"]), 0, "sj_ej_1"),
        lower_entry(parts["__factor_Zp"]),
    )) + '''

end Generated.StrictFactorZp
'''


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    parts = pass8_parts(json.loads((AST_CACHE / "__factor_Zp.json").read_text()))
    generated = generate_strict_factor_zp(parts)
    if args.check:
        if not OUT.exists() or OUT.read_text() != generated:
            raise SystemExit(f"generated output is stale: {OUT}")
        verify_aggregate_sources(['__factor_Zp'])
        print("PASS: Strict and RawExec factor_zp outputs are reproducible from the same ASTs")
        return
    OUT.write_text(generated)


if __name__ == "__main__":
    main()
