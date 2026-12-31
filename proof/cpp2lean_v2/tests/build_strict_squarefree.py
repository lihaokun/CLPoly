"""Generate the strict raw control flow for the C++ ``__squarefree_Zp``.

The Yun controller executes the body emitted by Pass 8 with an independently
proved termination measure. Its entry wrapper carries representation evidence
for the recursive pth-root calls.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from build_pass8_corpus import AST_CACHE, emit_total_auxiliary_loop, lower_to_mir
from pass8_codegen import emit_template
from checked_squarefree import verify_asserts, guard_root, checked_step
from build_strict_factor_zp import checked_range_loop


OUT = (
    Path(__file__).resolve().parents[2] / "lean" / "CLPoly" / "Generated" /
    "StrictSquarefreeZp.lean"
)


def add_entry_evidence(source: str) -> str:
    # These insertions name the existing branch tests and transfer evidence
    # at the two recursive edges. All source-level lets and results stay put.
    edits = (
        ("partial def __squarefree_Zp_ir (f : SparsePolyZp) : Array (SparsePolyZp × UInt64) :=",
         "def pass8SQFStep (ops : SQFRawOps) (state : SQFRawState ops) :\n"
         "    SQFStep ops state :=\n  let f := state.f"),
        ("let bb_17 := fun result_9 =>", "let bb_17 := fun (result_9 : Array (SparsePolyZp × UInt64)) =>"),
        ("if (Array.isEmpty f_deriv_1) then", "if hderivative : (Array.isEmpty f_deriv_1) then"),
        ("(__upoly_make_monic_ir g_1)", "(Generated.StrictDDF.__upoly_make_monic_ir g_1)"),
        ("(__upoly_make_monic_ir g_3)", "(Generated.StrictDDF.__upoly_make_monic_ir g_3)"),
        ("    let sub_1 : Array (SparsePolyZp × UInt64) := (__squarefree_Zp_ir g_2)",
         "    have hstep := ops.derivativeZeroStep f state.valid hderivative\n"
         "    .descend ⟨g_2, hstep.1⟩ hstep.2 fun sub_1 =>"),
        ("    let __loop_ret___squarefree_Zp_1_1 : (Int64 × SparsePolyZp × Array (SparsePolyZp × UInt64)) := "
         "(_loop___squarefree_Zp_1_ir i_1 w_3 c_1 result_1)",
         "    have hnonzero := false_of_not_true f_deriv_1.isEmpty hderivative\n"
         "    let yun := pass8YunLoop ops (source := f)\n"
         "      ⟨i_1, w_3, c_1, result_1, ops.yunInitial f state.valid hnonzero⟩\n"
         "    let __loop_ret___squarefree_Zp_1_1 : (Int64 × SparsePolyZp × Array (SparsePolyZp × UInt64)) :=\n"
         "      (0, yun.state.c, yun.state.result)"),
        ("if ((! (Array.isEmpty c_2)) && ((get_deg c_2) > (0 : Int64))) then",
         "if hpositive : ((! (Array.isEmpty c_2)) && ((get_deg c_2) > (0 : Int64))) then"),
        ("      let sub_3 : Array (SparsePolyZp × UInt64) := (__squarefree_Zp_ir g_4)",
         "      have hstep := ops.remainderRootStep f yun.state.multiplicity yun.state.w c_2\n"
         "        result_4 state.valid hnonzero yun.state.valid yun.done hpositive\n"
         "      .descend ⟨g_4, hstep.1⟩ hstep.2 fun sub_3 =>"),
        ("      bb_17 result_4", "      .done (bb_17 result_4)"),
    )
    for before, after in edits:
        if source.count(before) != 1:
            raise ValueError(f"Pass 8 SQF entry changed at {before}")
        source = source.replace(before, after)
    lines = source.splitlines()
    for start, end in (("fun sub_1 =>", "    result_2"), ("fun sub_3 =>", "      bb_17 result_7")):
        begin = next(i for i, line in enumerate(lines) if line.endswith(start)) + 1
        stop = lines.index(end, begin) + 1
        lines[begin:stop] = ["  " + line for line in lines[begin:stop]]
    start = next(i for i, line in enumerate(lines) if "let __loop_ret___squarefree_Zp_1_1" in line)
    # Keep the completed Yun state abstract while elaborating the dependent
    # remainder proof; otherwise Lean tries to reduce the entire recursion.
    lines[start:] = ["    let finishYun (yun : YunRawFinalState ops f) : SQFStep ops state :="] + [
        "  " + line for line in lines[start:]
    ] + ["    finishYun yun"]
    return "\n".join(lines)


def generate_strict_squarefree() -> str:
    prefix = r'''-- Auto-generated strict raw C++ control flow for `__squarefree_Zp`.
import CLPoly.Generated.StrictDDF
import CLPoly.CheckedInt

set_option autoImplicit false
set_option maxErrors 2000

namespace Generated.StrictSquarefreeZp

def squarefreeMeasure (f : SparsePolyZp) : Nat :=
  if f.isEmpty then 0 else f[0]!.fst.deg + 1

structure YunIteration where
  multiplicity : UInt64
  w : SparsePolyZp
  c : SparsePolyZp
  result : Array (SparsePolyZp × UInt64)

'''
    loops = "\n\n".join(
        checked_range_loop(emit_total_auxiliary_loop("__squarefree_Zp", f"_loop___squarefree_Zp_{index}"),
                           index // 2, "si_ei_1" if index == 0 else "sj_ej_1")
        for index in (0, 2)
    )
    root = lower_to_mir(json.loads((AST_CACHE / "__extract_pth_root.json").read_text()))
    root_entry = emit_template(root)
    if not root_entry.startswith("partial def __extract_pth_root_ir "):
        raise ValueError("expected the Pass 8 pth-root entry")
    root_loop = emit_total_auxiliary_loop("__extract_pth_root", "_loop___extract_pth_root_0")
    sqf = lower_to_mir(json.loads((AST_CACHE / "__squarefree_Zp.json").read_text()))
    verify_asserts(root, sqf)
    root_loop, root_entry = guard_root(root_loop, root_entry)
    (yun,) = (aux for aux in sqf.aux_defs if aux.base_name == "_loop___squarefree_Zp_1")
    iteration = emit_template(yun)
    header, body = iteration.split(" :=\n", 1)
    params, result = header.rsplit(" : ", 1)
    if not params.startswith("partial def _loop___squarefree_Zp_1_ir ") or result != (
        "(Int64 × SparsePolyZp × Array (SparsePolyZp × UInt64))"
    ):
        raise ValueError("Pass 8 Yun loop signature changed")
    params = params.replace("partial def _loop___squarefree_Zp_1_ir", "def pass8YunIteration", 1)
    for before, after in (
        ("_loop___squarefree_Zp_1_ir i_3 w_5 c_4 result_6", "some ⟨i_3, w_5, c_4, result_6⟩"),
        ("((0 : Int64), c_2, result_4)", "none"),
        ("if ((! (Array.isEmpty z_3))", "if live : ((! (Array.isEmpty z_3))"),
        ("__upoly_make_monic_ir z_3",
         "Generated.StrictDDF.__upoly_make_monic_ir z_3 (Generated.StrictDDF.positiveHead z_3 live)"),
    ):
        if body.count(before) != 1:
            raise ValueError(f"Pass 8 Yun loop edge or binding changed: {before}")
        body = body.replace(before, after)
    iteration = f"{params} : Option YunIteration :=\n{body}"
    return prefix + "\n\n".join((loops, root_loop, root_entry.removeprefix("partial "), iteration)) + r'''

/-- Discard the Pass 8 loop's control tag and unchanged source array. -/
def scaleMultiplicityLoop (index : Nat)
    (source output : Array (SparsePolyZp × UInt64)) (prime : UInt64) :
    Array (SparsePolyZp × UInt64) :=
  (_loop___squarefree_Zp_0_ir index source output prime).2.2

/-- Result projection for the distinct post-Yun Pass 8 loop. -/
def scaleRemainderMultiplicityLoop (index : Nat)
    (source output : Array (SparsePolyZp × UInt64)) (prime : UInt64) :
    Array (SparsePolyZp × UInt64) :=
  (_loop___squarefree_Zp_2_ir index source output prime).2.2

theorem pass8YunIteration_done (multiplicity : UInt64) (w c : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64))
    (h : pass8YunIteration multiplicity w c result = none) :
    (!w.isEmpty && get_deg w > 0) = false := by
  by_cases active : (!w.isEmpty && get_deg w > 0) = true
  · unfold pass8YunIteration at h
    simp only [active, ↓reduceIte] at h
    split at h <;> contradiction
  · cases hguard : (!w.isEmpty && get_deg w > 0) <;> simp_all

def pass8RootRun (f : SparsePolyZp) : RawExec SparsePolyZp :=
  match __extract_pth_root_ir f with
  | .error fault => .error fault
  | .ok root =>
    if live : 0 < root.size then .ok (Generated.StrictDDF.__upoly_make_monic_ir root live).2
    else .error .assertionFailure

def pass8RootMonic (f : SparsePolyZp) (ok : (pass8RootRun f).isOk = true) : SparsePolyZp :=
  CheckedInt.constant (pass8RootRun f) ok

structure SQFRawOps where
  EntryInvariant : SparsePolyZp → Prop
  entryLive : ∀ f, EntryInvariant f → 0 < f.size
  YunInvariant : SparsePolyZp → UInt64 → SparsePolyZp → SparsePolyZp →
    Array (SparsePolyZp × UInt64) → Prop
  derivativeZeroStep : ∀ (f : SparsePolyZp),
    EntryInvariant f →
    (derivative f).isEmpty = true →
    ∃ ok : (pass8RootRun f).isOk = true,
      EntryInvariant (pass8RootMonic f ok) ∧
      squarefreeMeasure (pass8RootMonic f ok) < squarefreeMeasure f
  yunInitial : ∀ (f : SparsePolyZp),
    EntryInvariant f →
    (derivative f).isEmpty = false →
    let c := polynomial_GCD f (derivative f)
    let w := pair_vec_div SparsePolyZp.empty f c (SparsePolyZp.comp f)
    YunInvariant f 1 w.normalization c #[]
  yunStep : ∀ (source : SparsePolyZp) (multiplicity : UInt64) (w c : SparsePolyZp)
      (result : Array (SparsePolyZp × UInt64)) (next : YunIteration),
    YunInvariant source multiplicity w c result →
    pass8YunIteration multiplicity w c result = some next →
    YunInvariant source next.multiplicity next.w next.c next.result ∧
    squarefreeMeasure next.w + squarefreeMeasure next.c <
      squarefreeMeasure w + squarefreeMeasure c
  remainderRootStep : ∀ (f : SparsePolyZp)
      (multiplicity : UInt64) (w c : SparsePolyZp)
      (result : Array (SparsePolyZp × UInt64)),
    EntryInvariant f →
    (derivative f).isEmpty = false →
    YunInvariant f multiplicity w c result →
    (!w.isEmpty && get_deg w > 0) = false →
    (!c.isEmpty && get_deg c > 0) = true →
    ∃ ok : (pass8RootRun c).isOk = true,
      EntryInvariant (pass8RootMonic c ok) ∧
      squarefreeMeasure (pass8RootMonic c ok) < squarefreeMeasure f

structure YunRawState (ops : SQFRawOps) (source : SparsePolyZp) where
  multiplicity : UInt64
  w : SparsePolyZp
  c : SparsePolyZp
  result : Array (SparsePolyZp × UInt64)
  valid : ops.YunInvariant source multiplicity w c result

def yunStateMeasure {ops : SQFRawOps} {source : SparsePolyZp}
    (state : YunRawState ops source) : Nat :=
  squarefreeMeasure state.w + squarefreeMeasure state.c

structure YunRawFinalState (ops : SQFRawOps) (source : SparsePolyZp) where
  state : YunRawState ops source
  done : (!state.w.isEmpty && get_deg state.w > 0) = false

def pass8YunLoop (ops : SQFRawOps)
    {source : SparsePolyZp} (state : YunRawState ops source) :
    YunRawFinalState ops source :=
  match hstep : pass8YunIteration state.multiplicity state.w state.c state.result with
  | none => ⟨state, pass8YunIteration_done _ _ _ _ hstep⟩
  | some next =>
    have hnext := ops.yunStep source state.multiplicity state.w state.c state.result
      next state.valid hstep
    pass8YunLoop ops ⟨next.multiplicity, next.w, next.c, next.result, hnext.1⟩
termination_by yunStateMeasure state
decreasing_by exact hnext.2

def _loop___squarefree_Zp_1_raw_ir_state (ops : SQFRawOps)
    {source : SparsePolyZp} (state : YunRawState ops source) :
    RawExec (YunRawFinalState ops source) :=
  .ok (pass8YunLoop ops state)

def _loop___squarefree_Zp_1_raw_ir (ops : SQFRawOps)
    (source : SparsePolyZp) (multiplicity : UInt64) (w c : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64))
    (hvalid : ops.YunInvariant source multiplicity w c result) :
    RawExec (SparsePolyZp × Array (SparsePolyZp × UInt64)) :=
  match _loop___squarefree_Zp_1_raw_ir_state ops
      ⟨multiplicity, w, c, result, hvalid⟩ with
  | .error fault => .error fault
  | .ok finalState => .ok (finalState.state.c, finalState.state.result)

structure SQFRawState (ops : SQFRawOps) where
  f : SparsePolyZp
  valid : ops.EntryInvariant f

def sqfStateMeasure {ops : SQFRawOps} (state : SQFRawState ops) : Nat :=
  squarefreeMeasure state.f

private theorem false_of_not_true (value : Bool) (h : ¬value = true) : value = false := by
  cases value <;> simp_all

inductive SQFStep (ops : SQFRawOps) (state : SQFRawState ops) where
  | done (factors : Array (SparsePolyZp × UInt64))
  | descend (child : SQFRawState ops) (decreases : sqfStateMeasure child < sqfStateMeasure state)
      (finish : Array (SparsePolyZp × UInt64) → Array (SparsePolyZp × UInt64))

''' + checked_step(add_entry_evidence(emit_template(sqf))) + r'''

def pass8SQFRun (ops : SQFRawOps) (state : SQFRawState ops) : Array (SparsePolyZp × UInt64) :=
  match pass8SQFStep ops state with
  | .done factors => factors
  | .descend child decreases finish => finish (pass8SQFRun ops child)
termination_by sqfStateMeasure state
decreasing_by exact decreases

def __squarefree_Zp_raw_ir_state (ops : SQFRawOps) (state : SQFRawState ops) :
    RawExec (Array (SparsePolyZp × UInt64)) :=
  .ok (pass8SQFRun ops state)

def __squarefree_Zp_raw_ir (ops : SQFRawOps) (f : SparsePolyZp)
    (hinitial : ¬f.isEmpty → ops.EntryInvariant f) :
    RawExec (Array (SparsePolyZp × UInt64)) :=
  if hf : f.isEmpty then
    .error .assertionFailure
  else
    __squarefree_Zp_raw_ir_state ops ⟨f, hinitial hf⟩

end Generated.StrictSquarefreeZp
'''


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = generate_strict_squarefree()
    forbidden = ("sorry", "admit", "axiom", "partial def", "sqfZp")
    if any(token in source for token in forbidden):
        raise RuntimeError("strict SQF output contains a placeholder or L2 fallback")
    if args.check:
        if not args.output.exists() or args.output.read_text() != source:
            print(f"FAIL: {args.output} is not reproducible", file=sys.stderr)
            return 1
        print(f"PASS: {args.output} is reproducible and placeholder-free")
        return 0
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(source)
    print(f"generated {args.output} ({source.count(chr(10)) + 1} lines)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
