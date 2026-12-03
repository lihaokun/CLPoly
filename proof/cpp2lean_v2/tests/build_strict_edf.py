"""Generate strict well-founded raw control flow for C++ ``__edf_Zp``.

The source random retry loop has no unconditional termination argument.  The
generated state therefore consumes an exact finite trace of concrete RNG and
candidate executions.  This is conditional termination evidence for the real
source execution, not a fuel counter, invented rank, or L2 factor oracle.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from build_pass8_corpus import AST_CACHE, emit_total_auxiliary_loop, lower_to_mir
from pass8_codegen import emit_mirfunc
from pass9_refine_gen import LoopTermination


OUT = (
    Path(__file__).resolve().parents[2] / "lean" / "CLPoly" / "Generated" /
    "StrictEDF.lean"
)


def generate_trace_loop() -> str:
    return emit_total_auxiliary_loop(
        "__edf_Zp",
        "_loop___edf_Zp_0",
        LoopTermination(
            measure="d.toNat - i_2.toNat",
            decreasing="exact traceIndexDecreases hmore",
            guard="(i_2 < d)",
            guard_name="hmore",
        ),
    )


def generate_strict_edf() -> str:
    subtract_one = lower_to_mir(json.loads((AST_CACHE / "__upoly_subtract_one.json").read_text()))
    subtract_one_entry = emit_mirfunc(subtract_one)
    if not subtract_one_entry.startswith("partial def __upoly_subtract_one_ir "):
        raise ValueError("expected the Pass 8 subtract-one entry")
    subtract_one_loop = emit_total_auxiliary_loop("__upoly_subtract_one", "_loop___upoly_subtract_one_0")
    # The common blocks are called only with the current index, array and
    # prime. Capture these arguments and thread the existing bounds guard
    # through the let-bound continuation to justify its recursive edge.
    loop_edits = (
        ("fun __rangefor_idx_0_2 __rangefor_cont_0_1 p found_4 result_6 =>",
         "fun (_ : __rangefor_idx_0_2 < Array.size __rangefor_cont_0_1) found_4 result_6 =>"),
        ("fun __rangefor_idx_0_2 __rangefor_cont_0_1 p result_4 =>",
         "fun (hmore : __rangefor_idx_0_2 < Array.size __rangefor_cont_0_1) result_4 =>"),
        ("bb_7 __rangefor_idx_0_2 __rangefor_cont_0_1 p found_3 result_4", "bb_7 hmore found_3 result_4"),
        ("if (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_1)) then",
         "if hmore : (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_1)) then"),
        ("bb_10 __rangefor_idx_0_2 __rangefor_cont_0_1 p result_3", "bb_10 hmore result_3"),
        ("bb_10 __rangefor_idx_0_2 __rangefor_cont_0_1 p result_2", "bb_10 hmore result_2"),
        ("bb_7 __rangefor_idx_0_2 __rangefor_cont_0_1 p found_2 result_5", "bb_7 hmore found_2 result_5"),
    )
    for before, after in loop_edits:
        if subtract_one_loop.count(before) != 1:
            raise ValueError(f"Pass 8 subtract-one loop changed at {before}")
        subtract_one_loop = subtract_one_loop.replace(before, after)
    subtract_one_loop += "\ndecreasing_by omega"
    prefix = r'''-- Auto-generated strict raw C++ control flow for `__edf_Zp`.
import CLPoly.Generated.StrictDDF

set_option autoImplicit false
set_option maxErrors 2000

namespace Generated.StrictEDF
open Generated.StrictDDF (__upoly_mod_ir)

/-- Source RNG boundary used by the generated EDF translation.  `State` is
the concrete C++ engine state; an implementation must provide the actual
uniform draw-and-advance operation and prove its `[0, upper)` range. -/
structure RandomEngine (State : Type) where
  nextAdvance : State → UInt64 → UInt64 × State
  nextLt : ∀ state upper, 0 < upper → (nextAdvance state upper).1 < upper

def edfMeasure (f : SparsePolyZp) : Nat :=
  if f.isEmpty then 0 else f[0]!.fst.deg + 1

def certifyRawExec {α : Type} (run : RawExec α) :
    RawExec { output : α // run = .ok output } :=
  match hrun : run with
  | .error fault => .error fault
  | .ok output => .ok ⟨output, by simpa using hrun⟩

def certifyBool (value : Bool) : { result : Bool // value = result } :=
  ⟨value, rfl⟩

def __make_zp_ir (val : Int64) (p : UInt64) : Zp :=
  Zp.ofInt val.toInt p

''' + subtract_one_loop + "\n\n" + subtract_one_entry.removeprefix("partial ") + r'''

/-- Pair projection of the Pass 8 range-for's result. -/
def _loop___upoly_subtract_one_0_raw_ir (idx : Nat) (found : Bool)
    (result input : SparsePolyZp) (p : UInt64) : Bool × SparsePolyZp :=
  (_loop___upoly_subtract_one_0_ir idx found result input p).2

/-- Exact generated `__upoly_subtract_one` control flow, now total. -/
def __upoly_subtract_one_raw_ir (h : SparsePolyZp) (p : UInt64) :
    RawExec SparsePolyZp :=
  .ok (__upoly_subtract_one_ir h p)

/-- Well-founded lowering of the descending degree loop in
`__upoly_random`.  Coefficients are drawn from the requested modulus range;
zero coefficients are omitted exactly as in the C++ sparse constructor. -/
def _loop___upoly_random_0_raw_ir {State : Type}
    (engine : RandomEngine State) (remaining degree : Nat)
    (result : SparsePolyZp) (p : UInt64) (rng : State) :
    SparsePolyZp × State :=
  if hremaining : remaining = 0 then
    (result, rng)
  else
    let draw := engine.nextAdvance rng p
    let coefficient := draw.1
    let result' := if coefficient != 0 then
      result.push (UMonomial.mk degree, Zp.ofInt coefficient.toInt p)
    else result
    _loop___upoly_random_0_raw_ir engine (remaining - 1) (degree - 1)
      result' p draw.2
termination_by remaining
decreasing_by omega

/-- Exact total entry for the source `__upoly_random` loop. -/
def __upoly_random_raw_ir {State : Type} (engine : RandomEngine State)
    (maxDegree : Int64) (p : UInt64) (rng : State) :
    RawExec (SparsePolyZp × State) :=
  if hpositive : 0 < maxDegree then
    let count := maxDegree.toNatClampNeg
    .ok (_loop___upoly_random_0_raw_ir engine count (count - 1) #[] p rng)
  else
    .ok (#[], rng)

structure EDFRawOps (State : Type) where
  random : Int64 → UInt64 → State → RawExec (SparsePolyZp × State)
  powmod : SparsePolyZp → Int → SparsePolyZp → RawExec SparsePolyZp
  gcd : SparsePolyZp → SparsePolyZp → RawExec SparsePolyZp
  exactDiv : SparsePolyZp → SparsePolyZp → RawExec SparsePolyZp
  makeMonic : SparsePolyZp → RawExec SparsePolyZp
  EntryInvariant : SparsePolyZp → UInt64 → Prop

theorem traceIndexDecreases {i d : UInt64} (h : i < d) :
    d.toNat - (i + 1).toNat < d.toNat - i.toNat := by
  have hi : i.toNat < d.toNat := by simpa using h
  have hnoWrap : i.toNat + 1 < UInt64.size :=
    Nat.lt_of_le_of_lt (Nat.succ_le_of_lt hi) d.toNat_lt
  simp [UInt64.toNat_add, Nat.mod_eq_of_lt hnoWrap]
  omega

'''
    return prefix + generate_trace_loop() + r'''

def candidateRun {State : Type} (ops : EDFRawOps State) (f : SparsePolyZp) (d : UInt64)
    (r : SparsePolyZp) (_hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size) :
    RawExec SparsePolyZp :=
  if f[0]!.2.prime == 2 then
    let g0 := __upoly_mod_ir r f
    ops.gcd (_loop___edf_Zp_0_ir 1 g0 d f r).2 f
  else
    let exponent : Int := (f[0]!.2.prime.toNat ^ d.toNat - 1) / 2
    match certifyRawExec (ops.powmod r exponent f) with
    | .error fault => .error fault
    | .ok hpow =>
      match certifyRawExec (__upoly_subtract_one_raw_ir hpow.val f[0]!.2.prime) with
      | .error fault => .error fault
      | .ok hminus => ops.gcd hminus.val f

/-- Proof layer for a successful concrete candidate execution and the raw
division/monic calls that create the two recursive inputs. -/
structure EDFSplitLaw {State : Type} (ops : EDFRawOps State) where
  splitStep : ∀ (f : SparsePolyZp) (d : UInt64)
      (rngBefore rngAfter : State) (r g hRaw gMonic hMonic : SparsePolyZp),
    ops.EntryInvariant f d →
    ops.random (get_deg f) f[0]!.2.prime rngBefore = .ok (r, rngAfter) →
    (∃ hbudget, candidateRun ops f d r hbudget = .ok g) →
    get_deg g > 0 ∧ get_deg g < get_deg f →
    ops.exactDiv f g = .ok hRaw →
    ops.makeMonic g = .ok gMonic →
    ops.makeMonic hRaw.normalization = .ok hMonic →
    ops.EntryInvariant gMonic d ∧ ops.EntryInvariant hMonic d ∧
      edfMeasure gMonic < edfMeasure f ∧
      edfMeasure hMonic < edfMeasure f

structure SplitState {State : Type} (ops : EDFRawOps State) (f : SparsePolyZp) (d : UInt64) where
  factor : SparsePolyZp
  rngBefore : State
  rng : State
  randomPoly : SparsePolyZp
  randomRun : ops.random (get_deg f) f[0]!.2.prime rngBefore = .ok (randomPoly, rng)
  candidateRun : ∃ hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size,
    Generated.StrictEDF.candidateRun ops f d randomPoly hbudget = .ok factor
  nonempty : factor.isEmpty = false
  proper : get_deg factor > 0 ∧ get_deg factor < get_deg f

/-- Finite, exact big-step evidence for one terminating execution of the C++
`while (true)` retry loop.  Every constructor stores the concrete random and
candidate executions.  Recursion is structural on this trace, not on a
bounded retry counter or
an externally invented rank. -/
inductive RetryTrace {State : Type} (ops : EDFRawOps State)
    (f : SparsePolyZp) (d : UInt64) : State → Type
  | empty (rng : State) (r : SparsePolyZp) (rngNext : State)
      (randomRun : ops.random (get_deg f) f[0]!.2.prime rng =
        .ok (r, rngNext))
      (isEmpty : r.isEmpty = true)
      (next : RetryTrace ops f d rngNext) : RetryTrace ops f d rng
  | failed (rng : State) (r : SparsePolyZp) (rngNext : State)
      (candidate : SparsePolyZp)
      (hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size)
      (randomRun : ops.random (get_deg f) f[0]!.2.prime rng =
        .ok (r, rngNext))
      (randomNonempty : r.isEmpty = false)
      (candidateExec : candidateRun ops f d r hbudget = .ok candidate)
      (notProper : ¬(get_deg candidate > 0 ∧
        get_deg candidate < get_deg f))
      (next : RetryTrace ops f d rngNext) : RetryTrace ops f d rng
  | success (rng : State) (r : SparsePolyZp) (rngNext : State)
      (candidate : SparsePolyZp)
      (hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size)
      (randomRun : ops.random (get_deg f) f[0]!.2.prime rng =
        .ok (r, rngNext))
      (randomNonempty : r.isEmpty = false)
      (candidateExec : candidateRun ops f d r hbudget = .ok candidate)
      (candidateNonempty : candidate.isEmpty = false)
      (proper : get_deg candidate > 0 ∧ get_deg candidate < get_deg f) :
      RetryTrace ops f d rng

/-- Execute the retry loop by structurally consuming its exact C++ trace. -/
def retryLoop {State : Type} (ops : EDFRawOps State)
    (f : SparsePolyZp) (d : UInt64) (rng : State)
    (trace : RetryTrace ops f d rng) : RawExec (SplitState ops f d) :=
  match trace with
  | .empty _ _ rngNext _ _ next => retryLoop ops f d rngNext next
  | .failed _ _ rngNext _ _ _ _ _ _ next =>
      retryLoop ops f d rngNext next
  | .success rng r rngNext candidate hbudget randomRun _ candidateExec
      candidateNonempty proper =>
      .ok ⟨candidate, rng, rngNext, r, randomRun,
        ⟨hbudget, candidateExec⟩, candidateNonempty, proper⟩

structure EDFState {State : Type} (ops : EDFRawOps State) where
  result : Array SparsePolyZp
  f : SparsePolyZp
  d : UInt64
  rng : State
  valid : ops.EntryInvariant f d

/-- Termination evidence for each retry loop reached by recursive EDF.  Its
only payload is an exact finite source execution trace. -/
structure EDFTermination {State : Type} (ops : EDFRawOps State) where
  retryTrace : ∀ f d rng, ops.EntryInvariant f d → RetryTrace ops f d rng

def __edf_Zp_raw_ir_state {State : Type} (ops : EDFRawOps State)
    (splitLaw : EDFSplitLaw ops)
    (termination : EDFTermination ops)
    (state : EDFState ops) :
    RawExec (Array SparsePolyZp × State) :=
  if (get_deg state.f).toUInt64 == state.d then
    match certifyRawExec (ops.makeMonic state.f) with
    | .error fault => .error fault
    | .ok hmonic => .ok (state.result.push hmonic.val, state.rng)
  else if get_deg state.f ≤ 0 then
    .ok (state.result, state.rng)
  else
    match retryLoop ops state.f state.d state.rng
        (termination.retryTrace state.f state.d state.rng state.valid) with
    | .error fault => .error fault
    | .ok split =>
      match certifyRawExec (ops.exactDiv state.f split.factor) with
      | .error fault => .error fault
      | .ok hhRaw =>
        match certifyRawExec (ops.makeMonic split.factor) with
        | .error fault => .error fault
        | .ok hgMonic =>
          match certifyRawExec (ops.makeMonic hhRaw.val.normalization) with
          | .error fault => .error fault
          | .ok hhMonic =>
            have hstep := splitLaw.splitStep state.f state.d split.rngBefore
              split.rng split.randomPoly split.factor hhRaw.val hgMonic.val
              hhMonic.val state.valid split.randomRun split.candidateRun split.proper
              hhRaw.property hgMonic.property hhMonic.property
            match __edf_Zp_raw_ir_state ops splitLaw termination
                ⟨state.result, hgMonic.val, state.d, split.rng, hstep.1⟩ with
            | .error fault => .error fault
            | .ok leftRun =>
              __edf_Zp_raw_ir_state ops splitLaw termination
                ⟨leftRun.1, hhMonic.val, state.d, leftRun.2, hstep.2.1⟩
termination_by edfMeasure state.f
decreasing_by
  · exact hstep.2.2.1
  · exact hstep.2.2.2

def __edf_Zp_raw_ir {State : Type} (ops : EDFRawOps State)
    (splitLaw : EDFSplitLaw ops)
    (termination : EDFTermination ops)
    (result : Array SparsePolyZp)
    (f : SparsePolyZp) (d : UInt64) (rng : State)
    (hinitial : ops.EntryInvariant f d) : RawExec (Array SparsePolyZp × State) :=
  __edf_Zp_raw_ir_state ops splitLaw termination
    ⟨result, f, d, rng, hinitial⟩

end Generated.StrictEDF
'''


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = generate_strict_edf()
    forbidden = ("sorry", "admit", "axiom", "partial def", "fuel", "edf ")
    if any(token in source for token in forbidden):
        raise RuntimeError("strict EDF output contains placeholder or L2 fallback")
    if args.check:
        if not args.output.exists() or args.output.read_text() != source:
            raise RuntimeError(f"{args.output} is not reproducible")
        print(f"PASS: {args.output} is reproducible and placeholder-free")
        return 0
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(source)
    print(f"generated {args.output} ({source.count(chr(10))} lines)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
