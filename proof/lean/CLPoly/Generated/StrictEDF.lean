-- Auto-generated strict raw C++ control flow for `__edf_Zp`.
import CLPoly.Generated.StrictDDF
import CLPoly.CheckedIndex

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

def _loop___upoly_subtract_one_0_ir (__rangefor_idx_0_2 : Nat) (found_2 : Bool) (result_2 : SparsePolyZp) (__rangefor_cont_0_1 : SparsePolyZp) (p : UInt64) : (Int64 × Bool × SparsePolyZp) :=
  let bb_7 := fun (_ : __rangefor_idx_0_2 < Array.size __rangefor_cont_0_1) found_4 result_6 =>
    let __rangefor_idx_0_3 : Nat := (__rangefor_idx_0_2 + (1 : Nat))
    _loop___upoly_subtract_one_0_ir __rangefor_idx_0_3 found_4 result_6 __rangefor_cont_0_1 p
  let bb_10 := fun (hmore : __rangefor_idx_0_2 < Array.size __rangefor_cont_0_1) result_4 =>
    let found_3 : Bool := true
    bb_7 hmore found_3 result_4
  if hmore : (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_1)) then
    let term_1 : (UMonomial × Zp) /- ref residual -/ := (__rangefor_cont_0_1[__rangefor_idx_0_2]'hmore)
    if (term_1.fst.deg == (0 : Int64)) then
      let new_c_1 : Zp := (term_1.snd - (__make_zp_ir (1 : Int64) p))
      if (new_c_1.val != (0 : UInt64)) then
        let result_3 : SparsePolyZp := (Array.push result_2 (Prod.mk (UMonomial.mk (0 : Int64)) new_c_1))
        bb_10 hmore result_3
      else
        bb_10 hmore result_2
    else
      let result_5 : SparsePolyZp := (Array.push result_2 term_1)
      bb_7 hmore found_2 result_5
  else
    ((0 : Int64), found_2, result_2)
termination_by Array.size __rangefor_cont_0_1 - __rangefor_idx_0_2
decreasing_by omega

def __upoly_subtract_one_ir (h : SparsePolyZp) (p : UInt64) : SparsePolyZp :=
  let bb_13 := fun result_9 =>
    result_9
  let result_1 : SparsePolyZp := (SparsePolyZp.empty)
  let found_1 : Bool := false
  let __rangefor_cont_0_1 : SparsePolyZp := h
  let __rangefor_idx_0_1 : Nat := (0 : Nat)
  let __loop_ret___upoly_subtract_one_0_1 : (Int64 × Bool × SparsePolyZp) := (_loop___upoly_subtract_one_0_ir __rangefor_idx_0_1 found_1 result_1 __rangefor_cont_0_1 p)
  let found_2 : Bool := __loop_ret___upoly_subtract_one_0_1.2.1
  let result_2 : SparsePolyZp := __loop_ret___upoly_subtract_one_0_1.2.2
  if (! found_2) then
    let result_7 : SparsePolyZp := (Array.push result_2 (Prod.mk (UMonomial.mk (0 : Int64)) (Zp.ofInt ((p - (1 : UInt64))).toInt p)))
    let result_8 : SparsePolyZp := (SparsePolyZp.normalization result_7)
    bb_13 result_8
  else
    bb_13 result_2

/-- Pair projection of the Pass 8 range-for's result. -/
def _loop___upoly_subtract_one_0_raw_ir (idx : Nat) (found : Bool)
    (result input : SparsePolyZp) (p : UInt64) : Bool × SparsePolyZp :=
  (_loop___upoly_subtract_one_0_ir idx found result input p).2

/-- Exact generated `__upoly_subtract_one` control flow, now total. -/
def __upoly_subtract_one_raw_ir (h : SparsePolyZp) (p : UInt64) :
    RawExec SparsePolyZp :=
  .ok (__upoly_subtract_one_ir h p)

def _loop___upoly_random_0_ir {State : Type} (engine : RandomEngine State) (rng_1 : State) (d_2 : Int64) (result_2 : SparsePolyZp) (dist_1 : UInt64) (p : UInt64) : (Int64 × SparsePolyZp × State) :=
  let bb_11 := fun (hd : d_2 >= (0 : Int64)) rng_2 dist_1 p result_4 =>
    let d_3 : Int64 := (CheckedInt.decrement64 d_2 hd).val
    _loop___upoly_random_0_ir engine rng_2 d_3 result_4 dist_1 p
  if hmore : (d_2 >= (0 : Int64)) then
    let __refret_0_1 : (UInt64 × State) := (engine.nextAdvance rng_1 dist_1)
    let rng_2 : State := __refret_0_1.snd
    let c_1 : UInt64 := __refret_0_1.fst
    if (c_1 != (0 : UInt64)) then
      let result_3 : SparsePolyZp := (Array.push result_2 (Prod.mk (UMonomial.mk d_2) (Zp.ofInt (c_1).toInt p)))
      bb_11 hmore rng_2 dist_1 p result_3
    else
      bb_11 hmore rng_2 dist_1 p result_2
  else
    ((0 : Int64), result_2, rng_1)
termination_by (d_2.toInt + 1).toNat
decreasing_by exact int64_sub_one_measure_lt _ ‹_›

def __upoly_random_raw_ir {State : Type} (engine : RandomEngine State) (max_deg : Int64) (p : UInt64) (rng : State) : RawExec (SparsePolyZp × State) :=
  if 0 < p then
    let dist_1 : UInt64 := p
    let result_1 : SparsePolyZp := (SparsePolyZp.empty)
    if hstop : max_deg ≤ (0 : Int64) then
      .ok (result_1, rng)
    else
      let d_1 : Int64 := (CheckedInt.decrement64 max_deg (by rw [Int64.le_iff_toInt_le] at hstop ⊢; omega)).val
      let __loop_ret___upoly_random_0_1 : (Int64 × SparsePolyZp × State) := (_loop___upoly_random_0_ir engine rng d_1 result_1 dist_1 p)
      let result_2 : SparsePolyZp := __loop_ret___upoly_random_0_1.2.1
      let rng_1 : State := __loop_ret___upoly_random_0_1.2.2
      .ok (result_2, rng_1)
  else
    .error .arithmeticDomain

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

def _loop___edf_Zp_0_ir (i_2 : UInt64) (g_3 : SparsePolyZp) (d : UInt64) (f : SparsePolyZp) (r_1 : SparsePolyZp) : (Int64 × SparsePolyZp) :=
  if hmore : (i_2 < d) then
    let g_4 : SparsePolyZp := ((g_3 * g_3) + r_1)
    let g_5 : SparsePolyZp := (__upoly_mod_ir g_4 f)
    let i_3 : UInt64 := (i_2 + (1 : UInt64))
    _loop___edf_Zp_0_ir i_3 g_5 d f r_1
  else
    ((0 : Int64), g_3)
termination_by d.toNat - i_2.toNat
decreasing_by exact traceIndexDecreases hmore

def candidateRun {State : Type} (ops : EDFRawOps State) (f : SparsePolyZp) (d : UInt64)
    (r : SparsePolyZp) (_hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size) :
    RawExec SparsePolyZp :=
  if live : 0 < f.size then
    if ((f[0]'live).2.prime == (2 : UInt64)) then
      let g_2 : SparsePolyZp := (__upoly_mod_ir r f)
      let i_1 : UInt64 := (1 : UInt64)
      let __loop_ret___edf_Zp_0_1 : (Int64 × SparsePolyZp) := (_loop___edf_Zp_0_ir i_1 g_2 d f r)
      let g_3 : SparsePolyZp := __loop_ret___edf_Zp_0_1.snd
      ops.gcd g_3 f
    else
      let exp_1 : ZZ := (((HPow.hPow (((f[0]'live).2.prime).toNat : Int) d.toNat) - (1 : Int)) / (⟨2, by decide⟩ : {d : Int // d ≠ 0}).val)
      match certifyRawExec (ops.powmod r exp_1 f) with
      | .error fault => .error fault
      | .ok hpow =>
        match certifyRawExec (__upoly_subtract_one_raw_ir hpow.val (f[0]'live).2.prime) with
        | .error fault => .error fault
        | .ok hminus =>
          ops.gcd hminus.val f
  else .error .assertionFailure

inductive RetryDecision (State : Type) where
  | empty (sample : SparsePolyZp) (rngNext : State)
  | failed (sample candidate : SparsePolyZp) (rngNext : State)
  | success (sample candidate : SparsePolyZp) (rngNext : State)

/-- One iteration of the Pass 8 retry body, without its recursive edge. -/
def retryAttempt {State : Type} (ops : EDFRawOps State) (f : SparsePolyZp)
    (d : UInt64) (rng : State) (hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size) :
    RawExec (RetryDecision State) :=
  if live : 0 < f.size then do
    let (r, rngNext) ← ops.random (get_deg f) (f[0]'live).2.prime rng
    if (Array.isEmpty r) then
      return .empty r rngNext
    let candidate ← candidateRun ops f d r hbudget
    if (((get_deg candidate) > (0 : Int64)) && ((get_deg candidate) < (get_deg f))) then
      return .success r candidate rngNext
    return .failed r candidate rngNext
  else .error .assertionFailure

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

/-- Only a positive-degree non-leaf calls the retry loop. Its
only payload is an exact finite source execution trace. -/
structure EDFTermination {State : Type} (ops : EDFRawOps State) where
  retryTrace : ∀ f d rng, ops.EntryInvariant f d →
    ((get_deg f).toUInt64 == d) = false → 0 < get_deg f → RetryTrace ops f d rng

def __edf_Zp_raw_ir_state {State : Type} (ops : EDFRawOps State)
    (splitLaw : EDFSplitLaw ops)
    (termination : EDFTermination ops)
    (state : EDFState ops) :
    RawExec (Array SparsePolyZp × State) :=
  if hleaf : ((((get_deg state.f)).toUInt64) == state.d) then
    match certifyRawExec (ops.makeMonic state.f) with
    | .error fault => .error fault
    | .ok hmonic => .ok (state.result.push hmonic.val, state.rng)
  else if hsmall : ((get_deg state.f) <= (0 : Int64)) then
    .ok (state.result, state.rng)
  else
    match retryLoop ops state.f state.d state.rng
        (termination.retryTrace state.f state.d state.rng state.valid
          (Bool.eq_false_iff.mpr hleaf) (by
            rw [Int64.le_iff_toInt_le] at hsmall
            exact Int64.lt_iff_toInt_lt.mpr (by omega))) with
    | .error fault => .error fault
    | .ok split =>
      match certifyRawExec (ops.exactDiv state.f split.factor) with
      | .error fault => .error fault
      | .ok hhRaw =>
        let normalized := hhRaw.val.normalization
        match certifyRawExec (ops.makeMonic split.factor) with
        | .error fault => .error fault
        | .ok hgMonic =>
          match certifyRawExec (ops.makeMonic normalized) with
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
