-- Auto-generated strict raw C++ control flow for `__squarefree_Zp`.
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

def _loop___squarefree_Zp_0_ir (__rangefor_idx_0_2 : Nat) (__rangefor_cont_0_2 : Array (SparsePolyZp × UInt64)) (result_2 : Array (SparsePolyZp × UInt64)) (p_1 : UInt64) : (Int64 × Array (SparsePolyZp × UInt64) × Array (SparsePolyZp × UInt64)) :=
  if live : (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_2)) then
    let si_ei_1 : (SparsePolyZp × UInt64) /- ref residual -/ := (__rangefor_cont_0_2[__rangefor_idx_0_2]'live)
    let result_3 : Array (SparsePolyZp × UInt64) := (Array.push result_2 (((id si_ei_1.fst), (si_ei_1.snd * p_1))))
    let __rangefor_cont_0_3 : Array (SparsePolyZp × UInt64) := (Array.set __rangefor_cont_0_2 __rangefor_idx_0_2 si_ei_1 live)
    let __rangefor_idx_0_3 : Nat := (__rangefor_idx_0_2 + (1 : Nat))
    _loop___squarefree_Zp_0_ir __rangefor_idx_0_3 __rangefor_cont_0_3 result_3 p_1
  else
    ((0 : Int64), __rangefor_cont_0_2, result_2)
termination_by Array.size __rangefor_cont_0_2 - __rangefor_idx_0_2

def _loop___squarefree_Zp_2_ir (__rangefor_idx_1_2 : Nat) (__rangefor_cont_1_2 : Array (SparsePolyZp × UInt64)) (result_7 : Array (SparsePolyZp × UInt64)) (p_1 : UInt64) : (Int64 × Array (SparsePolyZp × UInt64) × Array (SparsePolyZp × UInt64)) :=
  if live : (__rangefor_idx_1_2 < (Array.size __rangefor_cont_1_2)) then
    let sj_ej_1 : (SparsePolyZp × UInt64) /- ref residual -/ := (__rangefor_cont_1_2[__rangefor_idx_1_2]'live)
    let result_8 : Array (SparsePolyZp × UInt64) := (Array.push result_7 (((id sj_ej_1.fst), (sj_ej_1.snd * p_1))))
    let __rangefor_cont_1_3 : Array (SparsePolyZp × UInt64) := (Array.set __rangefor_cont_1_2 __rangefor_idx_1_2 sj_ej_1 live)
    let __rangefor_idx_1_3 : Nat := (__rangefor_idx_1_2 + (1 : Nat))
    _loop___squarefree_Zp_2_ir __rangefor_idx_1_3 __rangefor_cont_1_3 result_8 p_1
  else
    ((0 : Int64), __rangefor_cont_1_2, result_7)
termination_by Array.size __rangefor_cont_1_2 - __rangefor_idx_1_2

def _loop___extract_pth_root_0_ir (__rangefor_idx_0_2 : Nat) (g_2 : SparsePolyZp) (__rangefor_cont_0_1 : SparsePolyZp) (p_1 : UInt64) : RawExec (Int64 × SparsePolyZp) :=
  if live : (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_1)) then
    let term_1 : (UMonomial × Zp) /- ref residual -/ := (__rangefor_cont_0_1[__rangefor_idx_0_2]'live)
    if p_1 = 0 then .error .arithmeticDomain
    else if term_1.fst.deg < 2 ^ 63 then
      if term_1.fst.deg.toUInt64 % p_1 = 0 then
        let quotient := term_1.fst.deg.toUInt64 / p_1
        if quotient.toNat < 2 ^ 63 then
          let g_3 : SparsePolyZp := (Array.push g_2 (Prod.mk (UMonomial.mk (quotient.toInt64)) term_1.snd))
          let __rangefor_idx_0_3 : Nat := (__rangefor_idx_0_2 + (1 : Nat))
          _loop___extract_pth_root_0_ir __rangefor_idx_0_3 g_3 __rangefor_cont_0_1 p_1
        else .error .arithmeticOverflow
      else .error .assertionFailure
    else .error .arithmeticOverflow
  else
    .ok ((0 : Int64), g_2)
termination_by Array.size __rangefor_cont_0_1 - __rangefor_idx_0_2

def __extract_pth_root_ir (f : SparsePolyZp) : RawExec SparsePolyZp :=
  if live : 0 < f.size then
    let p_1 : UInt64 := (f[0]'live).snd.prime
    let g_1 : SparsePolyZp := (SparsePolyZp.empty)
    let __rangefor_cont_0_1 : SparsePolyZp := f
    let __rangefor_idx_0_1 : Nat := (0 : Nat)
    match (_loop___extract_pth_root_0_ir __rangefor_idx_0_1 g_1 __rangefor_cont_0_1 p_1) with
    | .ok __loop_ret___extract_pth_root_0_1 => .ok __loop_ret___extract_pth_root_0_1.snd
    | .error fault => .error fault
  else .error .assertionFailure

def pass8YunIteration (i_2 : UInt64) (w_4 : SparsePolyZp) (c_2 : SparsePolyZp) (result_4 : Array (SparsePolyZp × UInt64)) : Option YunIteration :=
  let bb_14 := fun c_2 y_1 i_2 result_6 =>
    let c_new_1 : SparsePolyZp := (SparsePolyZp.empty)
    let c_new_2 : SparsePolyZp := (pair_vec_div c_new_1 c_2 y_1 (SparsePolyZp.comp c_2))
    let c_3 : SparsePolyZp := (id c_new_2)
    let c_4 : SparsePolyZp := (SparsePolyZp.normalization c_3)
    let w_5 : SparsePolyZp := (id y_1)
    let i_3 : UInt64 := (i_2 + (1 : UInt64))
    some ⟨i_3, w_5, c_4, result_6⟩
  if ((! (Array.isEmpty w_4)) && ((get_deg w_4) > (0 : Int64))) then
    let y_1 : SparsePolyZp := (polynomial_GCD w_4 c_2)
    let z_1 : SparsePolyZp := (SparsePolyZp.empty)
    let z_2 : SparsePolyZp := (pair_vec_div z_1 w_4 y_1 (SparsePolyZp.comp w_4))
    let z_3 : SparsePolyZp := (SparsePolyZp.normalization z_2)
    if live : ((! (Array.isEmpty z_3)) && ((get_deg z_3) > (0 : Int64))) then
      let __refret_1_1 : (Zp × SparsePolyZp) := (Generated.StrictDDF.__upoly_make_monic_ir z_3 (Generated.StrictDDF.positiveHead z_3 live))
      let z_4 : SparsePolyZp := __refret_1_1.snd
      let result_5 : Array (SparsePolyZp × UInt64) := (Array.push result_4 (((id z_4), i_2)))
      bb_14 c_2 y_1 i_2 result_5
    else
      bb_14 c_2 y_1 i_2 result_4
  else
    none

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

def pass8SQFStep (ops : SQFRawOps) (state : SQFRawState ops) :
    SQFStep ops state :=
  let f := state.f
  let bb_17 := fun (result_9 : Array (SparsePolyZp × UInt64)) =>
    result_9
  let result_1 : Array (SparsePolyZp × UInt64) := (#[])
  let p_1 : UInt64 := (f[0]'(ops.entryLive f state.valid)).snd.prime
  let f_deriv_1 : SparsePolyZp := (derivative f)
  if hderivative : (Array.isEmpty f_deriv_1) then
    have hstep := ops.derivativeZeroStep f state.valid hderivative
    .descend ⟨pass8RootMonic f hstep.choose, hstep.choose_spec.1⟩ hstep.choose_spec.2 fun sub_1 =>
      let __rangefor_cont_0_1 : Array (SparsePolyZp × UInt64) := sub_1
      let __rangefor_idx_0_1 : Nat := (0 : Nat)
      let __loop_ret___squarefree_Zp_0_1 : (Int64 × Array (SparsePolyZp × UInt64) × Array (SparsePolyZp × UInt64)) := (_loop___squarefree_Zp_0_ir __rangefor_idx_0_1 __rangefor_cont_0_1 result_1 p_1)
      let __rangefor_cont_0_2 : Array (SparsePolyZp × UInt64) := __loop_ret___squarefree_Zp_0_1.2.1
      let result_2 : Array (SparsePolyZp × UInt64) := __loop_ret___squarefree_Zp_0_1.2.2
      let _sub_2 : Array (SparsePolyZp × UInt64) := __rangefor_cont_0_2
      result_2
  else
    let c_1 : SparsePolyZp := (polynomial_GCD f f_deriv_1)
    let w_1 : SparsePolyZp := (SparsePolyZp.empty)
    let w_2 : SparsePolyZp := (pair_vec_div w_1 f c_1 (SparsePolyZp.comp f))
    let w_3 : SparsePolyZp := (SparsePolyZp.normalization w_2)
    let i_1 : UInt64 := (1 : UInt64)
    have hnonzero := false_of_not_true f_deriv_1.isEmpty hderivative
    let yun := pass8YunLoop ops (source := f)
      ⟨i_1, w_3, c_1, result_1, ops.yunInitial f state.valid hnonzero⟩
    let finishYun (yun : YunRawFinalState ops f) : SQFStep ops state :=
      let __loop_ret___squarefree_Zp_1_1 : (Int64 × SparsePolyZp × Array (SparsePolyZp × UInt64)) :=
        (0, yun.state.c, yun.state.result)
      let c_2 : SparsePolyZp := __loop_ret___squarefree_Zp_1_1.2.1
      let result_4 : Array (SparsePolyZp × UInt64) := __loop_ret___squarefree_Zp_1_1.2.2
      if hpositive : ((! (Array.isEmpty c_2)) && ((get_deg c_2) > (0 : Int64))) then
        have hstep := ops.remainderRootStep f yun.state.multiplicity yun.state.w c_2
          result_4 state.valid hnonzero yun.state.valid yun.done hpositive
        .descend ⟨pass8RootMonic c_2 hstep.choose, hstep.choose_spec.1⟩ hstep.choose_spec.2 fun sub_3 =>
          let __rangefor_cont_1_1 : Array (SparsePolyZp × UInt64) := sub_3
          let __rangefor_idx_1_1 : Nat := (0 : Nat)
          let __loop_ret___squarefree_Zp_2_1 : (Int64 × Array (SparsePolyZp × UInt64) × Array (SparsePolyZp × UInt64)) := (_loop___squarefree_Zp_2_ir __rangefor_idx_1_1 __rangefor_cont_1_1 result_4 p_1)
          let __rangefor_cont_1_2 : Array (SparsePolyZp × UInt64) := __loop_ret___squarefree_Zp_2_1.2.1
          let result_7 : Array (SparsePolyZp × UInt64) := __loop_ret___squarefree_Zp_2_1.2.2
          let _sub_4 : Array (SparsePolyZp × UInt64) := __rangefor_cont_1_2
          bb_17 result_7
      else
        .done (bb_17 result_4)
    finishYun yun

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
