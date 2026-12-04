import CLPoly.Generated.Pass8VanHoeijPipeline
import CLPoly.Refinement.VanHoeijFactorZZ

set_option autoImplicit false

namespace Refinement.VanHoeijPass8Pipeline

open Generated
open StrictVanHoeij StrictVanHoeijController StrictVanHoeijEntry
open StrictVanHoeijRetry
open Pass8VanHoeijPipeline (targetStep precisionStep roundBody columns recombine retry)

theorem precisionStep_eq (precision full : Int32) :
    precisionStep precision full = nextPrecision precision full := by
  simp only [precisionStep, nextPrecision, beq_iff_eq]

theorem roundBody_eq (execution : ControllerExecution)
    (f : SparsePolyZZ) (lifted cld : Array SparsePolyZZ)
    (m modulus scale residual : ZZ) (count target : Int32)
    (hcount : count.toInt.toNat = cld.size) (hs : scale ≠ 0) (hm : modulus ≠ 0)
    (answer : VanHoeijResult) :
    roundBody execution f lifted cld m modulus scale residual count target hcount hs hm answer =
      columnRound execution f lifted cld m modulus scale residual count target hcount hs hm answer := by
  unfold roundBody columnRound
  split
  next fault hl =>
    symm
    split
    next fault' hs =>
      rw [Pass8VanHoeijPipeline.sourceMatrix_eq, hs] at hl
      cases hl
      rfl
    next matrix hs =>
      rw [Pass8VanHoeijPipeline.sourceMatrix_eq, hs] at hl
      contradiction
  next matrix hl =>
    symm
    split
    next fault hs =>
      rw [Pass8VanHoeijPipeline.sourceMatrix_eq, hs] at hl
      contradiction
    next matrix' hs =>
      rw [Pass8VanHoeijPipeline.sourceMatrix_eq, hs] at hl
      cases hl
      rfl

theorem columns_eq (execution : ControllerExecution)
    (f : SparsePolyZZ) (lifted cld : Array SparsePolyZZ)
    (m modulus scale residual : ZZ) (count width target : Int32)
    (hcount : count.toInt.toNat = cld.size) (hs : scale ≠ 0) (hm : modulus ≠ 0)
    (hb : target.toInt ≤ width.toInt) (answer : VanHoeijResult) :
    columns execution f lifted cld m modulus scale residual count width target hcount hs hm hb answer =
      columnLoop execution f lifted cld m modulus scale residual count width target hcount hs hm hb answer := by
  rw [columns, columnLoop, roundBody_eq]
  split
  next ht =>
    cases hrun : columnRound execution f lifted cld m modulus scale residual
        count target hcount hs hm answer with
    | error fault => rfl
    | ok out =>
      by_cases hd : out.1 = true
      · simp [hd]
      · by_cases hw : target = width
        · simp [hd, hw]
        · simp only [hd, hw, ↓reduceIte, ↓reduceDIte]
          exact columns_eq execution f lifted cld m modulus scale residual count width
            (nextCldTarget target width) hcount hs hm
            (execution.targetBound target width ht hw hb) out.2
  next => rfl
termination_by (width.toInt - target.toInt).toNat
decreasing_by exact execution.targetDecreases target width (by assumption) hw hb

theorem recombine_eq (execution : EntryExecution) (f : SparsePolyZZ)
    (lifted : Array SparsePolyZZ) (m : ZZ) (hcount : lifted.size < 2 ^ 31) :
    recombine execution f lifted m hcount = tryRecombine execution f lifted m hcount := by
  simp only [recombine, tryRecombine, columns_eq]
  rfl

theorem retry_eq (execution : RetryExecution) (f : SparsePolyZZ)
    (factors : Array SparsePolyZp) (p : UInt64) (hp : 2 ≤ p.toNat)
    (full precision : Int32) :
    retry execution f factors p hp full precision =
      retryLoop execution f factors p hp full precision := by
  rw [retry, retryLoop]
  split
  next fault hl =>
    symm
    split
    next fault' h =>
      rw [hl] at h
      cases h
      rfl
    next current h =>
      rw [hl] at h
      contradiction
  next current hl =>
    symm
    split
    next fault h =>
      rw [hl] at h
      contradiction
    next current' h =>
      have he := Except.ok.inj (h.symm.trans hl)
      subst current'
      symm
      simp only [recombine_eq]
      cases hr : tryRecombine execution.entry f current.1 current.2
          (execution.liftedCountFits f factors p precision hp current hl) with
      | error fault => rfl
      | ok result =>
        by_cases hc : result.complete = true
        · simp [hc]
        · simp [hc]
          split
          next fault hn =>
            have hnext := (precisionStep_eq precision full).symm.trans hn
            rw [hnext]
          next next hn =>
            have hnext := (precisionStep_eq precision full).symm.trans hn
            rw [hnext]
            have hg := nextPrecision_increases precision full next
              (execution.precisionNonnegative f factors p precision hp current hl) hnext
            have hu := Int32.toInt_lt next
            have hdecrease :
                (2147483647 - next.toInt).toNat < (2147483647 - precision.toInt).toNat := by omega
            exact retry_eq execution f factors p hp full next
termination_by (2147483647 - precision.toInt).toNat
decreasing_by assumption

open Pass8VanHoeijPipeline (sourceClamp sourceFullLoop sourceFull sourceStarting)
open StrictVanHoeijHeuristic

theorem sourceFullLoop_eq (p : UInt64) (hp : 2 ≤ p.toNat) (target pa : ZZ)
    (hpa : 0 < pa) (exponent : Int32) :
    sourceFullLoop p hp target pa hpa exponent = fullPrecisionLoop p hp target pa hpa exponent := by
  rw [sourceFullLoop, fullPrecisionLoop]
  split
  next h =>
    split
    · rfl
    · exact sourceFullLoop_eq p hp target (pa * ↑p.toNat) (Int.mul_pos hpa (by omega))
        (exponent + 1)
  next => rfl
termination_by (target + 1 - pa).toNat
decreasing_by
  have hpInt : (2 : Int) ≤ p.toNat := by exact_mod_cast hp
  have hd := Int.mul_le_mul_of_nonneg_left (c := pa) hpInt (Int.le_of_lt hpa)
  change pa * 2 ≤ pa * (p.toNat : Int) at hd
  change (0 : Int) < pa at hpa
  simp only [ZZ] at *
  rw [Int.toNat_lt_toNat (by omega : (0 : Int) < target + 1 - pa)]
  omega

theorem sourceFull_eq (p : UInt64) (target : ZZ) :
    sourceFull p target = fullPrecision p target := by
  simp only [sourceFull, fullPrecision, sourceFullLoop_eq]

theorem sourceClamp_eq (value : Float) : sourceClamp value = clampPrecision value := rfl

theorem sourceStarting_eq (f : SparsePolyZZ) (r : Int32) (p : UInt64) :
    sourceStarting f r p = startingPrecision f r p := by
  simp only [sourceStarting, startingPrecision, sourceClamp_eq, sourceFull_eq]
  split
  next =>
    cases StrictHensel.__mignotte_bound_upoly_raw_ir f with
    | error => rfl
    | ok bound =>
      cases f[0]? with
      | none => rfl
      | some leading =>
        have htwo : (2 : Int32).toInt = (2 : Int) := by decide
        simp only [bind, Except.bind, htwo]
        cases fullPrecision p (2 * (if leading.2 < 0 then -leading.2 else leading.2) * bound) <;> rfl
  next => rfl

theorem lllFactorize_eq (execution : RetryExecution) (f : SparsePolyZZ)
    (factors : Array SparsePolyZp) (p : UInt64) (hp : 2 ≤ p.toNat) :
    Pass8VanHoeijPipeline.lllFactorize execution f factors p hp =
      StrictVanHoeijRetry.lllFactorize execution f factors p hp := by
  simp only [Pass8VanHoeijPipeline.lllFactorize, StrictVanHoeijRetry.lllFactorize, sourceStarting_eq, retry_eq]
  rfl

theorem factorSquarefree_eq
    (selectPrime : SparsePolyZZ → Bool → RawExec PrimeSelectionResult)
    (provider : (p : UInt64) → Nat.Prime p.toNat → RetryExecution)
    (mode : Bool) (f : SparsePolyZZ)
    (prime : ∀ selection, selectPrime f mode = .ok selection → Nat.Prime selection.prime.toNat) :
    Pass8VanHoeijPipeline.factorSquarefree selectPrime provider mode f prime =
      StrictVanHoeijFactorZZ.factorSquarefree selectPrime provider mode f prime := by
  simp only [Pass8VanHoeijPipeline.factorSquarefree, StrictVanHoeijFactorZZ.factorSquarefree,
    lllFactorize_eq]
  rfl

noncomputable def concreteFactorSquarefree {State : Type}
    (engine : Generated.StrictEDF.RandomEngine State)
    (provider : StrictSelectPrime.CandidateRuntimeProvider engine)
    (initialRng : State) (mode : Bool) (f : SparsePolyZZ)
    (hinitial : Nat.Prime (if mode then
      ((18446744073709551615 : UInt64) - 58).toNat else (2 : UInt64).toNat))
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hnonempty : 0 < f.size)
    (hdegree : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (hfits : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 31) : RawExec (Array SparsePolyZZ) :=
  Pass8VanHoeijPipeline.factorSquarefree
    (StrictFactorZZ.concreteSelectPrime engine provider initialRng)
    (StrictRecombine.concreteRetryAtPrime engine provider) mode f
    (StrictRecombine.concreteSelectedPrime engine provider initialRng mode f
      hinitial hcanonical hnonempty hdegree hfits)

theorem concreteFactorSquarefree_eq {State : Type}
    (engine : Generated.StrictEDF.RandomEngine State)
    (provider : StrictSelectPrime.CandidateRuntimeProvider engine)
    (initialRng : State) (mode : Bool) (f : SparsePolyZZ)
    (hinitial : Nat.Prime (if mode then
      ((18446744073709551615 : UInt64) - 58).toNat else (2 : UInt64).toNat))
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hnonempty : 0 < f.size)
    (hdegree : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (hfits : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 31) :
    concreteFactorSquarefree engine provider initialRng mode f
      hinitial hcanonical hnonempty hdegree hfits =
    StrictRecombine.concreteFactorSquarefree engine provider initialRng mode f
      hinitial hcanonical hnonempty hdegree hfits := by
  unfold concreteFactorSquarefree StrictRecombine.concreteFactorSquarefree
  exact factorSquarefree_eq _ _ _ _ _

end Refinement.VanHoeijPass8Pipeline
