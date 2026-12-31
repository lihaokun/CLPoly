import CLPoly.Refinement.Generated
import CLPoly.Refinement.Pass8LiftPath
import CLPoly.Refinement.Pass8CandidatePath

/-! Compose successful integer factorization with the selected prime and
all concrete precision attempts, including the incomplete ones. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements

open CLPoly.Math
open Generated.StrictVanHoeijRetry Generated.StrictVanHoeijEntry
open Generated.StrictHensel
open StrictSelectPrime

def RetryCalls (ex : RetryExecution) (f : SparsePolyZZ) (factors : Array SparsePolyZp)
    (p : UInt64) (hp : 2 ≤ p.toNat) (full precision : Int32)
    (out : Array SparsePolyZZ) : Prop :=
  ∃ current, ∃ hl : __hensel_lift_upoly_raw_ir ex.step ex.tree f factors p precision hp = .ok current,
    LiftCalls ex.step ex.tree f factors p precision hp current ∧
    ∃ result, tryRecombine ex.entry f current.1 current.2
        (ex.liftedCountFits f factors p precision hp current hl) = .ok result ∧
      if result.complete then result.factors = out
      else ∃ next, ∃ _hn : nextPrecision precision full = .ok next,
        RetryCalls ex f factors p hp full next out
termination_by (2147483647 - precision.toInt).toNat
decreasing_by
  have := nextPrecision_increases precision full next
    (ex.precisionNonnegative f factors p precision hp current hl) _hn
  have := Int32.toInt_lt next
  omega

theorem retryCalls (ex : RetryExecution) (f : SparsePolyZZ) (factors : Array SparsePolyZp)
    (p : UInt64) (hp : 2 ≤ p.toNat) (full precision : Int32)
    (out : Array SparsePolyZZ)
    (run : retryLoop ex f factors p hp full precision = .ok out) :
    RetryCalls ex f factors p hp full precision out := by
  rw [retryLoop] at run
  rw [RetryCalls]
  split at run
  · contradiction
  next current hl =>
    split at run
    · contradiction
    next result hr =>
      refine ⟨current, hl, liftCalls _ _ _ _ _ _ _ _ hl, result, hr, ?_⟩
      split at run
      next complete => rw [if_pos complete]; exact Except.ok.inj run
      next more =>
        rw [if_neg more]
        split at run
        · contradiction
        next next hn =>
          have inc := nextPrecision_increases precision full next
            (ex.precisionNonnegative f factors p precision hp current hl) hn
          have upper := Int32.toInt_lt next
          have smaller : (2147483647 - next.toInt).toNat <
              (2147483647 - precision.toInt).toNat := by omega
          exact ⟨next, hn, retryCalls ex f factors p hp full next out run⟩
termination_by (2147483647 - precision.toInt).toNat
decreasing_by assumption

def IntegerCalls {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (rng : State) (large : Bool)
    (f : SparsePolyZZ) (out : Array SparsePolyZZ) : Prop :=
  Generated.StrictSelectPrime.Requirements.selectionHead f ∧
  SelectionPath (selectPrimeRawOps (concreteTryCandidate engine provider))
    (selectPrimeTermination (concreteTryCandidate engine provider)) rng large f ∧
  ∃ sel, StrictFactorZZ.concreteSelectPrime engine provider rng f large = .ok sel ∧
    CandidateRounds engine provider f (get_deg f) (SparsePolyZZ.front! f).2 large
      { tried := 0, p := if large then (18446744073709551615 : UInt64) - 58 else 2,
        rng := rng, bestCount := 18446744073709551615, best := default } sel ∧
    SelectionPhysical sel ∧ ∃ correct : SelectionCorrect (SparsePolyZZ.toPoly f) sel,
      let hp := correct.goodPrime.prime
      WordCalls (provider.physical sel.prime hp).dense ∧
      if sel.irreducible || sel.factors.size ≤ 1 then #[f] = out
      else sel.factors.size < 2 ^ 31 ∧ ∃ init,
        Generated.StrictVanHoeijHeuristic.startingPrecision f
          (Int32.ofNat sel.factors.size) sel.prime = .ok init ∧
        RetryCalls (StrictRecombine.concreteRetryAtPrime engine provider sel.prime hp)
          f sel.factors sel.prime hp.two_le init.2 init.1 out

/-- Same caller premises and same output as the published partial correctness theorem. -/
theorem factorZZEntry {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (rng : State) (large : Bool)
    (f : SparsePolyZZ)
    (initial : Nat.Prime
      (if large then ((18446744073709551615 : UInt64) - 58).toNat else (2 : UInt64).toNat))
    (ready : ∀ (sel : PrimeSelectionResult) (hp : Nat.Prime sel.prime.toNat),
      StrictFactorZZ.concreteSelectPrime engine provider rng f large = .ok sel →
      SelectionCorrect (SparsePolyZZ.toPoly f) sel → SelectionPhysical sel →
      2 ≤ sel.factors.size → ∀ target : Int32,
      let candidate := provider.physical sel.prime hp
      StrictHensel.HenselLiftRuntimeReadiness candidate.dense
        StrictHensel.concreteDivmodTermination candidate.mul f sel.factors target)
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (primitive : (SparsePolyZZ.toPoly f).IsPrimitive) (ne : 0 < f.size)
    (deg : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 31)
    (out : Array SparsePolyZZ)
    (run : VanHoeijPass8Pipeline.concreteFactorSquarefree engine provider rng large f
      initial canonical ne deg bound = .ok out) :
    IntegerCalls engine provider rng large f out ∧
    FactorZZCorrect (SparsePolyZZ.toPoly f) (out.toList.map SparsePolyZZ.toPoly) := by
  refine ⟨?_, __factor_squarefree_primitive_ZZ_raw_ir_refines_FactorZZCorrect
    engine provider rng large f initial ready canonical primitive ne deg bound out run⟩
  rw [VanHoeijPass8Pipeline.concreteFactorSquarefree_eq] at run
  unfold StrictRecombine.concreteFactorSquarefree
    Generated.StrictVanHoeijFactorZZ.factorSquarefree at run
  split at run
  · contradiction
  split at run
  · contradiction
  next sel hs =>
    have lead : ∀ p : UInt64, Nat.Prime p.toNat →
        ((SparsePolyZZ.front! f).2 : ZMod p.toNat) =
          ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod p.toNat) := by
      intro p _
      rw [SparsePolyZZ.front!, getElem!_pos f 0 ne,
        StrictRecombine.sparsePolyZZ_leadingCoeff_eq_head f canonical ne]
    obtain ⟨head, path, words, correct, physical⟩ :=
      selectionEntry engine provider rng large f initial canonical deg (by omega) lead sel hs
    have rounds := selectionCandidates engine provider rng large f sel canonical (by omega) lead hs
    refine ⟨head, path, sel, hs, rounds, physical, correct, words _ correct.goodPrime.prime, ?_⟩
    split at run
    next single => rw [if_pos single]; exact Except.ok.inj run
    next many =>
      rw [if_neg many]
      unfold Generated.StrictVanHoeijRetry.lllFactorize at run
      split at run
      next fits =>
        obtain ⟨init, hi, rest⟩ := bindSuccess run
        exact ⟨fits, init, hi, retryCalls _ _ _ _ _ _ _ _ rest⟩
      · contradiction

end Refinement.Pass8Requirements
