import CLPoly.Refinement.Pass8WordPath
import CLPoly.Refinement.SelectPrime

/-! The guard protects the initial coefficient even when a later candidate
fails. Each concrete candidate supplies its own word-arithmetic configuration. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements

open CLPoly.Math
open StrictSelectPrime
open Generated.StrictSelectPrime

/-- No success hypothesis: even failing loops must start with a valid read. -/
def SelectionPath {State : Type} (ops : SelectPrimeRawOps State)
    (term : PrimeEnumerationTermination ops) (rng : State) (large : Bool)
    (f : SparsePolyZZ) : Prop :=
  let run := __select_prime_raw_ir ops term rng large f
  if f.isEmpty || get_deg f < 2 then run = .error .assertionFailure
  else
    Requirements.selectionHead f ∧
    run = selectPrimeLoop ops term f (get_deg f) (SparsePolyZZ.front! f).2 large 3
      { tried := 0, p := if large then (18446744073709551615 : UInt64) - 58 else 2,
        rng := rng, bestCount := 18446744073709551615, best := default }

theorem selectionPath {State : Type} (ops : SelectPrimeRawOps State)
    (term : PrimeEnumerationTermination ops) (rng : State) (large : Bool)
    (f : SparsePolyZZ) : SelectionPath ops term rng large f := by
  unfold SelectionPath __select_prime_raw_ir
  dsimp only
  split
  · rfl
  next guard =>
    have live : 0 < f.size := by
      by_contra hn
      have empty : f.size = 0 := Nat.eq_zero_of_not_pos hn
      simp [Array.eq_empty_of_size_eq_zero empty] at guard
    refine ⟨live, ?_⟩
    rw [SparsePolyZZ.front!, getElem!_pos f 0 live]
    rfl

theorem selectionEntry {State : Type}
    (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (rng : State)
    (large : Bool) (f : SparsePolyZZ)
    (initialPrime : Nat.Prime
      (if large then ((18446744073709551615 : UInt64) - 58).toNat else (2 : UInt64).toNat))
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (degree : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (lead : ∀ p : UInt64, Nat.Prime p.toNat →
      ((SparsePolyZZ.front! f).2 : ZMod p.toNat) =
        ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod p.toNat))
    (result : PrimeSelectionResult)
    (run : __select_prime_raw_ir
      (selectPrimeRawOps (concreteTryCandidate engine provider))
      (selectPrimeTermination (concreteTryCandidate engine provider)) rng large f = .ok result) :
    Generated.StrictSelectPrime.Requirements.selectionHead f ∧
    SelectionPath (selectPrimeRawOps (concreteTryCandidate engine provider))
      (selectPrimeTermination (concreteTryCandidate engine provider)) rng large f ∧
    (∀ (p : UInt64) (hp : Nat.Prime p.toNat), WordCalls (provider.physical p hp).dense) ∧
    SelectionCorrect (SparsePolyZZ.toPoly f) result ∧ SelectionPhysical result := by
  have head := selectionHead _ _ rng large f result run
  exact ⟨head, selectionPath _ _ rng large f, fun p hp => wordCalls _ (provider.physical p hp).configured,
    __select_prime_raw_ir_refines engine provider rng large f initialPrime canonical head
      degree bound lead result run⟩

end Refinement.Pass8Requirements
