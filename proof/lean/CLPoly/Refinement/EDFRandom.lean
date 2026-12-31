/-
Execution facts for the generated C++ `__upoly_random` loop.
-/
import CLPoly.Generated.StrictEDF
import CLPoly.Math.Univariate

set_option autoImplicit false

namespace Refinement.StrictEDF

open CLPoly.Math

private theorem zpOfRandomReduced (p coefficient : UInt64)
    (hcoefficient : coefficient < p) :
    Zp.Reduced p.toNat (Zp.ofInt coefficient.toInt p) := by
  constructor
  · simp [Zp.ofInt]
  · simp only [Zp.ofInt, UInt64.toInt]
    rw [Int.emod_eq_of_lt]
    · change coefficient.toNat.toUInt64.toNat < p.toNat
      simpa [Nat.mod_eq_of_lt coefficient.toNat_lt_size] using hcoefficient
    · omega
    · exact_mod_cast hcoefficient

private theorem canonicalPushDescending (p degree : Nat)
    (result : SparsePolyZp) (coefficient : Zp)
    (hresult : SparsePolyZp.Canonical p result)
    (hdegrees : ∀ term ∈ result.toList, degree < term.1.deg)
    (hreduced : Zp.Reduced p coefficient)
    (hnonzero : coefficient.val ≠ 0) :
    SparsePolyZp.Canonical p
      (result.push (UMonomial.mk degree, coefficient)) := by
  rcases hresult with ⟨hwellFormed, hchain, hnonzeroResult⟩
  refine ⟨?_, ?_, ?_⟩
  · rw [SparsePolyZp.WellFormed_arr, Array.toList_push]
    intro term hterm
    rcases List.mem_append.mp hterm with hterm | hterm
    · exact hwellFormed term hterm
    · simp only [List.mem_singleton] at hterm
      subst term
      exact hreduced
  · rw [Array.toList_push]
    apply List.isChain_iff_pairwise.mpr
    rw [List.pairwise_append]
    refine ⟨List.isChain_iff_pairwise.mp hchain, by simp, ?_⟩
    intro earlier hearlier final hfinal
    simp only [List.mem_singleton] at hfinal
    subst final
    exact hdegrees earlier hearlier
  · rw [Array.toList_push]
    intro term hterm
    rcases List.mem_append.mp hterm with hterm | hterm
    · exact hnonzeroResult term hterm
    · simp only [List.mem_singleton] at hterm
      subst term
      exact hnonzero

private theorem randomLoopSpec {State : Type}
    (engine : Generated.StrictEDF.RandomEngine State)
    (index : Int64) (result : SparsePolyZp) (p : UInt64) (rng : State)
    (upper : Nat) (hp : 0 < p)
    (hcursor : 0 ≤ index → index.toNatClampNeg < upper)
    (hcanonical : SparsePolyZp.Canonical p.toNat result)
    (hdegrees : 0 ≤ index → ∀ term ∈ result.toList, index.toNatClampNeg < term.1.deg)
    (hbound : ∀ term ∈ result.toList, term.1.deg < upper) :
    let output := (Generated.StrictEDF._loop___upoly_random_0_ir
      engine rng index result p p).2.1
    SparsePolyZp.Canonical p.toNat output ∧
      (∀ term ∈ output.toList, term.1.deg < upper) := by
  dsimp only
  rw [Generated.StrictEDF._loop___upoly_random_0_ir]
  by_cases hi : 0 ≤ index
  · simp only [hi, ↓reduceDIte]
    have hold (hnext : 0 ≤ index - (1 : Int64)) :
        (index - (1 : Int64)).toNatClampNeg < index.toNatClampNeg := by
      have hnextInt : 0 ≤ (index - (1 : Int64)).toInt := by
        simpa [Int64.le_iff_toInt_le] using hnext
      rw [Int64.toNatClampNeg, Int64.toNatClampNeg, CheckedInt.decrement64_exact index hi]
      rw [CheckedInt.decrement64_exact index hi] at hnextInt
      omega
    have hnextBound (hnext : 0 ≤ index - (1 : Int64)) :
        (index - (1 : Int64)).toNatClampNeg < upper :=
      lt_trans (hold hnext) (hcursor hi)
    let draw := engine.nextAdvance rng p
    by_cases hnz : (draw.1 != 0) = true
    · have hzero : draw.1 ≠ 0 := by simpa using hnz
      let coefficient := Zp.ofInt draw.1.toInt p
      have hvalue : coefficient.val.toNat = draw.1.toNat := by
        unfold coefficient
        simp only [Zp.ofInt, UInt64.toInt]
        rw [Int.emod_eq_of_lt]
        · change draw.1.toNat.toUInt64.toNat = draw.1.toNat
          simp
        · omega
        · exact_mod_cast engine.nextLt rng p hp
      have hnonzero : coefficient.val ≠ 0 := by
        intro h
        rw [h] at hvalue
        exact hzero (UInt64.toNat_inj.mp hvalue.symm)
      have hpush := canonicalPushDescending p.toNat index.toNatClampNeg result coefficient
        hcanonical (hdegrees hi) (zpOfRandomReduced p draw.1 (engine.nextLt rng p hp)) hnonzero
      change SparsePolyZp.Canonical p.toNat _ ∧ _
      simp only [show ((engine.nextAdvance rng p).1 != 0) = true from hnz, ↓reduceIte]
      apply randomLoopSpec engine (index - 1) _ p draw.2 upper hp hnextBound hpush
      · intro hnext term hterm
        rw [Array.toList_push, List.mem_append] at hterm
        rcases hterm with hterm | hterm
        · exact lt_trans (hold hnext) (hdegrees hi term hterm)
        · simp only [List.mem_singleton] at hterm
          subst term
          exact hold hnext
      · intro term hterm
        rw [Array.toList_push, List.mem_append] at hterm
        rcases hterm with hterm | hterm
        · exact hbound term hterm
        · simp only [List.mem_singleton] at hterm
          subst term
          exact hcursor hi
    · have hb : ((engine.nextAdvance rng p).1 != 0) = false :=
        Bool.eq_false_of_not_eq_true hnz
      simp only [hb, Bool.false_eq_true, ↓reduceIte]
      exact randomLoopSpec engine (index - 1) result p draw.2 upper hp hnextBound
        hcanonical (fun hnext term hterm => lt_trans (hold hnext) (hdegrees hi term hterm)) hbound
  · simpa only [hi, ↓reduceDIte] using And.intro hcanonical hbound
termination_by (index.toInt + 1).toNat
decreasing_by all_goals exact int64_sub_one_measure_lt _ hi

/-- Nonpositive degree skips both subtraction and sampling, including at Int64.minValue. -/
theorem __upoly_random_raw_ir_nonpositive
    {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (maxDegree : Int64) (p : UInt64) (rng : State) (hp : 0 < p)
    (hstop : maxDegree ≤ 0) :
    Generated.StrictEDF.__upoly_random_raw_ir engine maxDegree p rng = .ok (#[], rng) := by
  simp only [Generated.StrictEDF.__upoly_random_raw_ir, hp, hstop, ↓reduceIte, ↓reduceDIte]
  rfl

/-- The generated entry succeeds for a positive modulus. Its output and
advanced RNG state are the values computed by the well-founded source loop. -/
theorem __upoly_random_raw_ir_terminates
    {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (maxDegree : Int64) (p : UInt64) (rng : State) (hp : 0 < p) :
    ∃ output rngNext,
      Generated.StrictEDF.__upoly_random_raw_ir engine maxDegree p rng =
        .ok (output, rngNext) := by
  unfold Generated.StrictEDF.__upoly_random_raw_ir
  simp only [hp, ↓reduceIte]
  split
  · exact ⟨#[], rng, rfl⟩
  · exact ⟨_, _, rfl⟩

/-- The generated random entry returns a canonical sparse polynomial.  This
is proved from its actual coefficient draws and descending push order; no
normalization or L2 result substitution is inserted after execution. -/
theorem __upoly_random_raw_ir_canonical
    {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (maxDegree : Int64) (p : UInt64) (rng : State) (hp : 0 < p) :
    ∃ output rngNext,
      Generated.StrictEDF.__upoly_random_raw_ir engine maxDegree p rng =
        .ok (output, rngNext) ∧
      SparsePolyZp.Canonical p.toNat output ∧
      (∀ term ∈ output.toList,
        term.1.deg < maxDegree.toNatClampNeg) := by
  unfold Generated.StrictEDF.__upoly_random_raw_ir
  simp only [hp, ↓reduceIte]
  split
  · refine ⟨#[], rng, rfl, ?_, ?_⟩
    · simp [SparsePolyZp.Canonical, SparsePolyZp.WellFormed_arr,
        SparsePolyZp.AllReduced]
    · simp
  · rename_i hstop
    refine ⟨_, _, rfl, ?_⟩
    have hposInt : 0 < maxDegree.toInt := by
      rw [Int64.le_iff_toInt_le] at hstop
      simpa using Int.lt_of_not_ge hstop
    have hnonneg : 0 ≤ maxDegree := Int64.le_iff_toInt_le.mpr (by simpa using le_of_lt hposInt)
    apply randomLoopSpec engine (maxDegree - 1) #[] p rng maxDegree.toNatClampNeg hp
    · intro hnext
      rw [Int64.toNatClampNeg, Int64.toNatClampNeg, CheckedInt.decrement64_exact maxDegree hnonneg]
      omega
    · simp [SparsePolyZp.Canonical, SparsePolyZp.WellFormed_arr, SparsePolyZp.AllReduced]
    · simp
    · simp

end Refinement.StrictEDF
