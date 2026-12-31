import CLPoly.Refinement.VanHoeijEntryWidth

set_option autoImplicit false

namespace Refinement.StrictRecombine
open Generated.StrictRecombine Generated.StrictVanHoeijParameters

/-- States reached by the two recursive calls of partitionCandidateColumns.
The inner call must return the array passed to the next outer iteration. -/
inductive GroupPrefix (matrix : Generated.StrictRecombine.LLLMatrix)
    (rows : Array Nat) (count : Nat) : Nat → Nat → Array (Option Nat) → Prop
  | start : GroupPrefix matrix rows count 0 0 (Array.replicate count none)
  | assigned {j n classes} (prior : GroupPrefix matrix rows count j n classes)
      (hj : j < count) (hc : j < classes.size) (existing : classes[j] ≠ none) :
      GroupPrefix matrix rows count (j + 1) n classes
  | fresh {j n classes next} (prior : GroupPrefix matrix rows count j n classes)
      (hj : j < count) (hc : j < classes.size) (unassigned : classes[j] = none)
      (run : assignCandidateClass matrix rows j count n (j + 1)
        (classes.set j (some n)) = .ok next) :
      GroupPrefix matrix rows count (j + 1) (n + 1) next

theorem GroupPrefix.bound {matrix : Generated.StrictRecombine.LLLMatrix}
    {rows : Array Nat} {count j n : Nat} {classes : Array (Option Nat)}
    (h : GroupPrefix matrix rows count j n classes) : n ≤ j ∧ j ≤ count := by
  induction h <;> omega

/-- A Nat successor in the model agrees with the source signed addition. -/
def SignedSuccessor (i : Nat) : Prop :=
  i + 1 < 2 ^ 31 ∧ CheckedInt.add32 (Int32.ofNat i) 1 = .ok (Int32.ofNat (i + 1))

theorem signedSuccessor_of_lt {i limit : Nat} (hi : i < limit) (hl : limit < 2 ^ 31) :
    SignedSuccessor i := by
  refine ⟨by omega, ?_⟩
  obtain ⟨result, hr, hv⟩ := CheckedInt.narrow32_exact ((i : Int) + 1) (by omega)
  unfold CheckedInt.add32
  rw [Int32.toInt_one, Int32.toInt_ofNat_of_lt (by omega : i < 2 ^ 31), hr]
  apply congrArg Except.ok
  apply Int32.toInt_inj.mp
  rw [hv, Int32.toInt_ofNat_of_lt (by omega : i + 1 < 2 ^ 31)]
  omega

/-- Domains for all matrix positions, including odd-only subtractions and
every successful class partition before the collection traversal. -/
structure ColumnDomains (cld : Array SparsePolyZZ) (count : Nat) : Prop where
  countFits : count < 2 ^ 31
  widthFits : cldSpiralWidth cld < 2 ^ 31
  head : ∀ i (hi : i < cld.size), cld[i].isEmpty = false →
    SignedSuccessor cld[i][0]!.1.deg
  lookup : ∀ i (hi : i < cld.size), ∀ term ∈ cld[i].toList, term.1.deg < 2 ^ 31
  position : ∀ k, k < cldSpiralWidth cld →
    SignedSuccessor k ∧ cldSpiralDegree (cldSpiralWidth cld) k < 2 ^ 31 ∧
      (k % 2 ≠ 0 → 0 < k ∧ 0 < cldSpiralWidth cld ∧
        (k - 1) / 2 ≤ cldSpiralWidth cld - 1)
  added : ∀ target : Int32, ∀ j, j < target.toInt.toNat → SignedSuccessor j
  row : ∀ i, i < count → SignedSuccessor i
  classes : ∀ matrix rows j n cells,
    GroupPrefix matrix rows count j n cells → j < count →
      SignedSuccessor j ∧ SignedSuccessor n
  sentinel : CheckedInt.neg32 1 = .ok (-1)
  collect : ∀ matrix rows cells total,
    partitionCandidateColumns matrix rows count 0 0 (Array.replicate count none) =
      .ok (cells, total) → ∀ j, j < cells.size →
        (Int32.ofNat j).toInt = (j : Int) ∧ SignedSuccessor j

theorem CldSeparationData.columnDomains
    {f : SparsePolyZZ} {active original : Array SparsePolyZZ} {modulus : Nat}
    (data : CldSeparationData f active original modulus)
    (truncated : Array SparsePolyZZ) (divisor : ZZ)
    (htruncate : Generated.StrictVanHoeij.truncateCld original divisor = .ok truncated)
    (hfits : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 31)
    (count : Nat) (hcount : count < 2 ^ 31) :
    (∃ width, cldWidth truncated = .ok width ∧
      width.toInt = (cldSpiralWidth truncated : Int)) ∧ ColumnDomains truncated count := by
  have hw := truncateCld_width_le original truncated divisor htruncate
    (fun i hi => (data.values i hi).canonical) _ data.degrees
  have hwidth : cldSpiralWidth truncated < 2 ^ 31 := by omega
  have head : ∀ i (hi : i < truncated.size), truncated[i].isEmpty = false →
      truncated[i][0]!.1.deg < cldSpiralWidth truncated := by
    intro i hi he
    have h := cldSpiralWidth_covers truncated i hi
    rw [getElem!_pos truncated i hi, he] at h
    simp only [Bool.false_eq_true, ↓reduceIte] at h
    omega
  refine ⟨data.truncated_width_toInt truncated divisor htruncate hfits, hcount, hwidth,
    fun i hi he => signedSuccessor_of_lt (head i hi he) hwidth, ?_, ?_, ?_,
    fun _ hi => signedSuccessor_of_lt hi hcount, ?_, rfl, ?_⟩
  · intro i hi term ht
    have hn : 0 < truncated[i].size := by
      by_contra he
      have hz := Array.size_eq_zero_iff.mp (show truncated[i].size = 0 by omega)
      simp [hz] at ht
    have htr := truncateCld_spec original truncated divisor htruncate
    have hio : i < original.size := by rw [← htr.2.1]; exact hi
    have hc : StrictPolynomialMod.SparsePolyZZCanonical truncated[i] := by
      rw [← getElem!_pos truncated i hi, htr.2.2 i hio]
      exact normalization_canonical _
    have he : truncated[i].isEmpty = false := by simp [Array.isEmpty, Nat.ne_of_gt hn]
    exact lt_of_le_of_lt (StrictHensel.canonical_headDominates _ hn hc term ht)
      ((head i hi he).trans hwidth)
  · intro k hk
    exact ⟨signedSuccessor_of_lt hk hwidth,
      (cldSpiralDegree_lt _ _ hk).trans hwidth, by intro; omega⟩
  · intro target j hj
    have ht := target.toInt_lt
    exact signedSuccessor_of_lt hj (by omega)
  · intro matrix rows j n cells h hj
    exact ⟨signedSuccessor_of_lt hj hcount, signedSuccessor_of_lt
      (lt_of_le_of_lt h.bound.1 hj) hcount⟩
  · intro matrix rows cells total hrun j hj
    rw [partitionCandidateColumns_size _ _ _ _ _ _ _ _ hrun, Array.size_replicate] at hj
    exact ⟨Int32.toInt_ofNat_of_lt (by omega), signedSuccessor_of_lt hj hcount⟩

end Refinement.StrictRecombine
