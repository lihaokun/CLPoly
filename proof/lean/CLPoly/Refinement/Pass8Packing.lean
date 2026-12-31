import CLPoly.Model

/-! Arithmetic for the 64-bit lex and grlex layouts in monomial_order.hh.
The field count includes the total degree for multivariate grlex. This
lemma does not model the C++ implementation or polynomial representation. -/

namespace Refinement.Pass8Requirements

theorem packingShiftBounds (fields : Nat) (lo : 0 < fields) (hi : fields ≤ 64) :
    let width := 64 / fields
    0 < width ∧ width ≤ 64 ∧ 64 - width < 64 ∧ width - 1 < 64 ∧
    (1 < fields → width < 64) ∧ ∀ i, i < fields → width * i < 64 := by
  dsimp only
  have pos := Nat.div_pos hi lo
  have bound := Nat.div_mul_le_self 64 fields
  have small := Nat.div_le_self 64 fields
  refine ⟨pos, small, by omega, by omega, ?_, ?_⟩
  · intro two
    have step := Nat.mul_le_mul_left (64 / fields) (show 2 ≤ fields from two)
    rw [Nat.mul_two] at step
    omega
  · intro i h
    exact lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_left h pos) bound

end Refinement.Pass8Requirements
