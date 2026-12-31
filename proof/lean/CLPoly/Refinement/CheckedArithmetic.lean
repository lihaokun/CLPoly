import CLPoly.CheckedInt

/-! All-input specifications of the primitives used at signed MIR sites. -/
set_option autoImplicit false

namespace CheckedInt

def ArithmeticResult {α : Type} (value : α → Int) (m z : Int) (r : RawExec α) : Prop :=
  if -m ≤ z ∧ z < m then ∃ v, r = .ok v ∧ value v = z
  else r = .error .arithmeticOverflow

def DivisionResult {α : Type} (value : α → Int) (m a b z : Int) (r : RawExec α) : Prop :=
  if b = 0 then r = .error .arithmeticDomain
  else if a = -m ∧ b = -1 then r = .error .arithmeticOverflow
  else ∃ v, r = .ok v ∧ value v = z

private theorem quotient_range {a b m : Int} (ha : -m ≤ a ∧ a < m)
    (hb : b ≠ 0) (ok : ¬ (a = -m ∧ b = -1)) :
    -m ≤ a.tdiv b ∧ a.tdiv b < m := by
  by_cases h : a = -m
  · by_cases one : b = 1
    · simpa only [one, Int.tdiv_one] using ha
    have lt : (a.tdiv b).natAbs < a.natAbs := by
      rw [Int.natAbs_tdiv]
      exact Nat.div_lt_self (by omega) (by omega)
    omega
  have := Int.natAbs_tdiv_le_natAbs a b
  omega

private theorem remainder_range {a b m : Int} (h : -m ≤ b ∧ b < m) (hb : b ≠ 0) :
    -m ≤ a.tmod b ∧ a.tmod b < m := by
  have lt : (a.tmod b).natAbs < b.natAbs := by
    rw [Int.natAbs_tmod]
    exact Nat.mod_lt _ (by omega)
  omega

theorem narrow32_spec (z : Int) :
    ArithmeticResult Int32.toInt 2147483648 z (narrow32 z) := by
  unfold ArithmeticResult
  split
  · exact narrow32_exact z (by omega)
  · exact if_neg (by omega)

theorem add32_spec (a b : Int32) :
    ArithmeticResult Int32.toInt 2147483648 (a.toInt + b.toInt) (add32 a b) :=
  narrow32_spec _

theorem sub32_spec (a b : Int32) :
    ArithmeticResult Int32.toInt 2147483648 (a.toInt - b.toInt) (sub32 a b) :=
  narrow32_spec _

theorem mul32_spec (a b : Int32) :
    ArithmeticResult Int32.toInt 2147483648 (a.toInt * b.toInt) (mul32 a b) :=
  narrow32_spec _

theorem neg32_spec (a : Int32) :
    ArithmeticResult Int32.toInt 2147483648 (-a.toInt) (neg32 a) :=
  narrow32_spec _

theorem div32_spec (a b : Int32) :
    DivisionResult Int32.toInt 2147483648 a.toInt b.toInt
      (a.toInt.tdiv b.toInt) (div32 a b) := by
  unfold DivisionResult div32
  by_cases h : b = 0
  · subst b
    rfl
  have hn : b.toInt ≠ 0 := fun he => h (Int32.toInt_inj.mp he)
  rw [if_neg hn, if_neg h]
  split
  · rfl
  · rename_i hex
    have ha := Int32.le_toInt a
    have ha' := Int32.toInt_lt a
    have range := quotient_range (m := 2147483648) (b := b.toInt) ⟨ha, ha'⟩ hn hex
    exact narrow32_exact _ (by omega)

theorem rem32_spec (a b : Int32) :
    DivisionResult Int32.toInt 2147483648 a.toInt b.toInt
      (a.toInt.tmod b.toInt) (rem32 a b) := by
  unfold DivisionResult rem32
  by_cases h : b = 0
  · subst b
    rfl
  have hn : b.toInt ≠ 0 := fun he => h (Int32.toInt_inj.mp he)
  rw [if_neg hn, if_neg h]
  split
  · rfl
  · have hb := Int32.le_toInt b
    have hb' := Int32.toInt_lt b
    have range := remainder_range (m := 2147483648) (a := a.toInt) ⟨hb, hb'⟩ hn
    exact narrow32_exact _ (by omega)

theorem narrow64_spec (z : Int) :
    ArithmeticResult Int64.toInt 9223372036854775808 z (narrow64 z) := by
  unfold ArithmeticResult
  split
  · exact narrow64_exact z (by omega)
  · exact if_neg (by omega)

theorem add64_spec (a b : Int64) :
    ArithmeticResult Int64.toInt 9223372036854775808 (a.toInt + b.toInt) (add64 a b) :=
  narrow64_spec _

theorem sub64_spec (a b : Int64) :
    ArithmeticResult Int64.toInt 9223372036854775808 (a.toInt - b.toInt) (sub64 a b) :=
  narrow64_spec _

theorem mul64_spec (a b : Int64) :
    ArithmeticResult Int64.toInt 9223372036854775808 (a.toInt * b.toInt) (mul64 a b) :=
  narrow64_spec _

theorem neg64_spec (a : Int64) :
    ArithmeticResult Int64.toInt 9223372036854775808 (-a.toInt) (neg64 a) :=
  narrow64_spec _

theorem div64_spec (a b : Int64) :
    DivisionResult Int64.toInt 9223372036854775808 a.toInt b.toInt
      (a.toInt.tdiv b.toInt) (div64 a b) := by
  unfold DivisionResult div64
  by_cases h : b = 0
  · subst b
    rfl
  have hn : b.toInt ≠ 0 := fun he => h (Int64.toInt_inj.mp he)
  rw [if_neg hn, if_neg h]
  split
  · rfl
  · rename_i hex
    have ha := Int64.le_toInt a
    have ha' := Int64.toInt_lt a
    have range := quotient_range (m := 9223372036854775808) (b := b.toInt) ⟨ha, ha'⟩ hn hex
    exact narrow64_exact _ (by omega)

theorem rem64_spec (a b : Int64) :
    DivisionResult Int64.toInt 9223372036854775808 a.toInt b.toInt
      (a.toInt.tmod b.toInt) (rem64 a b) := by
  unfold DivisionResult rem64
  by_cases h : b = 0
  · subst b
    rfl
  have hn : b.toInt ≠ 0 := fun he => h (Int64.toInt_inj.mp he)
  rw [if_neg hn, if_neg h]
  split
  · rfl
  · have hb := Int64.le_toInt b
    have hb' := Int64.toInt_lt b
    have range := remainder_range (m := 9223372036854775808) (a := a.toInt) ⟨hb, hb'⟩ hn
    exact narrow64_exact _ (by omega)

end CheckedInt
