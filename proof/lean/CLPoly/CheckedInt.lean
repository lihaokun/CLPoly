import CLPoly.Model

/-! Operations are checked in the mathematical domain, before narrowing. -/
set_option autoImplicit false

namespace CheckedInt

/-- A constant expression may be used as a pure value only with a kernel proof. -/
def constant {α : Type} (r : RawExec α) (h : r.isOk = true) : α :=
  match r with
  | .ok x => x
  | .error _ => by contradiction

def narrow32 (z : Int) : RawExec Int32 :=
  if -2147483648 ≤ z ∧ z ≤ 2147483647 then .ok (Int32.ofInt z)
  else .error .arithmeticOverflow

theorem narrow32_exact (z : Int) (hz : -2147483648 ≤ z ∧ z ≤ 2147483647) :
    ∃ v, narrow32 z = .ok v ∧ v.toInt = z := by
  refine ⟨Int32.ofInt z, if_pos hz, ?_⟩
  rw [Int32.toInt_ofInt]
  change z.bmod (2 ^ 32) = z
  apply Int.bmod_eq_of_le <;> omega

def add32 (a b : Int32) : RawExec Int32 :=
  narrow32 (a.toInt + b.toInt)

def sub32 (a b : Int32) : RawExec Int32 :=
  narrow32 (a.toInt - b.toInt)

def mul32 (a b : Int32) : RawExec Int32 :=
  narrow32 (a.toInt * b.toInt)

def neg32 (a : Int32) : RawExec Int32 :=
  narrow32 (-a.toInt)

def div32 (a b : Int32) : RawExec Int32 :=
  if b = 0 then .error .arithmeticDomain
  else if a.toInt = -2147483648 ∧ b.toInt = -1 then .error .arithmeticOverflow
  else narrow32 (a.toInt.tdiv b.toInt)

def rem32 (a b : Int32) : RawExec Int32 :=
  if b = 0 then .error .arithmeticDomain
  else if a.toInt = -2147483648 ∧ b.toInt = -1 then .error .arithmeticOverflow
  else narrow32 (a.toInt.tmod b.toInt)

def narrow64 (z : Int) : RawExec Int64 :=
  if -9223372036854775808 ≤ z ∧ z ≤ 9223372036854775807 then .ok (Int64.ofInt z)
  else .error .arithmeticOverflow

theorem narrow64_exact (z : Int) (hz : -9223372036854775808 ≤ z ∧ z ≤ 9223372036854775807) :
    ∃ v, narrow64 z = .ok v ∧ v.toInt = z := by
  refine ⟨Int64.ofInt z, if_pos hz, ?_⟩
  rw [Int64.toInt_ofInt]
  change z.bmod (2 ^ 64) = z
  apply Int.bmod_eq_of_le <;> omega

def add64 (a b : Int64) : RawExec Int64 :=
  narrow64 (a.toInt + b.toInt)

def sub64 (a b : Int64) : RawExec Int64 :=
  narrow64 (a.toInt - b.toInt)

def mul64 (a b : Int64) : RawExec Int64 :=
  narrow64 (a.toInt * b.toInt)

def neg64 (a : Int64) : RawExec Int64 :=
  narrow64 (-a.toInt)

def div64 (a b : Int64) : RawExec Int64 :=
  if b = 0 then .error .arithmeticDomain
  else if a.toInt = -9223372036854775808 ∧ b.toInt = -1 then .error .arithmeticOverflow
  else narrow64 (a.toInt.tdiv b.toInt)

def rem64 (a b : Int64) : RawExec Int64 :=
  if b = 0 then .error .arithmeticDomain
  else if a.toInt = -9223372036854775808 ∧ b.toInt = -1 then .error .arithmeticOverflow
  else narrow64 (a.toInt.tmod b.toInt)

theorem double32_exact (p : Int32)
    (lo : -1073741824 ≤ p.toInt) (hi : p.toInt ≤ 1073741823) :
    ∃ v, mul32 2 p = .ok v ∧ v.toInt = 2 * p.toInt := by
  exact narrow32_exact (2 * p.toInt) (by omega)

/-- The successor is exact by construction. Its proof is erased at runtime. -/
def increment32 (i : Int32) (h : i ≠ 2147483647) :
    {j : Int32 // j.toInt = i.toInt + 1} :=
  ⟨i + 1, by
    have hn : i.toInt ≠ 2147483647 := fun he => h (Int32.toInt_inj.mp he)
    have hlo := Int32.le_toInt i
    have hhi := Int32.toInt_lt i
    rw [Int32.toInt_add]
    change (i.toInt + 1).bmod (2 ^ 32) = i.toInt + 1
    apply Int.bmod_eq_of_le <;> omega⟩

theorem notMax_of_lt (i bound : Int32) (h : i < bound) : i ≠ 2147483647 := by
  intro he
  subst i
  have hlt := Int32.lt_iff_toInt_lt.mp h
  change (2147483647 : Int) < bound.toInt at hlt
  have := Int32.toInt_lt bound
  omega

theorem increment32_exact (i : Int32) (h : i ≠ 2147483647) :
    (increment32 i h).val.toInt = i.toInt + 1 :=
  (increment32 i h).property

end CheckedInt
