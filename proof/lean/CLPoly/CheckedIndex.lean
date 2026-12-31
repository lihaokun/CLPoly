import CLPoly.CheckedInt

set_option autoImplicit false

namespace CheckedInt

/-- Both the initial random degree and the loop cursor are nonnegative
when the C++ subtraction is evaluated. -/
def decrement64 (i : Int64) (h : 0 ≤ i) :
    { v : Int64 // v.toInt = i.toInt - 1 } :=
  ⟨i - 1, by
    have hlo : 0 ≤ i.toInt := by simpa [Int64.le_iff_toInt_le] using h
    have hhi := Int64.toInt_lt i
    have hone : (1 : Int64).toInt = 1 := by decide
    rw [Int64.toInt_sub, hone, Int.bmod_eq_of_le] <;> omega⟩

theorem decrement64_exact (i : Int64) (h : 0 ≤ i) :
    (i - 1).toInt = i.toInt - 1 :=
  (decrement64 i h).property

end CheckedInt
