import CLPoly.CheckedInt

set_option autoImplicit false

namespace CheckedInt

def half64 (n : Int64) : { q : Int64 // q.toInt = n.toInt.tdiv 2 } :=
  ⟨n / 2, by
    rw [Int64.toInt_div, show (2 : Int64).toInt = 2 by decide]
    have hlo := n.le_toInt
    have hhi := n.toInt_lt
    have hs : (2 : Int).sign = 1 := by decide
    apply Int.bmod_eq_of_le <;> rw [Int.tdiv_eq_ediv, hs] <;> split <;> omega⟩

def difference64 (n k : Int64) (hk : 0 ≤ k.toInt) (hle : k.toInt ≤ n.toInt) :
    { d : Int64 // d.toInt = n.toInt - k.toInt } :=
  ⟨n - k, by
    have hhi := n.toInt_lt
    rw [Int64.toInt_sub]
    apply Int.bmod_eq_of_le <;> omega⟩

def increment64 (i k : Int64) (hi : 0 ≤ i.toInt) (hlt : i < k) :
    { s : Int64 // s.toInt = i.toInt + 1 ∧ 0 < s.toInt } :=
  ⟨i + 1, by
    have hu := k.toInt_lt
    have hb := Int64.lt_iff_toInt_lt.mp hlt
    rw [Int64.toInt_add, show (1 : Int64).toInt = 1 by decide, Int.bmod_eq_of_le] <;> omega⟩

def positiveDiv (x y : Int) (_hy : 0 < y) : Int := x.tdiv y

theorem half64_exact (i : Int64) : (i / 2).toInt = i.toInt.tdiv 2 := (half64 i).property

theorem difference64_exact (n k : Int64) (hk : 0 ≤ k.toInt) (hle : k.toInt ≤ n.toInt) :
    (n - k).toInt = n.toInt - k.toInt := (difference64 n k hk hle).property

theorem increment64_exact (i k : Int64) (hi : 0 ≤ i.toInt) (hlt : i < k) :
    (i + 1).toInt = i.toInt + 1 ∧ 0 < (i + 1).toInt :=
  (increment64 i k hi hlt).property

theorem binomialBounds (n k : Int64) (h : ¬(k < 0 ∨ k > n)) :
    0 ≤ k.toInt ∧ k.toInt ≤ n.toInt := by
  change ¬(k < 0 ∨ n < k) at h
  simp only [Int64.lt_iff_toInt_lt, Int64.toInt_zero] at h
  omega

end CheckedInt
