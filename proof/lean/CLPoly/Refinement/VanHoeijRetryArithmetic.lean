import CLPoly.Generated.StrictVanHoeijRetry
import CLPoly.Refinement.VanHoeijWidth

set_option autoImplicit false

namespace Refinement.StrictRecombine

/-- Normal growth has the exact source value, including its saturation branch. -/
theorem nextPrecision_success_exact (precision full next : Int32)
    (hpositive : 0 ≤ precision)
    (hrun : Generated.StrictVanHoeijRetry.nextPrecision precision full = .ok next) :
    next.toInt = (if 1073741823 < precision.toInt then 2147483647
      else max full.toInt (max 1 (2 * precision.toInt))) ∧
      precision.toInt < next.toInt ∧ full.toInt ≤ next.toInt := by
  have hg := Generated.StrictVanHoeijRetry.nextPrecision_increases precision full next hpositive hrun
  have hp := Int32.le_iff_toInt_le.mp hpositive
  change (0 : Int) ≤ precision.toInt at hp
  unfold Generated.StrictVanHoeijRetry.nextPrecision at hrun
  split at hrun
  next hmax => contradiction
  next hnotMax =>
    split at hrun
    next hlarge =>
      have hl : 1073741823 < precision.toInt := by
        change (2147483647 : Int32) / 2 < precision at hlarge
        exact Int32.lt_iff_toInt_lt.mp hlarge
      have he := Except.ok.inj hrun
      have hu := Int32.toInt_lt full
      rw [← he] at hg ⊢
      change (2147483647 : Int) = _ ∧ precision.toInt < 2147483647 ∧ full.toInt ≤ 2147483647
      rw [if_pos hl]
      exact ⟨rfl, hg, by omega⟩
    next hsmall =>
      have hs : ¬1073741823 < precision.toInt := by
        simpa only [Int32.lt_iff_toInt_lt] using hsmall
      obtain ⟨doubled, hd, hdouble⟩ := CheckedInt.double32_exact precision (by omega) (by omega)
      rw [hd] at hrun
      change (Except.ok (max full (max 1 doubled)) : RawExec Int32) = .ok next at hrun
      have he := Except.ok.inj hrun
      rw [← he, int32_max_toInt, int32_max_toInt, hdouble, if_neg hs]
      exact ⟨rfl, by simpa only [← he, int32_max_toInt, hdouble] using hg, le_max_left _ _⟩

theorem nextPrecision_fault_iff (precision full : Int32) :
    Generated.StrictVanHoeijRetry.nextPrecision precision full = .error .arithmeticOverflow ↔
      precision = 2147483647 ∨ precision < -1073741824 := by
  unfold Generated.StrictVanHoeijRetry.nextPrecision
  split
  · simp_all
  next h =>
    refine iff_of_false ?_ h
    split
    · simp
    next hsmall =>
      have hl : -1073741824 ≤ precision.toInt :=
        by
          have hn := (not_or.mp h).2
          rw [Int32.lt_iff_toInt_lt] at hn
          exact le_of_not_gt hn
      have hu : precision.toInt ≤ 1073741823 :=
        by
        change ¬ (2147483647 : Int32) / 2 < precision at hsmall
        rw [Int32.lt_iff_toInt_lt] at hsmall
        exact le_of_not_gt hsmall
      obtain ⟨d, hd, _⟩ := CheckedInt.double32_exact precision hl hu
      rw [hd]
      simp

theorem nextPrecision_overflow (precision full : Int32)
    (hmax : precision = 2147483647) :
    Generated.StrictVanHoeijRetry.nextPrecision precision full = .error .arithmeticOverflow :=
  (nextPrecision_fault_iff precision full).mpr (.inl hmax)

theorem nextPrecision_succeeds (precision full : Int32)
    (hmin : -1073741824 ≤ precision) (hmax : precision ≠ 2147483647) :
    ∃ next, Generated.StrictVanHoeijRetry.nextPrecision precision full = .ok next ∧
      next.toInt = (if 1073741823 < precision.toInt then 2147483647
        else max full.toInt (max 1 (2 * precision.toInt))) := by
  unfold Generated.StrictVanHoeijRetry.nextPrecision
  have hn : ¬ precision < -1073741824 := by
    rw [Int32.lt_iff_toInt_lt]
    exact not_lt.mpr (Int32.le_iff_toInt_le.mp hmin)
  rw [if_neg (not_or.mpr ⟨hmax, hn⟩)]
  split
  next hlarge =>
    have hl : 1073741823 < precision.toInt := Int32.lt_iff_toInt_lt.mp hlarge
    refine ⟨2147483647, rfl, ?_⟩
    rw [if_pos hl]
    rfl
  next hsmall =>
    have hu : precision.toInt ≤ 1073741823 :=
      by
        change ¬ (2147483647 : Int32) / 2 < precision at hsmall
        rw [Int32.lt_iff_toInt_lt] at hsmall
        exact le_of_not_gt hsmall
    obtain ⟨d, hd, he⟩ := CheckedInt.double32_exact precision
      (Int32.le_iff_toInt_le.mp hmin) hu
    rw [hd]
    refine ⟨max full (max 1 d), rfl, ?_⟩
    rw [int32_max_toInt, int32_max_toInt, he, if_neg (not_lt.mpr hu)]
    rfl

end Refinement.StrictRecombine
