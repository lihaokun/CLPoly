import CLPoly.Generated.StrictVanHoeij

set_option autoImplicit false

namespace Refinement.StrictRecombine

theorem nextCldTarget_progress (target width : Int32)
    (ht : 0 < target) (hw : target < width) :
    target.toInt < (Generated.StrictVanHoeij.nextCldTarget target width ht
      (Int.le_of_lt (Int32.lt_iff_toInt_lt.mp hw))).toInt ∧
      (Generated.StrictVanHoeij.nextCldTarget target width ht
      (Int.le_of_lt (Int32.lt_iff_toInt_lt.mp hw))).toInt ≤ width.toInt := by
  have ht' := Int32.lt_iff_toInt_lt.mp ht
  change (0 : Int) < target.toInt at ht'
  have hw' := Int32.lt_iff_toInt_lt.mp hw
  rw [Generated.StrictVanHoeij.nextCldTarget_toInt]
  omega

theorem nextCldTarget_decreases_remaining (target width : Int32)
    (ht : 0 < target) (hw : target < width) :
    (width.toInt - (Generated.StrictVanHoeij.nextCldTarget target width ht
      (Int.le_of_lt (Int32.lt_iff_toInt_lt.mp hw))).toInt).toNat <
      (width.toInt - target.toInt).toNat := by
  obtain ⟨hprogress, hbound⟩ := nextCldTarget_progress target width ht hw
  omega

end Refinement.StrictRecombine
