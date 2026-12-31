import CLPoly.Generated.Pass8VanHoeijPipeline
import CLPoly.Refinement.HenselPass8Pipeline
import CLPoly.Refinement.VanHoeijHeuristicLoop
import CLPoly.Refinement.VanHoeijRetryArithmetic

set_option autoImplicit false

namespace Refinement.VanHoeijPass8Pipeline

open Generated
open StrictVanHoeijRetry
open Pass8VanHoeijPipeline (diagonalRun sourceMatrix precisionStep)
open Generated.StrictRecombine hiding nextPrecision

private theorem diagonalRun_eq (scale : ZZ) (stop index : Nat) (matrix : StrictRecombine.LLLMatrix)
    (limit : stop < 2 ^ 31) :
    diagonalRun scale stop index matrix limit = setInitialDiagonalLoop scale stop index matrix := by
  rw [diagonalRun, setInitialDiagonalLoop]
  split
  next h =>
    split
    next hr =>
      split
      next hc =>
        rw [(Pass8VanHoeijPipeline.diagonalNext index (by omega)).property.1]
        exact diagonalRun_eq scale stop (index + 1)
          (matrix.set index (matrix[index].set index scale)) limit
      next => rfl
    next => rfl
  next => rfl
termination_by stop - index
decreasing_by omega

private theorem zeroRow_replicate (size index : Nat) (h : index ≤ size) :
    zeroMatrixRowLoop size index (Array.replicate index 0) = Array.replicate size 0 := by
  rw [zeroMatrixRowLoop]
  split
  next hi =>
    rw [← Array.replicate_succ]
    exact zeroRow_replicate size (index + 1) (by omega)
  next hi =>
    have he : index = size := by omega
    rw [he]
termination_by size - index
decreasing_by omega

private theorem zeroRows_replicate (size columns index : Nat) (h : index ≤ size) :
    zeroMatrixLoop size columns index (Array.replicate index (zeroMatrixRow columns)) =
      Array.replicate size (zeroMatrixRow columns) := by
  rw [zeroMatrixLoop]
  split
  next hi =>
    rw [← Array.replicate_succ]
    exact zeroRows_replicate size columns (index + 1) (by omega)
  next hi =>
    have he : index = size := by omega
    rw [he]
termination_by size - index
decreasing_by omega

theorem diagonalNext_exact (i : Nat) (hi : i + 1 < 2 ^ 31) :
    (Int32.ofNat (Pass8VanHoeijPipeline.diagonalNext i hi).val).toInt =
      (Int32.ofNat i).toInt + 1 := by
  rw [(Pass8VanHoeijPipeline.diagonalNext i hi).property.1, Int32.toInt_ofNat_of_lt hi,
      Int32.toInt_ofNat_of_lt (by omega)]
  omega

theorem sourceMatrix_eq (count : Int32) (scale : ZZ) :
    sourceMatrix count scale = makeInitialMatrix count.toInt.toNat scale := by
  let size := count.toInt.toNat
  unfold sourceMatrix makeInitialMatrix zeroMatrix
  dsimp only
  rw [diagonalRun_eq]
  have hrow : zeroMatrixRow size = Array.replicate size 0 :=
    zeroRow_replicate size 0 (Nat.zero_le _)
  have hrows : zeroMatrixLoop size size 0 #[] = Array.replicate size (zeroMatrixRow size) :=
    zeroRows_replicate size size 0 (Nat.zero_le _)
  rw [hrows, hrow]

theorem targetStepRun_exact (target width : Int32)
    (ht : 0 < target) (hb : target.toInt ≤ width.toInt) :
    ∃ v, Pass8VanHoeijPipeline.targetStepRun target width = .ok v ∧
      v.toInt = min width.toInt (2 * target.toInt) :=
  StrictVanHoeij.nextCldTargetRun_exact target width ht hb

theorem precisionStep_eq (precision full : Int32) :
    precisionStep precision full = nextPrecision precision full := by
  simp only [precisionStep, nextPrecision, Bool.or_eq_true, beq_iff_eq, decide_eq_true_eq]
  rfl

/-- The entire Int32 domain, independently of retry termination and workspaces. -/
theorem precisionStep_spec (precision full : Int32) :
    if precision.toInt = 2147483647 ∨ precision.toInt < -1073741824 then
      precisionStep precision full = .error .arithmeticOverflow
    else
      ∃ next, precisionStep precision full = .ok next ∧
        next.toInt = (if 1073741823 < precision.toInt then 2147483647
          else max full.toInt (max 1 (2 * precision.toInt))) := by
  simp only [precisionStep_eq]
  split
  next bad =>
    apply (StrictRecombine.nextPrecision_fault_iff precision full).mpr
    rcases bad with h | h
    · exact .inl (Int32.toInt_inj.mp h)
    · exact .inr (Int32.lt_iff_toInt_lt.mpr h)
  next good =>
    apply StrictRecombine.nextPrecision_succeeds
    · rw [Int32.le_iff_toInt_le]
      exact le_of_not_gt (not_or.mp good).2
    · intro h
      exact good (.inl (congrArg Int32.toInt h))

open Pass8VanHoeijPipeline (sourceClamp sourceFullLoop sourceFull sourceStarting)
open StrictVanHoeijHeuristic

theorem sourceFullLoop_eq (p : UInt64) (hp : 2 ≤ p.toNat) (target pa : ZZ)
    (hpa : 0 < pa) (exponent : Int32) :
    sourceFullLoop p hp target pa hpa exponent = fullPrecisionLoop p hp target pa hpa exponent := by
  rw [sourceFullLoop, fullPrecisionLoop]
  split
  next h =>
    split
    · rfl
    · exact sourceFullLoop_eq p hp target (pa * ↑p.toNat) (Int.mul_pos hpa (by omega))
        (exponent + 1)
  next => rfl
termination_by (target + 1 - pa).toNat
decreasing_by
  have hpInt : (2 : Int) ≤ p.toNat := by exact_mod_cast hp
  have hd := Int.mul_le_mul_of_nonneg_left (c := pa) hpInt (Int.le_of_lt hpa)
  change pa * 2 ≤ pa * (p.toNat : Int) at hd
  change (0 : Int) < pa at hpa
  simp only [ZZ] at *
  rw [Int.toNat_lt_toNat (by omega : (0 : Int) < target + 1 - pa)]
  omega

theorem sourceFull_eq (p : UInt64) (target : ZZ) :
    sourceFull p target = fullPrecision p target := by
  simp only [sourceFull, fullPrecision, sourceFullLoop_eq]

theorem sourceClamp_eq (value : Float) : sourceClamp value = clampPrecision value := rfl

theorem sourceStarting_eq (f : SparsePolyZZ) (r : Int32) (p : UInt64) :
    sourceStarting f r p = startingPrecision f r p := by
  simp only [sourceStarting, startingPrecision, sourceClamp_eq, sourceFull_eq]
  split
  next =>
    rw [HenselPass8Helpers.bound_eq]
    cases hb : Pass8HenselPipeline.__mignotte_bound_upoly_ir f with
    | error => rfl
    | ok bound =>
      cases hh : f[0]? with
      | none => simp [bind, Except.bind]
      | some leading =>
        have htwo : (2 : Int32).toInt = (2 : Int) := by decide
        simp only [bind, Except.bind, htwo]
        cases fullPrecision p (2 * (if leading.2 < 0 then -leading.2 else leading.2) *
            bound) <;> rfl
  next => rfl

/-- A successful prefix supplies the head and a nonnegative precision even
when the full target requires no multiplications. -/
theorem starting_ready (f : SparsePolyZZ) (r : Int32) (p : UInt64) (result : Int32 × Int32)
    (hs : sourceStarting f r p = .ok result) :
    (∃ leading, f[0]? = some leading) ∧ 0 ≤ result.1 := by
  rw [sourceStarting_eq, startingPrecision] at hs
  split at hs
  next hp =>
    dsimp only at hs
    split at hs
    · contradiction
    next bound hb =>
      split at hs
      · contradiction
      next leading hh =>
        refine ⟨⟨leading, hh⟩, ?_⟩
        split at hs
        · contradiction
        next full hfull =>
          rw [← Except.ok.inj hs]
          rw [fullPrecision, dif_pos hp] at hfull
          have hf : (0 : Int32) ≤ full := Int32.le_iff_toInt_le.mpr
            (StrictRecombine.fullPrecisionLoop_output_ge p hp _ _ _ 0 full hfull)
          have hmin : ∀ v : Float, 0 ≤ min full (clampPrecision v) := by
            intro v
            apply Int32.le_iff_toInt_le.mpr
            rw [StrictRecombine.int32_min_toInt]
            exact le_min (Int32.le_iff_toInt_le.mp hf)
              (le_of_lt (Int32.lt_iff_toInt_lt.mp (StrictRecombine.clampPrecision_positive v)))
          exact hmin _
  next => contradiction

theorem lift_eq (ex : RetryExecution) (f : SparsePolyZZ) (factors : Array SparsePolyZp)
    (p : UInt64) (prec : Int32) (hp : 2 ≤ p.toNat)
    (hf : ∃ leading, f[0]? = some leading) (hn : 0 ≤ prec) :
    Pass8HenselPipeline.liftBody ex.step ex.tree f factors p prec hp =
      StrictHensel.__hensel_lift_upoly_raw_ir ex.step ex.tree f factors p prec hp :=
  (HenselPass8Pipeline.strictLift_eq_source _ _ _ _ _ _ _ hf
    (by
      rcases eq_or_lt_of_le (Int32.le_iff_toInt_le.mp hn) with he | ht
      · exact .inl (Int32.toInt_inj.mp he.symm)
      · exact .inr (Int32.lt_iff_toInt_lt.mpr ht))).symm

instance evidence : Pass8VanHoeijPipeline.Evidence where
  matrix := sourceMatrix_eq
  count := by
    intro n hn
    rw [Int32.toInt_ofNat_of_lt hn]
    exact Int.toNat_natCast _
  start := starting_ready
  liftCount := by
    intro ex f factors p prec hp output hf hn hl
    rw [lift_eq ex f factors p prec hp hf hn] at hl
    exact ex.liftedCountFits f factors p prec hp output hl
  advance := by
    intro prec full next hn hstep
    rw [precisionStep_eq] at hstep
    have hg := nextPrecision_increases prec full next hn hstep
    have hu := Int32.toInt_lt next
    exact ⟨Int32.le_iff_toInt_le.mpr ((Int32.le_iff_toInt_le.mp hn).trans hg.le), by omega⟩

end Refinement.VanHoeijPass8Pipeline
