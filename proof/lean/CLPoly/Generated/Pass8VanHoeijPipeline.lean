-- Generated from fresh Pass 8 van Hoeij CFGs.
import CLPoly.Generated.StrictVanHoeijFactorZZ

set_option autoImplicit false

namespace Generated.Pass8VanHoeijPipeline
open StrictRecombine StrictVanHoeij StrictVanHoeijParameters StrictVanHoeijController
open StrictVanHoeijEntry StrictVanHoeijRetry StrictVanHoeijHeuristic StrictHensel

def targetStep (target width : Int32) : Int32 :=
  (if (target > (width / (2 : Int32))) then width else ((2 : Int32) * target))

def precisionStep (precision full_precision : Int32) : RawExec Int32 :=
  if (precision == (2147483647 : Int32)) then .error .arithmeticOverflow
  else if (precision > ((2147483647 : Int32) / (2 : Int32))) then
    .ok (2147483647 : Int32)
  else
    .ok (max full_precision (max (1 : Int32) ((2 : Int32) * precision)))

/-- The first emitted loop writes only the diagonal of the zero matrix.
Indices are lowered to Nat and invalid accesses become raw bounds faults. -/
def diagonalRun (scale : ZZ) (stop index : Nat) (matrix : StrictRecombine.LLLMatrix) :
    RawExec StrictRecombine.LLLMatrix :=
  if index < stop then
    if hr : index < matrix.size then
      if hc : index < matrix[index].size then
        diagonalRun scale stop (index + 1)
          (matrix.set! index (matrix[index].set! index scale))
      else .error (.outOfBounds index matrix[index].size)
    else .error (.outOfBounds index matrix.size)
  else .ok matrix
termination_by stop - index
decreasing_by omega

private theorem diagonalRun_eq (scale : ZZ) (stop index : Nat) (matrix : StrictRecombine.LLLMatrix) :
    diagonalRun scale stop index matrix = setInitialDiagonalLoop scale stop index matrix := by
  rw [diagonalRun, setInitialDiagonalLoop]
  split
  next h =>
    split
    next hr =>
      split
      next hc =>
        simp only [Array.set!_eq_setIfInBounds, Array.setIfInBounds, hr, hc, ↓reduceDIte]
        exact diagonalRun_eq scale stop (index + 1)
          (matrix.set index (matrix[index].set index scale))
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

def sourceMatrix (size : Nat) (scale : ZZ) : RawExec StrictRecombine.LLLMatrix :=
  diagonalRun scale size 0 (Array.replicate size (Array.replicate size 0))

theorem sourceMatrix_eq (size : Nat) (scale : ZZ) :
    sourceMatrix size scale = makeInitialMatrix size scale := by
  unfold sourceMatrix makeInitialMatrix zeroMatrix
  rw [diagonalRun_eq]
  have hrow : zeroMatrixRow size = Array.replicate size 0 :=
    zeroRow_replicate size 0 (Nat.zero_le _)
  have hrows : zeroMatrixLoop size size 0 #[] = Array.replicate size (zeroMatrixRow size) :=
    zeroRows_replicate size size 0 (Nat.zero_le _)
  rw [hrows, hrow]

/-- Lower the round's ref outputs to result projections, retaining the
source bound, norms, statistics, and validation dataflow. -/
def roundBody (execution : ControllerExecution)
    (f : SparsePolyZZ) (lifted cld_2 : Array SparsePolyZZ)
    (m modulus_1 scale_1 residual_bound_1 : ZZ) (r_1 target_2 : Int32)
    (countSize : r_1.toInt.toNat = cld_2.size)
    (scaleNonzero : scale_1 ≠ 0) (modulusNonzero : modulus_1 ≠ 0)
    (answer_3 : VanHoeijResult) : RawExec (Bool × VanHoeijResult) := do
  match hi : sourceMatrix r_1.toInt.toNat scale_1 with
  | .error fault => .error fault
  | .ok matrix_2 =>
    match hb : buildCldMatrix matrix_2 cld_2 0 target_2.toInt.toNat modulus_1 with
    | .error fault => .error fault
    | .ok built => do
      let matrix_4 := built.1
      let added_1 := Int32.ofNat built.2
      let bound_1 : ZZ := ((((r_1).toInt * scale_1) * scale_1) + (((added_1).toInt * residual_bound_1) * residual_bound_1))
      let ready := execution.buildValid cld_2 target_2.toInt.toNat scale_1 modulus_1
        matrix_2 built scaleNonzero modulusNonzero (countSize ▸ (sourceMatrix_eq _ _ ▸ hi)) hb
      let reduced ← lllReduceWithNorms execution.lll matrix_4 ready bound_1
      let transform_2 := reduced.2.1
      let norms_2 := reduced.2.2.2
      let retained_1 := shortSpanFromNorms norms_2 bound_1
      let answer_4 := { answer_3 with cldColumns := added_1 }
      let answer_5 := { answer_4 with retainedRows := Int32.ofNat retained_1.size }
      let groups_1 ← extractCandidates retained_1 transform_2 r_1.toInt.toNat
      validatePartition f lifted m groups_1 answer_5

def columns (execution : ControllerExecution)
    (f : SparsePolyZZ) (lifted cld : Array SparsePolyZZ)
    (m modulus scale residual : ZZ) (count width : Int32) (target_2 : Int32)
    (countSize : count.toInt.toNat = cld.size)
    (scaleNonzero : scale ≠ 0) (modulusNonzero : modulus ≠ 0)
    (targetBound : target_2.toInt ≤ width.toInt)
    (answer : VanHoeijResult) : RawExec VanHoeijResult :=
  if ht : (target_2 > (0 : Int32)) then
    match roundBody execution f lifted cld m modulus scale residual
        count target_2 countSize scaleNonzero modulusNonzero answer with
    | .error fault => .error fault
    | .ok result =>
      if result.1 then .ok result.2
      else if he : (target_2 = width) then .ok result.2
      else
        have hnext : targetStep target_2 width = nextCldTarget target_2 width := rfl
        columns execution f lifted cld m modulus scale residual count width
          (targetStep target_2 width) countSize scaleNonzero modulusNonzero
          (hnext ▸ execution.targetBound target_2 width ht he targetBound) result.2
  else .ok answer
termination_by (width.toInt - target_2.toInt).toNat
decreasing_by exact execution.targetDecreases target_2 width ht he targetBound

def recombine (execution : EntryExecution) (f : SparsePolyZZ)
    (lifted : Array SparsePolyZZ) (m : ZZ) (countFits : lifted.size < 2 ^ 31) :
    RawExec VanHoeijResult := do
  let r_1 := lifted.size.toUInt32.toInt32
  if 2 ≤ r_1 ∧ 1 < m then
    let scale_1 : ZZ := ((32 : Int32)).toInt
    let coefficient_bound_1 ← cldBound f
    let singletons_1 ← singletonGroups r_1
    let __refret_0_1 ← validatePartition f lifted m singletons_1 {}
    let answer_2 := __refret_0_1.snd
    if __refret_0_1.fst then .ok answer_2
    else
      match hp : selectParameters r_1 coefficient_bound_1 m with
      | none => .ok answer_2
      | some parameters_2 =>
        match hc : cldPolys execution.cld f lifted m with
        | .error fault => .error fault
        | .ok cld_1 =>
          match ht : truncateCld cld_1 parameters_2.divisor with
          | .error fault => .error fault
          | .ok cld_2 =>
            let width_1 := cldWidth cld_2
            let target_1 := (min (2 : Int32) width_1)
            have countSize : r_1.toInt.toNat = cld_2.size := by
              have hr : r_1.toInt.toNat = lifted.size := by
                change (Int32.ofNat lifted.size).toInt.toNat = lifted.size
                rw [Int32.toInt_ofNat_of_lt countFits]
                exact Int.toNat_natCast _
              exact hr.trans ((execution.cldSize f lifted m cld_1 hc).symm.trans
                (execution.truncateSize cld_1 parameters_2.divisor cld_2 ht).symm)
            columns execution.controller f lifted cld_2 m parameters_2.modulus scale_1
              parameters_2.residual r_1 width_1 target_1 countSize (by decide)
              (execution.parameterModulus r_1 coefficient_bound_1 m parameters_2 hp)
              (execution.initialBound width_1) answer_2
  else .error .assertionFailure

def retry (execution : RetryExecution) (f : SparsePolyZZ)
    (factors : Array SparsePolyZp) (p : UInt64) (hp : 2 ≤ p.toNat)
    (full_precision_1 precision_2 : Int32) : RawExec (Array SparsePolyZZ) :=
  match hl : __hensel_lift_upoly_raw_ir execution.step execution.tree f factors p precision_2 hp with
  | .error fault => .error fault
  | .ok current_1 =>
    let lifted_2 := current_1.fst
    let modulus_2 := current_1.snd
    match recombine execution.entry f lifted_2 modulus_2
        (execution.liftedCountFits f factors p precision_2 hp current_1 hl) with
    | .error fault => .error fault
    | .ok result_1 =>
      if result_1.complete then .ok result_1.factors
      else
        match hn : precisionStep precision_2 full_precision_1 with
        | .error fault => .error fault
        | .ok precision_3 => retry execution f factors p hp full_precision_1 precision_3
termination_by (2147483647 - precision_2.toInt).toNat
decreasing_by
  have hn' : StrictVanHoeijRetry.nextPrecision precision_2 full_precision_1 = .ok precision_3 := by
    simpa only [precisionStep, StrictVanHoeijRetry.nextPrecision, beq_iff_eq] using hn
  have hg := nextPrecision_increases precision_2 full_precision_1 precision_3
    (execution.precisionNonnegative f factors p precision_2 hp current_1 hl) hn'
  have hu := Int32.toInt_lt precision_3
  omega

def sourceClamp (value : Float) : Int32 :=
  if ((value.isNaN) || (value >= ((2147483647.0 : Float)))) then
    (2147483647 : Int32)
  else
    if (value <= (1.0 : Float)) then
      (1 : Int32)
    else
      (max (1 : Int32) (Float.toInt32 (value)))

def sourceFullLoop (p : UInt64) (hp : 2 ≤ p.toNat) (target pa_2 : ZZ)
    (hpa : 0 < pa_2) (exponent_2 : Int32) : RawExec Int32 :=
  if hcontinue : pa_2 ≤ target then
    if exponent_2 = (2147483647 : Int32) then .error .arithmeticOverflow
    else sourceFullLoop p hp target (pa_2 * ((p).toNat : Int))
      (Int.mul_pos hpa (by omega)) (exponent_2 + (1 : Int32))
  else .ok exponent_2
termination_by (target + 1 - pa_2).toNat
decreasing_by
  have hpInt : (2 : Int) ≤ p.toNat := by exact_mod_cast hp
  have hd := Int.mul_le_mul_of_nonneg_left (c := pa_2) hpInt (Int.le_of_lt hpa)
  change pa_2 * 2 ≤ pa_2 * (p.toNat : Int) at hd
  simp only [ZZ] at *
  rw [Int.toNat_lt_toNat (by omega : (0 : Int) < target + 1 - pa_2)]
  omega

def sourceFull (p : UInt64) (target : ZZ) : RawExec Int32 :=
  if hp : 2 ≤ p.toNat then sourceFullLoop p hp target 1 (by decide) 0
  else .error .assertionFailure

/-- Source heuristic prefix, with vector size viewed as Nat and explicit
mapping of the checked precision exception. -/
def sourceStarting (f : SparsePolyZZ) (r : Int32) (p : UInt64) : RawExec (Int32 × Int32) :=
  if 2 ≤ p.toNat then do
    let logp_1 : Float := (Float.log (Nat.toFloat (UInt64.toNat p)))
    let min_b_1 : Int32 := (((ZZ.sizeinbase ((p).toNat : Int) (2 : Int32))).toUInt32.toInt32)
    let a_h_d_1 : Float := (Float.ceil ((((((2.5 : Float) * (Int.toFloat r.toInt)) + (Int.toFloat min_b_1.toInt)) * (Float.log (2.0 : Float))) / logp_1) + ((Float.log (Nat.toFloat (f.size))) / ((2.0 : Float) * logp_1))))
    let a_h_1 : Int32 := (sourceClamp a_h_d_1)
    let B_mig_1 ← __mignotte_bound_upoly_raw_ir f
    match f[0]? with
    | none => .error .assertionFailure
    | some leading =>
      let lc_f_1 := leading.2
      let lc_f_3 := if lc_f_1 < 0 then -lc_f_1 else lc_f_1
      let target_1 : ZZ := ((((2 : Int32)).toInt * lc_f_3) * B_mig_1)
      let a_mig_1 ← sourceFull p target_1
      .ok (min a_mig_1 a_h_1, a_mig_1)
  else .error .assertionFailure


def lllFactorize (execution : RetryExecution) (f : SparsePolyZZ)
    (factors : Array SparsePolyZp) (p : UInt64) (hp : 2 ≤ p.toNat) :
    RawExec (Array SparsePolyZZ) := do
  let r_1 : Int32 := (((Array.size factors)).toUInt32.toInt32)
  let __decomp_1_1 ← sourceStarting f r_1 p
  retry execution f factors p hp __decomp_1_1.snd __decomp_1_1.fst

def factorSquarefree
    (selectPrime : SparsePolyZZ → Bool → RawExec PrimeSelectionResult)
    (retryProvider : (p : UInt64) → Nat.Prime p.toNat → RetryExecution)
    (useLargePrime : Bool) (f : SparsePolyZZ)
    (selectedPrime : ∀ selection,
      selectPrime f useLargePrime = .ok selection → Nat.Prime selection.prime.toNat) :
    RawExec (Array SparsePolyZZ) :=
  if f.isEmpty || get_deg f < 2 then .error .assertionFailure
  else
    match hs : selectPrime f useLargePrime with
    | .error fault => .error fault
    | .ok sel_1 =>
      if (sel_1.irreducible || ((Array.size sel_1.factors) <= (1 : Nat))) then
        .ok #[f]
      else
        lllFactorize (retryProvider sel_1.prime (selectedPrime sel_1 hs))
          f sel_1.factors sel_1.prime (selectedPrime sel_1 hs).two_le

end Generated.Pass8VanHoeijPipeline
