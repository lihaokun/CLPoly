-- Auto-generated from the scoped Pass 8 Hensel CFG.
import CLPoly.Generated.StrictHensel

set_option autoImplicit false
set_option linter.unusedVariables false

namespace Generated.Pass8HenselPipeline

open StrictHensel

/-- The source chooses the prime from the nonempty left input. -/
def eeaInitial (F G : SparsePolyZp) : RawExec HenselEEAState := do
  let some leading := F[0]? | .error .assertionFailure
  if G.isEmpty then throw .assertionFailure
  let p_1 := leading.2.prime
  let one_1 : Zp := (Zp.ofInt ((1 : Int32)).toInt p_1)
  let r0_1 : SparsePolyZp := F
  let r1_1 : SparsePolyZp := G
  let s0_1 : SparsePolyZp := ((#[(Prod.mk (UMonomial.mk (0 : Int64)) one_1)] : SparsePolyZp))
  let s1_1 : SparsePolyZp := (SparsePolyZp.empty)
  let t0_1 : SparsePolyZp := (SparsePolyZp.empty)
  let t1_1 : SparsePolyZp := ((#[(Prod.mk (UMonomial.mk (0 : Int64)) one_1)] : SparsePolyZp))
  return { r0 := r0_1, r1 := r1_1, s0 := s0_1, s1 := s1_1, t0 := t0_1, t1 := t1_1 }

/-- The terminal continuation, retaining all three source scale calls. -/
def eeaFinish (ops : HenselEEARawOps) (r0_2 s0_2 t0_2 : SparsePolyZp) :
    RawExec (SparsePolyZp × SparsePolyZp × SparsePolyZp) := do
  let some leading := r0_2[0]? | .error .assertionFailure
  let inverse ← ops.inverse leading.2
  let gcd ← ops.scaleNormalize inverse r0_2
  let s ← ops.scaleNormalize inverse s0_2
  let t ← ops.scaleNormalize inverse t0_2
  return (gcd, s, t)

/-- The Pass 8 loop with its back edge and terminal continuation exposed.
The raw bindings are explicit; the generic EEA dispatcher is not called. -/
def eeaBody {α : Type} (ops : HenselEEARawOps)
    (again : HenselEEAState → RawExec α)
    (done : SparsePolyZp → SparsePolyZp → SparsePolyZp → RawExec α)
    (state : HenselEEAState) : RawExec α :=
  let r0_2 := state.r0
  let r1_2 := state.r1
  let s0_2 := state.s0
  let s1_2 := state.s1
  let t0_2 := state.t0
  let t1_2 := state.t1
  if (! (Array.isEmpty r1_2)) then
    do
      let qr ← ops.divmod r0_2 r1_2
      let q_3 : SparsePolyZp := qr.fst
      let r2_3 : SparsePolyZp := qr.snd
      let tmp_2 : SparsePolyZp := (q_3 * s1_2)
      let s2_1 : SparsePolyZp := (s0_2 - tmp_2)
      let s2_2 : SparsePolyZp := (SparsePolyZp.normalization s2_1)
      let tmp_3 : SparsePolyZp := (q_3 * t1_2)
      let t2_1 : SparsePolyZp := (t0_2 - tmp_3)
      let t2_2 : SparsePolyZp := (SparsePolyZp.normalization t2_1)
      let r0_3 : SparsePolyZp := (id r1_2)
      let r1_3 : SparsePolyZp := (id r2_3)
      let s0_3 : SparsePolyZp := (id s1_2)
      let s1_3 : SparsePolyZp := (id s2_2)
      let t0_3 : SparsePolyZp := (id t1_2)
      let t1_3 : SparsePolyZp := (id t2_2)
      again { r0 := r0_3, r1 := r1_3, s0 := s0_3, s1 := s1_3, t0 := t0_3, t1 := t1_3 }
  else
    done r0_2 s0_2 t0_2

abbrev treeMidpoint := StrictHensel.treeMidpointRun

def factorCountFits (factor_count : Nat) : Bool :=
  (factor_count <= (((2147483647 : Int32)).toNatClampNeg))

def leftProductWordBody
    (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp)
    (again : Int32 → SparsePolyZp → RawExec SparsePolyZp)
    (stop index : Int32) (product : SparsePolyZp) : RawExec SparsePolyZp :=
  if hlt : index < stop then
    let offset := index.toInt64.toUInt64.toNat
    match factors[offset]? with
    | none => .error (.outOfBounds 1 offset)
    | some factor => do
        let next ← ops.mul product factor
        again (CheckedInt.increment32 index (CheckedInt.notMax_of_lt index stop hlt)).val next
  else .ok product

def leftProductLoop (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (stop index : Nat)
    (product : SparsePolyZp) : RawExec SparsePolyZp :=
  if index < stop then
    match factors[index]? with
    | none => .error (.outOfBounds 1 index)
    | some factor => do
        let next ← ops.mul product factor
        leftProductLoop ops factors stop (index + 1) next
  else .ok product
termination_by stop - index
decreasing_by omega

def rightProductWordBody
    (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp)
    (again : Int32 → SparsePolyZp → RawExec SparsePolyZp)
    (stop index : Int32) (product : SparsePolyZp) : RawExec SparsePolyZp :=
  if hlt : index < stop then
    let offset := index.toInt64.toUInt64.toNat
    match factors[offset]? with
    | none => .error (.outOfBounds 1 offset)
    | some factor => do
        let next ← ops.mul product factor
        again (CheckedInt.increment32 index (CheckedInt.notMax_of_lt index stop hlt)).val next
  else .ok product

def rightProductLoop (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (stop index : Nat)
    (product : SparsePolyZp) : RawExec SparsePolyZp :=
  if index < stop then
    match factors[index]? with
    | none => .error (.outOfBounds 1 index)
    | some factor => do
        let next ← ops.mul product factor
        rightProductLoop ops factors stop (index + 1) next
  else .ok product
termination_by stop - index
decreasing_by omega

def productRange
    (loop : HenselTreeBuildRawOps → Array SparsePolyZp → Nat → Nat →
      SparsePolyZp → RawExec SparsePolyZp)
    (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp) (start stop : Nat) :
    RawExec SparsePolyZp :=
  if start < stop then
    match factors[start]? with
    | none => .error (.outOfBounds 1 start)
    | some first => loop ops factors stop (start + 1) first
  else .error .assertionFailure

/-- Open the child calls after lowering the tree's machine indices to Nat. -/
def treeBody (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp)
    (again : Array HenselNode → Nat → Nat → Nat → RawExec (Array HenselNode))
    (nodes : Array HenselNode) (start stop parent : Nat) : RawExec (Array HenselNode) :=
      if hlength : 2 ≤ stop - start then
        if hfit : stop < 2 ^ 31 then do
          let mid := (treeMiddle start stop hlength hfit).val
          let g ← productRange leftProductLoop ops factors start mid
          let h ← productRange rightProductLoop ops factors mid stop
          let eea ← ops.eea g h
          let nodes ← henselTreeStoreNodeRawIR nodes parent g h eea.2.1
            eea.2.2 start stop
          let nodes ←
            if hleft : 2 ≤ mid - start then do
              let child := nodes.size
              let childIndex ← treeChildIndex child
              let nodes := nodes.push henselTreeZeroNode
              let nodes ← henselTreeSetNodeRawIR nodes parent fun node =>
                { node with left := childIndex }
              again nodes start mid
                child
            else
              henselTreeSetNodeRawIR nodes parent fun node =>
                { node with left := CheckedInt.constant (CheckedInt.neg32 1) (by decide) }
          if hright : 2 ≤ stop - mid then do
            let child := nodes.size
            let childIndex ← treeChildIndex child
            let nodes := nodes.push henselTreeZeroNode
            let nodes ← henselTreeSetNodeRawIR nodes parent fun node =>
              { node with right := childIndex }
            again nodes mid stop child
          else
            henselTreeSetNodeRawIR nodes parent fun node =>
              { node with right := CheckedInt.constant (CheckedInt.neg32 1) (by decide) }
        else .error .arithmeticOverflow
      else .error .assertionFailure

/-- Terminate the source tree block by the width of the active interval. -/
def treeRun (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp)
    (nodes : Array HenselNode) (start stop parent : Nat) : RawExec (Array HenselNode) :=
      if hlength : 2 ≤ stop - start then
        if hfit : stop < 2 ^ 31 then do
          let mid := (treeMiddle start stop hlength hfit).val
          let g ← productRange leftProductLoop ops factors start mid
          let h ← productRange rightProductLoop ops factors mid stop
          let eea ← ops.eea g h
          let nodes ← henselTreeStoreNodeRawIR nodes parent g h eea.2.1
            eea.2.2 start stop
          let nodes ←
            if hleft : 2 ≤ mid - start then do
              let child := nodes.size
              let childIndex ← treeChildIndex child
              let nodes := nodes.push henselTreeZeroNode
              let nodes ← henselTreeSetNodeRawIR nodes parent fun node =>
                { node with left := childIndex }
              treeRun ops factors nodes start mid
                child
            else
              henselTreeSetNodeRawIR nodes parent fun node =>
                { node with left := CheckedInt.constant (CheckedInt.neg32 1) (by decide) }
          if hright : 2 ≤ stop - mid then do
            let child := nodes.size
            let childIndex ← treeChildIndex child
            let nodes := nodes.push henselTreeZeroNode
            let nodes ← henselTreeSetNodeRawIR nodes parent fun node =>
              { node with right := childIndex }
            treeRun ops factors nodes mid stop child
          else
            henselTreeSetNodeRawIR nodes parent fun node =>
              { node with right := CheckedInt.constant (CheckedInt.neg32 1) (by decide) }
        else .error .arithmeticOverflow
      else .error .assertionFailure
termination_by stop - start
decreasing_by
  all_goals
    have := (treeMiddle start stop hlength hfit).property.inside
    omega

/-- The source root allocation and explicit overflow exit. -/
def treeRoot (factors : Array SparsePolyZp)
    (again : Array HenselNode → Nat → Nat → Nat → RawExec (Array HenselNode)) :
    RawExec (Array HenselNode) :=
  if 2 ≤ factors.size then
    if factorCountFits factors.size then
      again #[henselTreeZeroNode] 0
        factors.size 0
    else .error .arithmeticOverflow
  else .error .assertionFailure

/-- The quadratic precision loop with its lift request and back edge open. -/
def precisionBody {α : Type}
    (lift : Array HenselNode → SparsePolyZZ → ZZ → RawExec (Array HenselNode))
    (again : ZZ → Array HenselNode → RawExec α)
    (done : ZZ → Array HenselNode → RawExec α)
    (m : ZZ) (nodes : Array HenselNode) (f : SparsePolyZZ) (target : ZZ) :
    RawExec α :=
  if m ≤ target then do
    let nodes ← lift nodes f m
    again (m * m) nodes
  else
    done m nodes

def _loop___binomial_0_ir (i_2 : Int64) (result_2 : ZZ) (k_2 : Int64) (n : Int64)
    (hi : 0 ≤ i_2.toInt) (hk : k_2.toInt ≤ n.toInt) : (Int64 × ZZ) :=
  if hmore : (i_2 < k_2) then
    have hle : i_2.toInt ≤ n.toInt := Int.le_trans (Int.le_of_lt (Int64.lt_iff_toInt_lt.mp hmore)) hk
    let result_3 : ZZ := (result_2 * (CheckedInt.difference64 n i_2 hi hle).val.toInt)
    let result_4 : ZZ := CheckedInt.positiveDiv result_3 (CheckedInt.increment64 i_2 k_2 hi hmore).val.toInt
      (CheckedInt.increment64 i_2 k_2 hi hmore).property.2
    let i_3 : Int64 := (CheckedInt.increment64 i_2 k_2 hi hmore).val
    _loop___binomial_0_ir i_3 result_4 k_2 n
      (Int.le_of_lt (CheckedInt.increment64 i_2 k_2 hi hmore).property.2) hk
  else
    ((0 : Int64), result_2)
termination_by (k_2.toInt - i_2.toInt).toNat
decreasing_by
  have hlt := Int64.lt_iff_toInt_lt.mp hmore
  have hnext := (CheckedInt.increment64 i_2 k_2 hi hmore).property.1
  omega

def __binomial_ir (n : Int64) (k : Int64) : ZZ :=
  let bb_11 := fun (k_2 : Int64) (hk : k_2.toInt ≤ n.toInt) =>
    let result_1 : ZZ := ((1 : Int32)).toInt
    let i_1 : Int64 := (0 : Int64)
    let __loop_ret___binomial_0_1 : (Int64 × ZZ) := (_loop___binomial_0_ir i_1 result_1 k_2 n (by decide) hk)
    let result_2 : ZZ := __loop_ret___binomial_0_1.snd
    result_2
  if hbad : k < 0 ∨ k > n then
    ((0 : Int32)).toInt
  else
    if ((k == (0 : Int64)) || (k == n)) then
      ((1 : Int32)).toInt
    else
      have h := CheckedInt.binomialBounds n k hbad
      if k > (CheckedInt.difference64 n k h.1 h.2).val then
        let k_1 : Int64 := (CheckedInt.difference64 n k h.1 h.2).val
        bb_11 k_1 (by
          have hd := (CheckedInt.difference64 n k h.1 h.2).property
          dsimp only [k_1]
          omega)
      else
        bb_11 k h.2

def _loop___upoly_norm_l2_sq_upoly_0_ir (__rangefor_idx_0_2 : Nat) (s_2 : ZZ) (__rangefor_cont_0_1 : SparsePolyZZ) : (Int64 × ZZ) :=
  if live : (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_1)) then
    let term_1 : (UMonomial × ZZ) /- ref residual -/ := (__rangefor_cont_0_1[__rangefor_idx_0_2]'live)
    let s_3 : ZZ := (s_2 + (term_1.snd * term_1.snd))
    let __rangefor_idx_0_3 : Nat := (__rangefor_idx_0_2 + (1 : Nat))
    _loop___upoly_norm_l2_sq_upoly_0_ir __rangefor_idx_0_3 s_3 __rangefor_cont_0_1
  else
    ((0 : Int64), s_2)
termination_by Array.size __rangefor_cont_0_1 - __rangefor_idx_0_2

def __upoly_norm_l2_sq_upoly_ir (f : SparsePolyZZ) : ZZ :=
  let s_1 : ZZ := ((0 : Int32)).toInt
  let __rangefor_cont_0_1 : SparsePolyZZ := f
  let __rangefor_idx_0_1 : Nat := (0 : Nat)
  let __loop_ret___upoly_norm_l2_sq_upoly_0_1 : (Int64 × ZZ) := (_loop___upoly_norm_l2_sq_upoly_0_ir __rangefor_idx_0_1 s_1 __rangefor_cont_0_1)
  let s_2 : ZZ := __loop_ret___upoly_norm_l2_sq_upoly_0_1.snd
  s_2

theorem sourceNewton_positive (n : Int) (hn : 0 < n) (x : Nat) (hx : 0 < x) :
    0 < (((x : Int) + n / x) / 2).toNat := by
  by_cases h : x = 1
  · subst x
    change 0 < (((1 : Int) + n / (1 : Int)) / 2).toNat
    rw [Int.ediv_one]
    omega
  · have := Int.ediv_nonneg (Int.le_of_lt hn) (Int.natCast_nonneg x)
    omega

def sourceNewton (n : ZZ) (hn : 0 < n) (x : Nat) (hx : 0 < x) : ZZ :=
  let x_3 : ZZ := x
  let x1_1 : ZZ := ((x_3 + (n / x_3)) / (⟨2, by decide⟩ : {d : Int // d ≠ 0}).val)
  if hstop : x1_1 >= x_3 then
    x_3
  else
    sourceNewton n hn x1_1.toNat (sourceNewton_positive n hn x hx)
termination_by x
decreasing_by
  have hlt : x1_1 < (x : Int) := Int.lt_of_not_ge hstop
  have pos : 0 < x1_1.toNat := sourceNewton_positive n hn x hx
  exact (Int.toNat_lt (by omega : (0 : Int) ≤ x1_1)).mpr hlt

def __isqrt_ceil_ir (n : ZZ) : ZZ :=
  let bb_14 := fun x_5 =>
    x_5
  if hzero : n ≤ 0 then
    ((0 : Int32)).toInt
  else
    let bits_1 : Nat := (ZZ.sizeinbase_nat n 2)
    let x_1 : ZZ := ((1 : Int32)).toInt
    let x_2 : ZZ := (x_1 <<< ((bits_1 + (1 : Nat)) / (⟨2, by decide⟩ : {d : Nat // d ≠ 0}).val))
    have hx : 0 < x_2.toNat := by
      simp only [x_2, x_1, Int.shiftLeft_eq', Int32.toInt_one, one_mul, Int.toNat_natCast]
      exact Nat.pow_pos (by decide)
    let x_3 := sourceNewton n (Int.lt_of_not_ge hzero) x_2.toNat hx
    if ((x_3 * x_3) < n) then
      let x_4 : ZZ := (x_3 + ((1 : Int32)).toInt)
      bb_14 x_4
    else
      bb_14 x_3

def __mignotte_bound_upoly_ir (f : SparsePolyZZ) : RawExec ZZ :=
  match f[0]? with
  | none => .error .assertionFailure
  | some leading =>
    if leading.1.deg < 2 ^ 63 then
      let n_1 : Int64 := (get_deg f)
      let binom_1 : ZZ := (__binomial_ir n_1 (CheckedInt.half64 n_1).val)
      let norm_sq_1 : ZZ := (__upoly_norm_l2_sq_upoly_ir f)
      let norm_1 : ZZ := (__isqrt_ceil_ir norm_sq_1)
      .ok (binom_1 * norm_1)
    else .error .arithmeticOverflow

/-- The source exponent loop starts at zero, even for negative exponents. -/
def liftTarget (f : SparsePolyZZ) (p : UInt64) (aTarget : Int32) : RawExec ZZ :=
  if aTarget = 0 then do
    match f[0]? with
    | none => .error .assertionFailure
    | some leading => do
      let bound ← __mignotte_bound_upoly_ir f
      .ok (2 * Int.natAbs leading.2 * bound)
  else
    .ok ((_loop___hensel_lift_upoly_0_ir 0 1 aTarget p).2 - 1)

/-- The complete lifting continuation, with its three verified call boundaries. -/
def liftBody (stepOps : HenselStepRawOps) (treeOps : HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64)
    (aTarget : Int32) (hp : 2 ≤ p.toNat) : RawExec (Array SparsePolyZZ × ZZ) := do
  if 2 ≤ factors.size then pure () else .error .assertionFailure
  if f.isEmpty then throw .assertionFailure
  if factorCountFits factors.size then pure ()
  else .error .arithmeticOverflow
  let tree := henselTreeBuildTopologyRawIR 0 factors.size 0
  let targetZZ ← liftTarget f p aTarget
  if htarget : 0 ≤ targetZZ then
    let adjusted ← __hensel_adjust_first_factor_raw_ir f factors p
    let nodes ← treeRoot adjusted (treeRun treeOps adjusted)
    let lifted ← __hensel_lift_loop_raw_ir stepOps tree f
      targetZZ.toNat p.toNat hp nodes
    let extracted ← extractFactorsAt tree lifted.1 0 #[]
    let normalized ← __hensel_normalize_result_raw_ir extracted lifted.2
    .ok (normalized, lifted.2)
  else .error .assertionFailure

end Generated.Pass8HenselPipeline
