-- Auto-generated strict raw C++ control flow for `__hensel_step`.
import CLPoly.CheckedBinomial

set_option autoImplicit false
set_option maxHeartbeats 1600000

namespace Generated.StrictHensel

theorem explicitTargetIndexStep (index limit : Int32) (hlt : index < limit) :
    (index + 1).toInt = index.toInt + 1 := by
  exact CheckedInt.increment32_exact index (CheckedInt.notMax_of_lt index limit hlt)

def _loop___hensel_lift_upoly_0_ir (i_2 : Int32) (target_4 : ZZ) (a_target : Int32) (p : UInt64) : (Int64 × ZZ) :=
  if hmore : (i_2 < a_target) then
    let target_5 : ZZ := (target_4 * ((p).toNat : Int))
    let i_3 : Int32 := (CheckedInt.increment32 i_2 (CheckedInt.notMax_of_lt i_2 a_target hmore)).val
    _loop___hensel_lift_upoly_0_ir i_3 target_5 a_target p
  else
    ((0 : Int64), target_4)
termination_by (a_target.toInt - i_2.toInt).toNat
decreasing_by
  simp only [i_3, CheckedInt.increment32_exact]
  have hlt := Int32.lt_iff_toInt_lt.mp hmore
  omega

def _loop___hensel_lift_upoly_1_ir (__rangefor_idx_0_2 : Nat) (__rangefor_cont_0_2 : SparsePolyZp) (lc_mod_p_1 : Zp) : (Int64 × SparsePolyZp) :=
  if (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_2)) then
    let term_1 : (UMonomial × Zp) /- ref residual -/ := (__rangefor_cont_0_2[(__rangefor_idx_0_2)]!)
    let term_2 : (UMonomial × Zp) := { term_1 with snd := (term_1.snd * lc_mod_p_1) }
    let __rangefor_cont_0_3 : SparsePolyZp := (Array.set! __rangefor_cont_0_2 __rangefor_idx_0_2 term_2)
    let __rangefor_idx_0_3 : Nat := (__rangefor_idx_0_2 + (1 : Nat))
    _loop___hensel_lift_upoly_1_ir __rangefor_idx_0_3 __rangefor_cont_0_3 lc_mod_p_1
  else
    ((0 : Int64), __rangefor_cont_0_2)
termination_by Array.size __rangefor_cont_0_2 - __rangefor_idx_0_2

def _loop___hensel_lift_upoly_3_ir (__rangefor_idx_1_2 : Nat) (__rangefor_cont_1_2 : SparsePolyZZ) (lc_inv_2 : ZZ) : (Int64 × SparsePolyZZ) :=
  if (__rangefor_idx_1_2 < (Array.size __rangefor_cont_1_2)) then
    let term_3 : (UMonomial × ZZ) /- ref residual -/ := (__rangefor_cont_1_2[(__rangefor_idx_1_2)]!)
    let term_4 : (UMonomial × ZZ) := { term_3 with snd := (term_3.snd * lc_inv_2) }
    let __rangefor_cont_1_3 : SparsePolyZZ := (Array.set! __rangefor_cont_1_2 __rangefor_idx_1_2 term_4)
    let __rangefor_idx_1_3 : Nat := (__rangefor_idx_1_2 + (1 : Nat))
    _loop___hensel_lift_upoly_3_ir __rangefor_idx_1_3 __rangefor_cont_1_3 lc_inv_2
  else
    ((0 : Int64), __rangefor_cont_1_2)
termination_by Array.size __rangefor_cont_1_2 - __rangefor_idx_1_2

def certifyRawExec {α : Type} (run : RawExec α) :
    RawExec { output : α // run = .ok output } :=
  match hrun : run with
  | .error fault => .error fault
  | .ok output => .ok ⟨output, by simpa using hrun⟩

/-- Exact lowering of the source coefficient loop implementing
`coefficient := fdiv_q(coefficient,m); coefficient := fdiv_r(coefficient,m)`
followed by the in-place zero compaction. -/
def divideCoeffs (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.map fun term => (term.fst, ZZ.fdiv_q term.snd term.snd m)

def divideThenReduceCoeffs (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.filterMap fun term =>
    let quotient := ZZ.fdiv_q term.snd term.snd m
    let coefficient := ZZ.fdiv_r quotient quotient m
    if coefficient != 0 then some (term.fst, coefficient) else none

/-- Exact total lowering shared by the four source range-for loops which
multiply every coefficient by `m`. -/
def scaleCoeffs (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.map fun term => (term.fst, term.snd * m)

/-- Exact total lowering of C++ `__upoly_mod_coeff`: floor remainder on every
coefficient followed by removal of zero terms. -/
def modCoeffOutput (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.filterMap fun term =>
    let coefficient := ZZ.fdiv_r term.snd term.snd m
    if coefficient != 0 then some (term.fst, coefficient) else none

def __upoly_mod_coeff_raw_ir (f : SparsePolyZZ) (m : ZZ) :
    RawExec SparsePolyZZ :=
  .ok (modCoeffOutput f m)

def pushNonzero (result : SparsePolyZZ) (degree : Nat)
    (coefficient : ZZ) : SparsePolyZZ :=
  if coefficient != 0 then result.push (UMonomial.mk degree, coefficient)
  else result

/-- Exact lowering of `pair_vec_add` for the canonical univariate vectors
used by `basic_polynomial::operator+`.  The two source iterator positions are
explicit and every recursive branch advances at least one iterator. -/
def pairVecAddLoop (a b : SparsePolyZZ) (aIndex bIndex : Nat)
    (result : SparsePolyZZ) : SparsePolyZZ :=
  if hmore : aIndex < a.size ∨ bIndex < b.size then
    if haDone : aIndex ≥ a.size then
      pairVecAddLoop a b aIndex (bIndex + 1) (result.push b[bIndex]!)
    else if hbDone : bIndex ≥ b.size then
      pairVecAddLoop a b (aIndex + 1) bIndex (result.push a[aIndex]!)
    else if hdegree : b[bIndex]!.1.deg > a[aIndex]!.1.deg then
      pairVecAddLoop a b aIndex (bIndex + 1) (result.push b[bIndex]!)
    else if hequal : b[bIndex]!.1.deg = a[aIndex]!.1.deg then
      pairVecAddLoop a b (aIndex + 1) (bIndex + 1)
        (pushNonzero result a[aIndex]!.1.deg
          (b[bIndex]!.2 + a[aIndex]!.2))
    else
      pairVecAddLoop a b (aIndex + 1) bIndex (result.push a[aIndex]!)
  else result
termination_by (a.size - aIndex) + (b.size - bIndex)
decreasing_by all_goals simp_wf; omega

def __upoly_add_raw_ir (a b : SparsePolyZZ) : RawExec SparsePolyZZ :=
  .ok (pairVecAddLoop a b 0 0 #[])

/-- Exact lowering of `pair_vec_sub`.  Terms consumed only from the right
source are negated, matching the C++ implementation. -/
def pairVecSubLoop (a b : SparsePolyZZ) (aIndex bIndex : Nat)
    (result : SparsePolyZZ) : SparsePolyZZ :=
  if hmore : aIndex < a.size ∨ bIndex < b.size then
    if haDone : aIndex ≥ a.size then
      pairVecSubLoop a b aIndex (bIndex + 1)
        (result.push (b[bIndex]!.1, -b[bIndex]!.2))
    else if hbDone : bIndex ≥ b.size then
      pairVecSubLoop a b (aIndex + 1) bIndex (result.push a[aIndex]!)
    else if hdegree : b[bIndex]!.1.deg > a[aIndex]!.1.deg then
      pairVecSubLoop a b aIndex (bIndex + 1)
        (result.push (b[bIndex]!.1, -b[bIndex]!.2))
    else if hequal : b[bIndex]!.1.deg = a[aIndex]!.1.deg then
      pairVecSubLoop a b (aIndex + 1) (bIndex + 1)
        (pushNonzero result a[aIndex]!.1.deg
          (a[aIndex]!.2 - b[bIndex]!.2))
    else
      pairVecSubLoop a b (aIndex + 1) bIndex (result.push a[aIndex]!)
  else result
termination_by (a.size - aIndex) + (b.size - bIndex)
decreasing_by all_goals simp_wf; omega

def __upoly_sub_raw_ir (a b : SparsePolyZZ) : RawExec SparsePolyZZ :=
  .ok (pairVecSubLoop a b 0 0 #[])

/-- One pending `addmul` contribution in the C++ multiplication heap. -/
structure MulProduct where
  degree : Nat
  coefficient : ZZ
deriving DecidableEq

def pairVecMulProducts (a b : SparsePolyZZ) : List MulProduct :=
  a.toList.flatMap fun ta =>
    b.toList.map fun tb =>
      ⟨ta.1.deg + tb.1.deg, ta.2 * tb.2⟩

def mulMaxDegree (products : List MulProduct) : Nat :=
  (products.map (fun product => product.degree)).max?.getD 0

def mulDegreeCoefficient (degree : Nat) : List MulProduct → ZZ
  | [] => 0
  | product :: products =>
      if product.degree = degree then
        product.coefficient + mulDegreeCoefficient degree products
      else mulDegreeCoefficient degree products

/-- Semantic lowering of the observable C++ multiplication heap loop.  A
step extracts the maximum monomial, performs every `addmul` attached to that
heap key, conditionally appends the coefficient, and leaves the other heap
frontier entries for the next extraction. -/
def pairVecMulHeapLoop (products : List MulProduct)
    (result : SparsePolyZZ) : SparsePolyZZ :=
  if hempty : products = [] then result
  else
    let degree := mulMaxDegree products
    let coefficient := mulDegreeCoefficient degree products
    let remaining := products.filter fun product => product.degree != degree
    pairVecMulHeapLoop remaining (pushNonzero result degree coefficient)
termination_by products.length
decreasing_by
  simp_wf
  have hsome :
      (products.map (fun product => product.degree)).max? =
        some (mulMaxDegree products) := by
    unfold mulMaxDegree
    cases hmax : (products.map (fun product => product.degree)).max? with
    | none =>
        have := List.max?_eq_none_iff.mp hmax
        simp at this
        contradiction
    | some maximum => simp [hmax]
  have hdegreeMem : mulMaxDegree products ∈
      products.map (fun product => product.degree) :=
    List.max?_mem hsome
  have hexists : ∃ product ∈ products,
      product.degree = mulMaxDegree products := by
    exact List.mem_map.mp hdegreeMem
  exact hexists

def __upoly_mul_raw_ir (a b : SparsePolyZZ) : RawExec SparsePolyZZ :=
  .ok (pairVecMulHeapLoop (pairVecMulProducts a b) #[])

/-- The inner ordered merge implementing
`r -= coefficient * x^degreeShift * g`.  Each branch advances at least one
source iterator, so termination is structural on the two remaining suffixes. -/
def divmodMergeLoop (r g : SparsePolyZZ) (coefficient m : ZZ)
    (degreeShift rIndex gIndex : Nat) (result : SparsePolyZZ) :
    SparsePolyZZ :=
  if hmore : rIndex < r.size ∨ gIndex < g.size then
    if hgDone : gIndex ≥ g.size then
      let c := ZZ.fdiv_r r[rIndex]!.2 r[rIndex]!.2 m
      divmodMergeLoop r g coefficient m degreeShift (rIndex + 1) gIndex
        (pushNonzero result r[rIndex]!.1.deg c)
    else if hrDone : rIndex ≥ r.size then
      let degree := g[gIndex]!.1.deg + degreeShift
      let cRaw := m - ((coefficient * g[gIndex]!.2 % m) % m)
      let c := ZZ.fdiv_r cRaw cRaw m
      divmodMergeLoop r g coefficient m degreeShift rIndex (gIndex + 1)
        (pushNonzero result degree c)
    else
      let rDegree := r[rIndex]!.1.deg
      let gDegree := g[gIndex]!.1.deg + degreeShift
      if rDegree > gDegree then
        let c := ZZ.fdiv_r r[rIndex]!.2 r[rIndex]!.2 m
        divmodMergeLoop r g coefficient m degreeShift (rIndex + 1) gIndex
          (pushNonzero result rDegree c)
      else if rDegree < gDegree then
        let cRaw := m - ((coefficient * g[gIndex]!.2 % m) % m)
        let c := ZZ.fdiv_r cRaw cRaw m
        divmodMergeLoop r g coefficient m degreeShift rIndex (gIndex + 1)
          (pushNonzero result gDegree c)
      else
        let cRaw := r[rIndex]!.2 - coefficient * g[gIndex]!.2
        let c := ZZ.fdiv_r cRaw cRaw m
        divmodMergeLoop r g coefficient m degreeShift (rIndex + 1)
          (gIndex + 1) (pushNonzero result rDegree c)
  else result
termination_by (r.size - rIndex) + (g.size - gIndex)
decreasing_by all_goals simp_wf; omega

def divmodCoefficient (r : SparsePolyZZ) (inverse m : ZZ) : ZZ :=
  ZZ.fdiv_r (r[0]!.2 * inverse) (r[0]!.2 * inverse) m

def divmodRemainder (r g : SparsePolyZZ) (coefficient m : ZZ)
    (degreeShift : Nat) : SparsePolyZZ :=
  divmodMergeLoop r g coefficient m degreeShift 1 1 #[]

/-- Exact finite source trace for the deterministic modular long-division
while-loop.  Each constructor records one concrete source branch. -/
inductive DivmodTrace (g : SparsePolyZZ) (inverse m : ZZ) :
    SparsePolyZZ → SparsePolyZZ → Type
  | done (r q) (inactive : ¬(!r.isEmpty && get_deg r ≥ get_deg g)) :
      DivmodTrace g inverse m r q
  | vanished (r q) (active : !r.isEmpty && get_deg r ≥ get_deg g)
      (zero : divmodCoefficient r inverse m = 0)
      (next : DivmodTrace g inverse m (r.eraseIdxIfInBounds 0) q) :
      DivmodTrace g inverse m r q
  | subtract (r q) (active : !r.isEmpty && get_deg r ≥ get_deg g)
      (nonzero : divmodCoefficient r inverse m ≠ 0)
      (next : DivmodTrace g inverse m
        (divmodRemainder r g (divmodCoefficient r inverse m) m
          (get_deg r - get_deg g).toNatClampNeg)
        (q.push (UMonomial.mk (get_deg r - get_deg g).toNatClampNeg,
          divmodCoefficient r inverse m))) :
      DivmodTrace g inverse m r q

def divmodLoop (g : SparsePolyZZ) (inverse m : ZZ) {r q : SparsePolyZZ}
    (trace : DivmodTrace g inverse m r q) : SparsePolyZZ × SparsePolyZZ :=
  match trace with
  | .done r q _ => (q, r)
  | .vanished _ _ _ _ next => divmodLoop g inverse m next
  | .subtract _ _ _ _ next => divmodLoop g inverse m next

structure DivmodTermination where
  inputValid : SparsePolyZZ → SparsePolyZZ → Prop
  inputValidDecidable : ∀ g r, Decidable (inputValid g r)
  trace : ∀ (f g reduced : SparsePolyZZ) (m : ZZ),
    __upoly_mod_coeff_raw_ir f m = .ok reduced →
    inputValid g reduced →
    let inverse := (ZZ.invert 0 g[0]!.2 m).2
    DivmodTrace g inverse m reduced #[]

/-- Strict generated C++ `__upoly_divmod_mod` entry.  Failed source asserts
remain explicit; a successful path consumes only its exact finite trace. -/
def __upoly_divmod_mod_raw_ir (termination : DivmodTermination)
    (f g : SparsePolyZZ) (m : ZZ) : RawExec (SparsePolyZZ × SparsePolyZZ) :=
  if g.isEmpty then .error .assertionFailure
  else
    match hreduce : __upoly_mod_coeff_raw_ir f m with
    | .error fault => .error fault
    | .ok reduced =>
      letI := termination.inputValidDecidable g reduced
      if hvalid : termination.inputValid g reduced then
        let inverseRun := ZZ.invert 0 g[0]!.2 m
        if inverseRun.1 then
          .ok (divmodLoop g inverseRun.2 m
            (termination.trace f g reduced m hreduce hvalid))
        else .error .assertionFailure
      else .error .arithmeticDomain

structure HenselStepRawOps where
  mul : SparsePolyZZ → SparsePolyZZ → RawExec SparsePolyZZ
  add : SparsePolyZZ → SparsePolyZZ → RawExec SparsePolyZZ
  sub : SparsePolyZZ → SparsePolyZZ → RawExec SparsePolyZZ
  divmodTermination : DivmodTermination

/-- First contiguous source phase of `__hensel_step`: correct `g` and `h`
from the factorization error, while leaving the Bezout coefficients intact. -/
def __hensel_step_factor_phase_raw_ir (ops : HenselStepRawOps)
    (node : HenselNode)
    (f : SparsePolyZZ) (m : ZZ) : RawExec HenselNode := do
  let m2 := m * m
  let gh ← ops.mul node.g node.h
  let difference ← ops.sub f gh
  let e := divideThenReduceCoeffs difference m
  let se ← ops.mul node.s e
  let qr ← __upoly_divmod_mod_raw_ir ops.divmodTermination se node.h m
  let te ← ops.mul node.t e
  let qg ← ops.mul qr.1 node.g
  let tauRaw ← ops.add te qg
  let tau ← __upoly_mod_coeff_raw_ir tauRaw m
  let gRaw ← ops.add node.g (scaleCoeffs tau m)
  let gNew ← __upoly_mod_coeff_raw_ir gRaw m2
  let hRaw ← ops.add node.h (scaleCoeffs qr.2 m)
  let hNew ← __upoly_mod_coeff_raw_ir hRaw m2
  return { node with g := gNew, h := hNew }

/-- Second contiguous source phase of `__hensel_step`: correct `s` and `t`
for the already-updated factor node. -/
def __hensel_step_bezout_phase_raw_ir (ops : HenselStepRawOps)
    (factorNode : HenselNode) (m : ZZ) : RawExec HenselNode := do
  let m2 := m * m
  let sg ← ops.mul factorNode.s factorNode.g
  let th ← ops.mul factorNode.t factorNode.h
  let one : SparsePolyZZ := #[(UMonomial.mk 0, 1)]
  let oneMinusSg ← ops.sub one sg
  let bezoutDifference ← ops.sub oneMinusSg th
  let ep := divideThenReduceCoeffs bezoutDifference m
  let sep ← ops.mul factorNode.s ep
  let qrBezout ← __upoly_divmod_mod_raw_ir ops.divmodTermination
    sep factorNode.h m
  let sRaw ← ops.add factorNode.s (scaleCoeffs qrBezout.2 m)
  let sNew ← __upoly_mod_coeff_raw_ir sRaw m2
  let tep ← ops.mul factorNode.t ep
  let qpg ← ops.mul qrBezout.1 factorNode.g
  let tau2Raw ← ops.add tep qpg
  let tau2 ← __upoly_mod_coeff_raw_ir tau2Raw m
  let tRaw ← ops.add factorNode.t (scaleCoeffs tau2 m)
  let tNew ← __upoly_mod_coeff_raw_ir tRaw m2
  return { factorNode with s := sNew, t := tNew }

/-- Strict sequential translation of C++ `__hensel_step`.  It neither calls
the L2 Hensel model nor manufactures an output when a raw operation fails.
The two binds above are only proof-visible boundaries between contiguous
source statement ranges; they preserve the exact source operation order. -/
def __hensel_step_raw_ir (ops : HenselStepRawOps) (node : HenselNode)
    (f : SparsePolyZZ) (m : ZZ) : RawExec HenselNode := do
  let factorNode ← __hensel_step_factor_phase_raw_ir ops node f m
  __hensel_step_bezout_phase_raw_ir ops factorNode m

/-- Finite topology certificate for the source Hensel tree traversal.  It
contains only concrete array indices and branching shape: in particular it
contains neither polynomial values nor expected outputs.  Structural
recursion on this certificate replaces the partial recursion emitted by the
legacy translator without introducing a fuel counter. -/
inductive HenselLiftTree where
  | node (index : Nat) (left right : Option HenselLiftTree)
deriving Inhabited

def HenselLiftTree.rootIndex : HenselLiftTree → Nat
  | .node index _ _ => index

noncomputable def HenselLiftTree.nodeCount : HenselLiftTree → Nat :=
  HenselLiftTree.rec (fun _ _ _ leftCount rightCount =>
    1 + leftCount + rightCount) 0 (fun _ childCount => childCount)

theorem HenselLiftTree.left_nodeCount_lt (index : Nat)
    (child : HenselLiftTree) (right : Option HenselLiftTree) :
    child.nodeCount <
      (HenselLiftTree.node index (some child) right).nodeCount := by
  simp [HenselLiftTree.nodeCount]
  omega

theorem HenselLiftTree.right_nodeCount_lt (index : Nat)
    (left : Option HenselLiftTree) (child : HenselLiftTree) :
    child.nodeCount <
      (HenselLiftTree.node index left (some child)).nodeCount := by
  simp [HenselLiftTree.nodeCount]
  omega

/-- Number of internal nodes allocated by the source interval splitter. -/
def henselTreeInternalNodeCountRawIR : Nat → Nat → Nat
  | start, stop =>
      if hlength : 2 ≤ stop - start then
        let mid := (start + stop) / 2
        1 + henselTreeInternalNodeCountRawIR start mid +
          henselTreeInternalNodeCountRawIR mid stop
      else 0
termination_by start stop => stop - start
decreasing_by
  all_goals omega

/-- Canonical finite traversal topology computed solely from the same source
interval splits and preorder allocation indices as the tree builder. -/
def henselTreeBuildTopologyRawIR : Nat → Nat → Nat → HenselLiftTree
  | start, stop, root =>
      let mid := (start + stop) / 2
      let leftCount := henselTreeInternalNodeCountRawIR start mid
      let left := if 2 ≤ mid - start then
        some (henselTreeBuildTopologyRawIR start mid (root + 1))
      else none
      let right := if 2 ≤ stop - mid then
        some (henselTreeBuildTopologyRawIR mid stop (root + 1 + leftCount))
      else none
      .node root left right
termination_by start stop root => stop - start
decreasing_by
  all_goals omega

-- BEGIN Pass 8 recursive Hensel lifting
/-- Pass 8 recursive lifting with checked lookups and a finite termination
witness. The updated array determines both recursive calls. -/
def liftRecursiveAt (ops : HenselStepRawOps) (tree : HenselLiftTree)
    (nodes : Array HenselNode) (index : Nat) (target : SparsePolyZZ) (m : ZZ) :
    RawExec (Array HenselNode) :=
  match tree with
  | .node _ left right => do
    let some node := nodes[index]? | .error (.outOfBounds 0 index)
    let liftedNode ← __hensel_step_raw_ir ops node target m
    let nodes_1 := nodes.set! index liftedNode
    let some lifted := nodes_1[index]? | .error (.outOfBounds 0 index)
    let leftResult : RawExec (Array HenselNode) :=
      if lifted.left != (CheckedInt.constant (CheckedInt.neg32 1) (by decide)) then
        match left with
        | none => .error .assertionFailure
        | some child => liftRecursiveAt ops child nodes_1 (((lifted.left).toInt64.toUInt64).toNat) lifted.g m
      else
        match left with
        | none => .ok nodes_1
        | some _ => .error .assertionFailure
    let nodes_3 ← leftResult
    let some parent := nodes_3[index]? | .error (.outOfBounds 0 index)
    if parent.right != (CheckedInt.constant (CheckedInt.neg32 1) (by decide)) then
      match right with
      | none => .error .assertionFailure
      | some child => liftRecursiveAt ops child nodes_3 (((parent.right).toInt64.toUInt64).toNat) parent.h m
    else
      match right with
      | none => .ok nodes_3
      | some _ => .error .assertionFailure
termination_by tree.nodeCount
decreasing_by
  all_goals first
    | exact HenselLiftTree.left_nodeCount_lt _ _ _
    | exact HenselLiftTree.right_nodeCount_lt _ _ _

def __hensel_lift_recursive_raw_ir (ops : HenselStepRawOps) (tree : HenselLiftTree)
    (nodes : Array HenselNode) (target : SparsePolyZZ) (m : ZZ) :
    RawExec (Array HenselNode) :=
  liftRecursiveAt ops tree nodes tree.rootIndex target m
-- END Pass 8 recursive Hensel lifting

/-- Exact lowering of the quadratic-precision `while (m <= target)` loop in
C++ `__hensel_lift`.  The natural-number parameters are the nonnegative view
of the source `ZZ` values; `hm` is erased termination evidence, not fuel.
Each successful iteration executes the strict tree traversal before replacing
`m` by `m * m`, exactly as in the source. -/
def __hensel_lift_loop_raw_ir (ops : HenselStepRawOps)
    (tree : HenselLiftTree) (f : SparsePolyZZ) (target : Nat) :
    (m : Nat) → 2 ≤ m → Array HenselNode →
      RawExec (Array HenselNode × Nat)
  | m, hm, nodes =>
      if hcontinue : m ≤ target then do
        let nodes ← __hensel_lift_recursive_raw_ir ops tree nodes f (m : Int)
        __hensel_lift_loop_raw_ir ops tree f target (m * m) (by
          have hmul := Nat.mul_le_mul_left m hm
          omega) nodes
      else
        .ok (nodes, m)
termination_by m hm nodes => target + 1 - m
decreasing_by
  have hmul := Nat.mul_le_mul_left m hm
  have hgrow : m < m * m := by omega
  omega

-- BEGIN Pass 8 Hensel factor extraction
/-- The completed Pass 8 body. The array index and sentinel tests drive the
walk; the finite tree only provides a smaller witness for a taken self-call. -/
def extractFactorsAt (tree : HenselLiftTree) (nodes : Array HenselNode)
    (index : Nat) (factors : Array SparsePolyZZ) : RawExec (Array SparsePolyZZ) :=
  match tree with
  | .node _ left right => do
    let some node_1 := nodes[index]? | .error (.outOfBounds 0 index)
    let leftResult : RawExec (Array SparsePolyZZ) :=
      if (node_1.left == (CheckedInt.constant (CheckedInt.neg32 1) (by decide))) then
        match left with
        | none => .ok (Array.push factors node_1.g)
        | some _ => .error .assertionFailure
      else
        match left with
        | none => .error .assertionFailure
        | some child => extractFactorsAt child nodes (((node_1.left).toInt64.toUInt64).toNat) factors
    let factors_3 ← leftResult
    if (node_1.right == (CheckedInt.constant (CheckedInt.neg32 1) (by decide))) then
      match right with
      | none => .ok (Array.push factors_3 node_1.h)
      | some _ => .error .assertionFailure
    else
      match right with
      | none => .error .assertionFailure
      | some child => extractFactorsAt child nodes (((node_1.right).toInt64.toUInt64).toNat) factors_3
termination_by tree.nodeCount
decreasing_by
  all_goals first
    | exact HenselLiftTree.left_nodeCount_lt _ _ _
    | exact HenselLiftTree.right_nodeCount_lt _ _ _

/-- Start extraction at the public topology witness's root index. -/
def __hensel_extract_factors_raw_ir (tree : HenselLiftTree) (nodes : Array HenselNode)
    (factors : Array SparsePolyZZ) : RawExec (Array SparsePolyZZ) :=
  extractFactorsAt tree nodes tree.rootIndex factors
-- END Pass 8 Hensel factor extraction

/-- Exact lowering of the final leading-coefficient normalization block in
C++ `__hensel_lift`.  Empty output takes the short-circuit branch.  A
nonempty output with an empty first polynomial exposes the source `front()`
precondition as a raw bounds fault, and a failed modular inverse exposes the
source assertion. -/
def __hensel_normalize_result_raw_ir
    (result : Array SparsePolyZZ) (m : ZZ) :
    RawExec (Array SparsePolyZZ) :=
  match result[0]? with
  | none => .ok result
  | some first =>
      match first[0]? with
      | none => .error (.outOfBounds 0 0)
      | some leading =>
          if leading.2 != 1 then
            let inverseRun := ZZ.invert 0 leading.2 m
            if inverseRun.1 then do
              let scaled := (_loop___hensel_lift_upoly_3_ir 0 first inverseRun.2).2
              let normalized ← __upoly_mod_coeff_raw_ir scaled m
              .ok (result.set! 0 normalized)
            else
              .error .assertionFailure
          else
            .ok result

def scaleZpCoeffs (f : SparsePolyZp) (coefficient : Zp) : SparsePolyZp :=
  f.map fun term => (term.1, term.2 * coefficient)

/-- The leading-coefficient baking block executes the Pass 8 range-for on
factor zero before normalizing it and writing it back. -/
def __hensel_adjust_first_factor_raw_ir
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64) :
    RawExec (Array SparsePolyZp) :=
  match f[0]? with
  | none => .error (.outOfBounds 0 0)
  | some leading =>
      match factors[0]? with
      | none => .error (.outOfBounds 1 0)
      | some first =>
          let lcModP := Zp.ofInt leading.2 p
          let scaled := (_loop___hensel_lift_upoly_1_ir 0 first lcModP).2
          let adjusted := SparsePolyZp.normalization scaled
          .ok (factors.set! 0 adjusted)

/-- The `a_target > 0` target branch of C++ `__hensel_lift`, including the
final subtraction which turns `m < p^a` into `m ≤ target`. -/
def __hensel_explicit_target_raw_ir (p : UInt64) (aTarget : Int32) :
    RawExec ZZ :=
  if aTarget > 0 then
    .ok ((_loop___hensel_lift_upoly_0_ir 0 1 aTarget p).2 - 1)
  else
    .error .assertionFailure

/-- Exact finite lowering of the source range-for computing the squared L2
coefficient norm. -/
def __upoly_norm_l2_sq_upoly_raw_ir (f : SparsePolyZZ) : ZZ :=
  f.foldl (fun sum term => sum + term.2 * term.2) 0

/-- Exact source recurrence for `__binomial`.  The remaining-distance measure
is erased termination evidence and is not an execution fuel parameter. -/
def __binomial_loop_raw_ir (n k : Nat) : Nat → ZZ → ZZ
  | i, result =>
      if i < k then
        __binomial_loop_raw_ir n k (i + 1)
          (CheckedInt.positiveDiv (result * ((n : ZZ) - i)) ((i : Int) + 1) (by exact Int.add_pos_of_nonneg_of_pos (Int.ofNat_nonneg i) (by decide)))
      else result
termination_by i _ => k - i
decreasing_by simp_wf; omega

def __binomial_raw_ir (n k : Int64) : ZZ :=
  if hbad : k < 0 ∨ k > n then 0
  else if k = 0 ∨ k = n then 1
  else
    have h := CheckedInt.binomialBounds n k hbad
    let k := if k > (CheckedInt.difference64 n k h.1 h.2).val then
      (CheckedInt.difference64 n k h.1 h.2).val else k
    __binomial_loop_raw_ir n.toNatClampNeg k.toNatClampNeg 0 1

/-- One-to-one well-founded lowering of the source Newton loop.  Recursive
calls occur exactly on the `next < current` branch, so `current.natAbs` is a
strictly decreasing measure for the positive states reached from the source
initial estimate. -/
def __isqrt_ceil_loop_raw_ir (n : Nat) : (current : Nat) → Nat
  | current =>
      if hzero : current = 0 then 0
      else
        let next := (current + n / current) / 2
        if hnext : next < current then __isqrt_ceil_loop_raw_ir n next
        else current
termination_by current => current
decreasing_by
  exact hnext

def __isqrt_ceil_raw_ir (n : ZZ) : ZZ :=
  if hn : n ≤ 0 then 0
  else
    let bits := ZZ.sizeinbase_nat n 2
    let initial : Nat := 2 ^ ((bits + 1) / 2)
    let root : ZZ := __isqrt_ceil_loop_raw_ir n.natAbs initial
    if root * root < n then root + 1 else root

/-- Strict composition of the three helpers called by C++
`__mignotte_bound`. -/
def __mignotte_bound_upoly_raw_ir (f : SparsePolyZZ) : RawExec ZZ :=
  match f[0]? with
  | none => .error .assertionFailure
  | some leading =>
      if leading.1.deg < 2 ^ 63 then
        let n : Int64 := Int64.ofInt leading.1.deg
        let binomial := __binomial_raw_ir n (CheckedInt.half64 n).val
        let normSquare := __upoly_norm_l2_sq_upoly_raw_ir f
        let norm := __isqrt_ceil_raw_ir normSquare
        .ok (binomial * norm)
      else .error .arithmeticOverflow

/-- Concrete mutable state of the source extended-Euclidean loop used by
`__hensel_tree_build_recursive`. -/
structure HenselEEAState where
  r0 : SparsePolyZp
  r1 : SparsePolyZp
  s0 : SparsePolyZp
  s1 : SparsePolyZp
  t0 : SparsePolyZp
  t1 : SparsePolyZp

/-- The one still-unexpanded C++ operation at this boundary is `pair_vec_div`
with both quotient and remainder outputs.  This interface carries an
executable raw call only; it contains no expected EEA result or L2 fact. -/
structure HenselEEARawOps where
  divmod : SparsePolyZp → SparsePolyZp →
    RawExec (SparsePolyZp × SparsePolyZp)
  inverse : Zp → RawExec Zp
  scaleNormalize : Zp → SparsePolyZp → RawExec SparsePolyZp

def henselEEAScaleNormalize (coefficient : Zp)
    (f : SparsePolyZp) : SparsePolyZp :=
  SparsePolyZp.normalization (scaleZpCoeffs f coefficient)

def henselEEANextState (state : HenselEEAState)
    (quotient remainder : SparsePolyZp) : HenselEEAState :=
  let s2 := SparsePolyZp.normalization
    (SparsePolyZp.subImpl state.s0
      (SparsePolyZp.mulImpl quotient state.s1))
  let t2 := SparsePolyZp.normalization
    (SparsePolyZp.subImpl state.t0
      (SparsePolyZp.mulImpl quotient state.t1))
  { r0 := state.r1, r1 := remainder
    s0 := state.s1, s1 := s2
    t0 := state.t1, t1 := t2 }

/-- Well-founded evidence for the actual EEA state transition.  The decrease
must hold for every successful result of the concrete raw division call, so
it cannot select a convenient quotient or remainder. -/
structure HenselEEATermination (ops : HenselEEARawOps) where
  measure : HenselEEAState → Nat
  decreases : ∀ state quotient remainder,
    ¬ state.r1.isEmpty = true →
    ops.divmod state.r0 state.r1 = .ok (quotient, remainder) →
    measure (henselEEANextState state quotient remainder) < measure state

/-- Strict well-founded lowering of C++ `polynomial_GCD(F,G,s,t)` over Zp.
It executes the concrete quotient/remainder call at each iteration and then
performs the source `q*s`, subtraction, normalization and six assignments in
order.  The final three inverse-scalings implement source monicization. -/
def __polynomial_GCD_eea_raw_ir (ops : HenselEEARawOps)
    (termination : HenselEEATermination ops) :
    HenselEEAState → RawExec (SparsePolyZp × SparsePolyZp × SparsePolyZp)
  | state =>
      if hdone : state.r1.isEmpty then
        match state.r0[0]? with
        | none => .error .assertionFailure
        | some leading =>
            match ops.inverse leading.2 with
            | .error fault => .error fault
            | .ok inverse => do
                let gcd ← ops.scaleNormalize inverse state.r0
                let s ← ops.scaleNormalize inverse state.s0
                let t ← ops.scaleNormalize inverse state.t0
                return (gcd, s, t)
      else
        match hrun : ops.divmod state.r0 state.r1 with
        | .error fault => .error fault
        | .ok qr =>
            __polynomial_GCD_eea_raw_ir ops termination
              (henselEEANextState state qr.1 qr.2)
termination_by state => termination.measure state
decreasing_by
  exact termination.decreases state qr.1 qr.2 hdone hrun

def henselEEAInitialState (p : UInt64)
    (left right : SparsePolyZp) : HenselEEAState :=
  let one : SparsePolyZp := #[(UMonomial.mk 0, Zp.ofUInt64 1 p)]
  { r0 := left, r1 := right, s0 := one, s1 := #[], t0 := #[], t1 := one }

/-- Executable operations used by the source Hensel-tree constructor.  These
are raw calls only: no field contains an expected product, gcd, tree, or L2
result. -/
structure HenselTreeBuildRawOps where
  mul : SparsePolyZp → SparsePolyZp → RawExec SparsePolyZp
  eea : SparsePolyZp → SparsePolyZp →
    RawExec (SparsePolyZp × SparsePolyZp × SparsePolyZp)

/-- C++ aggregate initialization with `{}`, before the tree stores either child. -/
def henselTreeZeroNode : HenselNode :=
  HenselNode.mk (0) (0) (SparsePolyZZ.empty) (SparsePolyZZ.empty) (SparsePolyZZ.empty) (SparsePolyZZ.empty) (0) (0)

/-- Exact coefficient representation conversion used by `poly_convert` in
the C++ tree builder. -/
def henselTreeZpToZZIR (f : SparsePolyZp) : SparsePolyZZ :=
  f.map fun term => (term.1, (term.2.val.toNat : Int))

/-- The two source product loops, with the current index and accumulator made
explicit.  The distance to `stop` is the well-founded measure; it is not an
execution fuel. -/
def henselTreeProductLoopRawIR (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (stop : Nat) :
    Nat → SparsePolyZp → RawExec SparsePolyZp
  | index, product =>
      if hmore : index < stop then
        match factors[index]? with
        | none => .error (.outOfBounds 1 index)
        | some factor => do
            let next ← ops.mul product factor
            henselTreeProductLoopRawIR ops factors stop (index + 1) next
      else .ok product
termination_by index _ => stop - index
decreasing_by simp_wf; omega

def henselTreeProductRangeRawIR (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (start stop : Nat) :
    RawExec SparsePolyZp :=
  if hnonempty : start < stop then
    match factors[start]? with
    | none => .error (.outOfBounds 1 start)
    | some first =>
        henselTreeProductLoopRawIR ops factors stop (start + 1) first
  else .error .assertionFailure

def henselTreeSetNodeRawIR (nodes : Array HenselNode) (index : Nat)
    (update : HenselNode → HenselNode) : RawExec (Array HenselNode) :=
  match nodes[index]? with
  | none => .error (.outOfBounds 0 index)
  | some node => .ok (nodes.set! index (update node))

/-- The six consecutive writes to the current C++ tree node. -/
def henselTreeStoreNodeRawIR (nodes : Array HenselNode) (index : Nat)
    (g h s t : SparsePolyZp) (start stop : Nat) :
    RawExec (Array HenselNode) := do
  let nodes ← henselTreeSetNodeRawIR nodes index fun node =>
    { node with g := henselTreeZpToZZIR g }
  let nodes ← henselTreeSetNodeRawIR nodes index fun node =>
    { node with h := henselTreeZpToZZIR h }
  let nodes ← henselTreeSetNodeRawIR nodes index fun node =>
    { node with s := henselTreeZpToZZIR s }
  let nodes ← henselTreeSetNodeRawIR nodes index fun node =>
    { node with t := henselTreeZpToZZIR t }
  let nodes ← henselTreeSetNodeRawIR nodes index fun node =>
    { node with leaf_start := start.toUInt32.toInt32 }
  henselTreeSetNodeRawIR nodes index fun node =>
    { node with leaf_end := stop.toUInt32.toInt32 }

theorem henselTreeMidpoint_gt_start (start stop : Nat)
    (hlength : 2 ≤ stop - start) :
    start < (start + stop) / 2 := by omega

theorem henselTreeMidpoint_lt_stop (start stop : Nat)
    (hlength : 2 ≤ stop - start) :
    (start + stop) / 2 < stop := by omega

/-- The checked C++ midpoint routine. -/
def treeMidpointRun (start «end» : Int32) : RawExec Int32 :=
  do
    let __checked_0 ← CheckedInt.sub32 «end» start
    let __checked_1 ← CheckedInt.div32 __checked_0 (2 : Int32)
    let __checked_2 ← CheckedInt.add32 start __checked_1
    .ok __checked_2

theorem treeMidpointRun_exact (start stop : Int32)
    (ha : 0 ≤ start.toInt) (hb : start.toInt ≤ stop.toInt) :
    ∃ v, treeMidpointRun start stop = .ok v ∧
      v.toInt = (start.toInt + stop.toInt) / 2 := by
  have hmax := stop.toInt_lt
  obtain ⟨d, hd, hde⟩ := CheckedInt.narrow32_exact (stop.toInt - start.toInt) (by omega)
  have hdiv : d.toInt.tdiv 2 = (stop.toInt - start.toInt) / 2 := by
    rw [hde, Int.tdiv_eq_ediv_of_nonneg (by omega)]
  obtain ⟨q, hq, hqe⟩ := CheckedInt.narrow32_exact (d.toInt.tdiv 2) (by omega)
  obtain ⟨v, hv, hve⟩ := CheckedInt.narrow32_exact (start.toInt + q.toInt) (by omega)
  have hrun : CheckedInt.div32 d 2 = .ok q := by
    simp only [CheckedInt.div32, show (2 : Int32) ≠ 0 by decide,
      show (2 : Int32).toInt = 2 by decide, ↓reduceIte]
    simpa using hq
  refine ⟨v, ?_, by omega⟩
  simp only [treeMidpointRun, CheckedInt.sub32, hd, hrun, CheckedInt.add32,
    hv, bind, Except.bind]

/-- The interval justifies the assertion difference, both child differences,
the two first successors and every subsequent product-loop successor. -/
structure TreeIntervalSafe (a b m : Nat) : Prop where
  run : treeMidpointRun (Int32.ofNat a) (Int32.ofNat b) = .ok (Int32.ofNat m)
  width : (Int32.ofNat b - Int32.ofNat a).toInt = (b : Int) - a
  left : (Int32.ofNat m - Int32.ofNat a).toInt = (m : Int) - a
  right : (Int32.ofNat b - Int32.ofNat m).toInt = (b : Int) - m
  inside : a < m ∧ m < b
  successor : ∀ i : Nat, i < b → (Int32.ofNat i + 1).toInt = (i : Int) + 1

theorem treeIntervalSafe (a b : Nat) (hlen : 2 ≤ b - a) (hfit : b < 2 ^ 31) :
    TreeIntervalSafe a b ((a + b) / 2) := by
  let m := (a + b) / 2
  have ha := Int32.toInt_ofNat_of_lt (show a < 2 ^ 31 by omega)
  have hb := Int32.toInt_ofNat_of_lt hfit
  have hm := Int32.toInt_ofNat_of_lt (show m < 2 ^ 31 by omega)
  obtain ⟨v, hrun, hv⟩ := treeMidpointRun_exact (Int32.ofNat a) (Int32.ofNat b)
    (by omega) (by omega)
  have heq : v = Int32.ofNat m := by
    apply Int32.toInt.inj
    rw [hm, hv, ha, hb]
    dsimp [m]
  change TreeIntervalSafe a b m
  refine ⟨hrun.trans (congrArg Except.ok heq), ?_, ?_, ?_, by omega, ?_⟩
  · rw [Int32.toInt_sub, ha, hb, Int.bmod_eq_of_le] <;> omega
  · rw [Int32.toInt_sub, ha, hm, Int.bmod_eq_of_le] <;> omega
  · rw [Int32.toInt_sub, hm, hb, Int.bmod_eq_of_le] <;> omega
  · intro i hi
    have h := Int32.toInt_ofNat_of_lt (show i < 2 ^ 31 by omega)
    rw [Int32.toInt_add, h, show (1 : Int32).toInt = 1 by decide,
      Int.bmod_eq_of_le] <;> omega

def treeMiddle (a b : Nat) (hlen : 2 ≤ b - a) (hfit : b < 2 ^ 31) :
    { m : Nat // TreeIntervalSafe a b m } :=
  ⟨(a + b) / 2, treeIntervalSafe a b hlen hfit⟩

def treeChildIndex (i : Nat) : RawExec Int32 :=
  if i < 2 ^ 31 then .ok i.toUInt32.toInt32 else .error .arithmeticOverflow

theorem treeChildIndex_exact (i : Nat) (h : i < 2 ^ 31) :
    treeChildIndex i = .ok i.toUInt32.toInt32 ∧ i.toUInt32.toInt32.toInt = (i : Int) :=
  ⟨if_pos h, Int32.toInt_ofNat_of_lt h⟩

/-- Strict well-founded lowering of `__hensel_tree_build_recursive`.  Every
recursive call operates on a proper subinterval.  Child nodes are appended
and visited left before right exactly as in the source. -/
def __hensel_tree_build_recursive_raw_ir (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) :
    (nodes : Array HenselNode) → (start stop parent : Nat) →
      RawExec (Array HenselNode)
  | nodes, start, stop, parent =>
      if hlength : 2 ≤ stop - start then
        if hfit : stop < 2 ^ 31 then do
          let mid := (treeMiddle start stop hlength hfit).val
          let g ← henselTreeProductRangeRawIR ops factors start mid
          let h ← henselTreeProductRangeRawIR ops factors mid stop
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
              __hensel_tree_build_recursive_raw_ir ops factors nodes start mid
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
            __hensel_tree_build_recursive_raw_ir ops factors nodes mid stop child
          else
            henselTreeSetNodeRawIR nodes parent fun node =>
              { node with right := CheckedInt.constant (CheckedInt.neg32 1) (by decide) }
        else .error .arithmeticOverflow
      else .error .assertionFailure
termination_by _ start stop _ => stop - start
decreasing_by
  all_goals
    have := (treeMiddle start stop hlength hfit).property.inside
    omega

/-- Exact lowering of the source guard protecting every `size_t` to `int`
conversion used by the Hensel topology. -/
def __hensel_factor_count_fits_ir (factorCount : Nat) : Bool :=
  factorCount < 2 ^ 31

/-- Strict entry lowering: assert at least two factors, check that every
source `int` topology index is representable, allocate the root, then execute
the well-founded recursive source builder. -/
def __hensel_tree_build_raw_ir (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (p : UInt64) :
    RawExec (Array HenselNode) :=
  if 2 ≤ factors.size then
    if __hensel_factor_count_fits_ir factors.size then
      __hensel_tree_build_recursive_raw_ir ops factors #[henselTreeZeroNode] 0
        factors.size 0
    else .error .arithmeticOverflow
  else .error .assertionFailure

/-- Exact source selection of the lifting threshold.  The zero exponent uses
the Mignotte bound and absolute leading coefficient; a positive exponent uses
the explicit `p^a - 1` loop.  Negative exponents violate the source contract
and are exposed as a raw assertion fault. -/
def __hensel_lift_target_raw_ir (f : SparsePolyZZ) (p : UInt64)
    (aTarget : Int32) : RawExec ZZ :=
  if aTarget = 0 then do
    let bound ← __mignotte_bound_upoly_raw_ir f
    match f[0]? with
    | none => .error (.outOfBounds 0 0)
    | some leading => .ok (2 * Int.natAbs leading.2 * bound)
  else
    __hensel_explicit_target_raw_ir p aTarget

/-- Strict end-to-end lowering of C++ `__hensel_lift_upoly_ir`.  The finite
control tree is computed internally from the same interval split and preorder
allocation scheme as the preceding builder; callers cannot supply an oracle.
All observable outputs are obtained by executing, in source order, target
selection, leading-coefficient adjustment, tree construction, quadratic
lifting, leaf extraction, and final normalization. -/
def __hensel_lift_upoly_raw_ir (stepOps : HenselStepRawOps)
    (treeOps : HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64)
    (aTarget : Int32) (hp : 2 ≤ p.toNat) :
    RawExec (Array SparsePolyZZ × ZZ) := do
  if 2 ≤ factors.size then pure () else .error .assertionFailure
  if __hensel_factor_count_fits_ir factors.size then pure ()
  else .error .arithmeticOverflow
  let tree := henselTreeBuildTopologyRawIR 0 factors.size 0
  let targetZZ ← __hensel_lift_target_raw_ir f p aTarget
  if htarget : 0 ≤ targetZZ then
    let adjusted ← __hensel_adjust_first_factor_raw_ir f factors p
    let nodes ← __hensel_tree_build_raw_ir treeOps adjusted p
    let lifted ← __hensel_lift_loop_raw_ir stepOps tree f
      targetZZ.toNat p.toNat hp nodes
    let extracted ← extractFactorsAt tree lifted.1 0 #[]
    let normalized ← __hensel_normalize_result_raw_ir extracted lifted.2
    .ok (normalized, lifted.2)
  else
    .error .assertionFailure

end Generated.StrictHensel
