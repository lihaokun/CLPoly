import CLPoly.Refinement.Pass8HGCDPath

/-! Follow the source swap, the HGCD driver and both normalizations using
the public GCD workspace. Each checked HGCD invocation carries its recursive
and iterative division paths from the same physical workspace. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements
open CLPoly.Math
open CLPoly.Impl.StrictWordArithmetic CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictEuclidRefinement CLPoly.Impl.StrictDivremRefinement
open CLPoly.Impl.StrictGCDHGCDRefinement CLPoly.Impl.StrictHGCDRawRefinement
open Generated.StrictGCD Generated.StrictDivrem Generated.StrictHGCD
open Generated.StrictGCDHGCD Generated.StrictPolyAddSub
open StrictDDF

def DriverCalls (this : DenseUPolyZp) (M : HgcdMat) (hM : M.Valid)
    (G J Q R : RawPtr UInt64) (W3 : RawPtr Word3)
    (W scratch ea eb eq er : RawPtr UInt64) (ew : RawPtr Word3)
    (heap : RawHeap) (ng nj : Nat) : Prop :=
  if nj = 0 then True else
    DivremCalls this Q R G ng J nj W3 heap ∧
    ∃ h nq nr, dense_upoly_zp__poly_divrem_ir this Q R G ng J nj W3 heap = .ok (h, nq, nr) ∧
      if nr = 0 then True
      else if nj < hgcdRecursiveCutoff then EuclidEntryCalls this J R ea eb eq er ew nj nr h
      else ∃ next : HgcdRecursiveResult, ∃ _lt : next.lenB < nj,
        hgcdRecursiveCallChecked this M hM false G J J R nj nr W scratch h = .ok next ∧
        RecursiveCalls this J R nj nr W scratch h ∧
        DriverCalls this M hM G J Q R W3 W scratch ea eb eq er ew next.heap next.lenA next.lenB
termination_by nj

theorem driverCalls (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (M : HgcdMat) (hM : M.Valid) (G J Q R : RawPtr UInt64) (W3 : RawPtr Word3)
    (W scratch ea eb eq er : RawPtr UInt64) (ew : RawPtr Word3)
    {origin : RawHeap}
    (divWs : GcdHgcdDynamicDivremWorkspaceProvider origin this G J Q R W3)
    (euclidWs : GcdHgcdDynamicEuclidWorkspaceProvider origin this G J R ea eb eq er ew)
    (hgcdWs : GcdHgcdDynamicHgcdWorkspaceProvider origin this cfg hp M hM G J R W scratch)
    (heap : RawHeap) (ng nj : Nat) (a b : Polynomial (ZMod this._p.toNat))
    (ga : RawDensePolyRep this heap G ng a) (jb : RawDensePolyRep this heap J nj b)
    (layout : RawHeap.SameLayout origin heap) :
    DriverCalls this M hM G J Q R W3 W scratch ea eb eq er ew heap ng nj := by
  rw [DriverCalls]
  split
  · trivial
  next nz =>
    obtain ⟨h, nq, nr, _, rem, div, _, j1, r1, _, layout1, lt⟩ :=
      gcdHgcdLoop_dynamic_divrem_step this G J Q R W3 ng nj heap a b divWs (by omega) ga jb cfg layout
    have same : RawHeap.SameLayout origin h := fun ptr n => (layout ptr n).trans (layout1 ptr n)
    refine ⟨divremCalls this cfg _ _ _ _ _ _ _ _ _ jb _ div, h, nq, nr, div, ?_⟩
    split
    · trivial
    split
    · obtain ⟨capacity, ws, lj, lr, cap⟩ := euclidWs h same nj nr b rem j1 r1
      exact euclidEntryCalls this G J R ea eb eq er ew nj nr capacity h b rem ws lj lr cap j1 r1 cfg
    next large =>
      obtain ⟨next, g', j', run, gs, js, _, smaller, nextLayout⟩ :=
        gcdHgcdLoop_dynamic_hgcd_step_succeeds this cfg hp M hM G J R W scratch hgcdWs
          h nj nr b rem lt large j1 r1 same
      let node := hgcdWs h same nj nr b rem lt j1 r1
      exact ⟨next, smaller, run,
        recursiveCalls this cfg hp M hM false G J J R nj nr W scratch h b rem lt
          node.invocation node.descendants,
        driverCalls this cfg hp M hM G J Q R W3 W scratch ea eb eq er ew
        divWs euclidWs hgcdWs next.heap next.lenA next.lenB g' j' gs js nextLayout⟩
termination_by nj
decreasing_by assumption

def OrderedCalls (this : DenseUPolyZp) (M : HgcdMat) (hM : M.Valid)
    (G A B ea eb J Q R : RawPtr UInt64) (W3 : RawPtr Word3)
    (W scratch eq er : RawPtr UInt64) (ew : RawPtr Word3)
    (na nb : Nat) (heap : RawHeap) : Prop :=
  if nb = 0 then True
  else if nb < denseGcdCutoff then EuclidEntryCalls this A B ea eb Q R W3 na nb heap
  else DivremCalls this Q R A na B nb W3 heap ∧
    ∃ h nq nr, dense_upoly_zp__poly_divrem_ir this Q R A na B nb W3 heap = .ok (h, nq, nr) ∧
      if nr = 0 then True else
        ∃ first, hgcdRecursiveCallChecked this M hM false G J B R nb nr W scratch h = .ok first ∧
          RecursiveCalls this B R nb nr W scratch h ∧
          DriverCalls this M hM G J Q R W3 W scratch ea eb eq er ew first.heap first.lenA first.lenB

theorem orderedCalls (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (M : HgcdMat) (hM : M.Valid) (G A B ea eb J Q R : RawPtr UInt64) (W3 : RawPtr Word3)
    (W scratch eq er : RawPtr UInt64) (ew : RawPtr Word3)
    (na nb : Nat) (heap : RawHeap) (a b : Polynomial (ZMod this._p.toNat))
    (ready : DenseGcdOrderedReady this cfg hp M hM G A B ea eb J Q R W3 W scratch eq er ew
      na nb heap a b) :
    OrderedCalls this M hM G A B ea eb J Q R W3 W scratch eq er ew na nb heap := by
  unfold OrderedCalls
  split
  · trivial
  next nz =>
    split
    · exact euclidEntryCalls this G A B ea eb Q R W3 na nb ready.capacity heap a b ready.euclid
        ready.lenLargeCapacity ready.lenSmallCapacity ready.capacityBound ready.leftRep ready.rightRep cfg
    have large : denseGcdCutoff ≤ nb := by omega
    obtain ⟨h, nq, nr, _, rem, div, _, b1, r1, _, layout, lt⟩ :=
      gcdHgcdLoop_dynamic_divrem_step this A B Q R W3 na nb heap a b (ready.initialDivrem large)
        (by omega) ready.leftRep ready.rightRep cfg (fun _ _ => Iff.rfl)
    refine ⟨divremCalls this cfg _ _ _ _ _ _ _ _ _ ready.rightRep _ div, h, nq, nr, div, ?_⟩
    split
    · trivial
    obtain ⟨first, g', j', run, gs, js, _, nextLayout⟩ :=
      gcdHgcdInitial_hgcd_step_succeeds this cfg hp M hM G J B R W scratch nb (ready.initialHgcd large)
        h nr b rem lt b1 r1 layout
    let node := ready.initialHgcd large h layout nr b rem lt b1 r1
    exact ⟨first, run,
      recursiveCalls this cfg hp M hM false G J B R nb nr W scratch h b rem lt
        node.invocation node.descendants,
      driverCalls this cfg hp M hM G J Q R W3 W scratch ea eb eq er ew
      (ready.loopDivrem large) (ready.loopEuclid large) (ready.loopHgcd large)
        first.heap first.lenA first.lenB g' j' gs js nextLayout⟩

def GCDCalls (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)] (a b : SparsePolyZp)
    (w : RawGCDWorkspace this a b) (result : SparsePolyZp) : Prop :=
  let na := sparseDenseLength a
  let nb := sparseDenseLength b
  ∃ h1 heap dense lead inner sparse final,
    sparse_upoly_zp_dense_constructor_raw_ir w.leftPtr a w.heap = .ok h1 ∧
    sparse_upoly_zp_dense_constructor_raw_ir w.rightPtr b h1 = .ok heap ∧
    (if na < nb then
       OrderedCalls this w.M w.hM w.resultPtr w.rightPtr w.leftPtr w.aBuf w.bBuf w.J w.Q w.R
         w.W3 w.W w.scratch w.euclidQ w.euclidR w.euclidW3 nb na heap
     else
       OrderedCalls this w.M w.hM w.resultPtr w.leftPtr w.rightPtr w.aBuf w.bBuf w.J w.Q w.R
         w.W3 w.W w.scratch w.euclidQ w.euclidR w.euclidW3 na nb heap) ∧
    dense_upoly_zp_gcd_raw_ir this w.M w.hM w.resultPtr w.leftPtr w.rightPtr w.aBuf w.bBuf
      w.J w.Q w.R w.W3 w.W w.scratch w.euclidQ w.euclidR w.euclidW3 na nb w.loopDecrease heap =
        .ok dense ∧
    0 < dense.lenG ∧ dense.heap.readU64 w.resultPtr (dense.lenG-1) = .ok lead ∧
    InverseEntryPath this lead ∧
    internalPolynomialGCDFinishRaw this w.resultPtr dense 1 (polynomialGCDDegreeBound a b) =
      .ok inner ∧ inner.output = some sparse ∧
    (∃ ne : 0 < sparse.size, sparse[0].2.val = 1 ∧ InverseEntryPath this sparse[0].2.val) ∧
    publicPolynomialGCDMonicFinish this inner = .ok final ∧ final.output = some result

theorem gcdPathEntry (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (a b : SparsePolyZp) (w : RawGCDWorkspace this a b)
    (ca : SparsePolyZp.Canonical this._p.toNat a) (cb : SparsePolyZp.Canonical this._p.toNat b)
    (nz : SparsePolyZp.toPoly this._p.toNat a ≠ 0)
    (nz' : SparsePolyZp.toPoly this._p.toNat b ≠ 0) :
    WordCalls this ∧ ∃ result,
      strictGCDIR this a b w = .ok result ∧ GCDCalls this a b w result ∧
      SparsePolyZp.Canonical this._p.toNat result ∧
      SparsePolyZp.toPoly this._p.toNat result = normalize
        (EuclideanDomain.gcd (SparsePolyZp.toPoly this._p.toNat a)
          (SparsePolyZp.toPoly this._p.toNat b)) := by
  have words := wordCalls this w.hcfg
  obtain ⟨h1, heap, ha, hb, layout, ra, rb⟩ :=
    two_sparse_dense_constructors_result this w.leftPtr w.rightPtr a b w.heap w.hcfg.1
      w.leftValid w.rightValid ca cb w.leftBound w.rightBound w.inputsDisjoint
  have ab := w.readyAB heap layout ra rb
  have ba := w.readyBA heap layout ra rb
  obtain ⟨dense, poly, hd, rep, gcd⟩ :=
    dense_upoly_zp_gcd_raw_ir_refines this w.hcfg w.hp w.M w.hM w.resultPtr w.leftPtr
      w.rightPtr w.aBuf w.bBuf w.J w.Q w.R w.W3 w.W w.scratch w.euclidQ w.euclidR w.euclidW3
      (sparseDenseLength a) (sparseDenseLength b) w.loopDecrease heap _ _ ab ba
  have nonzero := rawDense_gcd_result_nonzero this _ _ _ _ _ _ nz rep gcd
  have pos := Nat.pos_of_ne_zero nonzero.2
  obtain ⟨lead, read, _, _, path⟩ := words.2.1 _ _ _ _ pos rep
  have bound : ¬polynomialGCDDegreeBound a b < Int64.ofNat (dense.lenG - 1) := by
    simpa [polynomialGCDDegreeBound] using
      rawDense_gcd_degree_guard_safe this heap dense.heap w.leftPtr w.rightPtr w.resultPtr
        _ _ _ _ _ _ ra rb rep nz nz' w.leftBound w.rightBound gcd
  obtain ⟨inner, sparse, finish, stored, _, sparseRep, semantic⟩ :=
    internalPolynomialGCDFinishRaw_monic_succeeds this w.resultPtr dense
      (polynomialGCDDegreeBound a b) poly w.hcfg w.hp rep nonzero.1 bound
  have snz : SparsePolyZp.toPoly this._p.toNat sparse ≠ 0 := by
    rw [semantic]
    exact fun h => nonzero.1 (normalize_eq_zero.mp h)
  have monic : (SparsePolyZp.toPoly this._p.toNat sparse).Monic := by
    rw [semantic]
    exact Polynomial.monic_normalize nonzero.1
  have ne : 0 < sparse.size := by
    by_contra h
    exact snz (by simp [Array.size_eq_zero_iff.mp (Nat.eq_zero_of_not_pos h)])
  have one := sparse_leading_val_eq_one_of_monic _ sparse sparseRep.canonical ne monic
  have inv := words.2.2.1 sparse[0].2.val (by rw [one]; decide)
  obtain ⟨final, publicRun, _, _, _, result, output, canon, value⟩ :=
    publicPolynomialGCDMonicFinish_refines this inner sparse stored sparseRep.canonical snz monic w.hp
  refine ⟨words, result, ?_, ⟨h1, heap, dense, lead, inner, sparse, final, ha, hb, ?_, hd,
    pos, read, path, finish, stored, ⟨ne, one, inv⟩, publicRun, output⟩,
    canon, value.trans (semantic.trans gcd.symm)⟩
  · simp only [strictGCDIR, polynomialGCDPublicNonemptyRawIR, polynomial_GCD_nonempty_raw_ir,
      ha, hb, internal_polynomial_GCD_postconstruct_raw_ir, hd, finish, publicRun, output]
  · split
    next order => exact orderedCalls this w.hcfg w.hp _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ (ba order)
    next order => exact orderedCalls this w.hcfg w.hp _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ (ab (Nat.le_of_not_gt order))

end Refinement.Pass8Requirements
