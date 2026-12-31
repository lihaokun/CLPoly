import CLPoly.Refinement.Pass8DivremPath

/-! Both high-part dispatches use the source cutoff. Reconstruct from the
first actual result before deciding whether to divide and descend again. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements
open CLPoly.Math
open CLPoly.Impl.StrictWordArithmetic CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictEuclidRefinement CLPoly.Impl.StrictDivremRefinement
open CLPoly.Impl.StrictGCDHGCDRefinement CLPoly.Impl.StrictHGCDRawRefinement
open Generated.StrictGCD Generated.StrictDivrem Generated.StrictHGCD
open Generated.StrictGCDHGCD Generated.StrictPolyAddSub

def IterEntryCalls (this : DenseUPolyZp) (M : HgcdMat)
    (A B a b : RawPtr UInt64) (n k : Nat) (Q : RawPtr UInt64) (W3 : RawPtr Word3)
    (T0 T1 scratch : RawPtr UInt64) (heap : RawHeap) : Prop :=
  ∃ initial, hgcdIterInit M A B T0 T1 0 a n b k heap = .ok initial ∧
    IterCalls this (n/2) Q W3 scratch initial

theorem iterEntryCalls (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (M : HgcdMat) (hM : M.Valid) (A B a b : RawPtr UInt64) (n k : Nat)
    (Q : RawPtr UInt64) (W3 : RawPtr Word3) (T0 T1 scratch stage : RawPtr UInt64)
    (heap : RawHeap) (left right : Polynomial (ZMod this._p.toNat))
    (ws : HgcdRecursiveIterBranchTotalWorkspace this M hM A B a b n k Q W3
      T0 T1 scratch stage heap left right) :
    IterEntryCalls this M A B a b n k Q W3 T0 T1 scratch heap := by
  obtain ⟨initial, init, _, _, _, _, _, _, _, _, ok, mat, ra, rb, tr, det⟩ :=
    hgcdIterInit_refines this M A B T0 T1 0 a n b k heap left right hM hp
      ws.valid0 ws.valid3 ws.disjoint03 ws.validA3 ws.validB3 ws.a3InputA ws.b3InputB
      ws.a3InputB ws.b3A3 ws.row0InputA ws.row3InputA ws.row0InputB ws.row3InputB
      ws.a3Matrix ws.b3Matrix ws.matrixValid ws.leftRep ws.rightRep
  exact ⟨initial, init, iterCalls this (n/2) Q W3 scratch cfg hp ws.iterTotal
    left right left right (identityEntries this._p.toNat) initial ok ⟨mat, ra, rb, tr, det⟩⟩

def RecursiveCalls (this : DenseUPolyZp) (a b : RawPtr UInt64) (n k : Nat)
    (W scratch : RawPtr UInt64) (heap : RawHeap) : Prop :=
  if k < n / 2 + 1 then True else
    let ws := hgcdRecursiveWorkspace W n
    let hi := hgcdRecursiveHighInput a b n k
    ∃ _lt : hi.lenA0 < n,
      (if hi.lenA0 < hgcdRecursiveCutoff then
         IterEntryCalls this ws.R ws.a3 ws.b3 hi.a0 hi.b0 hi.lenA0 hi.lenB0
           ws.q ws.W3 ws.T0 ws.T1 scratch heap
       else RecursiveCalls this hi.a0 hi.b0 hi.lenA0 hi.lenB0 ws.next scratch heap) ∧
      ∃ first pair,
        HgcdFirstDispatchResult this n (hgcdRecursiveCallBelowOfCall n
          (hgcdRecursiveCallChecked this)) a b W scratch n k heap first ∧
        hgcdRecursiveReconstructPair this ws.a2 ws.b2 ws.T0 a b ws.a3 ws.b3 scratch
          (min n (n/2)) (min k (n/2)) first.lenA first.lenB (n/2)
          first.matrix first.valid first.sgn first.heap = .ok pair ∧
        if pair.lenB < n/2 + 1 then True else
          ∃ mid : HgcdRecursiveMiddleResult, ∃ _dec : mid.lenC0 < n,
            hgcdRecursiveMiddle this ws.q ws.d ws.a2 ws.b2 pair.lenA pair.lenB (n/2)
              ws.W3 pair.heap = .ok mid ∧
            DivremCalls this ws.q ws.d ws.a2 pair.lenA ws.b2 pair.lenB ws.W3 pair.heap ∧
            if mid.lenC0 < hgcdRecursiveCutoff then
              IterEntryCalls this ws.S ws.a3 ws.b3 mid.c0 mid.d0 mid.lenC0 mid.lenD0
                ws.a2 ws.W3 ws.T0 ws.T1 scratch mid.heap
            else RecursiveCalls this mid.c0 mid.d0 mid.lenC0 mid.lenD0 ws.next scratch mid.heap
termination_by n
decreasing_by all_goals assumption

theorem recursiveCalls (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (M : HgcdMat) (hM : M.Valid) (compute : Bool)
    (A B a b : RawPtr UInt64) (n k : Nat) (W scratch : RawPtr UInt64) (heap : RawHeap)
    (left right : Polynomial (ZMod this._p.toNat)) (order : k < n)
    (work : HgcdRecursiveInvocationTotalWorkspace this M hM compute A B a b n k W scratch
      heap left right cfg hp order)
    (below : HgcdRecursiveInvocationTotalWorkspaceProviderBelow this cfg hp
      M hM compute A B a b n k W scratch heap left right order work) :
    RecursiveCalls this a b n k W scratch heap := by
  rw [RecursiveCalls]
  split
  · trivial
  next active =>
    let ws := hgcdRecursiveWorkspace W n
    let hi := hgcdRecursiveHighInput a b n k
    let pkg := work.nonBase active
    let phys := work.body active
    let recurse := hgcdRecursiveCallBelowOfCall n (hgcdRecursiveCallChecked this)
    rw [HgcdRecursiveInvocationTotalWorkspaceProviderBelow] at below
    let child := (below active).1
    obtain ⟨first, pair, _, _, _, ord, lt, call, reconstruct, _, ra, rb, _, shape⟩ :=
      hgcdRecursiveFirstCall_succeeds this n recurse a b W scratch n k heap cfg hp
        rfl order active pkg phys.first (fun o l =>
          hgcdRecursiveCallChecked_succeeds_wf this cfg hp ws.R (hgcdRecursiveWorkspace_R_valid W n)
            true ws.a3 ws.b3 hi.a0 hi.b0 hi.lenA0 hi.lenB0 ws.next scratch heap
            pkg.inputHighA pkg.inputHighB o (child o l).1 (child o l).2)
    have actual : HgcdFirstDispatchResult this n recurse a b W scratch n k heap first :=
      ⟨ord, lt, call⟩
    refine ⟨lt, ?_, first, pair, actual, reconstruct, ?_⟩
    · split
      · exact iterEntryCalls this cfg hp _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ phys.first.iter
      · exact recursiveCalls this cfg hp ws.R (hgcdRecursiveWorkspace_R_valid W n) true
          ws.a3 ws.b3 hi.a0 hi.b0 hi.lenA0 hi.lenB0 ws.next scratch heap
          pkg.inputHighA pkg.inputHighB ord (child ord lt).1 (child ord lt).2
    · split
      · trivial
      next cont =>
        have tail := phys.nonEarly first pair actual reconstruct cont
        obtain ⟨mid, _, _, _, c, _, d, run, _, _, _, _, ord', lt', _, rc, _, rd, _⟩ :=
          hgcdRecursiveMiddleStage_succeeds this n W n k first pair _ _ cfg rfl order active
            shape cont tail.middle ra rb
        refine ⟨mid, lt', run, middleCalls this cfg W n pair _ rb mid run, ?_⟩
        split
        · exact iterEntryCalls this cfg hp _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _
            (tail.secondIter mid c d run rc rd ord' lt')
        · let child' := (below active).2 first pair mid c d actual reconstruct run rc rd ord' lt'
          exact recursiveCalls this cfg hp ws.S (hgcdRecursiveWorkspace_S_valid W n) true
            ws.a3 ws.b3 mid.c0 mid.d0 mid.lenC0 mid.lenD0 ws.next scratch mid.heap c d ord'
            child'.1 child'.2
termination_by n
decreasing_by all_goals assumption

end Refinement.Pass8Requirements
