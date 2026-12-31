import CLPoly.Refinement.Pass8WordPath

/-! The five callers of dense division share one checked long branch.
A short division copies the dividend without inverting any word. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements
open CLPoly.Math
open CLPoly.Impl.StrictWordArithmetic CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictEuclidRefinement CLPoly.Impl.StrictDivremRefinement
open CLPoly.Impl.StrictGCDHGCDRefinement CLPoly.Impl.StrictHGCDRawRefinement
open Generated.StrictGCD Generated.StrictDivrem Generated.StrictHGCD
open Generated.StrictGCDHGCD Generated.StrictPolyAddSub

def DivremCalls (this : DenseUPolyZp) (Q R A : RawPtr UInt64) (na : Nat)
    (B : RawPtr UInt64) (nb : Nat) (W3 : RawPtr Word3) (heap : RawHeap) : Prop :=
  let run := dense_upoly_zp__poly_divrem_ir this Q R A na B nb W3 heap
  if na < nb then ∃ copied, heap.copyU64 R A na = .ok copied ∧ run = .ok (copied, 0, na)
  else
    let d := nb - 1
    ∃ lead h1 h2, d < nb ∧ heap.readU64 B d = .ok lead ∧
      0 < lead.toNat ∧ lead.toNat < this._p.toNat ∧ InverseEntryPath this lead ∧
      initW3Loop heap A W3 na 0 = .ok h1 ∧
      ∃ hp hl, quotientLoop this hp Q B W3 d (dense_upoly_zp_nmod_inv_ir this lead hp hl) h1 (na-d) = .ok h2

theorem divremCalls (this : DenseUPolyZp) (cfg : DensePreinvConfigured this)
    (Q R A : RawPtr UInt64) (na : Nat) (B : RawPtr UInt64) (nb : Nat)
    (W3 : RawPtr Word3) (heap : RawHeap) (poly : Polynomial (ZMod this._p.toNat))
    (rep : RawDensePolyRep this heap B nb poly)
    (out : RawHeap × Nat × Nat)
    (run : dense_upoly_zp__poly_divrem_ir this Q R A na B nb W3 heap = .ok out) :
    DivremCalls this Q R A na B nb W3 heap := by
  cases nb with
  | zero => simp [dense_upoly_zp__poly_divrem_ir] at run
  | succ d =>
    unfold DivremCalls
    by_cases short : na < d + 1
    · simp only [dense_upoly_zp__poly_divrem_ir, short, ↓reduceIte] at run ⊢
      split at run
      · contradiction
      next copied h => exact ⟨copied, h, rfl⟩
    · obtain ⟨lead, read, pos, lt, path⟩ :=
        (wordCalls this cfg).2.1 heap B (d+1) poly (by omega) rep
      change heap.readU64 B d = .ok lead at read
      simp only [dense_upoly_zp__poly_divrem_ir, short, ↓reduceIte, read] at run
      rw [dif_pos (And.intro cfg.1 (word_ne_zero pos))] at run
      simp only [short, ↓reduceIte, Nat.add_sub_cancel]
      split at run
      · contradiction
      next h1 init =>
        split at run
        · contradiction
        next h2 quot => exact ⟨lead, h1, h2, Nat.lt_succ_self _, read, pos, lt, path, init, cfg.1, word_ne_zero pos, quot⟩

def EuclidCalls (this : DenseUPolyZp) (Q : RawPtr UInt64) (W3 : RawPtr Word3)
    (heap : RawHeap) (A : RawPtr UInt64) (na : Nat) (B : RawPtr UInt64)
    (nb : Nat) (R : RawPtr UInt64) : Prop :=
  if nb = 0 then True else
    DivremCalls this Q R A na B nb W3 heap ∧
    ∃ next nq nr, ∃ _smaller : nr < nb,
      dense_upoly_zp__poly_divrem_ir this Q R A na B nb W3 heap = .ok (next, nq, nr) ∧
      EuclidCalls this Q W3 next B nb R nr A
termination_by nb

theorem euclidCalls (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (Q : RawPtr UInt64) (W3 : RawPtr Word3) (capacity : Nat)
    (heap : RawHeap) (A : RawPtr UInt64) (lenA : Nat) (B : RawPtr UInt64)
    (lenB : Nat) (R : RawPtr UInt64) (dividend divisor : Polynomial (ZMod this._p.toNat))
    (hworkspace : EuclidWorkspace heap Q W3 A B R capacity)
    (hlenA : lenA ≤ capacity) (hlenB : lenB ≤ capacity) (hcapacity : capacity < limbBase)
    (hARep : RawDensePolyRep this heap A lenA dividend)
    (hBRep : RawDensePolyRep this heap B lenB divisor)
    (hcfg : DensePreinvConfigured this) :
    EuclidCalls this Q W3 heap A lenA B lenB R := by
  rw [EuclidCalls]
  split
  · trivial
  next nz =>
    have hQ := heap.validU64Slice_mono Q capacity (lenA - (lenB - 1))
      hworkspace.validQ (by omega)
    have hR := heap.validU64Slice_mono R capacity (min lenA (lenB - 1))
      hworkspace.validR (by omega)
    have hW3 : heap.ValidWord3Slice W3 lenA :=
      heap.validU64Slice_mono (RawPtr.reinterpret W3) (3 * capacity)
        (3 * lenA) hworkspace.validW3 (by omega)
    obtain ⟨h1, nq, nr, _, rem, run, _, b1, r1, _, _, layout, _, _, lt⟩ :=
      polyDivrem_next_state this Q R A B lenA lenB W3 heap dividend divisor (by omega)
        hARep hBRep hQ hR hW3 (by omega) hworkspace.regions.a_r.symm
        hworkspace.regions.w3_a hworkspace.regions.w3_b hworkspace.regions.q_b
        hworkspace.regions.q_w3 hworkspace.regions.w3_r.symm
        hworkspace.regions.q_r.symm hworkspace.regions.b_r.symm hcfg
    exact ⟨divremCalls this hcfg _ _ _ _ _ _ _ _ _ hBRep _ run, h1, nq, nr, lt, run,
      euclidCalls this Q W3 capacity h1 B lenB R nr A divisor rem
        (hworkspace.rotate_of_sameLayout layout) hlenB (by omega) hcapacity b1 r1 hcfg⟩
termination_by lenB
decreasing_by assumption

def EuclidEntryCalls (this : DenseUPolyZp) (A B aBuf bBuf Q R : RawPtr UInt64)
    (W3 : RawPtr Word3) (lenA lenB : Nat) (heap : RawHeap) : Prop :=
  ∃ h1 h2, heap.copyU64 aBuf A lenA = .ok h1 ∧ h1.copyU64 bBuf B lenB = .ok h2 ∧
    EuclidCalls this Q W3 h2 aBuf lenA bBuf lenB R

theorem euclidEntryCalls (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (G A B aBuf bBuf Q R : RawPtr UInt64) (W3 : RawPtr Word3)
    (lenA lenB capacity : Nat) (heap : RawHeap)
    (left right : Polynomial (ZMod this._p.toNat))
    (ws : GcdEuclidRawWorkspace heap G A B aBuf bBuf Q R W3 capacity)
    (la : lenA ≤ capacity) (lb : lenB ≤ capacity) (cap : capacity < limbBase)
    (a : RawDensePolyRep this heap A lenA left) (b : RawDensePolyRep this heap B lenB right)
    (cfg : DensePreinvConfigured this) :
    EuclidEntryCalls this A B aBuf bBuf Q R W3 lenA lenB heap := by
  have va := heap.validU64Slice_mono aBuf capacity lenA ws.euclid.validA la
  obtain ⟨h1, ca, layout, a1⟩ :=
    copyU64_refines_rawDense_of_region_ne this heap aBuf A lenA left va ws.aBuf_A a
  have b1 := (copyU64_preserves_rawDense_of_region_ne this heap h1 aBuf A lenA B lenB
    right va a.1 ws.aBuf_B ca b).2
  have ws1 := ws.euclid.of_sameLayout layout
  have vb := h1.validU64Slice_mono bBuf capacity lenB ws1.validB lb
  obtain ⟨h2, cb, layout', b2⟩ :=
    copyU64_refines_rawDense_of_region_ne this h1 bBuf B lenB right vb ws.bBuf_B b1
  have a2 := (copyU64_preserves_rawDense_of_region_ne this h1 h2 bBuf B lenB aBuf lenA
    left vb b1.1 ws.bBuf_aBuf cb a1).2
  exact ⟨h1, h2, ca, cb, euclidCalls this Q W3 capacity h2 aBuf lenA bBuf lenB R
    left right (ws1.of_sameLayout layout') la lb cap a2 b2 cfg⟩

def IterCalls (this : DenseUPolyZp) (m : Nat) (Q : RawPtr UInt64) (W3 : RawPtr Word3)
    (scratch : RawPtr UInt64) (s : HgcdIterState) : Prop :=
  if s.lenB ≥ m + 1 then
    DivremCalls this Q s.T s.A s.lenA s.B s.lenB W3 s.heap ∧
    ∃ h nq nr, ∃ _lt : nr < s.lenB, ∃ row23 row01,
      dense_upoly_zp__poly_divrem_ir this Q s.T s.A s.lenA s.B s.lenB W3 s.heap =
        .ok (h, nq, nr) ∧
      dense_upoly_zp__mat_row_update_ir this s.matrix 2 3 Q nq s.A s.lenT s.t scratch h =
        .ok row23 ∧
      dense_upoly_zp__mat_row_update_ir this row23.matrix 0 1 Q nq row23.T row23.lenT
        row23.t scratch row23.heap = .ok row01 ∧
      IterCalls this m Q W3 scratch {
        heap := row01.heap, matrix := row01.matrix, A := s.B, lenA := s.lenB,
        B := s.T, lenB := nr, T := row01.T, lenT := row01.lenT, t := row01.t, sgn := -s.sgn }
  else True
termination_by s.lenB
decreasing_by exact _lt

theorem iterCalls (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (m : Nat) (Q : RawPtr UInt64) (W3 : RawPtr Word3) (scratch : RawPtr UInt64)
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (physical : HgcdIterTotalWorkspaceProvider this m Q W3 scratch)
    (left right a b : Polynomial (ZMod this._p.toNat))
    (entries : Fin 4 → Polynomial (ZMod this._p.toNat))
    (s : HgcdIterState) (hm : s.matrix.Valid)
    (inv : HgcdIterRawInvariant this left right a b entries s hm) :
    IterCalls this m Q W3 scratch s := by
  rw [IterCalls]
  split
  next guard =>
    obtain ⟨h, nq, nr, r23, r01, q, rem, ok, div, eq23, eq01, mat, rb, rr, tr, det, _, lt⟩ :=
      hgcdIteration_succeeds this Q W3 scratch left right a b entries s hm cfg hp inv
        (by omega) (physical left right a b entries s hm guard inv)
    let next : HgcdIterState := {
      heap := r01.heap, matrix := r01.matrix, A := s.B, lenA := s.lenB,
      B := s.T, lenB := nr, T := r01.T, lenT := r01.lenT, t := r01.t, sgn := -s.sgn }
    have step : HgcdIterRawInvariant this left right b rem
        (CLPoly.Impl.StrictHGCDRefinement.hgcdStepEntries q entries) next ok :=
      ⟨mat, rb, rr, tr, det⟩
    exact ⟨divremCalls this cfg _ _ _ _ _ _ _ _ _ inv.bRep _ div, h, nq, nr, lt,
      r23, r01, div, eq23, eq01,
      iterCalls this m Q W3 scratch cfg hp physical left right b rem _ next ok step⟩
  · trivial
termination_by s.lenB
decreasing_by exact lt

/-- The non-early recursive branch divides the reconstructed pair, not the
original operands. Use the very same workspace offsets as the middle stage. -/
theorem middleCalls (this : DenseUPolyZp) (cfg : DensePreinvConfigured this)
    (W : RawPtr UInt64) (n : Nat) (pair : HgcdRecursiveReconstructPairResult)
    (b : Polynomial (ZMod this._p.toNat))
    (rep : RawDensePolyRep this pair.heap (hgcdRecursiveWorkspace W n).b2 pair.lenB b)
    (out : HgcdRecursiveMiddleResult)
    (run : let ws := hgcdRecursiveWorkspace W n
      hgcdRecursiveMiddle this ws.q ws.d ws.a2 ws.b2 pair.lenA pair.lenB (n/2)
        ws.W3 pair.heap = .ok out) :
    let ws := hgcdRecursiveWorkspace W n
    DivremCalls this ws.q ws.d ws.a2 pair.lenA ws.b2 pair.lenB ws.W3 pair.heap := by
  simp only [hgcdRecursiveMiddle] at run
  split at run
  · contradiction
  next h nq nr div => exact divremCalls this cfg _ _ _ _ _ _ _ _ _ rep _ div

end Refinement.Pass8Requirements
