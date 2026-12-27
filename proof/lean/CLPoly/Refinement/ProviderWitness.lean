import CLPoly.Refinement.EDFFairEngine
import CLPoly.Refinement.EDFSplitExistence
import CLPoly.Refinement.SelectPrime
import CLPoly.Refinement.Pass8GCD

/-! Non-vacuity of the strict EDF, prime-selection and physical GCD providers. -/

set_option autoImplicit false

open CLPoly.Math Generated.StrictEDF

namespace Refinement.StrictEDF

private theorem sample_nonempty (p : ℕ) [Fact (Nat.Prime p)] (r : SparsePolyZp)
    (hr : SparsePolyZp.toPoly p r ≠ 0) : r.isEmpty = false := by
  have hs := StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero p r hr
  simp [Array.isEmpty, Nat.ne_of_gt hs]

/-- Before the scheduled draw, every real attempt either succeeds immediately
or consumes one complete block. At the scheduled draw it must succeed. -/
theorem fair_retry_nonempty (this : DenseUPolyZp) [hprime : Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp) (d : UInt64) (s : ℕ) (hv : EDFEntryInvariant this f d)
    (hleaf : ((get_deg f).toUInt64 == d) = false) (hpos : 0 < get_deg f) :
    Nonempty (RetryTrace (strictEDFRawOps Fair.engine this) f d s) := by
  have hp : 0 < this._p := by simpa using hprime.out.pos
  have hn : (SparsePolyZp.toPoly this._p.toNat f).natDegree ≠ d.toNat := by
    intro he
    have hw := StrictDDF.strict_get_deg_toUInt64_toNat this._p.toNat f
      hv.canonical hv.nonempty hv.natDegree_lt
    have heq := UInt64.toNat_inj.mp (hw.trans he)
    simp [heq] at hleaf
  obtain ⟨r, hr, hrdeg, hproper⟩ := exists_proper_sample hv.monic hv.degreePositive
    hv.squarefree hv.dPositive hv.equalDegree hn
  have hbound := StrictDDF.strict_get_deg_toNatClampNeg this._p.toNat f
    hv.canonical hv.nonempty hv.natDegree_lt
  obtain ⟨t, hit⟩ := Fair.sample_hit this._p hp (get_deg f) hpos s r
    (by rw [hbound]; exact hrdeg)
  have hb : 0 < d.toNat ∧ d.toNat < UInt64.size := ⟨hv.dPositive, d.toNat_lt_size⟩
  induction t generalizing s with
  | zero =>
    obtain ⟨a, next, ha, hc, _⟩ :=
      __upoly_random_raw_ir_canonical Fair.engine (get_deg f) this._p s hp
    have he := hit a next (by simpa using ha)
    obtain ⟨g, hg, gc, gm, gd, ge⟩ :=
      strictCandidateRun_factor Fair.engine this f d a hv hc hb
    rw [he] at ge
    have hdraw : (strictEDFRawOps Fair.engine this).random (get_deg f) f[0]!.2.prime s =
        .ok (a, next) := by rw [hv.primeMatches hv.nonempty]; exact ha
    refine ⟨.success s a next g hb hdraw
      (sample_nonempty _ a (he ▸ hr)) hg (sample_nonempty _ g gm.ne_zero) ?_⟩
    rw [strictCandidateProper_iff this f g d hv gc gm gd, ge]
    exact hproper
  | succ t ih =>
    obtain ⟨a, next, ha, hc, _⟩ :=
      __upoly_random_raw_ir_canonical Fair.engine (get_deg f) this._p s hp
    have hnext := (Fair.sample_spec this._p hp (get_deg f) hpos s a next ha).1
    have hdraw : (strictEDFRawOps Fair.engine this).random (get_deg f) f[0]!.2.prime s =
        .ok (a, next) := by rw [hv.primeMatches hv.nonempty]; exact ha
    have later : Nonempty (RetryTrace (strictEDFRawOps Fair.engine this) f d next) := by
      apply ih
      rw [hnext, add_assoc, add_comm (get_deg f).toNatClampNeg, ← Nat.mul_succ]
      exact hit
    cases hz : a.isEmpty with
    | true => exact ⟨.empty s a next hdraw hz later.some⟩
    | false =>
      obtain ⟨g, hg, _, gm, _, _⟩ :=
        strictCandidateRun_factor Fair.engine this f d a hv hc hb
      by_cases hgood : get_deg g > 0 ∧ get_deg g < get_deg f
      · exact ⟨.success s a next g hb hdraw hz hg (sample_nonempty _ g gm.ne_zero) hgood⟩
      · exact ⟨.failed s a next g hb hdraw hz hg hgood later.some⟩

/-- The state type is inhabited and the same engine works for every prime. -/
theorem edfTermination_nonempty (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)] :
    Nonempty (EDFTermination (strictEDFRawOps Fair.engine this)) :=
  ⟨⟨fun f d s hv hl hp => Classical.choice (fair_retry_nonempty this f d s hv hl hp)⟩⟩

end Refinement.StrictEDF

namespace Refinement.StrictDDF

/-- The review's oversized singleton is rejected before any dense allocation. -/
theorem oversized_singleton (this : DenseUPolyZp) (provider : RawMulWorkspaceProvider this) :
    let big : SparsePolyZp := #[(⟨2 ^ 64⟩, ⟨1, this._p⟩)]
    strictMulIR this big big provider = .error .arithmeticOverflow := by
  intro big
  apply strictMulIR_overflow this big big provider (by simp [big]) (by simp [big])
  left
  change ¬ (2 ^ 64 + 1 < (2 ^ 64 : ℕ))
  decide

end Refinement.StrictDDF

namespace Refinement.StrictSelectPrime

open CLPoly.Impl.StrictWordArithmetic

def freshPhysical (p : UInt64) (hp : Nat.Prime p.toNat) : CandidatePhysical p :=
  let hne : p ≠ 0 := fun he => hp.ne_zero (he ▸ rfl)
  let high : 2 ^ 63 ≤ (p <<< denseNorm p).toNat :=
    (denseNormalizedModulus_spec p hne).2.2
  let ninv := Generated.StrictGCD.dense_upoly_zp___preinvert_limb_ir (p <<< denseNorm p) high
  let arithmetic : CandidateArithmetic p := ⟨#[], ninv, denseNorm p⟩
  ⟨hp, arithmetic, ⟨hne, rfl, high, rfl⟩, StrictDDF.freshMulProvider arithmetic.dense⟩

theorem candidateRuntimeProvider_nonempty :
    Nonempty (CandidateRuntimeProvider StrictEDF.Fair.engine) := by
  refine ⟨⟨freshPhysical, ?_⟩⟩
  intro p hp
  exact Classical.choice (StrictEDF.edfTermination_nonempty (freshPhysical p hp).dense)

end Refinement.StrictSelectPrime

namespace Refinement.GCDWitness

open CLPoly.Impl.StrictPolynomialGCDRefinement CLPoly.Impl.StrictWordArithmetic
open CLPoly.Impl.StrictEuclidRefinement StrictDDF StrictSquarefreeZp

private def buf {α : Type} (i : Nat) : RawPtr α := ⟨some i, 0⟩

-- Seven disjoint regions: output, two inputs, two rotating Euclid buffers,
-- quotient and remainder. The eighth region is a three-limb vector.
private def storage : RawHeap :=
  ⟨Array.replicate 8 (Array.replicate (3 * 339) 0)⟩

private theorem valid (i n : Nat) (hi : i < 7) (hn : n ≤ 339) :
    storage.ValidU64Slice (buf i) n := by
  refine ⟨i, rfl, by simp [storage]; omega, ?_⟩
  simp [buf, storage]; omega

private theorem words : storage.ValidWord3Slice (buf 7) 339 := by
  refine ⟨7, rfl, by decide, ?_⟩
  simp [buf, storage, RawPtr.reinterpret]

private theorem matrix : HgcdMat.uninit.Valid := by
  simp [HgcdMat.Valid, HgcdMat.uninit]

variable (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)] (cfg : DensePreinvConfigured this)

private def ordered (i j m n : Nat) (hi : i = 1 ∨ i = 2) (hj : j = 1 ∨ j = 2)
    (hm : m ≤ 339) (hn : n ≤ 339) (heap : RawHeap)
    (layout : RawHeap.SameLayout storage heap)
    {a b : Polynomial (ZMod this._p.toNat)}
    (ha : RawDensePolyRep this heap (buf i) m a)
    (hb : RawDensePolyRep this heap (buf j) n b) :
    DenseGcdOrderedReady this cfg (Fact.out : Nat.Prime this._p.toNat).one_lt
      HgcdMat.uninit matrix (buf 0) (buf i) (buf j) (buf 3) (buf 4) default
      (buf 5) (buf 6) (buf 7) default default default default default m n heap a b := by
  have small : ¬ denseGcdCutoff ≤ n := by unfold denseGcdCutoff; omega
  have live (k : Nat) (hk : k < 7) := (layout _ _).mp (valid k 339 hk le_rfl)
  refine {
    capacity := 339
    initialDivrem := fun h => (small h).elim
    initialHgcd := fun h => (small h).elim
    loopDivrem := fun h => (small h).elim
    loopEuclid := fun h => (small h).elim
    loopHgcd := fun h => (small h).elim
    leftRep := ha
    rightRep := hb
    validGLarge := (layout _ _).mp (valid 0 m (by decide) hm)
    validGSmall := (layout _ _).mp (valid 0 n (by decide) hn)
    gLargeRegion := by simp [buf]; omega
    gSmallRegion := by simp [buf]; omega
    euclid := ?_
    lenLargeCapacity := hm
    lenSmallCapacity := hn
    capacityBound := by decide }
  refine ⟨live 0 (by decide),
    ⟨live 5 (by decide), (layout _ _).mp words, live 3 (by decide), live 4 (by decide),
      live 6 (by decide), ?_⟩, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · constructor <;> decide
  all_goals simp [buf] <;> omega

variable (a b : SparsePolyZp)

/-- Construct the actual physical package for every pair fitting the small buffers. -/
noncomputable def raw (ha : sparseDenseLength a ≤ 339) (hb : sparseDenseLength b ≤ 339)
    (cfg : DensePreinvConfigured this) : RawGCDWorkspace this a b where
  M := HgcdMat.uninit
  hM := matrix
  resultPtr := buf 0
  leftPtr := buf 1
  rightPtr := buf 2
  aBuf := buf 3
  bBuf := buf 4
  J := default
  Q := buf 5
  R := buf 6
  W3 := buf 7
  W := default
  scratch := default
  euclidQ := default
  euclidR := default
  euclidW3 := default
  heap := storage
  hcfg := cfg
  hp := (Fact.out : Nat.Prime this._p.toNat).one_lt
  loopDecrease := by unfold denseGcdCutoff; omega
  leftValid := valid 1 _ (by decide) ha
  rightValid := valid 2 _ (by decide) hb
  leftBound := by omega
  rightBound := by omega
  inputsDisjoint := by intro _ _ _ _; exact Or.inl (by decide)
  readyAB := fun heap layout x y =>
    ordered this cfg 1 2 _ _ (Or.inl rfl) (Or.inr rfl) ha hb heap layout x y
  readyBA := fun heap layout x y =>
    ordered this cfg 2 1 _ _ (Or.inr rfl) (Or.inl rfl) hb ha heap layout y x

noncomputable def yun (ha : sparseDenseLength a ≤ 339) (hb : sparseDenseLength b ≤ 339)
    (cfg : DensePreinvConfigured this) : YunRawGCDWorkspace this cfg a b :=
  let w := raw this a b ha hb cfg
  { M := w.M, hM := w.hM, resultPtr := w.resultPtr, leftPtr := w.leftPtr,
    rightPtr := w.rightPtr, aBuf := w.aBuf, bBuf := w.bBuf, J := w.J,
    Q := w.Q, R := w.R, W3 := w.W3, W := w.W, scratch := w.scratch,
    euclidQ := w.euclidQ, euclidR := w.euclidR, euclidW3 := w.euclidW3,
    heap := w.heap, loopDecrease := w.loopDecrease,
    leftValid := w.leftValid, rightValid := w.rightValid, disjoint := w.inputsDisjoint,
    readyAB := w.readyAB, readyBA := w.readyBA }

def x : SparsePolyZp := #[(⟨1⟩, ⟨1, 7⟩)]
def xOne : SparsePolyZp := #[(⟨1⟩, ⟨1, 7⟩), (⟨0⟩, ⟨1, 7⟩)]

def seven := StrictSelectPrime.freshPhysical 7 (by decide)
private instance : Fact (Nat.Prime seven.dense._p.toNat) := ⟨seven.prime⟩

/-- Both allocation packages are used to execute the checked nonzero branch
on X and X + 1 over the field of seven elements. -/
theorem nonzero_gcd_witness :
    ∃ (w : RawGCDWorkspace seven.dense x xOne)
      (y : YunRawGCDWorkspace seven.dense seven.configured x xOne),
      strictGCDIR seven.dense x xOne w = .ok (polynomial_GCD x xOne) ∧
      ∃ out, yunRawGCDIR seven.dense seven.configured x xOne y = .ok out ∧
        out.output = some (polynomial_GCD x xOne) := by
  have hx : SparsePolyZp.Canonical seven.dense._p.toNat x := by
    change SparsePolyZp.Canonical 7 x
    simp [x, SparsePolyZp.Canonical, SparsePolyZp.WellFormed_arr, SparsePolyZp.AllReduced,
      Zp.Reduced]
  have hy : SparsePolyZp.Canonical seven.dense._p.toNat xOne := by
    change SparsePolyZp.Canonical 7 xOne
    simp [xOne, SparsePolyZp.Canonical, SparsePolyZp.WellFormed_arr, SparsePolyZp.AllReduced,
      Zp.Reduced]
  have nx := StrictHensel.sparsePolyZpToPoly_ne_zero_of_canonical_nonempty _ x hx (by decide)
  have ny := StrictHensel.sparsePolyZpToPoly_ne_zero_of_canonical_nonempty _ xOne hy (by decide)
  exact ⟨raw seven.dense x xOne (by decide) (by decide) seven.configured,
    yun seven.dense x xOne (by decide) (by decide) seven.configured,
    Pass8Dispatch.gcd_eq_dense _ _ _ hx hy nx ny _,
    Pass8Dispatch.gcd_eq_yun _ _ _ hx hy nx ny seven.configured _ (by decide) (by decide)⟩

end Refinement.GCDWitness
