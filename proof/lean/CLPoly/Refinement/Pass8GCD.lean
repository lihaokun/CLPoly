import CLPoly.Refinement.Pass8Dispatch
import CLPoly.Refinement.Hensel.Tree

/-! Public two-argument polynomial_GCD, including both sparse early returns. -/

set_option autoImplicit false
namespace Refinement.Pass8Dispatch

open CLPoly.Math CLPoly.Impl.StrictPolynomialGCDRefinement
open StrictDDF StrictSquarefreeZp
open CLPoly.Impl.StrictWordArithmetic

variable (this : DenseUPolyZp) [hp : Fact (Nat.Prime this._p.toNat)]
variable (a b : SparsePolyZp)

/-- The C++ early return still inverts and multiplies when the lead is one. -/
def gcdEarly (f : SparsePolyZp) : RawExec SparsePolyZp :=
  if h : 0 < f.size then
    if valid : this._p ≠ 0 ∧ f[0].2.val ≠ 0 then
      .ok (sparseMonicLoop 0 f (generatedZpInvIR this f[0].2 valid.1 valid.2))
    else .error .assertionFailure
  else .ok f

theorem gcdEarly_refines (hc : SparsePolyZp.Canonical this._p.toNat a) :
    ∃ r, gcdEarly this a = .ok r ∧ SparsePolyZp.Canonical this._p.toNat r ∧
      SparsePolyZp.toPoly this._p.toNat r = normalize (SparsePolyZp.toPoly this._p.toNat a) := by
  unfold gcdEarly
  split
  next h =>
    have hm := Array.getElem_mem_toList (xs := a) h
    have hr := hc.1 a[0] hm
    have hn := hc.2.2 a[0] hm
    have hmod := word_ne_zero hp.out.pos
    let inv := generatedZpInvIR this a[0].2 hmod hn
    have hi := dense_upoly_zp_nmod_inv_ir_correct this a[0].2.val hp.out
      (Nat.pos_of_ne_zero (fun h0 => hn (UInt64.toNat_inj.mp h0))) hr.2
    change inv.val.toNat < this._p.toNat ∧
      Zp.toZMod this._p.toNat inv * Zp.toZMod this._p.toNat a[0].2 = 1 at hi
    have hi' : Zp.Reduced this._p.toNat inv := ⟨hr.1, hi.1⟩
    have hn' : inv.val ≠ 0 := by
      intro hz
      have hbad := hi.2
      simp [Zp.toZMod, hz] at hbad
    rw [dif_pos (And.intro hmod hn)]
    refine ⟨_, rfl, sparseMonicLoop_canonical _ a inv hc hi' hn' this._p.toNat_lt_size, ?_⟩
    have hdeg := sparsePolyZp_toPoly_degree_eq_head _ a hc h
    have hl : (SparsePolyZp.toPoly this._p.toNat a).leadingCoeff =
        Zp.toZMod this._p.toNat a[0].2 := by
      rw [Polynomial.leadingCoeff, Polynomial.natDegree_eq_of_degree_eq_some hdeg]
      exact listSum_coeff_of_mem_chain _ _ _ hc.2.1 hm
    have hc0 : (SparsePolyZp.toPoly this._p.toNat a).leadingCoeff ≠ 0 := by
      rw [hl]
      exact right_ne_zero_of_mul_eq_one hi.2
    rw [sparseMonicLoop_toPoly _ a inv hc hi'.1 hp.out.pos this._p.toNat_lt_size,
      eq_inv_of_mul_eq_one_left hi.2, ← hl, normalize_apply, Polynomial.coe_normUnit, mul_comm]
    congr 2
    simp [normUnit, hc0]
  next h =>
    have he := Array.size_eq_zero_iff.mp (Nat.eq_zero_of_not_pos h)
    exact ⟨a, rfl, hc, by simp [he]⟩

/-- The physical kernel is requested only when both inputs are nonempty. -/
def publicGCD (run : 0 < a.size → 0 < b.size → RawExec SparsePolyZp) : RawExec SparsePolyZp :=
  if hl : 0 < a.size then
    if hr : 0 < b.size then run hl hr else gcdEarly this a
  else gcdEarly this b

variable (ha : SparsePolyZp.Canonical this._p.toNat a)
variable (hb : SparsePolyZp.Canonical this._p.toNat b)

include ha hb in
theorem publicGCD_eq (run : 0 < a.size → 0 < b.size → RawExec SparsePolyZp)
    (hrun : ∀ hl hr, run hl hr = .ok (polynomial_GCD a b)) :
    publicGCD this a b run = strictDDFGCDIR a b := by
  obtain ⟨hc, hv⟩ := Pass8SparseDivision.gcd_refines this._p a b ha hb
  unfold publicGCD strictDDFGCDIR
  split
  · split
    · apply hrun
    next h =>
      obtain ⟨r, he, hcr, hv'⟩ := gcdEarly_refines this a ha
      refine he.trans (congrArg Except.ok
        (SparsePolyZp.toPoly_inj_canonical _ _ _ hcr hc (hv'.trans ?_)))
      have hz := Array.size_eq_zero_iff.mp (Nat.eq_zero_of_not_pos h)
      simpa [hz] using hv.symm
  next h =>
    obtain ⟨r, he, hcr, hv'⟩ := gcdEarly_refines this b hb
    refine he.trans (congrArg Except.ok
      (SparsePolyZp.toPoly_inj_canonical _ _ _ hcr hc (hv'.trans ?_)))
    have hz := Array.size_eq_zero_iff.mp (Nat.eq_zero_of_not_pos h)
    simpa [hz] using hv.symm

include hb in
/-- No physical assumptions are needed for the zero-left DDF/EDF case. -/
theorem gcd_zero_left :
    gcdEarly this b = strictDDFGCDIR #[] b := by
  have he : SparsePolyZp.Canonical this._p.toNat #[] := by
    simp [SparsePolyZp.Canonical, SparsePolyZp.WellFormed_arr, SparsePolyZp.AllReduced]
  exact publicGCD_eq this #[] b he hb (fun _ _ => .error .assertionFailure)
    (fun hl _ => by simp at hl)

include ha hb in
theorem gcd_eq_dense_public
    (workspace : 0 < a.size → 0 < b.size → RawGCDWorkspace this a b) :
    publicGCD this a b (fun hl hr => strictGCDIR this a b (workspace hl hr)) =
      strictDDFGCDIR a b := by
  apply publicGCD_eq this a b ha hb
  intro hl hr
  exact gcd_eq_dense this a b ha hb
    (StrictHensel.sparsePolyZpToPoly_ne_zero_of_canonical_nonempty _ a ha hl)
    (StrictHensel.sparsePolyZpToPoly_ne_zero_of_canonical_nonempty _ b hb hr)
    (workspace hl hr)

def yunOutput (hcfg : DensePreinvConfigured this)
    (workspace : YunRawGCDWorkspace this hcfg a b) : RawExec SparsePolyZp :=
  match yunRawGCDIR this hcfg a b workspace with
  | .error fault => .error fault
  | .ok final =>
    match final.output with
    | none => .error .assertionFailure
    | some result => .ok result

include ha hb in
theorem gcd_eq_yun_public (hcfg : DensePreinvConfigured this)
    (workspace : 0 < a.size → 0 < b.size → YunRawGCDWorkspace this hcfg a b)
    (bounds : 0 < a.size → 0 < b.size →
      sparseDenseLength a < 2 ^ 63 ∧ sparseDenseLength b < 2 ^ 63) :
    publicGCD this a b (fun hl hr => yunOutput this a b hcfg (workspace hl hr)) =
      .ok (polynomial_GCD a b) := by
  apply publicGCD_eq this a b ha hb
  intro hl hr
  obtain ⟨final, hrun, hout⟩ := gcd_eq_yun this a b ha hb
    (StrictHensel.sparsePolyZpToPoly_ne_zero_of_canonical_nonempty _ a ha hl)
    (StrictHensel.sparsePolyZpToPoly_ne_zero_of_canonical_nonempty _ b hb hr)
    hcfg (workspace hl hr) (bounds hl hr).1 (bounds hl hr).2
  simp [yunOutput, hrun, hout]

end Refinement.Pass8Dispatch
