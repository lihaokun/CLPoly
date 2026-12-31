import CLPoly.Refinement.DDF

/-! Exact results of the Pass 8 calls on the domain of the checked physical
implementations. No allocation service is assumed for arbitrary inputs. -/
set_option autoImplicit false

namespace Refinement.Pass8Dispatch
open CLPoly.Math CLPoly.Impl.StrictEuclidRefinement CLPoly.Impl.StrictPolynomialGCDRefinement
open StrictDDF StrictSquarefreeZp

variable (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
variable (a b : SparsePolyZp)
variable (ha : SparsePolyZp.Canonical this._p.toNat a)
variable (hb : SparsePolyZp.Canonical this._p.toNat b)
variable (hna : SparsePolyZp.toPoly this._p.toNat a ≠ 0)
variable (hnb : SparsePolyZp.toPoly this._p.toNat b ≠ 0)

include ha hb hna hnb in
theorem gcd_eq_dense (workspace : RawGCDWorkspace this a b) :
    strictGCDIR this a b workspace = .ok (polynomial_GCD a b) := by
  obtain ⟨result, run, hc, he⟩ := strictGCDIR_refines this a b workspace ha hb hna hnb
  obtain ⟨hc', he'⟩ := Pass8SparseDivision.gcd_refines this._p a b ha hb
  exact run.trans (congrArg Except.ok
    (SparsePolyZp.toPoly_inj_canonical _ _ _ hc hc' (he.trans he'.symm)))

include ha hb hna hnb in
theorem gcd_eq_yun (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (workspace : YunRawGCDWorkspace this hcfg a b)
    (hla : sparseDenseLength a < 2 ^ 63) (hlb : sparseDenseLength b < 2 ^ 63) :
    ∃ final, yunRawGCDIR this hcfg a b workspace = .ok final ∧
      final.output = some (polynomial_GCD a b) := by
  obtain ⟨final, result, run, hout, hc, he⟩ :=
    yunRawGCDWorkspace_succeeds this hcfg a b workspace ha hb hna hnb hla hlb
  obtain ⟨hc', he'⟩ := Pass8SparseDivision.gcd_refines this._p a b ha hb
  exact ⟨final, run, hout.trans (congrArg some
    (SparsePolyZp.toPoly_inj_canonical _ _ _ hc hc' (he.trans he'.symm)))⟩

include ha hb in
theorem quotient_eq_pairVecDivIR
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hne : 0 < b.size) (hm : (SparsePolyZp.toPoly this._p.toNat b).Monic)
    (hd : SparsePolyZp.toPoly this._p.toNat b ∣ SparsePolyZp.toPoly this._p.toNat a) :
    pairVecDivIR this a b =
      .ok (pair_vec_div SparsePolyZp.empty a b (SparsePolyZp.comp a)) := by
  obtain ⟨q, run, hc, he⟩ := pairVecDivIR_refines_divByMonic this a b hcfg ha hb hne hm hd
  obtain ⟨q', run', hc', he'⟩ := strictExactDivIR_refines this._p a b ha hb hne hm
  have eq := SparsePolyZp.toPoly_inj_canonical _ _ _ hc hc' (he.trans he'.symm)
  exact run.trans ((congrArg Except.ok eq).trans run'.symm)

end Refinement.Pass8Dispatch
