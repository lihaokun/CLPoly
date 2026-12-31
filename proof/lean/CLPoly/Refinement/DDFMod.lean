import CLPoly.Refinement.DDF
import CLPoly.Refinement.Hensel.DivmodVHC

set_option autoImplicit false

namespace Refinement.StrictDDF

open CLPoly.Math
open Polynomial

/-- The fresh-output five-argument sparse division model used by Hensel EEA
also supplies the remainder observed by the source DDF `__upoly_mod` call. -/
theorem sparseMod_refines_modByMonic
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (dividend divisor : SparsePolyZp)
    (hdividendCanonical : SparsePolyZp.Canonical this._p.toNat dividend)
    (hdivisorCanonical : SparsePolyZp.Canonical this._p.toNat divisor)
    (hdivisorNonempty : 0 < divisor.size)
    (hdivisorMonic : (SparsePolyZp.toPoly this._p.toNat divisor).Monic) :
    ∃ quotient remainder,
      StrictHensel.henselDivmodVHCIR this dividend divisor =
        .ok (quotient, remainder) ∧
      SparsePolyZp.Canonical this._p.toNat remainder ∧
      SparsePolyZp.toPoly this._p.toNat remainder =
        SparsePolyZp.toPoly this._p.toNat dividend %ₘ
          SparsePolyZp.toPoly this._p.toNat divisor := by
  rcases StrictHensel.henselDivmodVHCIR_refines this dividend divisor hcfg
    hdividendCanonical hdivisorCanonical hdivisorNonempty with
    ⟨⟨quotient, remainder⟩, hrun, hresult⟩
  have hdegree : (SparsePolyZp.toPoly this._p.toNat remainder).degree <
      (SparsePolyZp.toPoly this._p.toNat divisor).degree := by
    rw [StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
      this._p.toNat divisor hdivisorCanonical hdivisorNonempty]
    by_cases hempty : remainder.size = 0
    · rw [Array.eq_empty_of_size_eq_zero hempty]
      simp [SparsePolyZp.toPoly, listSum]
    · have hnonempty : 0 < remainder.size := Nat.pos_of_ne_zero hempty
      rw [StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
        this._p.toNat remainder hresult.remainderCanonical hnonempty]
      exact_mod_cast hresult.remainderBelow remainder[0]
        (Array.getElem_mem_toList hnonempty)
  refine ⟨quotient, remainder, hrun, hresult.remainderCanonical, ?_⟩
  exact (div_modByMonic_unique (SparsePolyZp.toPoly this._p.toNat quotient)
    (SparsePolyZp.toPoly this._p.toNat remainder) hdivisorMonic
    ⟨by simpa only [add_comm, mul_comm] using hresult.equation, hdegree⟩).2.symm

/-- The Hensel VHC division and the Pass 8 reduction used by DDF both
succeed and return the same concrete remainder on the DDF mod domain. -/
theorem strictModIR_matches_sparseMod
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (dividend divisor : SparsePolyZp)
    (hdividendCanonical : SparsePolyZp.Canonical this._p.toNat dividend)
    (hdivisorCanonical : SparsePolyZp.Canonical this._p.toNat divisor)
    (hdivisorNonempty : 0 < divisor.size)
    (hdivisorMonic : (SparsePolyZp.toPoly this._p.toNat divisor).Monic) :
    ∃ quotient remainder,
      StrictHensel.henselDivmodVHCIR this dividend divisor =
        .ok (quotient, remainder) ∧
      strictModIR dividend divisor = .ok remainder := by
  rcases sparseMod_refines_modByMonic this hcfg dividend divisor
    hdividendCanonical hdivisorCanonical hdivisorNonempty hdivisorMonic with
    ⟨quotient, sparseRemainder, hsparse, hsparseCanonical, hsparsePoly⟩
  rcases strictModIR_refines_modByMonic this._p dividend divisor
    hdividendCanonical hdivisorCanonical hdivisorNonempty hdivisorMonic with
    ⟨pass8Remainder, hpass8, hpass8Canonical, hpass8Poly⟩
  have heq := SparsePolyZp.toPoly_inj_canonical this._p.toNat
    pass8Remainder sparseRemainder hpass8Canonical hsparseCanonical
    (hpass8Poly.trans hsparsePoly.symm)
  exact ⟨quotient, sparseRemainder, hsparse, hpass8.trans (congrArg Except.ok heq)⟩

end Refinement.StrictDDF
