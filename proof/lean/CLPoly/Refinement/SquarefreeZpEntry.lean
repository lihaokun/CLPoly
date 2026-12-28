import CLPoly.Generated.StrictSquarefreeZp
import CLPoly.Refinement.Pass8Dispatch

set_option autoImplicit false

namespace Refinement.StrictSquarefreeEntry

open CLPoly.Math
open CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictWordArithmetic
open Refinement.StrictSquarefreeZp

/-- The derivative binding selected by Pass 8 agrees with the checked C++
modular multiplier on canonical inputs. -/
theorem pass8Derivative_eq_derivativeIR
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp) (hcfg : DensePreinvConfigured this)
    (hc : SparsePolyZp.Canonical this._p.toNat f) :
    derivative f = derivativeIR this hcfg.1 f := by
  change SparsePolyZp.derivative f = derivativeIR this hcfg.1 f
  rw [SparsePolyZp.derivative]
  split
  · rename_i hEmpty
    rw [Array.empty_of_isEmpty hEmpty]
    rw [← Array.toList_inj, derivativeIR_toList]
    rfl
  · rename_i hNonempty
    have hs : 0 < f.size := Nat.pos_of_ne_zero
      (fun h => hNonempty (Array.isEmpty_iff_size_eq_zero.mpr h))
    have hprime : f[0]!.2.prime = this._p := by
      rw [getElem!_pos f 0 hs]
      exact UInt64.toNat_inj.mp (hc.1 _ (Array.getElem_mem_toList hs)).1
    dsimp only
    rw [hprime, ← Array.toList_inj, Array.toList_filterMap, derivativeIR_toList]
    apply List.filterMap_congr
    rintro ⟨m, c⟩ hmem
    obtain ⟨hpc, hval⟩ := hc.1 (m, c) hmem
    have hwordPrime : c.prime = this._p := UInt64.toNat_inj.mp hpc
    have hpos := (Fact.out : Nat.Prime this._p.toNat).pos
    have hvalue : ((c.val.toNat * m.deg.toUInt64.toNat) % this._p.toNat).toUInt64 =
        derivativeValueIR this hcfg.1 (m, c) := by
      apply UInt64.toNat_inj.mp
      rw [Nat.toUInt64_eq, UInt64.toNat_ofNat_of_lt'
        ((Nat.mod_lt _ hpos).trans this._p.toNat_lt)]
      unfold derivativeValueIR
      rw [nmod_mul_ir_correct_of_configured this _ _ hcfg hval,
        UInt64.toNat_mod, Nat.mul_mod_mod]
    simp only [derivativeTermIR, beq_iff_eq, hvalue, hwordPrime]

/-- Concrete representation conditions for every recursive invocation of the
generated SQF entry. -/
structure EntryInvariant
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp) : Prop where
  canonical : SparsePolyZp.Canonical this._p.toNat f
  monic : (SparsePolyZp.toPoly this._p.toNat f).Monic
  nonempty : 0 < f.size
  positive : 0 < (SparsePolyZp.toPoly this._p.toNat f).natDegree
  denseBound : sparseDenseLength f < 2 ^ 63

noncomputable def sourceYunC
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (source : SparsePolyZp) :
    Polynomial (ZMod this._p.toNat) :=
  normalize (EuclideanDomain.gcd
    (SparsePolyZp.toPoly this._p.toNat source)
    (Polynomial.derivative (SparsePolyZp.toPoly this._p.toNat source)))

noncomputable def sourceYunTarget
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (source : SparsePolyZp) :
    List (Polynomial (ZMod this._p.toNat) × Nat) ×
      Polynomial (ZMod this._p.toNat) :=
  let c := sourceYunC this source
  if hc : c ≠ 0 then
    yunLoop (normalize (SparsePolyZp.toPoly this._p.toNat source /ₘ c))
      c 1 [] hc
  else
    ([], c)

/-- Local representation and machine-word invariant for the generated Yun
state.  Semantic accumulator fields will be added when the loop simulation is
connected; these fields already suffice to execute every raw primitive. -/
structure YunInvariant
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (source : SparsePolyZp) (multiplicity : UInt64) (w c : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) : Prop where
  wCanonical : SparsePolyZp.Canonical this._p.toNat w
  cCanonical : SparsePolyZp.Canonical this._p.toNat c
  wMonic : (SparsePolyZp.toPoly this._p.toNat w).Monic
  cMonic : (SparsePolyZp.toPoly this._p.toNat c).Monic
  wBound : sparseDenseLength w < 2 ^ 63
  cBound : sparseDenseLength c < 2 ^ 63
  multiplicityBudget : multiplicity.toNat +
      Generated.StrictSquarefreeZp.squarefreeMeasure w +
      Generated.StrictSquarefreeZp.squarefreeMeasure c < UInt64.size
  resultCanonical : ∀ item ∈ result.toList,
    SparsePolyZp.Canonical this._p.toNat item.1
  semanticContinuation :
    yunLoop (SparsePolyZp.toPoly this._p.toNat w)
        (SparsePolyZp.toPoly this._p.toNat c) multiplicity.toNat
        (toPolyList result this._p.toNat) cMonic.ne_zero =
      sourceYunTarget this source
  targetDerivativeZero :
    Polynomial.derivative (sourceYunTarget this source).2 = 0
  targetDegreeLeSource :
    (sourceYunTarget this source).2.natDegree ≤
      (SparsePolyZp.toPoly this._p.toNat source).natDegree

/-- Project the sparse result of the checked C++ make-monic entry. -/
def makeMonicRawIR (_this : DenseUPolyZp) (f : SparsePolyZp) :
    RawExec SparsePolyZp :=
  StrictDDF.strictMakeMonicIR f

/-- On the monic states used by SQF, the projected generated make-monic call
returns the same concrete sparse array. -/
theorem makeMonicRawIR_eq_of_monic
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp)
    (hcanonical : SparsePolyZp.Canonical this._p.toNat f)
    (hnonempty : 0 < f.size)
    (hmonic : (SparsePolyZp.toPoly this._p.toNat f).Monic) :
    makeMonicRawIR this f = .ok f :=
  StrictDDF.strictMakeMonicIR_eq_of_monic this f hcanonical hnonempty hmonic

/-- The generated derivative-zero transition is justified by the outputs of
the actual p-th-root and make-monic executions. -/
private theorem rootRun_eq (this : DenseUPolyZp) (f root : SparsePolyZp)
    (hroot : extractPthRootIR f = .ok root)
    (hmonic : makeMonicRawIR this root = .ok root) :
    Generated.StrictSquarefreeZp.pass8RootRun f = .ok root := by
  unfold extractPthRootIR at hroot
  rw [Generated.StrictSquarefreeZp.pass8RootRun, hroot]
  exact hmonic

private theorem pass8RootMonic_eq (this : DenseUPolyZp) (f root : SparsePolyZp)
    (ok : (Generated.StrictSquarefreeZp.pass8RootRun f).isOk = true)
    (hroot : extractPthRootIR f = .ok root)
    (hmonic : makeMonicRawIR this root = .ok root) :
    Generated.StrictSquarefreeZp.pass8RootMonic f ok = root := by
  unfold Generated.StrictSquarefreeZp.pass8RootMonic
  generalize hx : Generated.StrictSquarefreeZp.pass8RootRun f = x at ok ⊢
  rw [rootRun_eq this f root hroot hmonic] at hx
  subst x
  rfl

theorem derivativeZeroStep
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (f : SparsePolyZp)
    (hinvariant : EntryInvariant this f)
    (hderivative : (derivativeIR this hcfg.1 f).isEmpty = true)
    : ∃ ok : (Generated.StrictSquarefreeZp.pass8RootRun f).isOk = true,
      EntryInvariant this (Generated.StrictSquarefreeZp.pass8RootMonic f ok) ∧
      Generated.StrictSquarefreeZp.squarefreeMeasure (Generated.StrictSquarefreeZp.pass8RootMonic f ok) <
        Generated.StrictSquarefreeZp.squarefreeMeasure f := by
  have hdegreeWord : ∀ term ∈ f.toList, term.1.deg < UInt64.size := by
    intro term hterm
    obtain ⟨index, hindex, htermEq⟩ := List.mem_iff_getElem.mp hterm
    have hi : index < f.size := by simpa using hindex
    have heq : f[index] = term := by
      rw [← Array.getElem_toList hi]
      exact htermEq
    rw [← heq]
    exact lt_trans (Nat.lt_trans
      (sparse_degree_lt_denseLength this._p.toNat f hinvariant.canonical
        index hi) hinvariant.denseBound) (by norm_num [UInt64.size])
  have hderivativeEq : derivativeIR this hcfg.1 f = #[] := by
    have hsize : (derivativeIR this hcfg.1 f).size = 0 := by
      simpa [Array.isEmpty] using hderivative
    exact Array.size_eq_zero_iff.mp hsize
  have hderivativeSemantic : Polynomial.derivative
      (SparsePolyZp.toPoly this._p.toNat f) = 0 :=
    (derivativeIR_eq_empty_iff this f hcfg hinvariant.canonical
      hdegreeWord).mp hderivativeEq
  rcases sqfDerivativeZeroIR_prepares_recursive_call this hcfg f
      hinvariant.canonical hinvariant.monic hinvariant.nonempty
      hinvariant.positive hinvariant.denseBound hderivativeSemantic with
    ⟨preparedRoot, hpreparedRun, hrootCanonical, hrootSemantic,
      hrootMonic, hpreparedMonic, hmeasure, hrootBound, _⟩
  have hpreparedProjected : makeMonicRawIR this preparedRoot =
      .ok preparedRoot := by
    exact makeMonicRawIR_eq_of_monic this preparedRoot hrootCanonical
      (sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat preparedRoot hrootMonic.ne_zero)
      hrootMonic
  have ok : (Generated.StrictSquarefreeZp.pass8RootRun f).isOk = true := by
    rw [rootRun_eq this f preparedRoot hpreparedRun hpreparedProjected]
    rfl
  refine ⟨ok, ?_⟩
  rw [pass8RootMonic_eq this f preparedRoot ok hpreparedRun hpreparedProjected]
  have hrootPositive :
      0 < (SparsePolyZp.toPoly this._p.toNat preparedRoot).natDegree := by
    have hp := (Fact.out : Nat.Prime this._p.toNat)
    have hexpand := Polynomial.expand_contract this._p.toNat
      hderivativeSemantic hp.ne_zero
    have hdegree :
        (SparsePolyZp.toPoly this._p.toNat f).natDegree =
          (SparsePolyZp.toPoly this._p.toNat preparedRoot).natDegree *
            this._p.toNat := by
      rw [hrootSemantic, ← Polynomial.natDegree_expand
        (R := ZMod this._p.toNat) (p := this._p.toNat), hexpand]
    by_contra hnot
    have hzero :
        (SparsePolyZp.toPoly this._p.toNat preparedRoot).natDegree = 0 :=
      Nat.eq_zero_of_not_pos hnot
    rw [hzero, zero_mul] at hdegree
    have hfPositive := hinvariant.positive
    rw [hdegree] at hfPositive
    omega
  exact ⟨⟨hrootCanonical, hrootMonic,
    sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat preparedRoot
      hrootMonic.ne_zero,
    hrootPositive, hrootBound⟩, by simpa using hmeasure⟩

private theorem pass8YunDivisions_refine
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : DensePreinvConfigured this)
    (w c y : SparsePolyZp)
    (hwCanonical : SparsePolyZp.Canonical this._p.toNat w)
    (hcCanonical : SparsePolyZp.Canonical this._p.toNat c)
    (hyCanonical : SparsePolyZp.Canonical this._p.toNat y)
    (hwNonzero : SparsePolyZp.toPoly this._p.toNat w ≠ 0)
    (hySemantic : SparsePolyZp.toPoly this._p.toNat y = normalize
      (EuclideanDomain.gcd (SparsePolyZp.toPoly this._p.toNat w)
        (SparsePolyZp.toPoly this._p.toNat c))) :
    ∃ z cNext,
      StrictDDF.strictExactDivIR w y = .ok z ∧
      StrictDDF.strictExactDivIR c y = .ok cNext ∧
      SparsePolyZp.Canonical this._p.toNat z ∧
      SparsePolyZp.Canonical this._p.toNat cNext ∧
      SparsePolyZp.normalization z = z ∧
      SparsePolyZp.normalization cNext = cNext ∧
      SparsePolyZp.toPoly this._p.toNat z =
        SparsePolyZp.toPoly this._p.toNat w /ₘ
          SparsePolyZp.toPoly this._p.toNat y ∧
      SparsePolyZp.toPoly this._p.toNat cNext =
        SparsePolyZp.toPoly this._p.toNat c /ₘ
          SparsePolyZp.toPoly this._p.toNat y := by
  rcases rawGCDOutput_yun_invariants this._p.toNat w c y hwNonzero
      hySemantic with ⟨hySize, hyMonic, hyDvdW, hyDvdC⟩
  rcases pairVecDivIR_refines_divByMonic this w y hcfg hwCanonical
      hyCanonical hySize hyMonic hyDvdW with
    ⟨z, hzRun, hzCanonical, hzSemantic⟩
  rcases pairVecDivIR_refines_divByMonic this c y hcfg hcCanonical
      hyCanonical hySize hyMonic hyDvdC with
    ⟨cNext, hcRun, hcNextCanonical, hcNextSemantic⟩
  rw [Pass8Dispatch.quotient_eq_pairVecDivIR this w y hwCanonical hyCanonical
    hcfg hySize hyMonic hyDvdW] at hzRun
  rw [Pass8Dispatch.quotient_eq_pairVecDivIR this c y hcCanonical hyCanonical
    hcfg hySize hyMonic hyDvdC] at hcRun
  exact ⟨z, cNext, hzRun, hcRun, hzCanonical, hcNextCanonical,
    sparsePolyZp_normalization_eq_of_canonical this._p.toNat z hzCanonical,
    sparsePolyZp_normalization_eq_of_canonical this._p.toNat cNext
      hcNextCanonical,
    hzSemantic, hcNextSemantic⟩

/-- Build the initial Yun invariant from the actual sparse GCD and quotient.
The quotient is identified with the checked four-argument division call. -/
private theorem pass8SqfPreparesYun
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp)
    (hcanonical : SparsePolyZp.Canonical this._p.toNat source)
    (hmonic : (SparsePolyZp.toPoly this._p.toNat source).Monic)
    (hnonempty : 0 < source.size)
    (hbound : sparseDenseLength source < 2 ^ 63) :
    let derivative := derivativeIR this hcfg.1 source
    ∃ c w,
      StrictDDF.strictDDFGCDIR source derivative = .ok c ∧
      StrictDDF.strictExactDivIR source c = .ok w ∧
      SparsePolyZp.normalization w = w ∧
      SparsePolyZp.Canonical this._p.toNat c ∧
      SparsePolyZp.Canonical this._p.toNat w ∧
      (SparsePolyZp.toPoly this._p.toNat c).Monic ∧
      (SparsePolyZp.toPoly this._p.toNat w).Monic ∧
      sparseDenseLength c < 2 ^ 63 ∧
      sparseDenseLength w < 2 ^ 63 ∧
      1 + Generated.squarefreeMeasure w +
        Generated.squarefreeMeasure c < UInt64.size ∧
      SparsePolyZp.toPoly this._p.toNat c = normalize
        (EuclideanDomain.gcd (SparsePolyZp.toPoly this._p.toNat source)
          (Polynomial.derivative
            (SparsePolyZp.toPoly this._p.toNat source))) ∧
      SparsePolyZp.toPoly this._p.toNat w = normalize
        (SparsePolyZp.toPoly this._p.toNat source /ₘ
          SparsePolyZp.toPoly this._p.toNat c) := by
  dsimp only
  have hdegreeWord : ∀ term ∈ source.toList, term.1.deg < UInt64.size := by
    intro term hterm
    obtain ⟨index, hidx, htermEq⟩ := List.mem_iff_getElem.mp hterm
    have hi : index < source.size := by simpa using hidx
    have htermArray : source[index] = term := by
      rw [← Array.getElem_toList hi]
      exact htermEq
    rw [← htermArray]
    exact lt_trans (lt_trans
      (sparse_degree_lt_denseLength this._p.toNat source hcanonical index hi) hbound)
      (by norm_num [UInt64.size])
  let derivative := derivativeIR this hcfg.1 source
  have hderivativeSemantic : SparsePolyZp.toPoly this._p.toNat derivative =
      Polynomial.derivative (SparsePolyZp.toPoly this._p.toNat source) :=
    derivativeIR_toPoly this source hcfg hcanonical hdegreeWord
  obtain ⟨c, hgcdRun, hcCanonical, hcSemanticRaw⟩ :=
    StrictDDF.strictDDFGCDIR_refines this._p source derivative
      hcanonical (derivativeIR_canonical this source hcfg hcanonical)
  have hcSemantic : SparsePolyZp.toPoly this._p.toNat c = normalize
      (EuclideanDomain.gcd (SparsePolyZp.toPoly this._p.toNat source)
        (Polynomial.derivative
          (SparsePolyZp.toPoly this._p.toNat source))) := by
    rw [hcSemanticRaw, hderivativeSemantic]
  rcases rawGCDOutput_yun_invariants this._p.toNat source derivative c
      hmonic.ne_zero hcSemanticRaw with ⟨hcSize, hcMonic, hcDvdSource, _⟩
  rcases pairVecDivIR_refines_divByMonic this source c hcfg hcanonical
      hcCanonical hcSize hcMonic hcDvdSource with
    ⟨w, hwRun, hwCanonical, hwSemanticRaw⟩
  have hwMonic : (SparsePolyZp.toPoly this._p.toNat w).Monic := by
    rw [hwSemanticRaw]
    exact divByMonic_monic_of_monic_of_dvd
      (SparsePolyZp.toPoly this._p.toNat source)
      (SparsePolyZp.toPoly this._p.toNat c) hmonic hcMonic hcDvdSource
  have hwSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat w
    hwMonic.ne_zero
  have hcBound : sparseDenseLength c < 2 ^ 63 := by
    have hcDegree : (SparsePolyZp.toPoly this._p.toNat c).natDegree ≤
        (SparsePolyZp.toPoly this._p.toNat source).natDegree :=
      Polynomial.natDegree_le_of_dvd hcDvdSource hmonic.ne_zero
    rcases sparseDenseLength_eq_squarefreeMeasure_eq_natDegree_succ
      this._p.toNat source hcanonical hnonempty with ⟨hsourceLength, _⟩
    rcases sparseDenseLength_eq_squarefreeMeasure_eq_natDegree_succ
      this._p.toNat c hcCanonical hcSize with ⟨hcLength, hcMeasure⟩
    rw [hsourceLength] at hbound
    rw [hcLength, hcMeasure]
    omega
  have hwBound := yunQuotient_sparseDenseLength_bound this source c w
    hcanonical hwCanonical hnonempty hwMonic hcMonic hwSemanticRaw hbound
  have hwSemantic : SparsePolyZp.toPoly this._p.toNat w = normalize
      (SparsePolyZp.toPoly this._p.toNat source /ₘ
        SparsePolyZp.toPoly this._p.toNat c) := by
    rw [← hwSemanticRaw, hwMonic.normalize_eq_self]
  have hbudget : 1 + Generated.squarefreeMeasure w +
      Generated.squarefreeMeasure c < UInt64.size := by
    have hcDegree : (SparsePolyZp.toPoly this._p.toNat c).natDegree ≤
        (SparsePolyZp.toPoly this._p.toNat source).natDegree :=
      Polynomial.natDegree_le_of_dvd hcDvdSource hmonic.ne_zero
    have hdegreeSum :
        (SparsePolyZp.toPoly this._p.toNat w).natDegree +
          (SparsePolyZp.toPoly this._p.toNat c).natDegree =
        (SparsePolyZp.toPoly this._p.toNat source).natDegree := by
      rw [hwSemanticRaw, Polynomial.natDegree_divByMonic _ hcMonic]
      omega
    rw [generated_squarefreeMeasure_eq_natDegree_succ this._p.toNat w
        hwCanonical hwSize,
      generated_squarefreeMeasure_eq_natDegree_succ this._p.toNat c
        hcCanonical hcSize]
    rcases sparseDenseLength_eq_squarefreeMeasure_eq_natDegree_succ
      this._p.toNat source hcanonical hnonempty with ⟨hsourceLength,
        hsourceMeasure⟩
    rw [hsourceLength, hsourceMeasure] at hbound
    have hhalf : 2 ^ 63 + 2 < UInt64.size := by norm_num [UInt64.size]
    omega
  rw [Pass8Dispatch.quotient_eq_pairVecDivIR this source c hcanonical hcCanonical
    hcfg hcSize hcMonic hcDvdSource] at hwRun
  exact ⟨c, w, hgcdRun, hwRun,
    sparsePolyZp_normalization_eq_of_canonical this._p.toNat w hwCanonical,
    hcCanonical, hwCanonical, hcMonic, hwMonic, hcBound, hwBound, hbudget,
    hcSemantic, hwSemantic⟩

/-- The nonzero-derivative prefix constructs the initial generated Yun state
from the actual raw GCD and exact-division outputs. -/
theorem yunInitial
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (f derivativeOut c wRaw : SparsePolyZp)
    (hinvariant : EntryInvariant this f)
    (hderivativeOut : derivativeOut = derivativeIR this hcfg.1 f)
    (hgcd : StrictDDF.strictDDFGCDIR f derivativeOut = .ok c)
    (hdiv : StrictDDF.strictExactDivIR f c = .ok wRaw) :
    YunInvariant this f 1 wRaw.normalization c #[] := by
  subst derivativeOut
  rcases pass8SqfPreparesYun this hcfg f
      hinvariant.canonical hinvariant.monic hinvariant.nonempty
      hinvariant.denseBound with
    ⟨preparedC, preparedW, hprojectedGCD, hpreparedDiv,
      hpreparedNorm, hcCanonical, hwCanonical, hcMonic, hwMonic,
      hcBound, hwBound, hbudget, hcSemantic, hwSemantic⟩
  have hcEq : c = preparedC :=
    Except.ok.inj (hgcd.symm.trans hprojectedGCD)
  subst c
  have hwEq : wRaw = preparedW :=
    Except.ok.inj (hdiv.symm.trans hpreparedDiv)
  subst wRaw
  rw [hpreparedNorm]
  let target := yunLoop
    (SparsePolyZp.toPoly this._p.toNat preparedW)
    (SparsePolyZp.toPoly this._p.toNat preparedC) 1 [] hcMonic.ne_zero
  have htargetDerivative : Polynomial.derivative target.2 = 0 := by
    have hraw := yunLoop_sqf_remainder_derivative_zero
      (SparsePolyZp.toPoly this._p.toNat f) hinvariant.monic.ne_zero
      (by rw [← hcSemantic]; exact hcMonic.ne_zero)
    simpa [target, hcSemantic, hwSemantic] using hraw
  have hcDvdSource : SparsePolyZp.toPoly this._p.toNat preparedC ∣
      SparsePolyZp.toPoly this._p.toNat f := by
    rw [hcSemantic]
    exact normalize_dvd_iff.mpr (EuclideanDomain.gcd_dvd_left _ _)
  have htargetDegree : target.2.natDegree ≤
      (SparsePolyZp.toPoly this._p.toNat f).natDegree :=
    (yunLoop_c_natDegree_le
      (SparsePolyZp.toPoly this._p.toNat preparedW)
      (SparsePolyZp.toPoly this._p.toNat preparedC) 1 []
      hcMonic.ne_zero).trans
      (Polynomial.natDegree_le_of_dvd hcDvdSource hinvariant.monic.ne_zero)
  have hsourceTarget : sourceYunTarget this f = target := by
    rw [sourceYunTarget, dif_pos (by
      unfold sourceYunC
      rw [← hcSemantic]
      exact hcMonic.ne_zero)]
    simp only [sourceYunC]
    simpa only [← hcSemantic, ← hwSemantic] using (show
      yunLoop (SparsePolyZp.toPoly this._p.toNat preparedW)
        (SparsePolyZp.toPoly this._p.toNat preparedC) 1 []
          hcMonic.ne_zero = target from rfl)
  refine ⟨hwCanonical, hcCanonical, hwMonic, hcMonic, hwBound, hcBound,
    ?_, ?_, ?_, ?_, ?_⟩
  · simpa using hbudget
  · intro item hitem
    simp at hitem
  · rw [hsourceTarget]
    simp [target]
  · rw [hsourceTarget]
    exact htargetDerivative
  · rw [hsourceTarget]
    exact htargetDegree

/-- Common semantic and machine payload of one generated Yun body.  Every
property is derived after identifying the actual raw GCD/division outputs. -/
theorem yunRawStep_prepares
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp) (multiplicity : UInt64) (w c : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64))
    (y zRaw cRaw : SparsePolyZp)
    (hinvariant : YunInvariant this source multiplicity w c result)
    (hguard : (!w.isEmpty && get_deg w > 0) = true)
    (hgcd : StrictDDF.strictDDFGCDIR w c = .ok y)
    (hz : StrictDDF.strictExactDivIR w y = .ok zRaw)
    (hc : StrictDDF.strictExactDivIR c y = .ok cRaw) :
    SparsePolyZp.Canonical this._p.toNat y ∧
      SparsePolyZp.Canonical this._p.toNat zRaw ∧
      SparsePolyZp.Canonical this._p.toNat cRaw ∧
      zRaw.normalization = zRaw ∧
      cRaw.normalization = cRaw ∧
      (SparsePolyZp.toPoly this._p.toNat y).Monic ∧
      (SparsePolyZp.toPoly this._p.toNat zRaw).Monic ∧
      (SparsePolyZp.toPoly this._p.toNat cRaw).Monic ∧
      sparseDenseLength y < 2 ^ 63 ∧
      sparseDenseLength cRaw < 2 ^ 63 ∧
      Generated.StrictSquarefreeZp.squarefreeMeasure y +
          Generated.StrictSquarefreeZp.squarefreeMeasure cRaw <
        Generated.StrictSquarefreeZp.squarefreeMeasure w +
          Generated.StrictSquarefreeZp.squarefreeMeasure c ∧
      (multiplicity + 1).toNat = multiplicity.toNat + 1 ∧
      (multiplicity + 1).toNat +
          Generated.StrictSquarefreeZp.squarefreeMeasure y +
          Generated.StrictSquarefreeZp.squarefreeMeasure cRaw <
        UInt64.size ∧
      SparsePolyZp.toPoly this._p.toNat y = normalize
        (EuclideanDomain.gcd (SparsePolyZp.toPoly this._p.toNat w)
          (SparsePolyZp.toPoly this._p.toNat c)) ∧
      SparsePolyZp.toPoly this._p.toNat zRaw =
        SparsePolyZp.toPoly this._p.toNat w /ₘ
          SparsePolyZp.toPoly this._p.toNat y ∧
      SparsePolyZp.toPoly this._p.toNat cRaw =
        SparsePolyZp.toPoly this._p.toNat c /ₘ
          SparsePolyZp.toPoly this._p.toNat y := by
  have hwSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat w
    hinvariant.wMonic.ne_zero
  have hcSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat c
    hinvariant.cMonic.ne_zero
  have hwHeadBound : w[0].1.deg < 2 ^ 63 := by
    have hdense : sparseDenseLength w = w[0].1.deg + 1 := by
      simp [sparseDenseLength, hwSize]
    have hwBound := hinvariant.wBound
    rw [hdense] at hwBound
    omega
  have hwPositive := (generated_yun_guard_eq_true_iff this._p.toNat w
    hinvariant.wCanonical hwSize hwHeadBound).mp hguard
  rcases StrictDDF.strictDDFGCDIR_refines this._p w c hinvariant.wCanonical
      hinvariant.cCanonical with
    ⟨preparedY, hpreparedGCD, hyCanonical, hySemantic⟩
  have hyEq : y = preparedY :=
    Except.ok.inj (hgcd.symm.trans hpreparedGCD)
  subst y
  rcases rawGCDOutput_yun_invariants this._p.toNat w c preparedY
      hinvariant.wMonic.ne_zero hySemantic with
    ⟨hySize, hyMonic, hyDvdW, hyDvdC⟩
  rcases pass8YunDivisions_refine this hcfg w c preparedY
      hinvariant.wCanonical hinvariant.cCanonical hyCanonical
      hinvariant.wMonic.ne_zero hySemantic with
    ⟨preparedZ, preparedC, hpreparedZ, hpreparedC, hzCanonical,
      hcCanonical, hzNorm, hcNorm, hzSemantic, hcSemantic⟩
  have hzEq : zRaw = preparedZ :=
    Except.ok.inj (hz.symm.trans hpreparedZ)
  subst zRaw
  have hcEq : cRaw = preparedC :=
    Except.ok.inj (hc.symm.trans hpreparedC)
  subst cRaw
  have hzMonic :
      (SparsePolyZp.toPoly this._p.toNat preparedZ).Monic := by
    rw [hzSemantic]
    exact divByMonic_monic_of_monic_of_dvd
      (SparsePolyZp.toPoly this._p.toNat w)
      (SparsePolyZp.toPoly this._p.toNat preparedY) hinvariant.wMonic
      hyMonic hyDvdW
  have hcMonic :
      (SparsePolyZp.toPoly this._p.toNat preparedC).Monic := by
    rw [hcSemantic]
    exact divByMonic_monic_of_monic_of_dvd
      (SparsePolyZp.toPoly this._p.toNat c)
      (SparsePolyZp.toPoly this._p.toNat preparedY) hinvariant.cMonic
      hyMonic hyDvdC
  have hdecrease := yunNext_generatedMeasure_lt this w c preparedY
    preparedC hinvariant.wCanonical hinvariant.cCanonical hyCanonical
    hcCanonical hwSize hcSize hwPositive hinvariant.cMonic hyMonic hyDvdC
    hcSemantic
  have hnextBounds := yunNext_sparseDenseLength_bounds this w c preparedY
    preparedC hinvariant.wCanonical hinvariant.cCanonical hyCanonical
    hcCanonical hwSize hcSize hinvariant.wMonic hinvariant.cMonic hyMonic
    hyDvdW hyDvdC hcSemantic hinvariant.wBound hinvariant.cBound
  have hnextBudget := yunMultiplicityBudget_step multiplicity
    (Generated.squarefreeMeasure w + Generated.squarefreeMeasure c)
    (Generated.squarefreeMeasure preparedY +
      Generated.squarefreeMeasure preparedC) hdecrease (by
        simpa [Nat.add_assoc] using hinvariant.multiplicityBudget)
  exact ⟨hyCanonical, hzCanonical, hcCanonical, hzNorm, hcNorm, hyMonic,
    hzMonic, hcMonic, hnextBounds.1, hnextBounds.2, by simpa using hdecrease,
    hnextBudget.1, by simpa [Nat.add_assoc] using hnextBudget.2,
    hySemantic, hzSemantic, hcSemantic⟩

theorem yunFactorStep
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp) (multiplicity : UInt64) (w c : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64))
    (y zRaw zMonic cRaw : SparsePolyZp)
    (hinvariant : YunInvariant this source multiplicity w c result)
    (hguard : (!w.isEmpty && get_deg w > 0) = true)
    (hgcd : StrictDDF.strictDDFGCDIR w c = .ok y)
    (hz : StrictDDF.strictExactDivIR w y = .ok zRaw)
    (_hzGuard : (!zRaw.normalization.isEmpty &&
      get_deg zRaw.normalization > 0) = true)
    (hmonic : makeMonicRawIR this zRaw.normalization = .ok zMonic)
    (hc : StrictDDF.strictExactDivIR c y = .ok cRaw) :
    YunInvariant this source (multiplicity + 1) y cRaw.normalization
        (result.push (zMonic, multiplicity)) ∧
      Generated.StrictSquarefreeZp.squarefreeMeasure y +
          Generated.StrictSquarefreeZp.squarefreeMeasure cRaw.normalization <
        Generated.StrictSquarefreeZp.squarefreeMeasure w +
          Generated.StrictSquarefreeZp.squarefreeMeasure c := by
  rcases yunRawStep_prepares this hcfg source multiplicity w c result y
      zRaw cRaw hinvariant hguard hgcd hz hc with
    ⟨hyCanonical, hzCanonical, hcCanonical, hzNorm, hcNorm, hyMonic,
      hzMonic, hcMonic, hyBound, hcBound, hdecrease, hincrement,
      hbudget, hySemantic, hzSemantic, hcSemantic⟩
  have hzSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat zRaw
    hzMonic.ne_zero
  have hsameMonic : makeMonicRawIR this zRaw.normalization = .ok zRaw := by
    rw [hzNorm]
    exact makeMonicRawIR_eq_of_monic this zRaw hzCanonical hzSize hzMonic
  have hzMonicEq : zMonic = zRaw :=
    Except.ok.inj (hmonic.symm.trans hsameMonic)
  subst zMonic
  have hwSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat w
    hinvariant.wMonic.ne_zero
  have hwHeadBound : w[0].1.deg < 2 ^ 63 := by
    have hdense : sparseDenseLength w = w[0].1.deg + 1 := by
      simp [sparseDenseLength, hwSize]
    have hwBound := hinvariant.wBound
    rw [hdense] at hwBound
    omega
  have hwPositive := (generated_yun_guard_eq_true_iff this._p.toNat w
    hinvariant.wCanonical hwSize hwHeadBound).mp hguard
  have hzBound := yunQuotient_sparseDenseLength_bound this w y zRaw
    hinvariant.wCanonical hzCanonical hwSize hzMonic hyMonic hzSemantic
    hinvariant.wBound
  have hzGuard : (!zRaw.isEmpty && get_deg zRaw > 0) = true := by
    simpa [hzNorm] using _hzGuard
  have hnextList := yunNextResult_toPolyList this result zRaw multiplicity
    hzCanonical hzMonic hzBound
  simp only [hzGuard, if_pos] at hnextList
  have hzConcrete : SparsePolyZp.toPoly this._p.toNat zRaw = normalize
      (SparsePolyZp.toPoly this._p.toNat w /ₘ
        SparsePolyZp.toPoly this._p.toNat y) := by
    rw [← hzSemantic, hzMonic.normalize_eq_self]
  have hcConcrete : SparsePolyZp.toPoly this._p.toNat cRaw = normalize
      (SparsePolyZp.toPoly this._p.toNat c /ₘ
        SparsePolyZp.toPoly this._p.toNat y) := by
    rw [← hcSemantic, hcMonic.normalize_eq_self]
  have hloopStep := yunLoop_eq_concrete_step
    (SparsePolyZp.toPoly this._p.toNat w)
    (SparsePolyZp.toPoly this._p.toNat c)
    (SparsePolyZp.toPoly this._p.toNat y)
    (SparsePolyZp.toPoly this._p.toNat zRaw)
    (SparsePolyZp.toPoly this._p.toNat cRaw) multiplicity.toNat
    (toPolyList result this._p.toNat) hinvariant.cMonic.ne_zero
    hcMonic.ne_zero hwPositive hySemantic hzConcrete hcConcrete
  rw [← hnextList, ← hincrement] at hloopStep
  have hcontinuation : yunLoop (SparsePolyZp.toPoly this._p.toNat y)
      (SparsePolyZp.toPoly this._p.toNat cRaw)
      (multiplicity + 1).toNat
      (toPolyList (result.push (zRaw, multiplicity)) this._p.toNat)
      hcMonic.ne_zero =
        sourceYunTarget this source :=
    hloopStep.symm.trans hinvariant.semanticContinuation
  rw [hcNorm]
  refine ⟨⟨hyCanonical, hcCanonical, hyMonic, hcMonic, hyBound, hcBound,
    ?_, ?_, ?_, hinvariant.targetDerivativeZero,
      hinvariant.targetDegreeLeSource⟩, ?_⟩
  · simpa [Nat.add_assoc] using hbudget
  · intro item hitem
    rw [Array.toList_push] at hitem
    rcases List.mem_append.mp hitem with hprevious | hlast
    · exact hinvariant.resultCanonical item hprevious
    · simp at hlast
      subst item
      exact hzCanonical
  · simpa [hcNorm] using hcontinuation
  · simpa using hdecrease

theorem yunNoFactorStep
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp) (multiplicity : UInt64) (w c : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64))
    (y zRaw cRaw : SparsePolyZp)
    (hinvariant : YunInvariant this source multiplicity w c result)
    (hguard : (!w.isEmpty && get_deg w > 0) = true)
    (hgcd : StrictDDF.strictDDFGCDIR w c = .ok y)
    (hz : StrictDDF.strictExactDivIR w y = .ok zRaw)
    (_hzGuard : (!zRaw.normalization.isEmpty &&
      get_deg zRaw.normalization > 0) = false)
    (hc : StrictDDF.strictExactDivIR c y = .ok cRaw) :
    YunInvariant this source (multiplicity + 1) y cRaw.normalization result ∧
      Generated.StrictSquarefreeZp.squarefreeMeasure y +
          Generated.StrictSquarefreeZp.squarefreeMeasure cRaw.normalization <
        Generated.StrictSquarefreeZp.squarefreeMeasure w +
          Generated.StrictSquarefreeZp.squarefreeMeasure c := by
  rcases yunRawStep_prepares this hcfg source multiplicity w c result y
      zRaw cRaw hinvariant hguard hgcd hz hc with
    ⟨hyCanonical, hzCanonical, hcCanonical, hzNorm, hcNorm, hyMonic,
      hzMonic, hcMonic,
      hyBound, hcBound, hdecrease, hincrement, hbudget, hySemantic,
      hzSemantic, hcSemantic⟩
  have hwSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat w
    hinvariant.wMonic.ne_zero
  have hwHeadBound : w[0].1.deg < 2 ^ 63 := by
    have hdense : sparseDenseLength w = w[0].1.deg + 1 := by
      simp [sparseDenseLength, hwSize]
    have hwBound := hinvariant.wBound
    rw [hdense] at hwBound
    omega
  have hwPositive := (generated_yun_guard_eq_true_iff this._p.toNat w
    hinvariant.wCanonical hwSize hwHeadBound).mp hguard
  have hzBound := yunQuotient_sparseDenseLength_bound this w y zRaw
    hinvariant.wCanonical hzCanonical hwSize hzMonic hyMonic hzSemantic
    hinvariant.wBound
  have hzGuard : (!zRaw.isEmpty && get_deg zRaw > 0) = false := by
    simpa [hzNorm] using _hzGuard
  have hnextList := yunNextResult_toPolyList this result zRaw multiplicity
    hzCanonical hzMonic hzBound
  simp only [hzGuard] at hnextList
  have hzConcrete : SparsePolyZp.toPoly this._p.toNat zRaw = normalize
      (SparsePolyZp.toPoly this._p.toNat w /ₘ
        SparsePolyZp.toPoly this._p.toNat y) := by
    rw [← hzSemantic, hzMonic.normalize_eq_self]
  have hcConcrete : SparsePolyZp.toPoly this._p.toNat cRaw = normalize
      (SparsePolyZp.toPoly this._p.toNat c /ₘ
        SparsePolyZp.toPoly this._p.toNat y) := by
    rw [← hcSemantic, hcMonic.normalize_eq_self]
  have hloopStep := yunLoop_eq_concrete_step
    (SparsePolyZp.toPoly this._p.toNat w)
    (SparsePolyZp.toPoly this._p.toNat c)
    (SparsePolyZp.toPoly this._p.toNat y)
    (SparsePolyZp.toPoly this._p.toNat zRaw)
    (SparsePolyZp.toPoly this._p.toNat cRaw) multiplicity.toNat
    (toPolyList result this._p.toNat) hinvariant.cMonic.ne_zero
    hcMonic.ne_zero hwPositive hySemantic hzConcrete hcConcrete
  rw [← hnextList, ← hincrement] at hloopStep
  have hcontinuation : yunLoop (SparsePolyZp.toPoly this._p.toNat y)
      (SparsePolyZp.toPoly this._p.toNat cRaw)
      (multiplicity + 1).toNat (toPolyList result this._p.toNat)
      hcMonic.ne_zero =
        sourceYunTarget this source :=
    hloopStep.symm.trans hinvariant.semanticContinuation
  rw [hcNorm]
  exact ⟨⟨hyCanonical, hcCanonical, hyMonic, hcMonic, hyBound, hcBound,
    by simpa [Nat.add_assoc] using hbudget, hinvariant.resultCanonical,
    by simpa [hcNorm] using hcontinuation,
    hinvariant.targetDerivativeZero, hinvariant.targetDegreeLeSource⟩,
    by simpa using hdecrease⟩

/-- The generated Yun loop can enter the post-loop p-th-root branch only
after its actual C++ loop guard has become false.  The carried continuation
then identifies the concrete remainder with the L2 Yun remainder, so the
recursive SQF call is justified by the real raw root and make-monic runs. -/
theorem remainderRootStep
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (f _derivativeOut : SparsePolyZp)
    (multiplicity : UInt64) (w c : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64))
    (hentry : EntryInvariant this f)
    (_hderivative : (derivativeIR this hcfg.1 f).isEmpty = false)
    (hinvariant : YunInvariant this f multiplicity w c result)
    (hdone : (!w.isEmpty && get_deg w > 0) = false)
    (hcGuard : (!c.isEmpty && get_deg c > 0) = true)
    : ∃ ok : (Generated.StrictSquarefreeZp.pass8RootRun c).isOk = true,
      EntryInvariant this (Generated.StrictSquarefreeZp.pass8RootMonic c ok) ∧
      Generated.StrictSquarefreeZp.squarefreeMeasure (Generated.StrictSquarefreeZp.pass8RootMonic c ok) <
        Generated.StrictSquarefreeZp.squarefreeMeasure f := by
  have hwSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat w
    hinvariant.wMonic.ne_zero
  have hwHeadBound : w[0].1.deg < 2 ^ 63 := by
    have hdense : sparseDenseLength w = w[0].1.deg + 1 := by
      simp [sparseDenseLength, hwSize]
    have hwBound := hinvariant.wBound
    rw [hdense] at hwBound
    omega
  have hwNotPositive : ¬ 0 <
      (SparsePolyZp.toPoly this._p.toNat w).natDegree := by
    intro hwPositive
    have hguardTrue := (generated_yun_guard_eq_true_iff this._p.toNat w
      hinvariant.wCanonical hwSize hwHeadBound).mpr hwPositive
    rw [hdone] at hguardTrue
    contradiction
  have hwDegree : (SparsePolyZp.toPoly this._p.toNat w).natDegree = 0 :=
    Nat.eq_zero_of_not_pos hwNotPositive
  have hcontinuation := hinvariant.semanticContinuation
  rw [yunLoop, dif_pos hwDegree] at hcontinuation
  have hcSemantic : SparsePolyZp.toPoly this._p.toNat c =
      (sourceYunTarget this f).2 := congrArg Prod.snd hcontinuation
  have hcDerivative : Polynomial.derivative
      (SparsePolyZp.toPoly this._p.toNat c) = 0 := by
    rw [hcSemantic]
    exact hinvariant.targetDerivativeZero
  have hcDegree : (SparsePolyZp.toPoly this._p.toNat c).natDegree ≤
      (SparsePolyZp.toPoly this._p.toNat f).natDegree := by
    rw [hcSemantic]
    exact hinvariant.targetDegreeLeSource
  have hcSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat c
    hinvariant.cMonic.ne_zero
  have hcHeadBound : c[0].1.deg < 2 ^ 63 := by
    have hdense : sparseDenseLength c = c[0].1.deg + 1 := by
      simp [sparseDenseLength, hcSize]
    have hcBound := hinvariant.cBound
    rw [hdense] at hcBound
    omega
  have hcPositive := (generated_yun_guard_eq_true_iff this._p.toNat c
    hinvariant.cCanonical hcSize hcHeadBound).mp hcGuard
  rcases sqfPostYunIR_prepares_recursive_call this hcfg f c
      hentry.canonical hentry.nonempty hinvariant.cCanonical
      hinvariant.cMonic hcPositive hinvariant.cBound hcDerivative hcDegree with
    ⟨preparedRoot, hpreparedRoot, hrootCanonical, hrootSemantic,
      hrootMonic, hpreparedMonic, hmeasure, hrootBound⟩
  have hprojectedMonic : makeMonicRawIR this preparedRoot =
      .ok preparedRoot := by
    exact makeMonicRawIR_eq_of_monic this preparedRoot hrootCanonical
      (sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat preparedRoot hrootMonic.ne_zero)
      hrootMonic
  have ok : (Generated.StrictSquarefreeZp.pass8RootRun c).isOk = true := by
    rw [rootRun_eq this c preparedRoot hpreparedRoot hprojectedMonic]
    rfl
  refine ⟨ok, ?_⟩
  rw [pass8RootMonic_eq this c preparedRoot ok hpreparedRoot hprojectedMonic]
  refine ⟨⟨hrootCanonical, hrootMonic, ?_, ?_, hrootBound⟩, ?_⟩
  · exact sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat preparedRoot
      hrootMonic.ne_zero
  · rw [hrootSemantic]
    have hp := (Fact.out : Nat.Prime this._p.toNat)
    have hexpand : Polynomial.expand (ZMod this._p.toNat) this._p.toNat
        (Polynomial.contract this._p.toNat
          (SparsePolyZp.toPoly this._p.toNat c)) =
          SparsePolyZp.toPoly this._p.toNat c :=
      Polynomial.expand_contract this._p.toNat hcDerivative hp.ne_zero
    have hdegree : (SparsePolyZp.toPoly this._p.toNat c).natDegree =
        (Polynomial.contract this._p.toNat
          (SparsePolyZp.toPoly this._p.toNat c)).natDegree *
            this._p.toNat := by
      conv_lhs => rw [← hexpand]
      rw [Polynomial.natDegree_expand]
    by_contra hnot
    have hzero : (Polynomial.contract this._p.toNat
        (SparsePolyZp.toPoly this._p.toNat c)).natDegree = 0 :=
      Nat.eq_zero_of_not_pos hnot
    rw [hzero, zero_mul] at hdegree
    omega
  · simpa only [Generated.StrictSquarefreeZp.squarefreeMeasure,
      Generated.squarefreeMeasure] using hmeasure

private theorem pass8YunStep
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : DensePreinvConfigured this)
    (source : SparsePolyZp) (multiplicity : UInt64) (w c : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) (next : Generated.StrictSquarefreeZp.YunIteration)
    (hinvariant : YunInvariant this source multiplicity w c result)
    (hrun : Generated.StrictSquarefreeZp.pass8YunIteration multiplicity w c result = some next) :
    YunInvariant this source next.multiplicity next.w next.c next.result ∧
      Generated.StrictSquarefreeZp.squarefreeMeasure next.w +
        Generated.StrictSquarefreeZp.squarefreeMeasure next.c <
      Generated.StrictSquarefreeZp.squarefreeMeasure w +
        Generated.StrictSquarefreeZp.squarefreeMeasure c := by
  by_cases hguard : (!w.isEmpty && get_deg w > 0) = true
  · obtain ⟨y, hyRun, hyCanonical, hySemantic⟩ := StrictDDF.strictDDFGCDIR_refines this._p w c
      hinvariant.wCanonical hinvariant.cCanonical
    obtain ⟨zRaw, cRaw, hzRun, hcRun, hzCanonical, _, hzNorm, _, _, _⟩ :=
      pass8YunDivisions_refine this hcfg w c y hinvariant.wCanonical hinvariant.cCanonical
        hyCanonical hinvariant.wMonic.ne_zero hySemantic
    have hyEq : polynomial_GCD w c = y := Except.ok.inj hyRun
    have hzEq : pair_vec_div SparsePolyZp.empty w y (SparsePolyZp.comp w) = zRaw :=
      Except.ok.inj hzRun
    have hcEq : pair_vec_div SparsePolyZp.empty c y (SparsePolyZp.comp c) = cRaw :=
      Except.ok.inj hcRun
    simp only [Generated.StrictSquarefreeZp.pass8YunIteration, hguard, ↓reduceIte,
      hyEq, hzEq, hcEq, id_eq] at hrun
    by_cases hzGuard : (!zRaw.normalization.isEmpty && get_deg zRaw.normalization > 0) = true
    · have hprepared := yunRawStep_prepares this hcfg source multiplicity w c result
        y zRaw cRaw hinvariant hguard hyRun hzRun hcRun
      obtain ⟨_, _, _, _, _, _, hzMonic, _⟩ := hprepared
      have hzSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat zRaw hzMonic.ne_zero
      have hmake : makeMonicRawIR this zRaw.normalization = .ok zRaw := by
        rw [hzNorm]
        exact makeMonicRawIR_eq_of_monic this zRaw hzCanonical hzSize hzMonic
      have hzMonicEq : (Generated.StrictDDF.__upoly_make_monic_ir zRaw.normalization (Generated.StrictDDF.positiveHead _ hzGuard)).2 = zRaw := by
        have hpos : 0 < zRaw.normalization.size := by simpa only [hzNorm] using hzSize
        have h := hmake
        change StrictDDF.strictMakeMonicIR zRaw.normalization = .ok zRaw at h
        rw [StrictDDF.strictMakeMonicIR, dif_pos hpos] at h
        exact Except.ok.inj h
      simp only [dif_pos hzGuard, hzMonicEq, hcEq, id_eq, Option.some.injEq] at hrun
      subst next
      exact yunFactorStep this hcfg source multiplicity w c result
        y zRaw zRaw cRaw hinvariant hguard hyRun hzRun hzGuard hmake hcRun
    · have hzFalse := Bool.eq_false_of_not_eq_true hzGuard
      simp only [dif_neg hzGuard, hcEq, id_eq, Option.some.injEq] at hrun
      subst next
      exact yunNoFactorStep this hcfg source multiplicity w c result
        y zRaw cRaw hinvariant hguard hyRun hzRun hzFalse hcRun
  · simp [Generated.StrictSquarefreeZp.pass8YunIteration, hguard] at hrun

noncomputable def strictSQFRawOps
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : DensePreinvConfigured this) :
    Generated.StrictSquarefreeZp.SQFRawOps where
  EntryInvariant := EntryInvariant this
  entryLive := fun _ h => h.nonempty
  YunInvariant := YunInvariant this
  derivativeZeroStep := fun f hinvariant hderivative => by
    exact derivativeZeroStep this hcfg f hinvariant
      (by rwa [pass8Derivative_eq_derivativeIR this f hcfg hinvariant.canonical] at hderivative)
  yunInitial := fun f hinvariant _ => by
    have hEq := pass8Derivative_eq_derivativeIR this f hcfg hinvariant.canonical
    exact yunInitial this hcfg f (derivative f) _ _ hinvariant
      hEq rfl rfl
  yunStep := pass8YunStep this hcfg
  remainderRootStep := fun f multiplicity w c result hentry hderivative hinvariant hdone hcGuard => by
    exact remainderRootStep this hcfg f (derivative f) multiplicity w c result
      hentry (by rwa [pass8Derivative_eq_derivativeIR this f hcfg hentry.canonical] at hderivative)
      hinvariant hdone hcGuard

theorem generatedYunLoopState_executes
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp) :
    ∀ state : Generated.StrictSquarefreeZp.YunRawState
        (strictSQFRawOps this hcfg) source,
      ∃ finalState : Generated.StrictSquarefreeZp.YunRawFinalState
          (strictSQFRawOps this hcfg) source,
        Generated.StrictSquarefreeZp._loop___squarefree_Zp_1_raw_ir_state
            (strictSQFRawOps this hcfg) state = .ok finalState := by
  intro state
  exact ⟨_, rfl⟩

/-- Successful execution of the generated Yun loop returns exactly the
deterministic L2 Yun result associated with its top-level SQF source. -/
theorem generatedYunLoopState_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp)
    (state : Generated.StrictSquarefreeZp.YunRawState
      (strictSQFRawOps this hcfg) source) :
    ∃ finalState : Generated.StrictSquarefreeZp.YunRawFinalState
        (strictSQFRawOps this hcfg) source,
      Generated.StrictSquarefreeZp._loop___squarefree_Zp_1_raw_ir_state
          (strictSQFRawOps this hcfg) state = .ok finalState ∧
      toPolyList finalState.state.result this._p.toNat =
        (sourceYunTarget this source).1 ∧
      SparsePolyZp.toPoly this._p.toNat finalState.state.c =
        (sourceYunTarget this source).2 := by
  rcases generatedYunLoopState_executes this hcfg source state with
    ⟨finalState, hrun⟩
  have hwSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat
    finalState.state.w finalState.state.valid.wMonic.ne_zero
  have hwHeadBound : finalState.state.w[0].1.deg < 2 ^ 63 := by
    have hdense : sparseDenseLength finalState.state.w =
        finalState.state.w[0].1.deg + 1 := by
      simp [sparseDenseLength, hwSize]
    have hwBound := finalState.state.valid.wBound
    rw [hdense] at hwBound
    omega
  have hwNotPositive : ¬ 0 < (SparsePolyZp.toPoly this._p.toNat
      finalState.state.w).natDegree := by
    intro hwPositive
    have hguardTrue := (generated_yun_guard_eq_true_iff this._p.toNat
      finalState.state.w finalState.state.valid.wCanonical hwSize
      hwHeadBound).mpr hwPositive
    rw [finalState.done] at hguardTrue
    contradiction
  have hwDegree : (SparsePolyZp.toPoly this._p.toNat
      finalState.state.w).natDegree = 0 := Nat.eq_zero_of_not_pos hwNotPositive
  have hsemantic := finalState.state.valid.semanticContinuation
  rw [yunLoop, dif_pos hwDegree] at hsemantic
  refine ⟨finalState, hrun, ?_, ?_⟩
  · exact congrArg Prod.fst hsemantic
  · exact congrArg Prod.snd hsemantic

@[simp] theorem strict_squarefreeMeasure_eq_generated
    (f : SparsePolyZp) :
    Generated.StrictSquarefreeZp.squarefreeMeasure f =
      Generated.squarefreeMeasure f := by
  rfl

/-- An in-bounds Pass 8 range-for writeback of the unchanged element is inert. -/
theorem set_read_back {α : Type} [Inhabited α] (source : Array α)
    (index : Nat) (hi : index < source.size) :
    source.set! index source[index]! = source := by
  simp [Array.set!_eq_setIfInBounds, Array.setIfInBounds, hi,
    getElem!_pos source index hi]

/-- The generated Pass 8 result-copy loop implements multiplicity scaling.
Its extra array write stores the element just read back at the same index. -/
theorem generated_scaleMultiplicityLoop_eq
    (index : Nat) (source output : Array (SparsePolyZp × UInt64))
    (prime : UInt64) :
    Generated.StrictSquarefreeZp.scaleMultiplicityLoop index source output
        prime =
      scaleMultiplicityLoop index source output prime := by
  rw [Generated.StrictSquarefreeZp.scaleMultiplicityLoop,
    Generated.StrictSquarefreeZp._loop___squarefree_Zp_0_ir,
    scaleMultiplicityLoop]
  split
  next hmore =>
    simp only [id_eq]
    rw [Array.set_getElem_self hmore]
    exact generated_scaleMultiplicityLoop_eq (index + 1) source
      (output.push (source[index].1, source[index].2 * prime)) prime
  next _ => simp
termination_by source.size - index
decreasing_by omega

/-- The post-Yun loop also executes its own Pass 8 declaration. -/
theorem generated_scaleRemainderMultiplicityLoop_eq
    (index : Nat) (source output : Array (SparsePolyZp × UInt64))
    (prime : UInt64) :
    Generated.StrictSquarefreeZp.scaleRemainderMultiplicityLoop index source output
        prime =
      scaleMultiplicityLoop index source output prime := by
  rw [Generated.StrictSquarefreeZp.scaleRemainderMultiplicityLoop,
    Generated.StrictSquarefreeZp._loop___squarefree_Zp_2_ir,
    scaleMultiplicityLoop]
  split
  next hmore =>
    simp only [id_eq]
    rw [Array.set_getElem_self hmore]
    exact generated_scaleRemainderMultiplicityLoop_eq (index + 1) source
      (output.push (source[index].1, source[index].2 * prime)) prime
  next _ => simp
termination_by source.size - index
decreasing_by omega

theorem sqfZp_eq_sourceYunTarget
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (source : SparsePolyZp)
    (hpositive : 0 < (SparsePolyZp.toPoly this._p.toNat source).natDegree)
    (hderivative : Polynomial.derivative
      (SparsePolyZp.toPoly this._p.toNat source) ≠ 0) :
    sqfZp (SparsePolyZp.toPoly this._p.toNat source) =
      if 0 < (sourceYunTarget this source).2.natDegree then
        (sourceYunTarget this source).1 ++
          (sqfZp (Polynomial.contract this._p.toNat
            (sourceYunTarget this source).2)).map
              (fun item => (item.1, item.2 * this._p.toNat))
      else
        (sourceYunTarget this source).1 := by
  have hsourceNonzero : SparsePolyZp.toPoly this._p.toNat source ≠ 0 := by
    intro hzero
    rw [hzero] at hpositive
    simp at hpositive
  have hcNonzero : sourceYunC this source ≠ 0 := by
    unfold sourceYunC
    intro hnormalize
    have hgcdZero := normalize_eq_zero.mp hnormalize
    exact hsourceNonzero
      (zero_dvd_iff.mp (hgcdZero ▸ EuclideanDomain.gcd_dvd_left
        (SparsePolyZp.toPoly this._p.toNat source)
        (Polynomial.derivative (SparsePolyZp.toPoly this._p.toNat source))))
  rw [sqfZp, dif_neg (Nat.ne_of_gt hpositive), dif_neg hderivative]
  unfold sourceYunTarget
  rw [dif_pos hcNonzero]
  unfold sourceYunC
  simp only

set_option maxHeartbeats 800000 in
/-- Semantic composition of the generated top-level derivative-zero branch.
The recursive premise is itself the generated raw state entry. -/
theorem generatedSQFDerivativeZero_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp) (hentry : EntryInvariant this source)
    (hderivative : Polynomial.derivative
      (SparsePolyZp.toPoly this._p.toNat source) = 0)
    (hrecursive : ∀ root (hrootEntry : EntryInvariant this root),
      Generated.StrictSquarefreeZp.squarefreeMeasure root <
        Generated.StrictSquarefreeZp.squarefreeMeasure source →
      ∃ factors,
        Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir_state
            (strictSQFRawOps this hcfg) ⟨root, hrootEntry⟩ =
          .ok factors ∧
        toPolyList factors this._p.toNat =
          sqfZp (SparsePolyZp.toPoly this._p.toNat root) ∧
        ∀ item ∈ factors.toList,
          SparsePolyZp.Canonical this._p.toNat item.1) :
    ∃ factors,
      Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir_state
          (strictSQFRawOps this hcfg) ⟨source, hentry⟩ = .ok factors ∧
      toPolyList factors this._p.toNat =
        sqfZp (SparsePolyZp.toPoly this._p.toNat source) ∧
      ∀ item ∈ factors.toList,
        SparsePolyZp.Canonical this._p.toNat item.1 := by
  have hdegreeWord : ∀ term ∈ source.toList,
      term.1.deg < UInt64.size := by
    intro term hterm
    obtain ⟨index, hindex, htermEq⟩ := List.mem_iff_getElem.mp hterm
    have hi : index < source.size := by simpa using hindex
    have heq : source[index] = term := by
      rw [← Array.getElem_toList hi]
      exact htermEq
    rw [← heq]
    exact lt_trans (Nat.lt_trans
      (sparse_degree_lt_denseLength this._p.toNat source hentry.canonical
        index hi) hentry.denseBound) (by norm_num [UInt64.size])
  have hderivativeEq : derivativeIR this hcfg.1 source = #[] :=
    (derivativeIR_eq_empty_iff this source hcfg hentry.canonical
      hdegreeWord).mpr hderivative
  have hderivativeEmpty : (derivativeIR this hcfg.1 source).isEmpty = true := by
    simp [hderivativeEq]
  rcases sqfDerivativeZeroIR_prepares_recursive_call this hcfg source
      hentry.canonical hentry.monic hentry.nonempty hentry.positive
      hentry.denseBound hderivative with
    ⟨root, hrootRun, hrootCanonical, hrootSemantic, hrootMonic,
      hmonicCore, hmeasure, hrootBound, hprime⟩
  have hmonicRun : makeMonicRawIR this root = .ok root := by
    exact makeMonicRawIR_eq_of_monic this root hrootCanonical
      (sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat root hrootMonic.ne_zero)
      hrootMonic
  have hpass8Empty : (derivative source).isEmpty = true := by
    simpa only [pass8Derivative_eq_derivativeIR this source hcfg hentry.canonical]
      using hderivativeEmpty
  have hstep := (strictSQFRawOps this hcfg).derivativeZeroStep source hentry hpass8Empty
  rcases hrecursive (Generated.StrictSquarefreeZp.pass8RootMonic source hstep.choose) hstep.choose_spec.1 hstep.choose_spec.2 with
    ⟨subfactors, hsubRun, hsubSemantic, hsubCanonical⟩
  rw [pass8RootMonic_eq this source root hstep.choose hrootRun hmonicRun] at hsubSemantic
  let factors := Generated.StrictSquarefreeZp.scaleMultiplicityLoop 0
    subfactors #[] source[0]!.2.prime
  have hscaledDegree : (SparsePolyZp.toPoly this._p.toNat root).natDegree *
      this._p.toNat < UInt64.size := by
    have hp := (Fact.out : Nat.Prime this._p.toNat)
    have hexpand := Polynomial.expand_contract this._p.toNat hderivative
      hp.ne_zero
    have heq : (SparsePolyZp.toPoly this._p.toNat root).natDegree *
        this._p.toNat =
        (SparsePolyZp.toPoly this._p.toNat source).natDegree := by
      rw [hrootSemantic, ← Polynomial.natDegree_expand
        (R := ZMod this._p.toNat) (p := this._p.toNat), hexpand]
    rw [heq]
    have hsourceMeasure :=
      sparseDenseLength_eq_squarefreeMeasure_eq_natDegree_succ
        this._p.toNat source hentry.canonical hentry.nonempty
    have hbound := hentry.denseBound
    rw [hsourceMeasure.1, hsourceMeasure.2] at hbound
    exact lt_trans (by omega :
      (SparsePolyZp.toPoly this._p.toNat source).natDegree < 2 ^ 63)
      (by norm_num [UInt64.size])
  refine ⟨factors, ?_, ?_, ?_⟩
  · unfold Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir_state at hsubRun ⊢
    rw [Generated.StrictSquarefreeZp.pass8SQFRun.eq_1]
    simp only [Generated.StrictSquarefreeZp.pass8SQFStep, hpass8Empty, ↓reduceDIte]
    rw [Except.ok.inj hsubRun] <;> simp only [factors, getElem!_pos source 0 hentry.nonempty] <;> rfl
  · change toPolyList
      (Generated.StrictSquarefreeZp.scaleMultiplicityLoop 0 subfactors #[]
        source[0]!.2.prime) this._p.toNat = _
    rw [generated_scaleMultiplicityLoop_eq]
    have hscaled := scaleMultiplicityLoop_toPolyList_sqfZp
      this._p.toNat subfactors source[0]!.2.prime
      (SparsePolyZp.toPoly this._p.toNat root)
      (congrArg UInt64.toNat hprime) hsubSemantic hscaledDegree
    rw [hscaled]
    have hsourceSqf : sqfZp
        (SparsePolyZp.toPoly this._p.toNat source) =
        (sqfZp (Polynomial.contract this._p.toNat
          (SparsePolyZp.toPoly this._p.toNat source))).map
            (fun item => (item.1, item.2 * this._p.toNat)) := by
      rw [sqfZp, dif_neg (Nat.ne_of_gt hentry.positive),
        dif_pos hderivative]
    rw [hsourceSqf, ← hrootSemantic]
  · intro item hitem
    change item ∈ (Generated.StrictSquarefreeZp.scaleMultiplicityLoop 0
      subfactors #[] source[0]!.2.prime).toList at hitem
    rw [generated_scaleMultiplicityLoop_eq,
      scaleMultiplicityLoop_toList] at hitem
    simp only [Array.toList_empty, List.nil_append, List.mem_map] at hitem
    rcases hitem with ⟨original, horiginal, rfl⟩
    exact hsubCanonical original horiginal

set_option maxHeartbeats 1600000 in
/-- Semantic composition of the generated nonzero-derivative branch.  The
raw prefix and generated Yun loop are executed before the optional recursive
contraction call; the accumulator is the actual generated result array. -/
theorem generatedSQFNonzeroDerivative_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp) (hentry : EntryInvariant this source)
    (hderivative : Polynomial.derivative
      (SparsePolyZp.toPoly this._p.toNat source) ≠ 0)
    (hrecursive : ∀ root (hrootEntry : EntryInvariant this root),
      Generated.StrictSquarefreeZp.squarefreeMeasure root <
        Generated.StrictSquarefreeZp.squarefreeMeasure source →
      ∃ factors,
        Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir_state
            (strictSQFRawOps this hcfg) ⟨root, hrootEntry⟩ =
          .ok factors ∧
        toPolyList factors this._p.toNat =
          sqfZp (SparsePolyZp.toPoly this._p.toNat root) ∧
        ∀ item ∈ factors.toList,
          SparsePolyZp.Canonical this._p.toNat item.1) :
    ∃ factors,
      Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir_state
          (strictSQFRawOps this hcfg) ⟨source, hentry⟩ = .ok factors ∧
      toPolyList factors this._p.toNat =
        sqfZp (SparsePolyZp.toPoly this._p.toNat source) ∧
      ∀ item ∈ factors.toList,
        SparsePolyZp.Canonical this._p.toNat item.1 := by
  have hdegreeWord : ∀ term ∈ source.toList,
      term.1.deg < UInt64.size := by
    intro term hterm
    obtain ⟨index, hindex, htermEq⟩ := List.mem_iff_getElem.mp hterm
    have hi : index < source.size := by simpa using hindex
    have heq : source[index] = term := by
      rw [← Array.getElem_toList hi]
      exact htermEq
    rw [← heq]
    exact lt_trans (Nat.lt_trans
      (sparse_degree_lt_denseLength this._p.toNat source hentry.canonical
        index hi) hentry.denseBound) (by norm_num [UInt64.size])
  have hderivativeSemantic := derivativeIR_toPoly this source hcfg
    hentry.canonical hdegreeWord
  have hderivativeNotEmpty : (derivativeIR this hcfg.1 source).isEmpty = false := by
    have hne : derivativeIR this hcfg.1 source ≠ #[] := by
      intro hempty
      apply hderivative
      rw [← hderivativeSemantic]
      simp [hempty]
    simpa [Array.isEmpty_iff, hne]
  rcases pass8SqfPreparesYun this hcfg source
      hentry.canonical hentry.monic hentry.nonempty hentry.denseBound with
    ⟨c, wRaw, hgcdRun, hwRun, hwNorm,
      hcCanonical, hwCanonical, hcMonic, hwMonic, hcBound, hwBound,
      hbudget, hcSemantic, hwSemantic⟩
  have hpass8Derivative := pass8Derivative_eq_derivativeIR this source hcfg hentry.canonical
  have hpass8NotEmpty : (derivative source).isEmpty = false := by
    simpa only [hpass8Derivative] using hderivativeNotEmpty
  have hpass8Gcd : StrictDDF.strictDDFGCDIR source (derivative source) = .ok c := by
    simpa only [hpass8Derivative] using hgcdRun
  have hcEq : polynomial_GCD source (derivative source) = c := Except.ok.inj hpass8Gcd
  have hwEq : pair_vec_div SparsePolyZp.empty source c (SparsePolyZp.comp source) = wRaw :=
    Except.ok.inj hwRun
  subst c
  subst wRaw
  let c := polynomial_GCD source (derivative source)
  let w := pair_vec_div SparsePolyZp.empty source c (SparsePolyZp.comp source)
  let initialState : Generated.StrictSquarefreeZp.YunRawState
      (strictSQFRawOps this hcfg) source :=
    ⟨1, w.normalization, c, #[], (strictSQFRawOps this hcfg).yunInitial
      source hentry hpass8NotEmpty⟩
  rcases generatedYunLoopState_refines this hcfg source
      initialState with
    ⟨finalState, hyunRun, hresultSemantic, hcRemSemantic⟩
  have hfinal : Generated.StrictSquarefreeZp.pass8YunLoop
      (strictSQFRawOps this hcfg) initialState = finalState := Except.ok.inj hyunRun
  have hcRemSize := sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat
    finalState.state.c finalState.state.valid.cMonic.ne_zero
  have hcRemHeadBound : finalState.state.c[0].1.deg < 2 ^ 63 := by
    have hdense : sparseDenseLength finalState.state.c =
        finalState.state.c[0].1.deg + 1 := by
      simp [sparseDenseLength, hcRemSize]
    have hbound := finalState.state.valid.cBound
    rw [hdense] at hbound
    omega
  have hcGuardIff := generated_yun_guard_eq_true_iff this._p.toNat
    finalState.state.c finalState.state.valid.cCanonical hcRemSize
    hcRemHeadBound
  have hprime : source[0]!.2.prime.toNat = this._p.toNat := by
    have hsourceNonempty := hentry.nonempty
    have hmem : source[0] ∈ source.toList :=
      Array.getElem_mem_toList hsourceNonempty
    have hp := (hentry.canonical.1 source[0] hmem).1
    simpa [getElem!_pos source 0 hsourceNonempty] using hp
  by_cases hcPositive : 0 <
      (SparsePolyZp.toPoly this._p.toNat finalState.state.c).natDegree
  · have hcGuard : (!finalState.state.c.isEmpty &&
        get_deg finalState.state.c > 0) = true := hcGuardIff.mpr hcPositive
    have hcDerivative : Polynomial.derivative
        (SparsePolyZp.toPoly this._p.toNat finalState.state.c) = 0 := by
      rw [hcRemSemantic]
      exact finalState.state.valid.targetDerivativeZero
    have hcDegree : (SparsePolyZp.toPoly this._p.toNat
        finalState.state.c).natDegree ≤
        (SparsePolyZp.toPoly this._p.toNat source).natDegree := by
      rw [hcRemSemantic]
      exact finalState.state.valid.targetDegreeLeSource
    rcases sqfPostYunIR_prepares_recursive_call this hcfg source
        finalState.state.c hentry.canonical hentry.nonempty
        finalState.state.valid.cCanonical finalState.state.valid.cMonic
        hcPositive finalState.state.valid.cBound hcDerivative hcDegree with
      ⟨root, hrootRun, hrootCanonical, hrootSemantic, hrootMonic,
        hmonicCore, hmeasure, hrootBound⟩
    have hmonicRun : makeMonicRawIR this root = .ok root := by
      exact makeMonicRawIR_eq_of_monic this root hrootCanonical
        (sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat root hrootMonic.ne_zero)
        hrootMonic
    have hstep := (strictSQFRawOps this hcfg).remainderRootStep source
      finalState.state.multiplicity finalState.state.w finalState.state.c finalState.state.result
      hentry hpass8NotEmpty finalState.state.valid finalState.done hcGuard
    rcases hrecursive (Generated.StrictSquarefreeZp.pass8RootMonic finalState.state.c hstep.choose)
        hstep.choose_spec.1 hstep.choose_spec.2 with
      ⟨subfactors, hsubRun, hsubSemantic, hsubCanonical⟩
    rw [pass8RootMonic_eq this finalState.state.c root hstep.choose hrootRun hmonicRun] at hsubSemantic
    let factors := Generated.StrictSquarefreeZp.scaleRemainderMultiplicityLoop 0
      subfactors finalState.state.result source[0]!.2.prime
    have hscaledDegree :
        (SparsePolyZp.toPoly this._p.toNat root).natDegree *
          this._p.toNat < UInt64.size := by
      have hp := (Fact.out : Nat.Prime this._p.toNat)
      have hexpand := Polynomial.expand_contract this._p.toNat hcDerivative
        hp.ne_zero
      have heq : (SparsePolyZp.toPoly this._p.toNat root).natDegree *
          this._p.toNat =
          (SparsePolyZp.toPoly this._p.toNat finalState.state.c).natDegree := by
        rw [hrootSemantic, ← Polynomial.natDegree_expand
          (R := ZMod this._p.toNat) (p := this._p.toNat), hexpand]
      rw [heq]
      have hsourceDegreeLt :
          (SparsePolyZp.toPoly this._p.toNat source).natDegree < 2 ^ 63 := by
        rcases sparseDenseLength_eq_squarefreeMeasure_eq_natDegree_succ
          this._p.toNat source hentry.canonical hentry.nonempty with
          ⟨hsourceLength, hsourceMeasure⟩
        have hbound := hentry.denseBound
        rw [hsourceLength, hsourceMeasure] at hbound
        omega
      exact lt_trans (lt_of_le_of_lt hcDegree hsourceDegreeLt)
        (by norm_num [UInt64.size])
    refine ⟨factors, ?_, ?_, ?_⟩
    · unfold Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir_state at hsubRun ⊢
      rw [Generated.StrictSquarefreeZp.pass8SQFRun.eq_1]
      simp only [Generated.StrictSquarefreeZp.pass8SQFStep, hpass8NotEmpty,
        Bool.false_eq_true, ↓reduceDIte]
      rw [show Generated.StrictSquarefreeZp.pass8YunLoop (strictSQFRawOps this hcfg)
        initialState = finalState from hfinal]
      simp only [hcGuard, ↓reduceDIte]
      rw [Except.ok.inj hsubRun] <;> simp only [factors, getElem!_pos source 0 hentry.nonempty] <;> rfl
    · change toPolyList
        (Generated.StrictSquarefreeZp.scaleRemainderMultiplicityLoop 0 subfactors
          finalState.state.result source[0]!.2.prime) this._p.toNat = _
      rw [generated_scaleRemainderMultiplicityLoop_eq]
      have hscaled := scaleMultiplicityLoop_toPolyList_sqfZp_append
        this._p.toNat subfactors finalState.state.result
        source[0]!.2.prime (SparsePolyZp.toPoly this._p.toNat root)
        hprime hsubSemantic hscaledDegree
      rw [hscaled, hresultSemantic]
      rw [sqfZp_eq_sourceYunTarget this source hentry.positive hderivative,
        if_pos (by simpa [hcRemSemantic] using hcPositive), hrootSemantic,
        hcRemSemantic]
    · intro item hitem
      change item ∈ (Generated.StrictSquarefreeZp.scaleRemainderMultiplicityLoop 0
        subfactors finalState.state.result source[0]!.2.prime).toList at hitem
      rw [generated_scaleRemainderMultiplicityLoop_eq,
        scaleMultiplicityLoop_toList] at hitem
      simp only [List.drop_zero, List.mem_append, List.mem_map] at hitem
      rcases hitem with hprevious | ⟨original, horiginal, rfl⟩
      · exact finalState.state.valid.resultCanonical item hprevious
      · exact hsubCanonical original horiginal
  · have hcGuardFalse : (!finalState.state.c.isEmpty &&
        get_deg finalState.state.c > 0) = false :=
      Bool.eq_false_of_not_eq_true (fun htrue =>
        hcPositive (hcGuardIff.mp htrue))
    refine ⟨finalState.state.result, ?_, ?_,
      finalState.state.valid.resultCanonical⟩
    · unfold Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir_state
      rw [Generated.StrictSquarefreeZp.pass8SQFRun.eq_1]
      simp only [Generated.StrictSquarefreeZp.pass8SQFStep, hpass8NotEmpty,
        Bool.false_eq_true, ↓reduceDIte]
      rw [hfinal]
      simp only [hcGuardFalse, Bool.false_eq_true, ↓reduceDIte]
    · rw [hresultSemantic,
        sqfZp_eq_sourceYunTarget this source hentry.positive hderivative,
        if_neg (by simpa [hcRemSemantic] using hcPositive)]

set_option maxHeartbeats 2000000 in
/-- The complete generated outer state recursion refines `sqfZp`. -/
theorem generatedSQFState_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this) :
    ∀ state : Generated.StrictSquarefreeZp.SQFRawState
        (strictSQFRawOps this hcfg),
      ∃ factors,
        Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir_state
            (strictSQFRawOps this hcfg) state = .ok factors ∧
        toPolyList factors this._p.toNat =
          sqfZp (SparsePolyZp.toPoly this._p.toNat state.f) ∧
        ∀ item ∈ factors.toList,
          SparsePolyZp.Canonical this._p.toNat item.1 := by
  suffices hstrong : ∀ n state,
      Generated.StrictSquarefreeZp.sqfStateMeasure state = n →
      ∃ factors,
        Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir_state
            (strictSQFRawOps this hcfg) state = .ok factors ∧
        toPolyList factors this._p.toNat =
          sqfZp (SparsePolyZp.toPoly this._p.toNat state.f) ∧
        ∀ item ∈ factors.toList,
          SparsePolyZp.Canonical this._p.toNat item.1 by
    intro state
    exact hstrong (Generated.StrictSquarefreeZp.sqfStateMeasure state)
      state rfl
  intro n
  induction n using Nat.strongRecOn with
  | ind n ih =>
      intro state hmeasureEq
      rcases state with ⟨source, hentry⟩
      by_cases hderivative : Polynomial.derivative
          (SparsePolyZp.toPoly this._p.toNat source) = 0
      · apply generatedSQFDerivativeZero_refines this hcfg source
          hentry hderivative
        intro root hrootEntry hdecrease
        apply ih (Generated.StrictSquarefreeZp.sqfStateMeasure
          (⟨root, hrootEntry⟩ : Generated.StrictSquarefreeZp.SQFRawState
            (strictSQFRawOps this hcfg)))
        · simpa [Generated.StrictSquarefreeZp.sqfStateMeasure] using
            hdecrease.trans_le (Nat.le_of_eq hmeasureEq)
        · rfl
      · apply generatedSQFNonzeroDerivative_refines this hcfg source
          hentry hderivative
        intro root hrootEntry hdecrease
        apply ih (Generated.StrictSquarefreeZp.sqfStateMeasure
          (⟨root, hrootEntry⟩ : Generated.StrictSquarefreeZp.SQFRawState
            (strictSQFRawOps this hcfg)))
        · simpa [Generated.StrictSquarefreeZp.sqfStateMeasure] using
            hdecrease.trans_le (Nat.le_of_eq hmeasureEq)
        · rfl

/-- Public genuine C++ L1 → Lean L2 refinement contract.  Its name retains
the original C++ `__squarefree_Zp` spelling, including both underscores. -/
theorem __squarefree_Zp_raw_ir_refines_sqfZp
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp)
    (hcanonical : SparsePolyZp.Canonical this._p.toNat source)
    (hmonic : (SparsePolyZp.toPoly this._p.toNat source).Monic)
    (hnonempty : 0 < source.size)
    (hpositive : 0 < (SparsePolyZp.toPoly this._p.toNat source).natDegree)
    (hbound : sparseDenseLength source < 2 ^ 63) :
    ∃ factors,
      Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir
          (strictSQFRawOps this hcfg) source
          (fun _ => ⟨hcanonical, hmonic, hnonempty, hpositive, hbound⟩) =
        .ok factors ∧
      toPolyList factors this._p.toNat =
        sqfZp (SparsePolyZp.toPoly this._p.toNat source) ∧
      ∀ item ∈ factors.toList,
        SparsePolyZp.Canonical this._p.toNat item.1 := by
  let hentry : EntryInvariant this source :=
    ⟨hcanonical, hmonic, hnonempty, hpositive, hbound⟩
  rcases generatedSQFState_refines this hcfg
      (⟨source, hentry⟩ : Generated.StrictSquarefreeZp.SQFRawState
        (strictSQFRawOps this hcfg)) with
    ⟨factors, hrun, hsemantic, hcanonicalResult⟩
  have hnotEmpty : source.isEmpty = false := by
    simp [Array.isEmpty, Nat.ne_of_gt hnonempty]
  refine ⟨factors, ?_, hsemantic, hcanonicalResult⟩
  simp only [Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir,
    hnotEmpty]
  simpa [hentry] using hrun

end Refinement.StrictSquarefreeEntry
