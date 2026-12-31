import CLPoly.Refinement.Hensel.TreeBuild
import CLPoly.Refinement.Hensel.Normalize

/-! Composition of adjustment, construction, lifting, extraction and normalization at the C++ entry. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

/-- Algebraic facts required at the complete generated C++ Hensel entry.
These describe only the concrete source and adjusted modular factors; they do
not select any tree, lifted node array, modulus, or returned factorization. -/
structure HenselLiftAlgebraicInvariant
    (this : DenseUPolyZp)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp)
    (aTarget : Int32) : Prop where
  sourceLeading : ∃ leading, f[0]? = some leading
  degreeFits : ∀ leading, f[0]? = some leading → leading.1.deg < 2 ^ 63
  exponent : aTarget = 0 ∨ aTarget > 0
  targetNonnegative : ∀ target,
    HenselLiftTargetCorrect f this._p aTarget target → 0 ≤ target
  adjustedCanonical : ∀ adjusted,
    HenselAdjustFirstFactorCorrect f factors this._p adjusted →
    ∀ factor ∈ adjusted.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor
  adjustedNonempty : ∀ adjusted,
    HenselAdjustFirstFactorCorrect f factors this._p adjusted →
    ∀ factor ∈ adjusted.toList, 0 < factor.size
  factorsMonic : ∀ index (hindex : index < factors.size),
    (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
      (getElem factors index hindex)).Monic
  adjustedFits : ∀ adjusted,
    HenselAdjustFirstFactorCorrect f factors this._p adjusted →
    TreeProductFits this._p.toNat adjusted
  adjustedPairwise : ∀ adjusted,
    HenselAdjustFirstFactorCorrect f factors this._p adjusted →
    ∀ i j (hi : i < adjusted.size) (hj : j < adjusted.size), i < j →
      IsCoprime
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
          (getElem adjusted i hi))
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
          (getElem adjusted j hj))

/-- Execution readiness for the two recursive stages reached after the
literal target, adjustment, and tree-build executions.  Every premise is
universally quantified over the value returned by the preceding raw stage,
so these fields cannot prescribe a node array, modulus, or final answer. -/
structure HenselLiftRuntimeReadiness
    (this : DenseUPolyZp)
    (termination : Generated.StrictHensel.DivmodTermination)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp)
    (aTarget : Int32) : Prop where
  liftReady : ∀ target adjusted nodes,
    HenselLiftTargetCorrect f this._p aTarget target →
    HenselAdjustFirstFactorCorrect f factors this._p adjusted →
    Generated.StrictHensel.__hensel_tree_build_raw_ir
        (strictHenselTreeBuildRawOps this mulProvider) adjusted this._p =
          .ok nodes →
    HenselLiftLoopRefinementInvariant termination
      (henselTreeBuildTopology 0 factors.size 0) f target.toNat this._p.toNat
      nodes
  normalizeReady : ∀ target adjusted nodes liftedNodes outputM extracted,
    HenselLiftTargetCorrect f this._p aTarget target →
    HenselAdjustFirstFactorCorrect f factors this._p adjusted →
    Generated.StrictHensel.__hensel_tree_build_raw_ir
        (strictHenselTreeBuildRawOps this mulProvider) adjusted this._p =
          .ok nodes →
    HenselLiftLoopCorrect termination
      (henselTreeBuildTopology 0 factors.size 0) f target.toNat this._p.toNat
      nodes liftedNodes outputM →
    HenselExtractCorrect (henselTreeBuildTopology 0 factors.size 0)
      liftedNodes #[] extracted →
    HenselNormalizeExecutionInvariant extracted outputM

/-- Complete safety and inductive premises for the generated C++ Hensel
entry.  The split between source algebra and runtime readiness makes explicit
which fields the outer FactorZZ proof must derive from the selected concrete
candidate, and which fields are genuine low-level execution contracts. -/
structure HenselLiftEntryInvariant
    (this : DenseUPolyZp)
    (termination : Generated.StrictHensel.DivmodTermination)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp)
    (aTarget : Int32) : Prop
    extends HenselLiftAlgebraicInvariant this f factors aTarget,
      HenselLiftRuntimeReadiness this termination mulProvider f factors
        aTarget

/-- Complete semantic trace of the original C++ `__hensel_lift_upoly`
entry, retaining the correctness evidence for every executed stage. -/
def HenselLiftEntryCorrect
    (termination : Generated.StrictHensel.DivmodTermination)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64)
    [Fact (Nat.Prime p.toNat)]
    (aTarget : Int32) (output : Array SparsePolyZZ × ZZ) : Prop :=
  ∃ target adjusted nodes liftedNodes outputM extracted,
    HenselLiftTargetCorrect f p aTarget target ∧
    HenselAdjustFirstFactorCorrect f factors p adjusted ∧
    HenselTreeSemanticBuildCertificate p.toNat adjusted 0
      0 factors.size (henselTreeBuildTopology 0 factors.size 0) nodes ∧
    HenselLiftLoopCorrect termination
      (henselTreeBuildTopology 0 factors.size 0) f target.toNat p.toNat nodes
        liftedNodes outputM ∧
    HenselArrayHOneHead liftedNodes ∧
    HenselExtractCorrect (henselTreeBuildTopology 0 factors.size 0)
      liftedNodes #[] extracted ∧
    HenselNormalizeCorrect extracted outputM output.1 ∧
    output.2 = outputM ∧
    HenselFactorArrayCanonical output.1 ∧
    HenselFactorArrayOneHeadFrom 0 output.1

/-- Every factor returned by the literal generated Hensel entry retains the
canonical sparse representation established by extraction and normalization.
This is a projection of the concrete execution certificate, not a separately
chosen semantic representative. -/
theorem HenselLiftEntryCorrect.outputCanonical
    {termination : Generated.StrictHensel.DivmodTermination}
    {f : SparsePolyZZ} {factors : Array SparsePolyZp} {p : UInt64}
    [Fact (Nat.Prime p.toNat)]
    {aTarget : Int32} {output : Array SparsePolyZZ × ZZ}
    (hcorrect : HenselLiftEntryCorrect termination f factors p aTarget output)
    (index : Nat) (hindex : index < output.1.size) :
    StrictPolynomialMod.SparsePolyZZCanonical output.1[index] := by
  rcases hcorrect with
    ⟨_target, _adjusted, _nodes, _liftedNodes, _outputM, _extracted,
      _htarget, _hadjust, _hsemantic, _hlift, _hliftedOneHead, _hextract,
      _hnormalize, _houtputM, hcanonical, _honeHead⟩
  exact hcanonical output.1[index] (Array.getElem_mem_toList hindex)

/-- Every concrete normalized Hensel factor literally stores coefficient one
at its first array cell. -/
theorem HenselLiftEntryCorrect.outputOneHead
    {termination : Generated.StrictHensel.DivmodTermination}
    {f : SparsePolyZZ} {factors : Array SparsePolyZp} {p : UInt64}
    [Fact (Nat.Prime p.toNat)]
    {aTarget : Int32} {output : Array SparsePolyZZ × ZZ}
    (hcorrect : HenselLiftEntryCorrect termination f factors p aTarget output)
    (index : Nat) (hindex : index < output.1.size) :
    HasPhysicalOneHead output.1[index] := by
  rcases hcorrect with
    ⟨_target, _adjusted, _nodes, _liftedNodes, _outputM, _extracted,
      _htarget, _hadjust, _hsemantic, _hlift, _hliftedOneHead, _hextract,
      _hnormalize, _houtputM, _hcanonical, honeHead⟩
  exact honeHead index (Nat.zero_le index) hindex

/-- Representation-level heads from the actual Hensel output imply that every
returned factor is monic modulo any observation modulus. -/
theorem HenselLiftEntryCorrect.outputToPolyModMonic
    {termination : Generated.StrictHensel.DivmodTermination}
    {f : SparsePolyZZ} {factors : Array SparsePolyZp} {p : UInt64}
    [Fact (Nat.Prime p.toNat)]
    {aTarget : Int32} {output : Array SparsePolyZZ × ZZ}
    (hcorrect : HenselLiftEntryCorrect termination f factors p aTarget output)
    (modulus index : Nat) (hindex : index < output.1.size) :
    (toPolyMod modulus output.1[index]).Monic := by
  exact HasPhysicalOneHead.toPolyMod_monic
    (hcorrect.outputOneHead index hindex)
    (hcorrect.outputCanonical index hindex)

/-- Integer-polynomial form of the same concrete physical-head certificate. -/
theorem HenselLiftEntryCorrect.outputToPolyMonic
    {termination : Generated.StrictHensel.DivmodTermination}
    {f : SparsePolyZZ} {factors : Array SparsePolyZp} {p : UInt64}
    [Fact (Nat.Prime p.toNat)]
    {aTarget : Int32} {output : Array SparsePolyZZ × ZZ}
    (hcorrect : HenselLiftEntryCorrect termination f factors p aTarget output)
    (index : Nat) (hindex : index < output.1.size) :
    (SparsePolyZZ.toPoly output.1[index]).Monic := by
  exact HasPhysicalOneHead.toPoly_monic
    (hcorrect.outputOneHead index hindex)
    (hcorrect.outputCanonical index hindex)

private theorem henselLeafOrigins_trans
    {p : Nat} {inputs : List SparsePolyZp} {initial final : List SparsePolyZZ}
    (horigins : List.Forall₂
      (fun input lifted => toPolyMod p lifted =
        CLPoly.Math.SparsePolyZp.toPoly p input) inputs initial)
    (hreduces : List.Forall₂
      (fun old new => toPolyMod p new = toPolyMod p old) initial final) :
    List.Forall₂
      (fun input lifted => toPolyMod p lifted =
        CLPoly.Math.SparsePolyZp.toPoly p input) inputs final := by
  induction horigins generalizing final with
  | nil =>
      cases hreduces
      exact .nil
  | cons horigin horigins ih =>
      cases hreduces with
      | cons hreduce hreduces =>
          exact .cons (hreduce.trans horigin) (ih hreduces)

/-- Before the source normalization block, every factor extracted by the
actual Hensel entry still reduces to its concrete adjusted finite-field input
factor, pointwise and in source order. -/
theorem HenselLiftEntryCorrect.preNormalizationOrigins
    {termination : Generated.StrictHensel.DivmodTermination}
    {f : SparsePolyZZ} {factors : Array SparsePolyZp} {p : UInt64}
    [Fact (Nat.Prime p.toNat)]
    {aTarget : Int32} {output : Array SparsePolyZZ × ZZ}
    (hcount : 2 ≤ factors.size)
    (hcorrect : HenselLiftEntryCorrect termination f factors p aTarget output) :
    ∃ adjusted extracted outputM,
      HenselAdjustFirstFactorCorrect f factors p adjusted ∧
      HenselNormalizeCorrect extracted outputM output.1 ∧
      output.2 = outputM ∧
      List.Forall₂
        (fun input lifted => toPolyMod p.toNat lifted =
          CLPoly.Math.SparsePolyZp.toPoly p.toNat input)
        (henselFactorRangeList adjusted factors.size 0) extracted.toList ∧
      HenselNormalizeUnitRel p.toNat extracted output.1 := by
  rcases hcorrect with
    ⟨target, adjusted, nodes, liftedNodes, outputM, extracted,
      htarget, hadjust, hsemantic, hlift, _hliftedOneHead, hextract,
      hnormalize, houtputM,
      _houtputCanonical, _houtputOneHead⟩
  have hinitial := hsemantic.extractedFactors_forall₂ hcount
  have harray := hlift.arrayReduces_of_dvd (dvd_refl p.toNat)
  have hlifted := hsemantic.extractedFactors_forall₂_of_reduces harray
  have horigins := henselLeafOrigins_trans hinitial hlifted
  have hnormalizeRel := hnormalize.unitRel hlift.initialM_dvd_outputM
  have hextracted : extracted.toList =
      henselExtractedFactors
        (henselTreeBuildTopology 0 factors.size 0) liftedNodes := by
    simpa using hextract.toList_eq
  rw [← hextracted] at horigins
  exact ⟨adjusted, extracted, outputM, hadjust, hnormalize, houtputM,
    horigins, hnormalizeRel⟩

/-- Before the source normalization block, the factors extracted by the
actual generated Hensel entry multiply to the input polynomial at the exact
modulus returned by the well-founded lift loop.  The finite-field source
equation remains an explicit premise and is supplied by the preceding Zp
factorization refinement; Hensel lifting does not assume a semantic oracle. -/
theorem HenselLiftEntryCorrect.preNormalizationProduct
    {termination : Generated.StrictHensel.DivmodTermination}
    {f : SparsePolyZZ} {factors : Array SparsePolyZp} {p : UInt64}
    [Fact (Nat.Prime p.toNat)]
    {aTarget : Int32} {output : Array SparsePolyZZ × ZZ}
    (hcount : 2 ≤ factors.size)
    (hsource : ∀ adjusted,
      HenselAdjustFirstFactorCorrect f factors p adjusted →
      ((henselFactorRangeList adjusted factors.size 0).map
        (CLPoly.Math.SparsePolyZp.toPoly p.toNat)).prod =
          toPolyMod p.toNat f)
    (hcorrect : HenselLiftEntryCorrect termination f factors p aTarget output) :
    ∃ adjusted, ∃ extracted, ∃ outputM : Nat,
      HenselAdjustFirstFactorCorrect f factors p adjusted ∧
      HenselNormalizeCorrect extracted (outputM : Int) output.1 ∧
      output.2 = (outputM : Int) ∧
      (extracted.toList.map (toPolyMod outputM)).prod =
        toPolyMod outputM f := by
  rcases hcorrect with
    ⟨target, adjusted, nodes, liftedNodes, outputM, extracted,
      _htarget, hadjust, hsemantic, hlift, _hliftedOneHead, hextract,
      hnormalize, houtputM,
      _houtputCanonical, _houtputOneHead⟩
  have hproduct := hsemantic.liftLoop_extractedFactors_product hlift hcount
    (hsource adjusted hadjust)
  have hextracted : extracted.toList =
      henselExtractedFactors
        (henselTreeBuildTopology 0 factors.size 0) liftedNodes := by
    simpa using hextract.toList_eq
  have hproduct' :
      (extracted.toList.map (toPolyMod outputM)).prod =
        toPolyMod outputM f := by
    rw [hextracted]
    exact hproduct
  exact ⟨adjusted, extracted, outputM, hadjust, hnormalize, houtputM,
    hproduct'⟩

/-- A successful full generated Hensel entry exposes the precision reached by
its own well-founded loop.  In particular, the returned modulus is not an
oracle-provided value: it strictly exceeds the concrete target computed by
`__hensel_lift_target_raw_ir`. -/
theorem HenselLiftEntryCorrect.outputModulus_gt_target
    {termination : Generated.StrictHensel.DivmodTermination}
    {f : SparsePolyZZ} {factors : Array SparsePolyZp} {p : UInt64}
    [Fact (Nat.Prime p.toNat)]
    {aTarget : Int32} {output : Array SparsePolyZZ × ZZ}
    (htargetNonnegative : ∀ target,
      HenselLiftTargetCorrect f p aTarget target → 0 ≤ target)
    (hcorrect : HenselLiftEntryCorrect termination f factors p aTarget output) :
    ∃ target : ZZ,
      HenselLiftTargetCorrect f p aTarget target ∧ target < output.2 := by
  rcases hcorrect with
    ⟨target, adjusted, nodes, liftedNodes, outputM, extracted,
      htarget, hadjust, _hsemantic, hlift, _hliftedOneHead, hextract,
      hnormalize, houtputM,
      _houtputCanonical, _houtputOneHead⟩
  refine ⟨target, htarget, ?_⟩
  rw [houtputM]
  have htargetNonnegative' := htargetNonnegative target htarget
  have hprecision := hlift.outputM_gt_target
  calc
    target = (target.toNat : Int) := (Int.toNat_of_nonneg htargetNonnegative').symm
    _ < (outputM : Int) := by exact_mod_cast hprecision

/-- Entry-level form of the concrete quadratic-loop modulus certificate. -/
theorem HenselLiftEntryCorrect.outputModulus_eq_prime_pow
    {termination : Generated.StrictHensel.DivmodTermination}
    {f : SparsePolyZZ} {factors : Array SparsePolyZp} {p : UInt64}
    [Fact (Nat.Prime p.toNat)]
    {aTarget : Int32} {output : Array SparsePolyZZ × ZZ}
    (hcorrect : HenselLiftEntryCorrect termination f factors p aTarget output) :
    ∃ exponent : Nat, 0 < exponent ∧
      output.2 = ((p.toNat ^ exponent : Nat) : Int) := by
  rcases hcorrect with
    ⟨_target, _adjusted, _nodes, _liftedNodes, outputM, _extracted,
      _htarget, _hadjust, _hsemantic, hlift, _hliftedOneHead, _hextract,
      _hnormalize, houtputM, _hcanonical, _honeHead⟩
  rcases hlift.outputM_eq_initialM_pow with
    ⟨exponent, hexponent, hpower⟩
  refine ⟨exponent, hexponent, ?_⟩
  rw [houtputM, hpower]

private theorem henselLiftUpolyRawIR_run_of_stages
    (stepOps : Generated.StrictHensel.HenselStepRawOps)
    (treeOps : Generated.StrictHensel.HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors adjusted : Array SparsePolyZp)
    (p : UInt64) (aTarget : Int32) (hp : 2 ≤ p.toNat)
    (target : ZZ) (nodes liftedNodes : Array HenselNode)
    (outputM : Nat) (extracted normalized : Array SparsePolyZZ)
    (hcount : 2 ≤ factors.size)
    (hfactorFits : factors.size < 2 ^ 31)
    (htarget : Generated.StrictHensel.__hensel_lift_target_raw_ir
      f p aTarget = .ok target)
    (htargetNonnegative : 0 ≤ target)
    (hadjust : Generated.StrictHensel.__hensel_adjust_first_factor_raw_ir
      f factors p = .ok adjusted)
    (hbuild : Generated.StrictHensel.__hensel_tree_build_raw_ir
      treeOps adjusted p = .ok nodes)
    (hlift : Generated.StrictHensel.__hensel_lift_loop_raw_ir stepOps
      (Generated.StrictHensel.henselTreeBuildTopologyRawIR 0 factors.size 0)
      f target.toNat p.toNat hp nodes = .ok (liftedNodes, outputM))
    (hextract : Generated.StrictHensel.extractFactorsAt
      (Generated.StrictHensel.henselTreeBuildTopologyRawIR 0 factors.size 0)
      liftedNodes 0 #[] = .ok extracted)
    (hnormalize : Generated.StrictHensel.__hensel_normalize_result_raw_ir
      extracted outputM = .ok normalized) :
    Generated.StrictHensel.__hensel_lift_upoly_raw_ir stepOps treeOps
      f factors p aTarget hp = .ok (normalized, outputM) := by
  rw [Generated.StrictHensel.__hensel_lift_upoly_raw_ir]
  simp only [hcount, ↓reduceIte,
    Generated.StrictHensel.__hensel_factor_count_fits_ir, hfactorFits,
    pure, Except.pure, htarget, bind, Except.bind]
  split
  · simp only [hadjust, Except.bind]
    rw [hbuild]
    simp only [Except.bind]
    rw [hlift]
    simp only [Except.bind]
    rw [hextract]
    simp only [Except.bind]
    rw [hnormalize]
  · contradiction

/-- A successful concrete Hensel entry proves that the source `size_t` factor
count survived its explicit `int`-range guard. -/
theorem __hensel_lift_upoly_raw_ir_factorCountFits_of_success
    (stepOps : Generated.StrictHensel.HenselStepRawOps)
    (treeOps : Generated.StrictHensel.HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64)
    (aTarget : Int32) (hp : 2 ≤ p.toNat)
    (output : Array SparsePolyZZ × ZZ)
    (hrun : Generated.StrictHensel.__hensel_lift_upoly_raw_ir stepOps treeOps
      f factors p aTarget hp = .ok output) :
    factors.size < 2 ^ 31 := by
  rw [Generated.StrictHensel.__hensel_lift_upoly_raw_ir] at hrun
  by_cases hcount : 2 ≤ factors.size
  · simp only [hcount, ↓reduceIte, pure, Except.pure, bind,
      Except.bind] at hrun
    by_cases hfits : factors.size < 2147483648
    · norm_num at hfits ⊢
      exact hfits
    · simp [Generated.StrictHensel.__hensel_factor_count_fits_ir,
        hfits] at hrun
  · simp only [hcount, ↓reduceIte, pure, Except.pure, bind,
      Except.bind] at hrun
    contradiction

/-- A successful concrete Hensel entry also proves that the source assertion
requiring at least two modular factors was taken. -/
theorem __hensel_lift_upoly_raw_ir_factorCount_of_success
    (stepOps : Generated.StrictHensel.HenselStepRawOps)
    (treeOps : Generated.StrictHensel.HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64)
    (aTarget : Int32) (hp : 2 ≤ p.toNat)
    (output : Array SparsePolyZZ × ZZ)
    (hrun : Generated.StrictHensel.__hensel_lift_upoly_raw_ir stepOps treeOps
      f factors p aTarget hp = .ok output) :
    2 ≤ factors.size := by
  rw [Generated.StrictHensel.__hensel_lift_upoly_raw_ir] at hrun
  by_cases hcount : 2 ≤ factors.size
  · exact hcount
  · simp only [hcount, ↓reduceIte, pure, Except.pure, bind,
      Except.bind] at hrun
    contradiction

/-- Successful execution also proves the source exponent contract.  A
negative `Int32` exponent reaches the literal assertion-failure branch of the
generated target helper and therefore cannot produce an output. -/
theorem __hensel_lift_upoly_raw_ir_exponent_of_success
    (stepOps : Generated.StrictHensel.HenselStepRawOps)
    (treeOps : Generated.StrictHensel.HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64)
    (aTarget : Int32) (hp : 2 ≤ p.toNat)
    (output : Array SparsePolyZZ × ZZ)
    (hrun : Generated.StrictHensel.__hensel_lift_upoly_raw_ir stepOps treeOps
      f factors p aTarget hp = .ok output) :
    aTarget = 0 ∨ aTarget > 0 := by
  by_cases hzero : aTarget = 0
  · exact Or.inl hzero
  · right
    by_contra hnotPositive
    have htargetError :
        Generated.StrictHensel.__hensel_lift_target_raw_ir f p aTarget =
          .error .assertionFailure := by
      simp [Generated.StrictHensel.__hensel_lift_target_raw_ir,
        Generated.StrictHensel.__hensel_explicit_target_raw_ir,
        hzero, hnotPositive]
    rw [Generated.StrictHensel.__hensel_lift_upoly_raw_ir] at hrun
    simp only [pure, Except.pure, bind, Except.bind] at hrun
    by_cases hcount : 2 ≤ factors.size
    · by_cases hfits :
          Generated.StrictHensel.__hensel_factor_count_fits_ir
            factors.size = true
      · simp [hcount, hfits, htargetError] at hrun
      · simp [hcount, hfits] at hrun
    · simp [hcount] at hrun

/-- Genuine raw-to-safe and L1-to-L2 composition theorem for the full C++
Hensel entry.  Every intermediate is obtained from the strict generated raw
program before its invariant is instantiated. -/
theorem __hensel_lift_upoly_raw_ir_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (termination : Generated.StrictHensel.DivmodTermination)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (aTarget : Int32)
    (hinvariant : HenselLiftEntryInvariant this termination mulProvider f
      factors aTarget)
    (hfactorCount : 2 ≤ factors.size)
    (hfactorFits : factors.size < 2 ^ 31) :
    ∃ output,
      Generated.StrictHensel.__hensel_lift_upoly_raw_ir
          (strictHenselRawOps termination)
          (strictHenselTreeBuildRawOps this mulProvider)
          f factors this._p aTarget
            (Nat.Prime.two_le (Fact.out : Nat.Prime this._p.toNat)) =
              .ok output ∧
      HenselLiftEntryCorrect termination f factors this._p aTarget output := by
  rcases __hensel_lift_target_raw_ir_refines f this._p aTarget
      hinvariant.sourceLeading hinvariant.degreeFits hinvariant.exponent with
    ⟨target, htargetRun, htargetCorrect⟩
  have htargetNonnegative := hinvariant.targetNonnegative target htargetCorrect
  rcases __hensel_adjust_first_factor_raw_ir_refines f factors this._p
      ⟨hinvariant.sourceLeading, by
        have hzero : 0 < factors.size := lt_of_lt_of_le (by omega)
          hfactorCount
        exact ⟨factors[0], Array.getElem?_eq_getElem hzero⟩⟩ with
    ⟨adjusted, hadjustRun, hadjustCorrect⟩
  have hadjustSize : adjusted.size = factors.size := by
    cases hadjustCorrect with
    | adjusted leading first value hsource hfirst hvalue =>
        have hindex : 0 < factors.size := by
          by_contra hnot
          rw [Array.getElem?_eq_none (by omega)] at hfirst
          contradiction
        simp [Array.set!, hindex]
  let tree := henselTreeBuildTopology 0 factors.size 0
  have hfactorsPositive : 0 < factors.size := by
    exact lt_of_lt_of_le (by omega) hfactorCount
  have htopologyFits : henselTreeInternalNodeCount 0 factors.size < 2 ^ 31 :=
    (henselTreeInternalNodeCount_lt_length 0 factors.size hfactorsPositive).trans
      hfactorFits
  rcases strictHenselTreeBuildRawIR_refines_topology_root this hcfg
      mulProvider adjusted (hinvariant.adjustedCanonical adjusted hadjustCorrect)
      (hinvariant.adjustedNonempty adjusted hadjustCorrect)
      (hinvariant.adjustedFits adjusted hadjustCorrect)
      (hadjustCorrect.monic_of_pos hinvariant.factorsMonic)
      (hinvariant.adjustedPairwise adjusted hadjustCorrect)
      (by rw [hadjustSize]; exact hfactorCount)
      (by rw [hadjustSize]; exact hfactorFits)
      (by rw [hadjustSize]; exact htopologyFits) with
    ⟨nodes, hnodesRun, hroot, hsize, hrootIndex, hleft, hright,
      hextractInvariant, hsemanticInvariant, hrootInvariant,
      hnodesCanonical, hnodesOneHead⟩
  have htreeEq : Generated.StrictHensel.henselTreeBuildTopologyRawIR
      0 factors.size 0 = tree := henselTreeBuildTopologyRawIR_eq 0 factors.size 0
  have hsemanticInvariant' :
      HenselTreeSemanticBuildCertificate this._p.toNat adjusted 0
        0 factors.size tree nodes := by
    simpa [tree, hadjustSize] using hsemanticInvariant
  rcases __hensel_lift_loop_raw_ir_refines termination tree f target.toNat
      this._p.toNat nodes
      (hinvariant.liftReady target adjusted nodes htargetCorrect hadjustCorrect
      hnodesRun) with
    ⟨liftedNodes, outputM, hliftRun, hliftCorrect⟩
  have htreeNodup : (henselLiftTreeIndices tree).Nodup := by
    simpa [tree] using
      (henselTreeBuildTopology_indices_nodup_bounded 0 factors.size 0
        hfactorCount).1
  have hinitialPhysical := hsemanticInvariant'.toPhysicalHeads
  have hliftedPhysical : HenselTreePhysicalHeads 0 factors.size tree
      liftedNodes :=
    hliftCorrect.physicalHeads hinitialPhysical htreeNodup
      (Nat.Prime.two_le (Fact.out : Nat.Prime this._p.toNat))
      (fun h => by omega) (fun h => by omega)
  have hextractInvariant' : HenselExtractInvariant tree nodes := by
    simpa [tree, hadjustSize] using hextractInvariant
  have hliftedExtract :=
    hextractInvariant'.of_topologyEq hliftCorrect.topologyEq
  rcases __hensel_extract_factors_raw_ir_refines tree liftedNodes #[]
      hliftedExtract with ⟨extracted, hextractRun, hextractCorrect⟩
  have hextractedOneHead : HenselFactorArrayOneHeadFrom 1 extracted := by
    apply hextractCorrect.outputOneHeadFrom_empty
    · simpa [tree] using hliftedPhysical
    · exact hfactorCount
  have hliftedCanonical : HenselArrayCanonical liftedNodes :=
    hliftCorrect.arrayCanonical hnodesCanonical
  have hliftedOneHead : HenselArrayHOneHead liftedNodes :=
    hliftCorrect.arrayHOneHead
      (Nat.Prime.two_le (Fact.out : Nat.Prime this._p.toNat))
      hnodesOneHead
  have hemptyCanonical : HenselFactorArrayCanonical (#[] : Array SparsePolyZZ) := by
    intro factor hfactor
    simp at hfactor
  have hextractedCanonical : HenselFactorArrayCanonical extracted :=
    hextractCorrect.outputCanonical hliftedCanonical hemptyCanonical
  rcases __hensel_normalize_result_raw_ir_refines extracted outputM
      (hinvariant.normalizeReady target adjusted nodes liftedNodes outputM
        extracted htargetCorrect hadjustCorrect
        hnodesRun hliftCorrect hextractCorrect) with
    ⟨normalized, hnormalizeRun, hnormalizeCorrect⟩
  have hnormalizedCanonical : HenselFactorArrayCanonical normalized :=
    hnormalizeCorrect.outputCanonical hextractedCanonical
  have hnormalizedOneHead : HenselFactorArrayOneHeadFrom 0 normalized :=
    hnormalizeCorrect.outputOneHead
      (by have := hliftCorrect.outputM_ge_two
            (Nat.Prime.two_le (Fact.out : Nat.Prime this._p.toNat))
          omega)
      hextractedOneHead
  refine ⟨(normalized, outputM), ?_,
    ⟨target, adjusted, nodes, liftedNodes, outputM, extracted,
      htargetCorrect, hadjustCorrect, hsemanticInvariant', hliftCorrect,
      hliftedOneHead, hextractCorrect,
      hnormalizeCorrect, rfl, hnormalizedCanonical, hnormalizedOneHead⟩⟩
  apply henselLiftUpolyRawIR_run_of_stages
    (hcount := hfactorCount)
    (hfactorFits := hfactorFits) (htarget := htargetRun)
    (htargetNonnegative := htargetNonnegative) (hadjust := hadjustRun)
    (hbuild := hnodesRun)
  · simpa [htreeEq] using hliftRun
  · have hroot : tree.rootIndex = 0 := henselTreeBuildTopology_rootIndex _ _ _
    simpa [htreeEq, Generated.StrictHensel.__hensel_extract_factors_raw_ir, hroot]
      using hextractRun
  · exact hnormalizeRun

end Refinement.StrictHensel
