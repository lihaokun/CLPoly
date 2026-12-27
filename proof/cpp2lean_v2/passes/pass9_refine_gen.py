"""Pass 9: emit the centralized, fully proved public refinement contracts.

The input MIR list is accepted for pipeline compatibility, but public output
is determined by ``REFINEMENT_MAP``.  This pass never emits theorem skeletons,
``sorry`` declarations, or semantic fallbacks.  The generated theorem names
retain the original C++ entry names, including their leading double
underscores, and wrap the checked strict L1-to-L2 proofs.
"""

from __future__ import annotations
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from class_map import REFINEMENT_MAP


# ============================================================
# 输出目录
# ============================================================

REFINEMENT_DIR = Path(__file__).resolve().parent.parent.parent / "lean" / "CLPoly" / "Refinement"


@dataclass(frozen=True)
class LoopTermination:
    measure: str
    decreasing: str
    guard: str
    guard_name: str


def strictify_loop(source: str, termination: LoopTermination | None = None) -> str:
    """Preserve the Pass 8 loop body and add only erased termination evidence."""
    if termination is None:
        if not source.startswith("def ") or "\ntermination_by " not in source:
            raise ValueError("Pass 8 loop needs a termination template")
        return source

    if not source.startswith("partial def "):
        raise ValueError("a new termination template requires a partial Pass 8 loop")
    guard = f"if {termination.guard} then"
    if source.count(guard) != 1:
        raise ValueError(f"expected one occurrence of the Pass 8 guard: {guard}")
    named_guard = f"if {termination.guard_name} : {termination.guard} then"
    body = source.removeprefix("partial ").replace(guard, named_guard, 1)
    separator = "" if termination.decreasing.startswith("\n") else " "
    return (
        body + f"\ntermination_by {termination.measure}"
        f"\ndecreasing_by{separator}{termination.decreasing}"
    )


def _emit_verified_contract(info: dict) -> str:
    """Emit one checked public wrapper around an already-proved strict theorem."""
    contract = info["verified_contract"]
    theorem_name = contract["theorem_name"]
    proof_theorem = contract["proof_theorem"]
    if contract["kind"] == "strict_select_prime":
        return f'''/-- Generated public contract for the original C++
`__select_prime` entry.  The strict L1 program uses well-founded machine-prime
enumeration and executes modular reduction, derivative/GCD, make-monic, DDF,
and EDF for every accepted candidate. -/
theorem {theorem_name}
    {{State : Type}} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : StrictSelectPrime.CandidateRuntimeProvider engine)
    (initialRng : State) (useLargePrime : Bool) (f : SparsePolyZZ)
    (hinitialPrimeCorrect : Nat.Prime
      (if useLargePrime then
        ((18446744073709551615 : UInt64) - 58).toNat
      else (2 : UInt64).toNat))
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hnonempty : 0 < f.size)
    (hdegree : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (hdegreeBound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (hlcSemantic : ∀ p : UInt64, Nat.Prime p.toNat →
      ((SparsePolyZZ.front! f).2 : ZMod p.toNat) =
        ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod p.toNat))
    (result : PrimeSelectionResult)
    (hrun : Generated.StrictSelectPrime.__select_prime_raw_ir
      (StrictSelectPrime.selectPrimeRawOps
        (StrictSelectPrime.concreteTryCandidate engine provider))
      (StrictSelectPrime.selectPrimeTermination
        (StrictSelectPrime.concreteTryCandidate engine provider))
      initialRng useLargePrime f = .ok result) :
    StrictSelectPrime.SelectionCorrect (SparsePolyZZ.toPoly f) result ∧
      StrictSelectPrime.SelectionPhysical result := by
  exact {proof_theorem} engine provider initialRng useLargePrime f
    hinitialPrimeCorrect hcanonical hnonempty hdegree hdegreeBound
      hlcSemantic result hrun
'''
    if contract["kind"] == "strict_factor_zp":
        return f"""/-- Generated public end-to-end contract for the original C++ `__factor_Zp`
entry.  Its executable side is the source-shaped strict L1 entry, including
make-monic, SQF, DDF, EDF, multiplicity attachment, RNG threading and the
sorted permutation under the emitted source comparator. -/
theorem {theorem_name}
    {{State : Type}} (engine : Generated.StrictEDF.RandomEngine State)
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (termination : Generated.StrictEDF.EDFTermination
      (StrictEDF.strictEDFRawOps engine this))
    (initialRng : State)
    (f : SparsePolyZp)
    (hcanonical : SparsePolyZp.Canonical this._p.toNat f)
    (hnonempty : 0 < f.size)
    (hdegreeBound :
      (SparsePolyZp.toPoly this._p.toNat f).natDegree < 2 ^ 62) :
    let ops : Generated.StrictFactorZp.FactorZpRawOps State := {{
      makeMonic := Generated.StrictSelectPrime.makeMonic
      squarefree := StrictFactorZp.strictSQFCall this hcfg
      ddf := Generated.StrictDDF.__ddf_Zp_raw_ir
      edf := StrictFactorZp.strictEDFCall engine this termination }}
    ∃ lc output,
      Generated.StrictFactorZp.__factor_Zp_raw_ir ops initialRng f =
        .ok (lc, output) ∧
      FactorZpCorrect (SparsePolyZp.toPoly this._p.toNat f)
        (Zp.toZMod this._p.toNat lc)
        (StrictFactorZp.factorResultToL2 this._p.toNat output) ∧
      (∀ item ∈ output.toList,
        SparsePolyZp.Canonical this._p.toNat item.1) ∧
      StrictFactorZp.FactorDegreeOrdered output := by
  exact {proof_theorem} engine this hcfg termination
    initialRng f hcanonical hnonempty hdegreeBound
"""
    if contract["kind"] == "strict_factor_zz":
        return f"""/-- Public contract for the new source-shaped
C++ `__factor_squarefree_primitive_ZZ` model: strict prime selection followed
by certificate-only van Hoeij retries at increasing Hensel precision, with no
Zassenhaus fallback. This wrapper states partial correctness (a successful run
is correct); retry success is proved separately in
`Refinement.VanHoeijPass8Pipeline.concrete_lllFactorize_succeeds`. The Pass 8-derived outer, retry and recombination runs agree with their
Strict counterparts under the checked primitive bindings. -/
theorem {theorem_name}
    {{State : Type}} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : StrictSelectPrime.CandidateRuntimeProvider engine)
    (initialRng : State) (useLargePrime : Bool) (f : SparsePolyZZ)
    (hinitialPrimeCorrect : Nat.Prime
      (if useLargePrime then
        ((18446744073709551615 : UInt64) - 58).toNat
      else (2 : UInt64).toNat))
    (hhenselInvariant : ∀ (selection : PrimeSelectionResult)
      (hp : Nat.Prime selection.prime.toNat),
      StrictFactorZZ.concreteSelectPrime engine provider initialRng f useLargePrime = .ok selection →
      StrictSelectPrime.SelectionCorrect (SparsePolyZZ.toPoly f) selection →
      StrictSelectPrime.SelectionPhysical selection → 2 ≤ selection.factors.size →
      ∀ aTarget : Int32,
      let candidate := provider.physical selection.prime hp
      @StrictHensel.HenselLiftRuntimeReadiness candidate.dense
        StrictHensel.concreteDivmodTermination candidate.mul
        f selection.factors aTarget)
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hprimitive : (SparsePolyZZ.toPoly f).IsPrimitive)
    (hnonempty : 0 < f.size)
    (hdegree : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (hdegree31 : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 31)
    (output : Array SparsePolyZZ)
    (hrun : VanHoeijPass8Pipeline.concreteFactorSquarefree engine provider initialRng useLargePrime f
      hinitialPrimeCorrect hcanonical hnonempty hdegree hdegree31 = .ok output) :
    FactorZZCorrect (SparsePolyZZ.toPoly f)
      (output.toList.map SparsePolyZZ.toPoly) := by
  rw [VanHoeijPass8Pipeline.concreteFactorSquarefree_eq] at hrun
  exact {proof_theorem} engine provider initialRng useLargePrime f
    hinitialPrimeCorrect hcanonical hnonempty hdegree hdegree31 hprimitive
      hhenselInvariant output hrun
"""
    if contract["kind"] == "strict_squarefree_zp":
        return f"""/-- Generated public contract for the original C++ `__squarefree_Zp` entry.
The executable side is the strict, well-founded L1 semantics; the result is
identified with the L2 `sqfZp` model. -/
theorem {theorem_name}
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (source : SparsePolyZp)
    (hcanonical : SparsePolyZp.Canonical this._p.toNat source)
    (hmonic : (SparsePolyZp.toPoly this._p.toNat source).Monic)
    (hnonempty : 0 < source.size)
    (hpositive : 0 < (SparsePolyZp.toPoly this._p.toNat source).natDegree)
    (hbound : CLPoly.Impl.StrictPolynomialGCDRefinement.sparseDenseLength source < 2 ^ 63) :
    ∃ factors,
      Generated.StrictSquarefreeZp.__squarefree_Zp_raw_ir
          (StrictSquarefreeEntry.strictSQFRawOps this hcfg)
          source (fun _ => ⟨hcanonical, hmonic, hnonempty, hpositive,
            hbound.le⟩) = .ok factors ∧
      toPolyList factors this._p.toNat =
        sqfZp (SparsePolyZp.toPoly this._p.toNat source) ∧
      ∀ item ∈ factors.toList,
        SparsePolyZp.Canonical this._p.toNat item.1 := by
  exact {proof_theorem} this hcfg source hcanonical hmonic
    hnonempty hpositive hbound.le
"""
    if contract["kind"] == "strict_ddf_zp":
        return f"""/-- Generated public contract for the original C++ `__ddf_Zp` entry.
The executable side is the strict, well-founded L1 semantics; the result is
identified with the L2 `ddf` model. -/
theorem {theorem_name}
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp)
    (hfPrime : f[0]!.2.prime = this._p)
    (hfCanonical : SparsePolyZp.Canonical this._p.toNat f)
    (hfDegree : ∀ term ∈ f.toList, term.1.deg < 2 ^ 62)
    (hfMonic : (SparsePolyZp.toPoly this._p.toNat f).Monic)
    (hfSquarefree : Squarefree (SparsePolyZp.toPoly this._p.toNat f)) :
    ∃ output,
      Generated.StrictDDF.__ddf_Zp_raw_ir f = .ok output ∧
      StrictDDF.ddfResultToL2 this._p.toNat output =
        ddf (SparsePolyZp.toPoly this._p.toNat f) ∧
      (∀ item ∈ output.toList,
        SparsePolyZp.Canonical this._p.toNat item.1) ∧
      (∀ item ∈ output.toList,
        0 < (SparsePolyZp.toPoly this._p.toNat item.1).natDegree) ∧
      ∀ item ∈ output.toList, 0 < item.2.toNat := by
  exact {proof_theorem} this f hfPrime
    hfCanonical hfDegree hfMonic hfSquarefree
"""
    if contract["kind"] == "strict_edf_zp":
        return f"""/-- Generated public contract for the original C++ `__edf_Zp` entry.
The executable side is the strict, well-founded L1 semantics. The new
factors and advanced RNG form a stateful L2 run and satisfy `EDFCorrect`. -/
theorem {theorem_name}
    {{State : Type}} (engine : Generated.StrictEDF.RandomEngine State)
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (termination : Generated.StrictEDF.EDFTermination
      (StrictEDF.strictEDFRawOps engine this))
    (result : Array SparsePolyZp) (f : SparsePolyZp) (d : UInt64)
    (rng : State) (hinvariant : StrictEDF.EDFEntryInvariant this f d)
    (hresultCanonical : ∀ factor ∈ result.toList,
      SparsePolyZp.Canonical this._p.toNat factor) :
    ∃ output rng' factors,
      Generated.StrictEDF.__edf_Zp_raw_ir
          (StrictEDF.strictEDFRawOps engine this)
          (StrictEDF.strictEDFSplitLaw engine this) termination
          result f d rng hinvariant = .ok (output, rng') ∧
      StrictEDF.edfResultToL2 this._p.toNat output =
        StrictEDF.edfResultToL2 this._p.toNat result ++ factors ∧
      EDFCorrect (SparsePolyZp.toPoly this._p.toNat f) d.toNat factors ∧
      (∀ factor ∈ output.toList, SparsePolyZp.Canonical this._p.toNat factor) ∧
      EDFRun (StrictEDF.sourceEDFDraw engine this._p) d.toNat
        (SparsePolyZp.toPoly this._p.toNat f) rng factors rng' := by
  exact {proof_theorem} engine this termination result f d rng
    hinvariant hresultCanonical
"""
    if contract["kind"] == "strict_hensel_eea":
        return f"""/-- Generated public contract for the polynomial extended
Euclidean entry used by Hensel tree construction. The executable side is the
strict degree-measured L1 loop, including generated division, inverse, and
terminal coefficient scaling; its first result is the L2 monic gcd and all
three concrete results satisfy the Bézout contract. Both arrays must be
nonempty, as required by the C++ assertion on F and G. -/
theorem {theorem_name}
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (left right : SparsePolyZp)
    (hleftCanonical : SparsePolyZp.Canonical this._p.toNat left)
    (hrightCanonical : SparsePolyZp.Canonical this._p.toNat right)
    (hleftNonempty : 0 < left.size) (hrightNonempty : 0 < right.size) :
    ∃ gcd s t,
      Generated.Pass8HenselPipeline.eeaInitial left right =
        .ok (Generated.StrictHensel.henselEEAInitialState this._p left right) ∧
      Generated.StrictHensel.__polynomial_GCD_eea_raw_ir
          (StrictHensel.strictHenselEEARawOps this)
          (StrictHensel.strictHenselEEATermination this)
          (Generated.StrictHensel.henselEEAInitialState this._p left right) =
        .ok (gcd, s, t) ∧
      HenselPass8Pipeline.EEAFiniteRun (StrictHensel.strictHenselEEARawOps this)
        (Generated.StrictHensel.henselEEAInitialState this._p left right)
        (gcd, s, t) ∧
      SparsePolyZp.toPoly this._p.toNat gcd =
        SparsePolyZp.toPoly this._p.toNat s *
            SparsePolyZp.toPoly this._p.toNat left +
          SparsePolyZp.toPoly this._p.toNat t *
            SparsePolyZp.toPoly this._p.toNat right ∧
      (SparsePolyZp.toPoly this._p.toNat gcd).Monic ∧
      SparsePolyZp.toPoly this._p.toNat gcd ∣
        SparsePolyZp.toPoly this._p.toNat left ∧
      SparsePolyZp.toPoly this._p.toNat gcd ∣
        SparsePolyZp.toPoly this._p.toNat right ∧
      SparsePolyZp.toPoly this._p.toNat gcd =
        GCDMonoid.gcd
          (SparsePolyZp.toPoly this._p.toNat left)
          (SparsePolyZp.toPoly this._p.toNat right) := by
  obtain ⟨gcd, s, t, hrun, hcorrect⟩ := {proof_theorem} this hcfg left right
    hleftCanonical hrightCanonical hleftNonempty
  have hinitial := HenselPass8Pipeline.eeaInitial_eq_of_canonical this._p
    (Nat.Prime.two_le (Fact.out : Nat.Prime this._p.toNat))
    left right hleftCanonical hleftNonempty hrightNonempty
  exact ⟨gcd, s, t, hinitial, hrun, (HenselPass8Pipeline.strictEEA_iff_finiteRun
    _ (StrictHensel.strictHenselEEATermination this) _ _).mp hrun, hcorrect⟩
"""
    if contract["kind"] == "strict_hensel_step":
        return f"""/-- Generated public contract for the original C++ `__hensel_step` entry.
The executable side is the exact strict raw L1 program, and its output
satisfies the L2 quadratic Hensel-step invariant without a model fallback. -/
theorem {theorem_name}
    (node : HenselNode) (f : SparsePolyZZ) (m : Nat)
    (hinvariant : StrictHensel.HenselStepRefinementInvariant
      StrictHensel.concreteDivmodTermination node f m) :
    ∃ output,
      Generated.StrictHensel.__hensel_step_raw_ir
          (StrictHensel.strictHenselRawOps
            StrictHensel.concreteDivmodTermination)
          node f (m : Int) = .ok output ∧
      StrictHensel.HenselStepCorrect f m node output := by
  exact {proof_theorem} StrictHensel.concreteDivmodTermination node f m hinvariant
"""
    if contract["kind"] == "strict_hensel_lift_recursive":
        return f"""/-- Generated public contract for the original C++
`__hensel_lift_recursive` entry.  The executable side performs the exact
Pass 8 traversal from the source index. The finite witness proves descent;
the semantic trace proves every concrete node update is a quadratic Hensel step. -/
theorem {theorem_name}
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (idx : Int32) (target : SparsePolyZZ) (m : Nat)
    (hroot : idx.toInt = (tree.rootIndex : Int))
    (hinvariant : StrictHensel.HenselLiftRecursiveRefinementInvariant
      StrictHensel.concreteDivmodTermination tree nodes target m) :
    ∃ output,
      Generated.StrictHensel.liftRecursiveAt
          (StrictHensel.strictHenselRawOps
            StrictHensel.concreteDivmodTermination)
          tree nodes idx.toInt64.toUInt64.toNat target (m : Int) = .ok output ∧
      StrictHensel.HenselLiftRecursiveCorrect
        StrictHensel.concreteDivmodTermination m tree nodes target output := by
  exact {proof_theorem} StrictHensel.concreteDivmodTermination tree nodes idx target m
    hroot hinvariant
"""
    if contract["kind"] == "strict_hensel_extract_factors":
        return f"""/-- Generated public contract for the original C++
`__hensel_extract_factors` entry.  The executable side performs the exact
left-before-right traversal from the source index and follows the concrete
node fields. The matching finite tree certifies recursion, and the semantic
trace records which leaf factors are appended to the input array. -/
theorem {theorem_name}
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (idx : Int32) (factors : Array SparsePolyZZ)
    (hroot : idx.toInt = (tree.rootIndex : Int))
    (hinvariant : StrictHensel.HenselExtractInvariant tree nodes) :
    ∃ output,
      Generated.StrictHensel.extractFactorsAt tree nodes idx.toInt64.toUInt64.toNat
        factors = .ok output ∧
      StrictHensel.HenselExtractCorrect tree nodes factors output := by
  exact {proof_theorem} tree nodes idx factors hroot hinvariant
"""
    if contract["kind"] == "strict_hensel_tree_build":
        return f"""/-- Generated public contract for the original C++
`__hensel_tree_build` entry. The actual strict raw builder allocates exactly
the canonical preorder topology and produces the invariant consumed by the
generated extraction traversal; no mathematical tree is supplied as an
oracle. -/
theorem {theorem_name}
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hprodFits : StrictHensel.TreeProductFits this._p.toNat factors)
    (hfactorsMonicAfterZero : ∀ index (hindex : index < factors.size),
      0 < index → (SparsePolyZp.toPoly this._p.toNat
        (getElem factors index hindex)).Monic)
    (hpairwise : ∀ i j (hi : i < factors.size) (hj : j < factors.size),
      i < j → IsCoprime
        (SparsePolyZp.toPoly this._p.toNat (getElem factors i hi))
        (SparsePolyZp.toPoly this._p.toNat (getElem factors j hj)))
    (htwo : 2 ≤ factors.size)
    (hfactorFits : factors.size < 2 ^ 31)
    (hfitsInt32 : StrictHensel.henselTreeInternalNodeCount
      0 factors.size < 2 ^ 31) :
    let tree := StrictHensel.henselTreeBuildTopology 0 factors.size 0
    ∃ output,
      Generated.Pass8HenselPipeline.treeRoot factors
          (Generated.Pass8HenselPipeline.treeRun
            (StrictHensel.strictHenselTreeBuildRawOps this mulProvider) factors) =
        .ok output ∧
      ∃ hroot : 0 < output.size,
      output.size = tree.nodeCount ∧ tree.rootIndex = 0 ∧
      StrictHensel.liftChildMatches (getElem output 0 hroot).left
        (match tree with | .node _ left _ => left) ∧
      StrictHensel.liftChildMatches (getElem output 0 hroot).right
        (match tree with | .node _ _ right => right) ∧
      StrictHensel.HenselExtractInvariant tree output ∧
      StrictHensel.HenselTreeSemanticBuildCertificate this._p.toNat factors 0
        0 factors.size tree output ∧
      StrictHensel.HenselTreeNodeInitialInvariant this._p.toNat factors
        0 factors.size (getElem output 0 hroot) ∧
      StrictHensel.HenselArrayCanonical output ∧
      StrictHensel.HenselArrayHOneHead output := by
  simp only [← HenselPass8Pipeline.strictTreeRoot_eq_source
    (StrictHensel.strictHenselTreeBuildRawOps this mulProvider) factors this._p]
  exact {proof_theorem} this hcfg mulProvider factors hfactors
    hfactorsNonempty hprodFits hfactorsMonicAfterZero hpairwise htwo hfactorFits
      hfitsInt32
"""
    if contract["kind"] == "strict_hensel_lift_upoly":
        return f"""/-- Generated public contract for the original C++
`__hensel_lift` entry. The source-derived L1 program executes target
selection, coefficient adjustment, tree construction, quadratic lifting,
leaf extraction, and normalization; the L2 trace records every actual stage
result without an oracle, fallback, or fuel parameter. -/
theorem {theorem_name}
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (aTarget : Int32)
    (hinvariant : StrictHensel.HenselLiftEntryInvariant this
      StrictHensel.concreteDivmodTermination mulProvider f factors aTarget)
    (hfactorCount : 2 ≤ factors.size)
    (hfactorFits : factors.size < 2 ^ 31) :
    ∃ output,
      Generated.Pass8HenselPipeline.liftBody
          (StrictHensel.strictHenselRawOps
            StrictHensel.concreteDivmodTermination)
          (StrictHensel.strictHenselTreeBuildRawOps this mulProvider)
          f factors this._p aTarget
            (Nat.Prime.two_le (Fact.out : Nat.Prime this._p.toNat)) =
              .ok output ∧
      StrictHensel.HenselLiftEntryCorrect
        StrictHensel.concreteDivmodTermination f factors this._p aTarget
        output := by
  rw [← HenselPass8Pipeline.strictLift_eq_source _ _ _ _ _ _ _
    hinvariant.sourceLeading hinvariant.exponent]
  exact {proof_theorem} this hcfg
    StrictHensel.concreteDivmodTermination mulProvider f factors aTarget
      hinvariant hfactorCount hfactorFits
"""
    raise ValueError(f"unsupported verified contract kind: {contract['kind']}")


def _emit_verified_contracts_file(infos: list[dict]) -> str:
    """Emit the single discoverable module containing every closed contract."""
    contracts = [info for info in infos if "verified_contract" in info]
    # Lead with the two user-facing end-to-end results.  Component contracts
    # follow in source-pipeline order, so opening Generated.lean presents the
    # conclusion before its implementation detail.
    contract_order = {
        "strict_factor_zp": 0,
        "strict_factor_zz": 1,
        "strict_select_prime": 2,
        "strict_squarefree_zp": 3,
        "strict_ddf_zp": 4,
        "strict_edf_zp": 5,
        "strict_hensel_eea": 6,
        "strict_hensel_step": 7,
        "strict_hensel_lift_recursive": 8,
        "strict_hensel_extract_factors": 9,
        "strict_hensel_tree_build": 10,
        "strict_hensel_lift_upoly": 11,
    }
    contracts.sort(key=lambda info: contract_order[
        info["verified_contract"]["kind"]])
    imports = sorted({info["verified_contract"]["proof_import"] for info in contracts})
    lines = [
        "-- Auto-generated by cpp2lean v2 Pass 9 (refine_gen)",
        "-- Do not edit: all completed public L1 → L2 contracts live here.",
        "",
        *(f"import {module}" for module in imports),
        "",
        "set_option autoImplicit false",
        "set_option linter.style.nameCheck false",
        "",
        "open Polynomial",
        "open CLPoly.Math",
        "",
        "namespace Refinement",
        "",
    ]
    for info in contracts:
        lines.extend((_emit_verified_contract(info).rstrip(), ""))
    lines.extend(("end Refinement", ""))
    return "\n".join(lines)


# ============================================================
# Pass 9 入口
# ============================================================

def refine_gen_pass(_top_funcs: list[object] | None = None) -> None:
    # Public refinement output is deliberately centralized.  Incomplete
    # per-algorithm skeletons used to obscure which contracts were actually
    # proved and introduced `sorry` declarations beside the checked API.
    out_path = REFINEMENT_DIR / "Generated.lean"
    out_path.write_text(_emit_verified_contracts_file(list(REFINEMENT_MAP.values())))
    print(f"  Verified refinements: {out_path}", file=sys.stderr)


def main():
    import json
    from pass1_parse import parse_pass
    from pass2_ref_elim import ref_elim_pass
    from pass2b_callsite_ref_elim import callsite_ref_elim_pass
    from pass3_lambda_lift import lambda_lift_pass
    from pass3b_lambda_ref_elim import lambda_ref_elim_pass
    from pass4_iter_recognize import iter_recognize_pass
    from pass5_operator_resolve import EDFRNG_DRAW, operator_resolve_pass
    from pass6_ssa_build import ssa_build_pass
    from pass7_loop_lower import loop_lower_pass

    ast_cache = Path(__file__).resolve().parent.parent / "tests" / "ast_cache"
    targets = [k for k in REFINEMENT_MAP if not k.startswith("_loop_")]
    mirs = []
    for fn in targets:
        cache = ast_cache / f"{fn}.json"
        if not cache.exists():
            print(f"  skip: {fn} (no AST cache)", file=sys.stderr)
            continue
        try:
            with open(cache) as f:
                ast = json.load(f)
            h = lambda_ref_elim_pass(lambda_lift_pass(callsite_ref_elim_pass(
                ref_elim_pass(parse_pass(ast)))))
            h3 = iter_recognize_pass(h)
            h4, _ = operator_resolve_pass(h3)
            h4 = callsite_ref_elim_pass(h4, callee_filter={"Rng.next_advance", EDFRNG_DRAW})
            mir0 = ssa_build_pass(h4)
            mir1 = loop_lower_pass(mir0)
            mirs.append(mir1)
        except Exception as e:
            print(f"  error: {fn} ({type(e).__name__}: {e})", file=sys.stderr)
    refine_gen_pass(mirs)


if __name__ == "__main__":
    main()
