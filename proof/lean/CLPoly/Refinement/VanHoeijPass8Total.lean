import CLPoly.Refinement.VanHoeijPass8Pipeline
import CLPoly.Refinement.VanHoeijRetryTotal

set_option autoImplicit false

namespace Refinement.VanHoeijPass8Pipeline
open Refinement.StrictRecombine

/-- The generated entry succeeds under the same input, representability and
runtime readiness hypotheses as the concrete retry theorem. -/
theorem concrete_lllFactorize_succeeds
    (this : DenseUPolyZp) (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    {f : SparsePolyZZ} {selection : PrimeSelectionResult}
    [Fact (Nat.Prime selection.prime.toNat)]
    (hprime : this._p = selection.prime)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hphysical : StrictSelectPrime.SelectionPhysical selection)
    (hselection : StrictSelectPrime.SelectionCorrect (SparsePolyZZ.toPoly f) selection)
    (hcount : 2 ≤ selection.factors.size) (hcountFits : selection.factors.size < 2 ^ 31)
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hnonempty : 0 < f.size) (hdegree : 0 < (SparsePolyZZ.toPoly f).natDegree)
    (hfits : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 31)
    (hprimitive : (SparsePolyZZ.toPoly f).IsPrimitive)
    (hpositive : (0 : Int) < (SparsePolyZZ.toPoly f).leadingCoeff)
    (hruntime : ∀ target, StrictHensel.HenselLiftRuntimeReadiness this
      StrictHensel.concreteDivmodTermination mulProvider f selection.factors target)
    (height : Int)
    (hheight : height = ((SparsePolyZZ.toPoly f).natDegree *
      2 ^ ((SparsePolyZZ.toPoly f).natDegree - 1) *
      (Finset.range ((SparsePolyZZ.toPoly f).natDegree + 1)).sum
        (fun k => ((SparsePolyZZ.toPoly f).coeff k).natAbs) : Nat))
    (hfeasible : vanHoeijInputThreshold (SparsePolyZZ.toPoly f)
      (Int32.ofNat selection.factors.size) height <
        ((selection.prime.toNat ^ 2147483647 : Nat) : Int))
    (hrecoveryFeasible : heuristicRecoveryTarget f <
      (selection.prime.toNat : Int) ^ 2147483647) :
    ∃ output, Generated.Pass8VanHoeijPipeline.lllFactorize (concreteVanHoeijRetryExecution this
      StrictHensel.concreteDivmodTermination mulProvider) f selection.factors selection.prime
      (Fact.out : Nat.Prime selection.prime.toNat).two_le = .ok output ∧
      FactorZZCorrect (SparsePolyZZ.toPoly f) (output.toList.map SparsePolyZZ.toPoly) := by
  simp only [lllFactorize_eq]
  exact StrictRecombine.concrete_lllFactorize_succeeds this mulProvider hprime hcfg
    hphysical hselection hcount hcountFits hcanonical hnonempty hdegree hfits hprimitive
    hpositive hruntime height hheight hfeasible hrecoveryFeasible

end Refinement.VanHoeijPass8Pipeline
