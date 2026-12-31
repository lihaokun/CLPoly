import CLPoly.Refinement.HenselPass8Divmod
import CLPoly.Refinement.Hensel.Lift

/-! Actual division calls in the two consecutive quadratic lifting phases. -/
set_option autoImplicit false

namespace Refinement.StrictHensel.Pass8Divmod
open _root_.Generated.StrictHensel

def factorDividend (node : HenselNode) (f : SparsePolyZZ) (m : ZZ) :=
  let gh := pairVecMulHeapLoop (pairVecMulProducts node.g node.h) #[]
  let difference := pairVecSubLoop f gh 0 0 #[]
  let e := divideThenReduceCoeffs difference m
  pairVecMulHeapLoop (pairVecMulProducts node.s e) #[]

def bezoutDividend (node : HenselNode) (m : ZZ) :=
  let sg := pairVecMulHeapLoop (pairVecMulProducts node.s node.g) #[]
  let th := pairVecMulHeapLoop (pairVecMulProducts node.t node.h) #[]
  let oneMinusSg := pairVecSubLoop (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
  let difference := pairVecSubLoop oneMinusSg th 0 0 #[]
  let ep := divideThenReduceCoeffs difference m
  pairVecMulHeapLoop (pairVecMulProducts node.s ep) #[]

/-- The source clears the output buffers. Both executions return identical
arrays for every choice of initial buffers. -/
def DivisionCall (t : DivmodTermination) (f g : SparsePolyZZ) (m : ZZ) : Prop :=
  ∃ result, __upoly_divmod_mod_raw_ir t f g m = .ok result ∧
    ∀ q r, EntryRun q r f g m result

theorem divisionCall (t : DivmodTermination) (f g : SparsePolyZZ) (m : ZZ)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (bound : DegreesBound f) (live : 0 < g.size)
    (degree : g[0]!.1.deg < 2 ^ 63) (head : HeadDominates g)
    (valid : t.inputValid g (modCoeffOutput f m))
    (invert : (ZZ.invert 0 g[0]!.2 m).1 = true) :
    DivisionCall t f g m := by
  have ne : g.isEmpty = false := by simp [Array.isEmpty, Nat.ne_of_gt live]
  obtain ⟨q, r, run⟩ := __upoly_divmod_mod_raw_ir_terminates t f g m ne valid invert
  exact ⟨(q, r), run, fun a b => pass8_modDivmod_of_strict_success t a b f g m hf hg
    bound (fun term ht => Nat.lt_of_le_of_lt (head term ht) degree) _ run⟩

def StepCalls (t : DivmodTermination) (node : HenselNode) (f : SparsePolyZZ)
    (m : Nat) (out : HenselNode) : Prop :=
  __hensel_step_raw_ir (strictHenselRawOps t) node f m = .ok out ∧
  DivisionCall t (factorDividend node f m) node.h m ∧
  ∃ mid, __hensel_step_factor_phase_raw_ir (strictHenselRawOps t) node f m = .ok mid ∧
    DivisionCall t (bezoutDividend mid m) mid.h m ∧
    __hensel_step_bezout_phase_raw_ir (strictHenselRawOps t) mid m = .ok out

set_option maxHeartbeats 1600000 in
theorem stepCalls (t : DivmodTermination) (node : HenselNode) (f : SparsePolyZZ)
    (m : Nat) (inv : HenselStepRefinementInvariant t node f m) :
    ∃ out, StepCalls t node f m out ∧ HenselStepCorrect f m node out := by
  obtain ⟨out, run, correct⟩ := __hensel_step_raw_ir_refines t node f m inv
  obtain ⟨mid, first, props⟩ :=
    __hensel_step_factor_phase_raw_ir_refines t node f m inv.positiveModulus
      inv.targetCanonical inv.gCanonical inv.hCanonical inv.hNonempty inv.hDegree
      inv.hHead inv.hInvertible inv.factorDifferenceDivisible inv.factorSeBound
      inv.factorDivmodValid inv.inputInvariant
  have hcanon := props.2.2.2.2.2.2.1
  have ready := inv.bezoutReady mid first
  refine ⟨out, ⟨run, ?_, mid, first, ?_, ?_⟩, correct⟩
  · refine divisionCall t _ _ _ ?_ inv.hCanonical
      inv.factorSeBound inv.hNonempty inv.hDegree inv.hHead inv.factorDivmodValid inv.hInvertible
    unfold factorDividend
    exact pairVecMul_canonical _ _
  · refine divisionCall t _ _ _ ?_ hcanon
      ready.sepBound ready.hNonempty ready.hDegree ready.hHead ready.divmodValid ready.hInvertible
    unfold bezoutDividend
    exact pairVecMul_canonical _ _
  · unfold __hensel_step_raw_ir at run
    rw [first] at run
    exact run

end Refinement.StrictHensel.Pass8Divmod
