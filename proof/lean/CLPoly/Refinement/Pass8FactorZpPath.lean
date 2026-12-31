import CLPoly.Refinement.Pass8DDFPath
import CLPoly.Refinement.Pass8SQFPath
import CLPoly.Refinement.FactorZp

/-! Compose on the actual arrays passed between the three Zp stages. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements

open CLPoly.Math
open StrictFactorZp
open CLPoly.Impl.StrictWordArithmetic
open CLPoly.Impl.StrictPolynomialGCDRefinement

def EDFCalls (this : DenseUPolyZp) (f : SparsePolyZp) : Prop :=
  Generated.StrictDDF.Requirements.makeMonicHead f ∧
  Generated.StrictDDF.Requirements.powmodHead f ∧
  f[0]!.2.prime = this._p ∧ Generated.StrictEDF.Requirements.exponentDivisor

/-- Recursive EDF calls and their retries use the same state invariant. -/
theorem edfStateCalls {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (state : Generated.StrictEDF.EDFState (StrictEDF.strictEDFRawOps engine this)) :
    EDFCalls this state.f := by
  have inv : StrictEDF.EDFEntryInvariant this state.f state.d := state.valid
  exact ⟨inv.nonempty, inv.nonempty, edfHead this _ _ inv, exponentDivisor⟩

def FactorCalls (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (f : SparsePolyZp) : Prop :=
  Generated.StrictFactorZp.Requirements.constantHead f ∧
  (0 < get_deg f →
    Generated.StrictDDF.Requirements.makeMonicHead f ∧
    ∃ lc monic parts, ∃ entry : StrictSquarefreeEntry.EntryInvariant this monic,
      Generated.StrictSelectPrime.makeMonic f = .ok (lc, monic) ∧
      strictSQFCall this cfg monic = .ok parts ∧
      SQFPath (StrictSquarefreeEntry.strictSQFRawOps this cfg) ⟨monic, entry⟩ ∧
      ∀ part ∈ parts.toList, DDFEntryPath part.1 ∧ ∃ groups,
        Generated.StrictDDF.__ddf_Zp_raw_ir part.1 = .ok groups ∧
        ∀ item ∈ groups.toList, EDFCalls this item.1)

/-- No extra safety hypothesis is required from the caller of the original
strict factorization entry. The nonconstant branch quantifies over every
element of both intermediate arrays, independent of the RNG state. -/
theorem factorEntry {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this)
    (termination : Generated.StrictEDF.EDFTermination (StrictEDF.strictEDFRawOps engine this))
    (rng : State) (f : SparsePolyZp)
    (canonical : SparsePolyZp.Canonical this._p.toNat f) (nonempty : 0 < f.size)
    (bound : (SparsePolyZp.toPoly this._p.toNat f).natDegree < 2 ^ 62) :
    FactorCalls this cfg f ∧ ∃ lc output,
      Generated.StrictFactorZp.__factor_Zp_raw_ir
        { makeMonic := Generated.StrictSelectPrime.makeMonic
          squarefree := strictSQFCall this cfg
          ddf := Generated.StrictDDF.__ddf_Zp_raw_ir
          edf := strictEDFCall engine this termination } rng f = .ok (lc, output) ∧
      FactorZpCorrect (SparsePolyZp.toPoly this._p.toNat f)
        (Zp.toZMod this._p.toNat lc) (factorResultToL2 this._p.toNat output) := by
  obtain ⟨lc, output, run, correct, _⟩ :=
    StrictFactorZp.__factor_Zp_raw_ir_refines_FactorZpCorrect engine this cfg
      termination rng f canonical nonempty bound
  refine ⟨⟨constantHead _ rng f (lc, output) run, ?_⟩, lc, output, run, correct⟩
  intro positive
  have pos := (StrictDDF.strict_get_deg_pos_iff_natDegree_pos this._p.toNat f
    canonical (lt_trans bound (by omega))).mp positive
  obtain ⟨a, monic, makeRun, canon, hm, _, size, degree⟩ :=
    upolyMakeMonicIR_refines this f canonical nonempty
  have ne : 0 < monic.size := by omega
  have dense : sparseDenseLength monic < 2 ^ 63 := by
    rw [sparseDenseLength_eq_natDegree_add_one this._p.toNat monic canon ne, degree]
    omega
  have ready : SQFReady this monic :=
    ⟨canon, hm, ne, degree ▸ pos, dense, degree ▸ bound⟩
  have entry : StrictSquarefreeEntry.EntryInvariant this monic :=
    ⟨canon, hm, ne, ready.degreePositive, dense⟩
  obtain ⟨parts, sqfRun, _, partsReady⟩ := strictSQFCall_refines this cfg monic ready
  refine ⟨nonempty, a, monic, parts, entry, ?_, sqfRun,
    (sqfEntry this cfg monic entry).1, ?_⟩
  · rw [pass8_makeMonic_eq this f canonical nonempty, makeRun]
  intro part mem
  have valid := (partsReady part mem).toDDFReady
  obtain ⟨groups, ddfRun, _, groupsReady⟩ := strictDDFCall_refines this _ valid
  refine ⟨(ddfEntry this _ valid.canonical valid.degreeBound valid.monic valid.squarefree).1,
    groups, ddfRun, ?_⟩
  intro item hi
  exact edfStateCalls engine this ⟨#[], item.1, item.2, rng, groupsReady item hi⟩

end Refinement.Pass8Requirements
