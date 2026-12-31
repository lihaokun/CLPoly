import CLPoly.Refinement.Pass8Packing
import CLPoly.Refinement.Pass8GCDPath
import CLPoly.Refinement.Pass8FactorZZPath
import CLPoly.Refinement.Pass8FactorZpPath
import CLPoly.Refinement.Pass8SelectionPath
import CLPoly.Refinement.Pass8HenselPath

/-! Reviewed types for the operation contracts. Changing hypotheses requires
independent review. Use @ to expose implicit parameters of the proof terms. -/

set_option autoImplicit false
-- The names of hypotheses are retained to compare full source statements.
set_option linter.unusedVariables false

namespace Refinement.Pass8Requirements

open CLPoly.Math
open Refinement.StrictDDF
open Refinement.StrictFactorZp
open Generated.StrictDDF (_loop___ddf_Zp_0_ir)
open Generated.StrictSquarefreeZp
open Refinement.StrictSquarefreeEntry
open CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictWordArithmetic

example : ∀ (f out : SparsePolyZp) (run : StrictDDF.strictMakeMonicIR f = .ok out),
    Generated.StrictDDF.Requirements.makeMonicHead f :=
  @makeMonicHead

example : ∀ {this : DenseUPolyZp}
    {original : Polynomial (ZMod this._p.toNat)} {d : UInt64} {f h : SparsePolyZp}
    {result : Array (SparsePolyZp × UInt64)} {prime : UInt64}
    (inv : StrictDDF.DDFLoopInvariant this original d f h result prime)
    [Fact (Nat.Prime this._p.toNat)],
    Generated.StrictDDF.Requirements.powmodHead f :=
  @powmodHead

example : ∀ {this : DenseUPolyZp}
    {original : Polynomial (ZMod this._p.toNat)} {d : UInt64} {f h : SparsePolyZp}
    {result : Array (SparsePolyZp × UInt64)} {prime : UInt64}
    (inv : StrictDDF.DDFLoopInvariant this original d f h result prime),
    Generated.StrictDDF.Requirements.twiceDegree d :=
  @twiceDegree

example : ∀ {this : DenseUPolyZp}
    {original : Polynomial (ZMod this._p.toNat)} {d : UInt64} {f h : SparsePolyZp}
    {result : Array (SparsePolyZp × UInt64)} {prime : UInt64}
    (inv : StrictDDF.DDFLoopInvariant this original d f h result prime)
    [Fact (Nat.Prime this._p.toNat)] (positive : 0 < get_deg f),
    Generated.StrictDDF.Requirements.outputDegree
      (Generated.StrictDDF.__upoly_make_monic_ir f (powmodHead inv)).2 :=
  @outputDegree

example : ∀ (f : SparsePolyZp) (out : Array (SparsePolyZp × UInt64))
    (run : Generated.StrictDDF.__ddf_Zp_raw_ir f = .ok out),
    Generated.StrictDDF.Requirements.ddfHead f :=
  @ddfHead

example : Generated.StrictEDF.Requirements.exponentDivisor :=
  @exponentDivisor

example : ∀ {State : Type} (ops : Generated.StrictFactorZp.FactorZpRawOps State)
    (rng : State) (f : SparsePolyZp) (out : Zp × Array (SparsePolyZp × UInt64))
    (run : Generated.StrictFactorZp.__factor_Zp_raw_ir ops rng f = .ok out),
    Generated.StrictFactorZp.Requirements.constantHead f :=
  @constantHead

example : ∀ {State : Type} (ops : Generated.StrictSelectPrime.SelectPrimeRawOps State)
    (term : Generated.StrictSelectPrime.PrimeEnumerationTermination ops)
    (rng : State) (large : Bool) (f : SparsePolyZZ) (out : PrimeSelectionResult)
    (run : Generated.StrictSelectPrime.__select_prime_raw_ir ops term rng large f = .ok out),
    Generated.StrictSelectPrime.Requirements.selectionHead f :=
  @selectionHead

example : ∀ (pn : UInt64) (norm : CLPoly.Impl.StrictWordArithmetic.limbBase / 2 ≤ pn.toNat),
    Generated.StrictGCD.Requirements.preinverse pn :=
  @preinverse

example : ∀ (b : UInt64)
    (valid : Generated.StrictGCD.Requirements.firstRemainder b ∨
             Generated.StrictGCD.Requirements.nextRemainder b),
    Generated.StrictGCD.Requirements.quotient b :=
  @quotient

example : ∀ (p : UInt64) (hp : p ≠ 0),
    Generated.StrictGCD.Requirements.modulus p :=
  @modulus

example : ∀ (c : UInt64) (active : (c != 0) = true),
    Generated.StrictGCD.Requirements.nextRemainder c :=
  @nextRemainder

example : ∀ (i : UInt64) (hi : 0 < i.toNat),
    Generated.StrictGCD.Requirements.firstRemainder i :=
  @firstRemainder

example : ∀ (lo hi : UInt64),
    Generated.StrictGCD.Requirements.mulCarry lo hi :=
  @mulCarry

example : ∀ (lo hi : UInt64),
    Generated.StrictGCD.Requirements.highCarry lo hi :=
  @highCarry

example : ∀ (lo hi : UInt64),
    Generated.StrictGCD.Requirements.lowCarry lo hi :=
  @lowCarry

example : ∀ (term : UMonomial × Zp),
    Generated.StrictSquarefreeZp.Requirements.rootDegree term :=
  @rootDegree

example : ∀ (f : SparsePolyZp) (i : Nat) (hi : i < f.size)
    (bound : ∀ term ∈ f.toList, term.1.deg < 2 ^ 63) (p : UInt64),
    Generated.StrictSquarefreeZp.Requirements.rootQuotient f[i]! p :=
  @rootQuotient

example : ∀ (p : Nat) [hp : Fact (Nat.Prime p)] (f : SparsePolyZp)
    (hne : 0 < f.size) (canonical : SparsePolyZp.Canonical p f),
    Generated.StrictSquarefreeZp.Requirements.rootPrime (SparsePolyZp.front! f).2.prime :=
  @rootPrime

example : ∀ (f out : SparsePolyZp) (run : StrictSquarefreeZp.extractPthRootIR f = .ok out),
    Generated.StrictSquarefreeZp.Requirements.rootHead f :=
  @rootHead

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)] (f : SparsePolyZp)
    (inv : StrictSquarefreeEntry.EntryInvariant this f),
    Generated.StrictSquarefreeZp.Requirements.sqfHead f :=
  @sqfHead

example : ∀ (m : ZZ) (positive : 0 < m),
    Generated.Pass8HenselDivmod.Requirements.divisorOnly m :=
  @divisorOnly

example : ∀ (m : ZZ) (positive : 0 < m),
    Generated.Pass8HenselDivmod.Requirements.divisorAhead m :=
  @divisorAhead

example : ∀ (r : SparsePolyZZ) (dg : Int64)
    (active : (!r.isEmpty && decide (get_deg r ≥ dg)) = true),
    Generated.Pass8HenselDivmod.Requirements.remainderHead r :=
  @remainderHead

example : ∀ (term : Generated.StrictHensel.DivmodTermination) (f g : SparsePolyZZ)
    (m : ZZ) (out : SparsePolyZZ × SparsePolyZZ)
    (run : Generated.StrictHensel.__upoly_divmod_mod_raw_ir term f g m = .ok out),
    Generated.Pass8HenselDivmod.Requirements.divisorHead g :=
  @divisorHead

example : ∀ {α : Type} [Inhabited α] (xs : Array α) (i : Nat) (x : α)
    (active : i < xs.size),
    xs[i]! = xs[i] ∧ xs.set! i x = xs.set i x :=
  @rangeAccess

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp) (d : UInt64) (inv : StrictEDF.EDFEntryInvariant this f d),
    f[0]!.2.prime = this._p :=
  @edfHead

example : ∀ (base : Nat) (xs : Array SparsePolyZZ)
    (quality : StrictRecombine.PhysicalFactorQuality base xs)
    (f : SparsePolyZZ) (mem : f ∈ xs.toList),
    0 < f.size :=
  @sortHead

example : ∀ (rows : Array Nat) (count i : Nat) (len : rows.size = count)
    (active : i < count),
    i < rows.size ∧ (rows.set! i i).size = count :=
  @iotaStep

example : ∀ (r g : SparsePolyZZ) (ri gi : Nat)
    (active : ri < r.size ∨ gi < g.size),
    (gi ≥ g.size → ri < r.size) ∧ (ri ≥ r.size → gi < g.size) ∧
    (¬ gi ≥ g.size → ¬ ri ≥ r.size → ri < r.size ∧ gi < g.size) :=
  @mergeAccess

example : ∀ (r g : SparsePolyZZ) (ri gi : Nat)
    (rlen : r.size < 2 ^ 63) (glen : g.size < 2 ^ 63)
    (hr : ri ≤ r.size) (hg : gi ≤ g.size)
    (active : Int64.ofNat ri < Int64.ofNat r.size ∨ Int64.ofNat gi < Int64.ofNat g.size),
    let i := (Int64.ofNat ri).toNatClampNeg
    let j := (Int64.ofNat gi).toNatClampNeg
    (j ≥ g.size → i < r.size) ∧ (i ≥ r.size → j < g.size) ∧
    (¬ j ≥ g.size → ¬ i ≥ r.size → i < r.size ∧ j < g.size) :=
  @mergeWords

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat))
    (d : UInt64) (f h : SparsePolyZp) (result : Array (SparsePolyZp × UInt64))
    (inv : DDFLoopInvariant this original d f h result this._p),
    DDFPath this._p d f h result (_loop___ddf_Zp_0_ir d f h result this._p) :=
  @ddfLoopPath

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp)
    (canonical : SparsePolyZp.Canonical this._p.toNat f)
    (degree : ∀ term ∈ f.toList, term.1.deg < 2 ^ 62)
    (monic : (SparsePolyZp.toPoly this._p.toNat f).Monic)
    (squarefree : Squarefree (SparsePolyZp.toPoly this._p.toNat f)),
    DDFEntryPath f ∧ ∃ output,
      Generated.StrictDDF.__ddf_Zp_raw_ir f = .ok output ∧
      ddfResultToL2 this._p.toNat output = ddf (SparsePolyZp.toPoly this._p.toNat f) :=
  @ddfEntry

example : ∀ (p : Nat) [Fact (Nat.Prime p)] (f : SparsePolyZp)
    (nonempty : 0 < f.size) (canonical : SparsePolyZp.Canonical p f)
    (bound : sparseDenseLength f < 2 ^ 63)
    (ok : (pass8RootRun f).isOk = true),
    RootPath f :=
  @rootPath

example : ∀ (ops : SQFRawOps) {source : SparsePolyZp}
    (s : YunRawState ops source),
    YunPath ops s :=
  @yunPath

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (s : SQFRawState (strictSQFRawOps this cfg)),
    SQFPath (strictSQFRawOps this cfg) s :=
  @sqfStatePath

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (f : SparsePolyZp)
    (entry : EntryInvariant this f),
    SQFPath (strictSQFRawOps this cfg) ⟨f, entry⟩ ∧ ∃ factors,
      __squarefree_Zp_raw_ir (strictSQFRawOps this cfg) f (fun _ => entry) = .ok factors ∧
      toPolyList factors this._p.toNat =
        sqfZp (SparsePolyZp.toPoly this._p.toNat f) :=
  @sqfEntry

example : ∀ {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (state : Generated.StrictEDF.EDFState (StrictEDF.strictEDFRawOps engine this)),
    EDFCalls this state.f :=
  @edfStateCalls

example : ∀ {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this)
    (termination : Generated.StrictEDF.EDFTermination (StrictEDF.strictEDFRawOps engine this))
    (rng : State) (f : SparsePolyZp)
    (canonical : SparsePolyZp.Canonical this._p.toNat f) (nonempty : 0 < f.size)
    (bound : (SparsePolyZp.toPoly this._p.toNat f).natDegree < 2 ^ 62),
    FactorCalls this cfg f ∧ ∃ lc output,
      Generated.StrictFactorZp.__factor_Zp_raw_ir
        { makeMonic := Generated.StrictSelectPrime.makeMonic
          squarefree := strictSQFCall this cfg
          ddf := Generated.StrictDDF.__ddf_Zp_raw_ir
          edf := strictEDFCall engine this termination } rng f = .ok (lc, output) ∧
      FactorZpCorrect (SparsePolyZp.toPoly this._p.toNat f)
        (Zp.toZMod this._p.toNat lc) (factorResultToL2 this._p.toNat output) :=
  @factorEntry

end Refinement.Pass8Requirements

namespace Refinement.Pass8Requirements

open CLPoly.Impl.StrictWordArithmetic
open Generated.StrictGCD
open CLPoly.Math

example : ∀ (s2 s1 c b a p : UInt64)
    (hp : p ≠ 0) (valid : Requirements.firstRemainder b ∨ Requirements.nextRemainder b),
    InversePath s2 s1 c b a p (_loop_inv_prime_0_ir s2 s1 c b a p hp (quotient b valid)) :=
  @inverseLoop

example : ∀ (this : DenseUPolyZp) (a : UInt64)
    (prime : Nat.Prime this._p.toNat) (positive : 0 < a.toNat) (lt : a.toNat < this._p.toNat),
    InverseEntryPath this a ∧
    let out := dense_upoly_zp_nmod_inv_ir this a (word_ne_zero prime.pos) (word_ne_zero positive)
    out.toNat < this._p.toNat ∧ (out.toNat : ZMod this._p.toNat) * (a.toNat : ZMod this._p.toNat) = 1 :=
  @inverseEntry

example : ∀ (this : DenseUPolyZp) (cfg : DensePreinvConfigured this),
    Requirements.preinverse (this._p <<< this._norm) ∧
    (∃ high, this._ninv = dense_upoly_zp___preinvert_limb_ir (this._p <<< this._norm) high) ∧
    limbBase + this._ninv.toNat = (limbBase ^ 2 - 1) / (this._p <<< this._norm).toNat :=
  @preinverseEntry

example : ∀ (this : DenseUPolyZp) (a b : UInt64)
    (cfg : DensePreinvConfigured this) (bound : a.toNat < this._p.toNat),
    MultiplyPath this a b ∧
    (dense_upoly_zp_nmod_mul_ir this a b cfg.1).toNat = (a.toNat * b.toNat) % this._p.toNat :=
  @multiplyEntry

example : ∀ (this : DenseUPolyZp) (hi mid lo : UInt64)
    (cfg : DensePreinvConfigured this) (bound : hi.toNat < this._p.toNat),
    ReductionPath this hi mid lo ∧
    (dense_upoly_zp__lll_mod_preinv_ir hi mid lo this._p this._ninv this._norm).toNat =
      word3Value { hi := hi, mid := mid, lo := lo } % this._p.toNat :=
  @reductionEntry

example : ∀ (this : DenseUPolyZp)
    (cfg : DensePreinvConfigured this),
    WordCalls this :=
  @wordCalls

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (left right : SparsePolyZp)
    (workspace : StrictDDF.RawGCDWorkspace this left right)
    (cl : SparsePolyZp.Canonical this._p.toNat left)
    (cr : SparsePolyZp.Canonical this._p.toNat right)
    (nl : SparsePolyZp.toPoly this._p.toNat left ≠ 0)
    (nr : SparsePolyZp.toPoly this._p.toNat right ≠ 0),
    WordCalls this ∧ ∃ result,
      StrictDDF.strictGCDIR this left right workspace = .ok result ∧
      SparsePolyZp.Canonical this._p.toNat result ∧
      SparsePolyZp.toPoly this._p.toNat result = normalize
        (EuclideanDomain.gcd (SparsePolyZp.toPoly this._p.toNat left)
          (SparsePolyZp.toPoly this._p.toNat right)) :=
  @gcdEntry

end Refinement.Pass8Requirements

namespace Refinement.Pass8Requirements

open CLPoly.Math
open StrictSelectPrime
open Generated.StrictSelectPrime

example : ∀ {State : Type} (ops : SelectPrimeRawOps State)
    (term : PrimeEnumerationTermination ops) (rng : State) (large : Bool)
    (f : SparsePolyZZ),
    SelectionPath ops term rng large f :=
  @selectionPath

example : ∀ {State : Type}
    (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (rng : State)
    (large : Bool) (f : SparsePolyZZ)
    (initialPrime : Nat.Prime
      (if large then ((18446744073709551615 : UInt64) - 58).toNat else (2 : UInt64).toNat))
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (degree : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (lead : ∀ p : UInt64, Nat.Prime p.toNat →
      ((SparsePolyZZ.front! f).2 : ZMod p.toNat) =
        ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod p.toNat))
    (result : PrimeSelectionResult)
    (run : __select_prime_raw_ir
      (selectPrimeRawOps (concreteTryCandidate engine provider))
      (selectPrimeTermination (concreteTryCandidate engine provider)) rng large f = .ok result),
    Generated.StrictSelectPrime.Requirements.selectionHead f ∧
    SelectionPath (selectPrimeRawOps (concreteTryCandidate engine provider))
      (selectPrimeTermination (concreteTryCandidate engine provider)) rng large f ∧
    (∀ (p : UInt64) (hp : Nat.Prime p.toNat), WordCalls (provider.physical p hp).dense) ∧
    SelectionCorrect (SparsePolyZZ.toPoly f) result ∧ SelectionPhysical result :=
  @selectionEntry

end Refinement.Pass8Requirements

namespace Refinement.Pass8Requirements

open Generated.Pass8HenselDivmod
open Generated.StrictHensel
open StrictHensel
open StrictHensel.Pass8Divmod

example : ∀ (m : ZZ) (positive : 0 < m),
    MergeCalls m :=
  @mergeCalls

example : ∀ (g : SparsePolyZZ) (inverse m : ZZ) (positive : 0 < m),
    OuterCalls g inverse m :=
  @outerCalls

example : ∀ (term : DivmodTermination) (initialQ initialR f g : SparsePolyZZ)
    (m : ZZ) (result : SparsePolyZZ × SparsePolyZZ)
    (run : __upoly_divmod_mod_raw_ir term f g m = .ok result),
    HenselCalls initialQ initialR f g m :=
  @henselCalls

example : ∀ (term : DivmodTermination)
    (initialQ initialR f g : SparsePolyZZ) (m : Nat)
    (cf : StrictPolynomialMod.SparsePolyZZCanonical f)
    (cg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (bf : DegreesBound f) (bg : DegreesBound g)
    (ne : 0 < g.size)
    (valid : term.inputValid g (modCoeffOutput f (m : Int)))
    (invertible : (ZZ.invert 0 g[0]!.2 (m : Int)).1 = true),
    HenselCalls initialQ initialR f g (m : Int) ∧ ∃ q r,
      __upoly_divmod_mod_raw_ir term f g (m : Int) = .ok (q, r) ∧
      EntryRun initialQ initialR f g (m : Int) (q, r) ∧
      toPolyMod m r + toPolyMod m q * toPolyMod m g = toPolyMod m f :=
  @henselEntry

end Refinement.Pass8Requirements

namespace Refinement.Pass8Requirements

open Generated.StrictHensel

example : ∀ {α β : Type} {a : RawExec α} {k : α → RawExec β} {b : β}
    (run : (a >>= k) = .ok b),
    ∃ x, a = .ok x ∧ k x = .ok b :=
  @bindSuccess

example : ∀ (ops : HenselStepRawOps) (node : HenselNode) (f : SparsePolyZZ)
    (m : ZZ) (output : HenselNode)
    (run : __hensel_step_raw_ir ops node f m = .ok output),
    StepCalls ops node f m output :=
  @stepCalls

example : ∀ (ops : HenselStepRawOps) (tree : HenselLiftTree)
    (nodes : Array HenselNode) (index : Nat) (target : SparsePolyZZ) (m : ZZ)
    (out : Array HenselNode)
    (run : liftRecursiveAt ops tree nodes index target m = .ok out),
    TreeCalls ops tree nodes index target m out :=
  @treeCalls

example : ∀ (ops : HenselStepRawOps) (tree : HenselLiftTree) (f : SparsePolyZZ)
    (limit m : Nat) (hm : 2 ≤ m) (nodes : Array HenselNode)
    (out : Array HenselNode × Nat)
    (run : __hensel_lift_loop_raw_ir ops tree f limit m hm nodes = .ok out),
    LiftRounds ops tree f limit m hm nodes out :=
  @liftRounds

example : ∀ (ops : HenselStepRawOps) (build : HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64) (precision : Int32)
    (hp : 2 ≤ p.toNat) (out : Array SparsePolyZZ × ZZ)
    (run : __hensel_lift_upoly_raw_ir ops build f factors p precision hp = .ok out),
    LiftCalls ops build f factors p precision hp out :=
  @liftCalls

end Refinement.Pass8Requirements

namespace Refinement.Pass8Requirements

open CLPoly.Math
open Generated.StrictVanHoeijRetry Generated.StrictVanHoeijEntry
open Generated.StrictHensel
open StrictSelectPrime

example : ∀ (ex : RetryExecution) (f : SparsePolyZZ) (factors : Array SparsePolyZp)
    (p : UInt64) (hp : 2 ≤ p.toNat) (full precision : Int32)
    (out : Array SparsePolyZZ)
    (run : retryLoop ex f factors p hp full precision = .ok out),
    RetryCalls ex f factors p hp full precision out :=
  @retryCalls

example : ∀ {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (rng : State) (large : Bool)
    (f : SparsePolyZZ)
    (initial : Nat.Prime
      (if large then ((18446744073709551615 : UInt64) - 58).toNat else (2 : UInt64).toNat))
    (ready : ∀ (sel : PrimeSelectionResult) (hp : Nat.Prime sel.prime.toNat),
      StrictFactorZZ.concreteSelectPrime engine provider rng f large = .ok sel →
      SelectionCorrect (SparsePolyZZ.toPoly f) sel → SelectionPhysical sel →
      2 ≤ sel.factors.size → ∀ target : Int32,
      let candidate := provider.physical sel.prime hp
      StrictHensel.HenselLiftRuntimeReadiness candidate.dense
        StrictHensel.concreteDivmodTermination candidate.mul f sel.factors target)
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (primitive : (SparsePolyZZ.toPoly f).IsPrimitive) (ne : 0 < f.size)
    (deg : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 31)
    (out : Array SparsePolyZZ)
    (run : VanHoeijPass8Pipeline.concreteFactorSquarefree engine provider rng large f
      initial canonical ne deg bound = .ok out),
    IntegerCalls engine provider rng large f out ∧
    FactorZZCorrect (SparsePolyZZ.toPoly f) (out.toList.map SparsePolyZZ.toPoly) :=
  @factorZZEntry

end Refinement.Pass8Requirements

namespace Refinement.Pass8Requirements

open CLPoly.Math
open CLPoly.Impl.StrictWordArithmetic CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictEuclidRefinement CLPoly.Impl.StrictDivremRefinement
open CLPoly.Impl.StrictGCDHGCDRefinement CLPoly.Impl.StrictHGCDRawRefinement
open Generated.StrictGCD Generated.StrictDivrem Generated.StrictHGCD
open Generated.StrictGCDHGCD Generated.StrictPolyAddSub

example : ∀ (this : DenseUPolyZp) (cfg : DensePreinvConfigured this)
    (Q R A : RawPtr UInt64) (na : Nat) (B : RawPtr UInt64) (nb : Nat)
    (W3 : RawPtr Word3) (heap : RawHeap) (poly : Polynomial (ZMod this._p.toNat))
    (rep : RawDensePolyRep this heap B nb poly)
    (out : RawHeap × Nat × Nat)
    (run : dense_upoly_zp__poly_divrem_ir this Q R A na B nb W3 heap = .ok out),
    DivremCalls this Q R A na B nb W3 heap :=
  @divremCalls

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (Q : RawPtr UInt64) (W3 : RawPtr Word3) (capacity : Nat)
    (heap : RawHeap) (A : RawPtr UInt64) (lenA : Nat) (B : RawPtr UInt64)
    (lenB : Nat) (R : RawPtr UInt64) (dividend divisor : Polynomial (ZMod this._p.toNat))
    (hworkspace : EuclidWorkspace heap Q W3 A B R capacity)
    (hlenA : lenA ≤ capacity) (hlenB : lenB ≤ capacity) (hcapacity : capacity < limbBase)
    (hARep : RawDensePolyRep this heap A lenA dividend)
    (hBRep : RawDensePolyRep this heap B lenB divisor)
    (hcfg : DensePreinvConfigured this),
    EuclidCalls this Q W3 heap A lenA B lenB R :=
  @euclidCalls

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (G A B aBuf bBuf Q R : RawPtr UInt64) (W3 : RawPtr Word3)
    (lenA lenB capacity : Nat) (heap : RawHeap)
    (left right : Polynomial (ZMod this._p.toNat))
    (ws : GcdEuclidRawWorkspace heap G A B aBuf bBuf Q R W3 capacity)
    (la : lenA ≤ capacity) (lb : lenB ≤ capacity) (cap : capacity < limbBase)
    (a : RawDensePolyRep this heap A lenA left) (b : RawDensePolyRep this heap B lenB right)
    (cfg : DensePreinvConfigured this),
    EuclidEntryCalls this A B aBuf bBuf Q R W3 lenA lenB heap :=
  @euclidEntryCalls

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (m : Nat) (Q : RawPtr UInt64) (W3 : RawPtr Word3) (scratch : RawPtr UInt64)
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (physical : HgcdIterTotalWorkspaceProvider this m Q W3 scratch)
    (left right a b : Polynomial (ZMod this._p.toNat))
    (entries : Fin 4 → Polynomial (ZMod this._p.toNat))
    (s : HgcdIterState) (hm : s.matrix.Valid)
    (inv : HgcdIterRawInvariant this left right a b entries s hm),
    IterCalls this m Q W3 scratch s :=
  @iterCalls

example : ∀ (this : DenseUPolyZp) (cfg : DensePreinvConfigured this)
    (W : RawPtr UInt64) (n : Nat) (pair : HgcdRecursiveReconstructPairResult)
    (b : Polynomial (ZMod this._p.toNat))
    (rep : RawDensePolyRep this pair.heap (hgcdRecursiveWorkspace W n).b2 pair.lenB b)
    (out : HgcdRecursiveMiddleResult)
    (run : let ws := hgcdRecursiveWorkspace W n
      hgcdRecursiveMiddle this ws.q ws.d ws.a2 ws.b2 pair.lenA pair.lenB (n/2)
        ws.W3 pair.heap = .ok out),
    let ws := hgcdRecursiveWorkspace W n
    DivremCalls this ws.q ws.d ws.a2 pair.lenA ws.b2 pair.lenB ws.W3 pair.heap :=
  @middleCalls

end Refinement.Pass8Requirements

namespace Refinement.Pass8Requirements

open CLPoly.Math
open CLPoly.Impl.StrictWordArithmetic CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictEuclidRefinement CLPoly.Impl.StrictDivremRefinement
open CLPoly.Impl.StrictGCDHGCDRefinement CLPoly.Impl.StrictHGCDRawRefinement
open Generated.StrictGCD Generated.StrictDivrem Generated.StrictHGCD
open Generated.StrictGCDHGCD Generated.StrictPolyAddSub

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (M : HgcdMat) (hM : M.Valid) (A B a b : RawPtr UInt64) (n k : Nat)
    (Q : RawPtr UInt64) (W3 : RawPtr Word3) (T0 T1 scratch stage : RawPtr UInt64)
    (heap : RawHeap) (left right : Polynomial (ZMod this._p.toNat))
    (ws : HgcdRecursiveIterBranchTotalWorkspace this M hM A B a b n k Q W3
      T0 T1 scratch stage heap left right),
    IterEntryCalls this M A B a b n k Q W3 T0 T1 scratch heap :=
  @iterEntryCalls

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (M : HgcdMat) (hM : M.Valid) (compute : Bool)
    (A B a b : RawPtr UInt64) (n k : Nat) (W scratch : RawPtr UInt64) (heap : RawHeap)
    (left right : Polynomial (ZMod this._p.toNat)) (order : k < n)
    (work : HgcdRecursiveInvocationTotalWorkspace this M hM compute A B a b n k W scratch
      heap left right cfg hp order)
    (below : HgcdRecursiveInvocationTotalWorkspaceProviderBelow this cfg hp
      M hM compute A B a b n k W scratch heap left right order work),
    RecursiveCalls this a b n k W scratch heap :=
  @recursiveCalls

end Refinement.Pass8Requirements

namespace Refinement.Pass8Requirements

open CLPoly.Math
open CLPoly.Impl.StrictWordArithmetic CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictEuclidRefinement CLPoly.Impl.StrictDivremRefinement
open CLPoly.Impl.StrictGCDHGCDRefinement CLPoly.Impl.StrictHGCDRawRefinement
open Generated.StrictGCD Generated.StrictDivrem Generated.StrictHGCD
open Generated.StrictGCDHGCD Generated.StrictPolyAddSub
open StrictDDF

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (M : HgcdMat) (hM : M.Valid) (G J Q R : RawPtr UInt64) (W3 : RawPtr Word3)
    (W scratch ea eb eq er : RawPtr UInt64) (ew : RawPtr Word3)
    {origin : RawHeap}
    (divWs : GcdHgcdDynamicDivremWorkspaceProvider origin this G J Q R W3)
    (euclidWs : GcdHgcdDynamicEuclidWorkspaceProvider origin this G J R ea eb eq er ew)
    (hgcdWs : GcdHgcdDynamicHgcdWorkspaceProvider origin this cfg hp M hM G J R W scratch)
    (heap : RawHeap) (ng nj : Nat) (a b : Polynomial (ZMod this._p.toNat))
    (ga : RawDensePolyRep this heap G ng a) (jb : RawDensePolyRep this heap J nj b)
    (layout : RawHeap.SameLayout origin heap),
    DriverCalls this M hM G J Q R W3 W scratch ea eb eq er ew heap ng nj :=
  @driverCalls

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (hp : 1 < this._p.toNat)
    (M : HgcdMat) (hM : M.Valid) (G A B ea eb J Q R : RawPtr UInt64) (W3 : RawPtr Word3)
    (W scratch eq er : RawPtr UInt64) (ew : RawPtr Word3)
    (na nb : Nat) (heap : RawHeap) (a b : Polynomial (ZMod this._p.toNat))
    (ready : DenseGcdOrderedReady this cfg hp M hM G A B ea eb J Q R W3 W scratch eq er ew
      na nb heap a b),
    OrderedCalls this M hM G A B ea eb J Q R W3 W scratch eq er ew na nb heap :=
  @orderedCalls

example : ∀ (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (a b : SparsePolyZp) (w : RawGCDWorkspace this a b)
    (ca : SparsePolyZp.Canonical this._p.toNat a) (cb : SparsePolyZp.Canonical this._p.toNat b)
    (nz : SparsePolyZp.toPoly this._p.toNat a ≠ 0)
    (nz' : SparsePolyZp.toPoly this._p.toNat b ≠ 0),
    WordCalls this ∧ ∃ result,
      strictGCDIR this a b w = .ok result ∧ GCDCalls this a b w result ∧
      SparsePolyZp.Canonical this._p.toNat result ∧
      SparsePolyZp.toPoly this._p.toNat result = normalize
        (EuclideanDomain.gcd (SparsePolyZp.toPoly this._p.toNat a)
          (SparsePolyZp.toPoly this._p.toNat b)) :=
  @gcdPathEntry

end Refinement.Pass8Requirements

namespace Refinement.Pass8Requirements

open CLPoly.Math
open StrictSelectPrime Generated.StrictSelectPrime
open StrictFactorZp

example : ∀ {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (ops : CandidateRawOps State) (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (groups : Array (SparsePolyZp × UInt64))
    (ready : ∀ item ∈ groups.toList, StrictEDF.EDFEntryInvariant this item.1 item.2)
    (i : Nat) (rng : State) (acc : Array SparsePolyZp) (out : Array SparsePolyZp × State)
    (run : factorComponentsLoop ops groups i rng acc = .ok out),
    ComponentCalls ops this groups i rng acc out :=
  @componentCalls

example : ∀ {State : Type} (ops : CandidateRawOps State) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (p : UInt64) (rng : State) (result : CandidateResult State)
    (run : tryCandidateRaw ops f deg lc p rng = .ok result),
    CandidateParts ops f deg lc p rng result :=
  @candidateParts

example : ∀ {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (p : UInt64) (rng : State) (result : CandidateResult State)
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (lead : ∀ q : UInt64, Nat.Prime q.toNat →
      (lc : ZMod q.toNat) = ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod q.toNat))
    (run : concreteTryCandidate engine provider f deg lc p rng = .ok result),
    CandidateCalls engine provider f deg lc p rng result :=
  @candidateCalls

example : ∀ {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (large : Bool) (s : LoopState State)
    (out : PrimeSelectionResult)
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (lead : ∀ q : UInt64, Nat.Prime q.toNat →
      (lc : ZMod q.toNat) = ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod q.toNat))
    (run : selectPrimeLoop (selectPrimeRawOps (concreteTryCandidate engine provider))
      (selectPrimeTermination (concreteTryCandidate engine provider)) f deg lc large 3 s = .ok out),
    CandidateRounds engine provider f deg lc large s out :=
  @candidateRounds

example : ∀ {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (rng : State) (large : Bool)
    (f : SparsePolyZZ) (out : PrimeSelectionResult)
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (lead : ∀ q : UInt64, Nat.Prime q.toNat →
      ((SparsePolyZZ.front! f).2 : ZMod q.toNat) =
        ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod q.toNat))
    (run : __select_prime_raw_ir (selectPrimeRawOps (concreteTryCandidate engine provider))
      (selectPrimeTermination (concreteTryCandidate engine provider)) rng large f = .ok out),
    CandidateRounds engine provider f (get_deg f) (SparsePolyZZ.front! f).2 large
      { tried := 0, p := if large then (18446744073709551615 : UInt64) - 58 else 2,
        rng := rng, bestCount := 18446744073709551615, best := default } out :=
  @selectionCandidates

example : ∀ (fields : Nat) (lo : 0 < fields) (hi : fields ≤ 64),
    let width := 64 / fields
    0 < width ∧ width ≤ 64 ∧ 64 - width < 64 ∧ width - 1 < 64 ∧
    (1 < fields → width < 64) ∧ ∀ i, i < fields → width * i < 64 :=
  @packingShiftBounds

end Refinement.Pass8Requirements
