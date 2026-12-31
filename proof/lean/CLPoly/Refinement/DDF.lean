import CLPoly.Algorithm.DDF
import CLPoly.Generated.StrictDDF
import CLPoly.Impl.StrictDivremRefinement
import CLPoly.Impl.StrictPolynomialGCDRefinement
import CLPoly.Impl.StrictMulDispatchRefinement
import CLPoly.Refinement.DDFSubtractX
import CLPoly.Refinement.Pass8SparseDivision
import CLPoly.Refinement.SquarefreeZp

set_option autoImplicit false

namespace Refinement

namespace StrictDDF

set_option maxHeartbeats 0

open CLPoly.Impl.RawPolynomialRep
open CLPoly.Impl.StrictDivremRefinement
open CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictEuclidRefinement
open Generated.StrictDivrem
open CLPoly.Math

/-- Concrete raw storage and readiness obligations for one nonempty public
C++ `polynomial_GCD` call.  This package contains no polynomial result and no
semantic oracle: every output is obtained by executing the generated dense
GCD/HGCD/Euclid path. -/
structure RawGCDWorkspace (this : DenseUPolyZp)
    [Fact (Nat.Prime this._p.toNat)]
    (left right : SparsePolyZp) where
  M : HgcdMat
  hM : M.Valid
  resultPtr : RawPtr UInt64
  leftPtr : RawPtr UInt64
  rightPtr : RawPtr UInt64
  aBuf : RawPtr UInt64
  bBuf : RawPtr UInt64
  J : RawPtr UInt64
  Q : RawPtr UInt64
  R : RawPtr UInt64
  W3 : RawPtr Word3
  W : RawPtr UInt64
  scratch : RawPtr UInt64
  euclidQ : RawPtr UInt64
  euclidR : RawPtr UInt64
  euclidW3 : RawPtr Word3
  heap : RawHeap
  hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this
  hp : 1 < this._p.toNat
  loopDecrease : denseGcdCutoff ≤ min (sparseDenseLength left) (sparseDenseLength right) →
    Generated.StrictGCDHGCD.HgcdGcdLoopLengthDecreases
    this M hM W scratch
  leftValid : heap.ValidU64Slice leftPtr (sparseDenseLength left)
  rightValid : heap.ValidU64Slice rightPtr (sparseDenseLength right)
  leftBound : sparseDenseLength left < 2 ^ 63
  rightBound : sparseDenseLength right < 2 ^ 63
  inputsDisjoint : CLPoly.Impl.StrictMulRefinement.U64SlicesDisjoint rightPtr
    (sparseDenseLength right) leftPtr (sparseDenseLength left)
  readyAB : ∀ finalHeap, RawHeap.SameLayout heap finalHeap →
    RawDensePolyRep this finalHeap leftPtr (sparseDenseLength left)
        (SparsePolyZp.toPoly this._p.toNat left) →
    RawDensePolyRep this finalHeap rightPtr (sparseDenseLength right)
        (SparsePolyZp.toPoly this._p.toNat right) →
    sparseDenseLength right ≤ sparseDenseLength left →
    DenseGcdOrderedReady this hcfg hp M hM resultPtr leftPtr rightPtr aBuf
      bBuf J Q R W3 W scratch euclidQ euclidR euclidW3
      (sparseDenseLength left) (sparseDenseLength right) finalHeap
      (SparsePolyZp.toPoly this._p.toNat left)
      (SparsePolyZp.toPoly this._p.toNat right)
  readyBA : ∀ finalHeap, RawHeap.SameLayout heap finalHeap →
    RawDensePolyRep this finalHeap leftPtr (sparseDenseLength left)
        (SparsePolyZp.toPoly this._p.toNat left) →
    RawDensePolyRep this finalHeap rightPtr (sparseDenseLength right)
        (SparsePolyZp.toPoly this._p.toNat right) →
    sparseDenseLength left < sparseDenseLength right →
    DenseGcdOrderedReady this hcfg hp M hM resultPtr rightPtr leftPtr aBuf
      bBuf J Q R W3 W scratch euclidQ euclidR euclidW3
      (sparseDenseLength right) (sparseDenseLength left) finalHeap
      (SparsePolyZp.toPoly this._p.toNat right)
      (SparsePolyZp.toPoly this._p.toNat left)

-- The same generated reduction is called by the EDF characteristic-two trace.
def strictModIR (dividend divisor : SparsePolyZp) : RawExec SparsePolyZp :=
  .ok (Generated.StrictDDF.__upoly_mod_ir dividend divisor)

/-- Refine the actual Pass 8 reduction on canonical inputs, including
proof that its sparse long-division binding does not take the fallback. -/
theorem strictModIR_refines_modByMonic
    (p : UInt64) [Fact (Nat.Prime p.toNat)] (dividend divisor : SparsePolyZp)
    (hdividendCanonical : SparsePolyZp.Canonical p.toNat dividend)
    (hdivisorCanonical : SparsePolyZp.Canonical p.toNat divisor)
    (hdivisorNonempty : 0 < divisor.size)
    (hdivisorMonic : (SparsePolyZp.toPoly p.toNat divisor).Monic) :
    ∃ remainder,
      strictModIR dividend divisor = .ok remainder ∧
      SparsePolyZp.Canonical p.toNat remainder ∧
      SparsePolyZp.toPoly p.toNat remainder =
        SparsePolyZp.toPoly p.toNat dividend %ₘ SparsePolyZp.toPoly p.toNat divisor := by
  refine ⟨_, rfl, ?_, ?_⟩
  · exact Pass8SparseDivision.remainder_canonical p.toNat
      dividend divisor hdividendCanonical hdivisorCanonical
  · exact congrArg Prod.snd (Pass8SparseDivision.divmod_eq_div_modByMonic p dividend divisor
      hdividendCanonical hdivisorCanonical hdivisorNonempty hdivisorMonic)

/-- Execute the complete nonempty public C++ GCD boundary and project its
concrete sparse result. -/
def strictGCDIR (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (left right : SparsePolyZp)
    (workspace : RawGCDWorkspace this left right) : RawExec SparsePolyZp :=
  match polynomialGCDPublicNonemptyRawIR this workspace.M workspace.hM
      workspace.resultPtr workspace.leftPtr workspace.rightPtr
      workspace.aBuf workspace.bBuf workspace.J workspace.Q workspace.R
      workspace.W3 workspace.W workspace.scratch workspace.euclidQ
      workspace.euclidR workspace.euclidW3 left right workspace.loopDecrease
      workspace.heap with
  | .error fault => .error fault
  | .ok final =>
    match final.output with
    | none => .error .assertionFailure
    | some result => .ok result

/-- End-to-end raw execution and semantics of the concrete public C++ GCD.
No `SparsePolyZp.gcd` implementation occurs in this execution path. -/
theorem strictGCDIR_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (left right : SparsePolyZp)
    (workspace : RawGCDWorkspace this left right)
    (hleftCanonical : SparsePolyZp.Canonical this._p.toNat left)
    (hrightCanonical : SparsePolyZp.Canonical this._p.toNat right)
    (hleftNonzero : SparsePolyZp.toPoly this._p.toNat left ≠ 0)
    (hrightNonzero : SparsePolyZp.toPoly this._p.toNat right ≠ 0) :
    ∃ result,
      strictGCDIR this left right workspace = .ok result ∧
      SparsePolyZp.Canonical this._p.toNat result ∧
      SparsePolyZp.toPoly this._p.toNat result = normalize
        (EuclideanDomain.gcd (SparsePolyZp.toPoly this._p.toNat left)
          (SparsePolyZp.toPoly this._p.toNat right)) := by
  rcases polynomialGCDPublicNonemptyRawIR_refines this workspace.M
      workspace.hM workspace.resultPtr workspace.leftPtr workspace.rightPtr
      workspace.aBuf workspace.bBuf workspace.J workspace.Q workspace.R
      workspace.W3 workspace.W workspace.scratch workspace.euclidQ
      workspace.euclidR workspace.euclidW3 left right workspace.loopDecrease
      workspace.heap workspace.hcfg workspace.hp workspace.leftValid
      workspace.rightValid hleftCanonical hrightCanonical hleftNonzero
      hrightNonzero workspace.leftBound workspace.rightBound
      workspace.inputsDisjoint workspace.readyAB workspace.readyBA with
    ⟨final, result, hrun, houtput, hcanonical, hsemantic⟩
  refine ⟨result, ?_, hcanonical, hsemantic⟩
  simp [strictGCDIR, hrun, houtput]

-- The translated four-argument call passes a fresh buffer and the dividend comparator.
def strictExactDivIR (dividend divisor : SparsePolyZp) : RawExec SparsePolyZp :=
  .ok (pair_vec_div SparsePolyZp.empty dividend divisor (SparsePolyZp.comp dividend))

/-- Execute the generated entry on its source nonempty domain. -/
def strictMakeMonicIR (f : SparsePolyZp) : RawExec SparsePolyZp :=
  if live : 0 < f.size then .ok (Generated.StrictDDF.__upoly_make_monic_ir f live).2
  else .error .assertionFailure

/-- A canonical monic input takes the generated early-return branch. -/
theorem strictMakeMonicIR_eq_of_monic
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp)
    (hcanonical : SparsePolyZp.Canonical this._p.toNat f)
    (hnonempty : 0 < f.size)
    (hmonic : (SparsePolyZp.toPoly this._p.toNat f).Monic) :
    strictMakeMonicIR f = .ok f := by
  have hlead := sparse_leading_val_eq_one_of_monic this._p.toNat f hcanonical
    hnonempty hmonic
  simp [strictMakeMonicIR, hnonempty, Generated.StrictDDF.__upoly_make_monic_ir,
    hlead]

/-- Execute the same typeclass binding as `polynomial_GCD` in Pass 8. -/
def strictDDFGCDIR (left right : SparsePolyZp) : RawExec SparsePolyZp :=
  .ok (polynomial_GCD left right)

theorem strictDDFGCDIR_refines
    (p : UInt64) [Fact (Nat.Prime p.toNat)] (left right : SparsePolyZp)
    (hleftCanonical : SparsePolyZp.Canonical p.toNat left)
    (hrightCanonical : SparsePolyZp.Canonical p.toNat right) :
    ∃ result,
      strictDDFGCDIR left right = .ok result ∧
      SparsePolyZp.Canonical p.toNat result ∧
      SparsePolyZp.toPoly p.toNat result = normalize
        (EuclideanDomain.gcd (SparsePolyZp.toPoly p.toNat left)
          (SparsePolyZp.toPoly p.toNat right)) := by
  exact ⟨_, rfl, Pass8SparseDivision.gcd_refines p left right hleftCanonical hrightCanonical⟩

theorem strictExactDivIR_refines
    (p : UInt64) [Fact (Nat.Prime p.toNat)] (dividend divisor : SparsePolyZp)
    (hdividendCanonical : SparsePolyZp.Canonical p.toNat dividend)
    (hdivisorCanonical : SparsePolyZp.Canonical p.toNat divisor)
    (hdivisorNonempty : 0 < divisor.size)
    (hdivisorMonic : (SparsePolyZp.toPoly p.toNat divisor).Monic) :
    ∃ quotient,
      strictExactDivIR dividend divisor = .ok quotient ∧
      SparsePolyZp.Canonical p.toNat quotient ∧
      SparsePolyZp.toPoly p.toNat quotient =
        SparsePolyZp.toPoly p.toNat dividend /ₘ SparsePolyZp.toPoly p.toNat divisor := by
  refine ⟨_, rfl, ?_, ?_⟩
  · exact Pass8SparseDivision.quotient_canonical p dividend divisor
      hdividendCanonical hdivisorCanonical hdivisorNonempty
  · exact congrArg Prod.fst (Pass8SparseDivision.divmod_eq_div_modByMonic p dividend divisor
      hdividendCanonical hdivisorCanonical hdivisorNonempty hdivisorMonic)

/-- Physical buffers for an ordered sparse multiplication.  As with raw
modular reduction, no semantic product is stored in the workspace. -/
structure RawMulWorkspace (this : DenseUPolyZp)
    (left right : SparsePolyZp) where
  heap : RawHeap
  leftPtr : RawPtr UInt64
  rightPtr : RawPtr UInt64
  outputPtr : RawPtr UInt64
  scratchPtr : RawPtr UInt64
  leftValid : heap.ValidU64Slice leftPtr (sparseDenseLength left)
  rightValid : heap.ValidU64Slice rightPtr (sparseDenseLength right)
  outputValid : heap.ValidU64Slice outputPtr
    (2 * sparseDenseLength left - 1)
  scratchValid : heap.ValidU64Slice scratchPtr
    (8 * sparseDenseLength left)
  inputsDisjoint : CLPoly.Impl.StrictMulRefinement.U64SlicesDisjoint
    rightPtr (sparseDenseLength right) leftPtr (sparseDenseLength left)
  outputLeftDisjoint : CLPoly.Impl.StrictMulRefinement.U64SlicesDisjoint
    outputPtr (2 * sparseDenseLength left - 1) leftPtr
      (sparseDenseLength left)
  outputRightDisjoint : CLPoly.Impl.StrictMulRefinement.U64SlicesDisjoint
    outputPtr (2 * sparseDenseLength left - 1) rightPtr
      (sparseDenseLength right)
  outputScratchDisjoint : CLPoly.Impl.StrictMulRefinement.U64SlicesDisjoint
    outputPtr (2 * sparseDenseLength left - 1) scratchPtr
      (8 * sparseDenseLength left)
  scratchLeftDisjoint : CLPoly.Impl.StrictMulRefinement.U64SlicesDisjoint
    scratchPtr (8 * sparseDenseLength left) leftPtr
      (sparseDenseLength left)
  scratchRightDisjoint : CLPoly.Impl.StrictMulRefinement.U64SlicesDisjoint
    scratchPtr (8 * sparseDenseLength left) rightPtr
      (sparseDenseLength right)
  leftLengthWord : sparseDenseLength left <
    CLPoly.Impl.StrictWordArithmetic.limbBase

/-- Actual sparse→dense, generated `_mul`, dense→sparse execution.  Callers
validate the product length and order operands before choosing this entry. -/
def strictMulOrderedIR (this : DenseUPolyZp)
    (left right : SparsePolyZp) (workspace : RawMulWorkspace this left right)
    (_hprod : sparseDenseLength left + sparseDenseLength right - 1 < 2 ^ 63) :
    RawExec SparsePolyZp :=
  match sparse_upoly_zp_dense_constructor_raw_ir workspace.leftPtr left
      workspace.heap with
  | .error fault => .error fault
  | .ok leftHeap =>
    match sparse_upoly_zp_dense_constructor_raw_ir workspace.rightPtr right
        leftHeap with
    | .error fault => .error fault
    | .ok inputHeap =>
      match Generated.StrictMul.dense_upoly_zp__mul_ir this
          workspace.outputPtr workspace.leftPtr (sparseDenseLength left)
          workspace.rightPtr (sparseDenseLength right) workspace.scratchPtr
          inputHeap with
      | .error fault => .error fault
      | .ok outputHeap =>
        dense_upoly_zp_to_upoly_raw_ir this outputHeap workspace.outputPtr
          (sparseDenseLength left + sparseDenseLength right - 1)

/-- Total semantic refinement of the ordered raw multiplication execution. -/
theorem strictMulOrderedIR_refines_mul
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (left right : SparsePolyZp)
    (workspace : RawMulWorkspace this left right)
    (hl : sparseDenseLength left < 2 ^ 63)
    (hr : sparseDenseLength right < 2 ^ 63)
    (hprod : sparseDenseLength left + sparseDenseLength right - 1 < 2 ^ 63)
    (hleftCanonical : SparsePolyZp.Canonical this._p.toNat left)
    (hrightCanonical : SparsePolyZp.Canonical this._p.toNat right)
    (hleftNonempty : 0 < left.size)
    (hrightNonempty : 0 < right.size)
    (horder : sparseDenseLength right ≤ sparseDenseLength left) :
    ∃ product,
      strictMulOrderedIR this left right workspace hprod = .ok product ∧
      SparsePolyZp.Canonical this._p.toNat product ∧
      SparsePolyZp.toPoly this._p.toNat product =
        SparsePolyZp.toPoly this._p.toNat left *
          SparsePolyZp.toPoly this._p.toNat right := by
  have hpNonzero : this._p ≠ 0 := by
    intro hzero
    apply (Fact.out : Nat.Prime this._p.toNat).ne_zero
    simpa using congrArg UInt64.toNat hzero
  rcases sparse_upoly_zp_dense_constructor_raw_ir_result this
      workspace.leftPtr left workspace.heap hpNonzero workspace.leftValid
      hl hleftCanonical with ⟨leftHeap, hleftRun, hleftLayout, hleftRep⟩
  have hrightValid' : leftHeap.ValidU64Slice workspace.rightPtr
      (sparseDenseLength right) :=
    (hleftLayout workspace.rightPtr _).mp workspace.rightValid
  rcases sparse_upoly_zp_dense_constructor_raw_ir_result this
      workspace.rightPtr right leftHeap hpNonzero hrightValid'
      hr hrightCanonical with
    ⟨inputHeap, hrightRun, hrightLayout, hrightRep⟩
  have hleftDense :=
    sparse_upoly_zp_dense_constructor_raw_ir_preserves_rawDense this
      workspace.rightPtr workspace.leftPtr right leftHeap inputHeap
      (sparseDenseLength left) (SparsePolyZp.toPoly this._p.toNat left)
      hpNonzero hrightValid' hrightCanonical workspace.inputsDisjoint
      hleftRep.dense hrightRun
  have hlayout : RawHeap.SameLayout workspace.heap inputHeap :=
    fun ptr length => (hleftLayout ptr length).trans
      (hrightLayout ptr length)
  have houtputValid :=
    (hlayout workspace.outputPtr _).mp workspace.outputValid
  have hscratchValid :=
    (hlayout workspace.scratchPtr _).mp workspace.scratchValid
  have hleftLengthPositive : 0 < sparseDenseLength left := by
    simp [sparseDenseLength, hleftNonempty]
  have hrightLengthPositive : 0 < sparseDenseLength right := by
    simp [sparseDenseLength, hrightNonempty]
  rcases CLPoly.Impl.StrictMulRefinement.mul_refines_rawDense this
      workspace.outputPtr workspace.leftPtr (sparseDenseLength left)
      workspace.rightPtr (sparseDenseLength right) workspace.scratchPtr
      inputHeap (SparsePolyZp.toPoly this._p.toNat left)
      (SparsePolyZp.toPoly this._p.toNat right) hcfg
      (Fact.out : Nat.Prime this._p.toNat).one_lt hleftLengthPositive
      hrightLengthPositive horder workspace.leftLengthWord houtputValid
      hscratchValid workspace.outputLeftDisjoint
      workspace.outputRightDisjoint workspace.outputScratchDisjoint
      workspace.scratchLeftDisjoint workspace.scratchRightDisjoint
      hleftDense.2 hrightRep.dense with
    ⟨outputHeap, hmulRun, hmulLayout, hproductRep⟩
  rcases dense_upoly_zp_to_upoly_raw_ir_refines this outputHeap
      workspace.outputPtr
      (sparseDenseLength left + sparseDenseLength right - 1)
      (SparsePolyZp.toPoly this._p.toNat left *
        SparsePolyZp.toPoly this._p.toNat right) hproductRep with
    ⟨product, hproductRun, hproductSemantic⟩
  rcases dense_upoly_zp_to_upoly_raw_ir_canonical this outputHeap
      workspace.outputPtr
      (sparseDenseLength left + sparseDenseLength right - 1)
      hproductRep.1 hproductRep.2.1 with
    ⟨canonicalProduct, hcanonicalRun, hcanonical⟩
  have hsame : canonicalProduct = product :=
    Except.ok.inj (hcanonicalRun.symm.trans hproductRun)
  subst canonicalProduct
  refine ⟨product, ?_, hcanonical, hproductSemantic⟩
  simp [strictMulOrderedIR, hleftRun, hrightRun, hmulRun, hproductRun]

/-- The caller supplies the representability proof before allocation.
The longer input is passed first. -/
structure RawMulWorkspaceProvider (this : DenseUPolyZp) where
  workspace : ∀ (left right : SparsePolyZp), 0 < left.size →
    0 < right.size → sparseDenseLength left < 2 ^ 63 →
    RawMulWorkspace this left right

/-- Four fresh regions in the model. Their contents carry no information
about the product. The size proof is a caller obligation, not allocator data. -/
def freshMulProvider (this : DenseUPolyZp) : RawMulWorkspaceProvider this where
  workspace left right _ _ hword :=
    { heap := ⟨#[Array.replicate (sparseDenseLength left) 0,
                 Array.replicate (sparseDenseLength right) 0,
                 Array.replicate (2 * sparseDenseLength left - 1) 0,
                 Array.replicate (8 * sparseDenseLength left) 0]⟩
      leftPtr := ⟨some 0, 0⟩
      rightPtr := ⟨some 1, 0⟩
      outputPtr := ⟨some 2, 0⟩
      scratchPtr := ⟨some 3, 0⟩
      leftValid := by simp [RawHeap.ValidU64Slice]
      rightValid := by simp [RawHeap.ValidU64Slice]
      outputValid := by simp [RawHeap.ValidU64Slice]; omega
      scratchValid := by simp [RawHeap.ValidU64Slice]
      inputsDisjoint := fun _ _ _ _ => Or.inl (by decide)
      outputLeftDisjoint := fun _ _ _ _ => Or.inl (by decide)
      outputRightDisjoint := fun _ _ _ _ => Or.inl (by decide)
      outputScratchDisjoint := fun _ _ _ _ => Or.inl (by decide)
      scratchLeftDisjoint := fun _ _ _ _ => Or.inl (by decide)
      scratchRightDisjoint := fun _ _ _ _ => Or.inl (by decide)
      leftLengthWord := hword.trans (by decide) }

theorem rawMulWorkspaceProvider_nonempty (this : DenseUPolyZp) :
    Nonempty (RawMulWorkspaceProvider this) := ⟨freshMulProvider this⟩

def LengthFits (poly : SparsePolyZp) : Prop :=
  sparseDenseLength poly < 2 ^ 63

instance (poly : SparsePolyZp) : Decidable (LengthFits poly) := by
  unfold LengthFits
  infer_instance

/-- Short circuit zero products before checking the product and input lengths.
An out-of-domain length never reaches the allocator. -/
def strictMulIR (this : DenseUPolyZp) (left right : SparsePolyZp)
    (provider : RawMulWorkspaceProvider this) : RawExec SparsePolyZp :=
  if hleft : 0 < left.size then
    if hright : 0 < right.size then
      if hprod : sparseDenseLength left + sparseDenseLength right - 1 < 2 ^ 63 then
        if sparseDenseLength right ≤ sparseDenseLength left then
          if fits : LengthFits left then
            strictMulOrderedIR this left right
              (provider.workspace left right hleft hright fits) hprod
          else .error .arithmeticOverflow
        else
          if fits : LengthFits right then
            strictMulOrderedIR this right left
              (provider.workspace right left hright hleft fits)
              (by rwa [Nat.add_comm])
          else .error .arithmeticOverflow
      else .error .arithmeticOverflow
    else
      .ok #[]
  else
    .ok #[]

theorem strictMulIR_overflow (this : DenseUPolyZp)
    (left right : SparsePolyZp) (provider : RawMulWorkspaceProvider this)
    (hl : 0 < left.size) (hr : 0 < right.size)
    (bad : ¬ LengthFits left ∨ ¬ LengthFits right) :
    strictMulIR this left right provider = .error .arithmeticOverflow := by
  unfold strictMulIR
  rw [dif_pos hl, dif_pos hr]
  split
  · unfold LengthFits at *
    split <;> rw [dif_neg (by omega)]
  · rfl

theorem strictMulIR_product_overflow (this : DenseUPolyZp)
    (left right : SparsePolyZp) (provider : RawMulWorkspaceProvider this)
    (hl : 0 < left.size) (hr : 0 < right.size)
    (bad : 2 ^ 63 ≤ sparseDenseLength left + sparseDenseLength right - 1) :
    strictMulIR this left right provider = .error .arithmeticOverflow := by
  rw [strictMulIR, dif_pos hl, dif_pos hr, dif_neg (Nat.not_lt_of_ge bad)]

/-- Semantic refinement on representable dense lengths. -/
theorem strictMulIR_refines_mul
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (left right : SparsePolyZp) (provider : RawMulWorkspaceProvider this)
    (hl : LengthFits left) (hr : LengthFits right)
    (hprod : sparseDenseLength left + sparseDenseLength right - 1 < 2 ^ 63)
    (hleftCanonical : SparsePolyZp.Canonical this._p.toNat left)
    (hrightCanonical : SparsePolyZp.Canonical this._p.toNat right) :
    ∃ product,
      strictMulIR this left right provider = .ok product ∧
      SparsePolyZp.Canonical this._p.toNat product ∧
      SparsePolyZp.toPoly this._p.toNat product =
        SparsePolyZp.toPoly this._p.toNat left *
          SparsePolyZp.toPoly this._p.toNat right := by
  by_cases hleft : 0 < left.size
  · by_cases hright : 0 < right.size
    · by_cases horder : sparseDenseLength right ≤ sparseDenseLength left
      · rcases strictMulOrderedIR_refines_mul this hcfg left right
          (provider.workspace left right hleft hright hl) hl hr hprod hleftCanonical
          hrightCanonical hleft hright horder with
          ⟨product, hrun, hcanonical, hsemantic⟩
        exact ⟨product, by simp only [strictMulIR, dif_pos hleft, dif_pos hright,
          dif_pos hprod, if_pos horder, dif_pos hl, hrun],
          hcanonical, hsemantic⟩
      · have hreverse : sparseDenseLength left ≤ sparseDenseLength right :=
          Nat.le_of_not_ge horder
        rcases strictMulOrderedIR_refines_mul this hcfg right left
            (provider.workspace right left hright hleft hr) hr hl (by rwa [Nat.add_comm])
            hrightCanonical
            hleftCanonical hright hleft hreverse with
          ⟨product, hrun, hcanonical, hsemantic⟩
        refine ⟨product, by simp only [strictMulIR, dif_pos hleft, dif_pos hright,
          dif_pos hprod, if_neg horder, dif_pos hr, hrun],
          hcanonical, ?_⟩
        simpa [mul_comm] using hsemantic
    · have hrightSize : right.size = 0 := Nat.eq_zero_of_not_pos hright
      have hrightEmpty : right = #[] := Array.size_eq_zero_iff.mp hrightSize
      refine ⟨#[], by simp [strictMulIR, hleft, hright], ?_, ?_⟩
      · refine ⟨?_, ?_, ?_⟩
        · intro x hx; simp at hx
        · simp
        · intro x hx; simp at hx
      · subst right
        simp [SparsePolyZp.toPoly]
  · have hleftSize : left.size = 0 := Nat.eq_zero_of_not_pos hleft
    have hleftEmpty : left = #[] := Array.size_eq_zero_iff.mp hleftSize
    refine ⟨#[], by simp [strictMulIR, hleft], ?_, ?_⟩
    · refine ⟨?_, ?_, ?_⟩
      · intro x hx; simp at hx
      · simp
      · intro x hx; simp at hx
    · subst left
      simp [SparsePolyZp.toPoly]

def strictPowmodIR (base : SparsePolyZp) (exponent : Int)
    (modulus : SparsePolyZp) : RawExec SparsePolyZp :=
  if live : 0 < modulus.size then
    .ok (Generated.StrictDDF.__upoly_powmod_ir base exponent modulus live)
  else
    .error .assertionFailure

/-- Decode the concrete C++ accumulator into the L2 list consumed by
`ddfLoop_correct`. -/
noncomputable def ddfResultToL2 (p : Nat)
    (result : Array (SparsePolyZp × UInt64)) :
    List (Polynomial (ZMod p) × Nat) :=
  result.toList.map fun item =>
    (SparsePolyZp.toPoly p item.1, item.2.toNat)

/-- Every stored term of a canonical sparse polynomial occurs as a nonzero
coefficient of its L2 denotation, hence lies below its natural degree. -/
theorem canonical_term_degree_le_natDegree (p : Nat) [Fact (Nat.Prime p)]
    (poly : SparsePolyZp) (hcanonical : SparsePolyZp.Canonical p poly) :
    ∀ term ∈ poly.toList,
      term.1.deg ≤ (SparsePolyZp.toPoly p poly).natDegree := by
  intro term hterm
  have hcoefficient :
      (SparsePolyZp.toPoly p poly).coeff term.1.deg ≠ 0 := by
    unfold SparsePolyZp.toPoly
    rw [Refinement.StrictSquarefreeZp.listSum_coeff_of_mem_chain
      p poly.toList term
      hcanonical.2.1 hterm]
    exact Zp.toZMod_ne_zero_of_val_ne_zero p term.2
      (hcanonical.1 term hterm) (hcanonical.2.2 term hterm)
  exact Polynomial.le_natDegree_of_ne_zero hcoefficient

/-- A nonzero canonical sparse polynomial inherits a uniform stored-degree
bound as an L2 natural-degree bound. -/
theorem canonical_natDegree_lt_of_terms_lt (p : Nat) [Fact (Nat.Prime p)]
    (poly : SparsePolyZp) (hcanonical : SparsePolyZp.Canonical p poly)
    (hnonzero : SparsePolyZp.toPoly p poly ≠ 0) (bound : Nat)
    (hterms : ∀ term ∈ poly.toList, term.1.deg < bound) :
    (SparsePolyZp.toPoly p poly).natDegree < bound := by
  have hnonempty :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      p poly hnonzero
  have hheadMem : poly[0] ∈ poly.toList := by
    simpa using Array.getElem_mem poly 0 hnonempty
  have hdegree :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
      p poly hcanonical hnonempty
  have hnatDegree : (SparsePolyZp.toPoly p poly).natDegree =
      poly[0].1.deg := Polynomial.natDegree_eq_of_degree_eq_some hdegree
  rw [hnatDegree]
  exact hterms poly[0] hheadMem

/-- On a canonical sparse polynomial whose degree fits signed 64 bits, the
C++ `get_deg` positivity test is exactly L2 positive natural degree. -/
theorem strict_get_deg_pos_iff_natDegree_pos (p : Nat) [Fact (Nat.Prime p)]
    (poly : SparsePolyZp) (hcanonical : SparsePolyZp.Canonical p poly)
    (hdegree : (SparsePolyZp.toPoly p poly).natDegree < 2 ^ 63) :
    get_deg poly > 0 ↔ 0 < (SparsePolyZp.toPoly p poly).natDegree := by
  by_cases hempty : poly.isEmpty
  · have hsize : poly.size = 0 := by simpa [Array.isEmpty] using hempty
    have hpoly : poly = #[] := Array.size_eq_zero_iff.mp hsize
    subst poly
    simp [get_deg]
  · have hnonempty : 0 < poly.size := by
      apply Nat.pos_of_ne_zero
      simpa [Array.isEmpty] using hempty
    have hdegreeHead :=
      Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
        p poly hcanonical hnonempty
    have hpolyNonzero : SparsePolyZp.toPoly p poly ≠ 0 := by
      intro hzero
      rw [hzero] at hdegreeHead
      simp at hdegreeHead
    have hnatDegree : (SparsePolyZp.toPoly p poly).natDegree =
        poly[0].1.deg := by
      rw [Polynomial.degree_eq_natDegree hpolyNonzero] at hdegreeHead
      exact WithBot.coe_eq_coe.mp hdegreeHead
    rw [hnatDegree] at hdegree
    exact Refinement.StrictSquarefreeZp.generated_getDeg_pos_iff_natDegree_pos
      p poly hcanonical hnonempty hdegree

/-- Exact natural value of the signed C++ degree word on a nonempty canonical
polynomial. -/
theorem strict_get_deg_toNatClampNeg (p : Nat) [Fact (Nat.Prime p)]
    (poly : SparsePolyZp) (hcanonical : SparsePolyZp.Canonical p poly)
    (hnonempty : 0 < poly.size)
    (hdegree : (SparsePolyZp.toPoly p poly).natDegree < 2 ^ 63) :
    (get_deg poly).toNatClampNeg =
      (SparsePolyZp.toPoly p poly).natDegree := by
  have hne : poly ≠ #[] := by
    intro hempty
    subst poly
    simp at hnonempty
  have hdegreeEq :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
      p poly hcanonical hnonempty
  have hnatDegree : (SparsePolyZp.toPoly p poly).natDegree =
      poly[0].1.deg := Polynomial.natDegree_eq_of_degree_eq_some hdegreeEq
  have hwordNat : poly[0].1.deg.toUInt64.toNat = poly[0].1.deg := by
    change (OfNat.ofNat poly[0].1.deg : UInt64).toNat = poly[0].1.deg
    rw [UInt64.toNat_ofNat, Nat.mod_eq_of_lt]
    omega
  have hheadBound : poly[0].1.deg < 2 ^ 63 := by
    rw [← hnatDegree]
    exact hdegree
  have hsignedNat : poly[0].1.deg.toUInt64.toInt64.toNatClampNeg =
      poly[0].1.deg := by
    rw [UInt64_toInt64_toNatClampNeg_eq_toNat_of_lt (by
      simpa [hwordNat] using hheadBound), hwordNat]
  have hget : get_deg poly = poly[0].1.deg.toUInt64.toInt64 := by
    simp [get_deg, Array.isEmpty_iff, hne, getElem!_pos poly 0 hnonempty]
  rw [hget, hsignedNat, hnatDegree]

/-- The unsigned degree stored by the C++ DDF result pair is the exact L2
natural degree, not a wrapped machine value. -/
theorem strict_get_deg_toUInt64_toNat (p : Nat) [Fact (Nat.Prime p)]
    (poly : SparsePolyZp) (hcanonical : SparsePolyZp.Canonical p poly)
    (hnonempty : 0 < poly.size)
    (hdegree : (SparsePolyZp.toPoly p poly).natDegree < 2 ^ 63) :
    (get_deg poly).toUInt64.toNat =
      (SparsePolyZp.toPoly p poly).natDegree := by
  have hne : poly ≠ #[] := by
    intro hempty
    subst poly
    simp at hnonempty
  have hdegreeEq :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
      p poly hcanonical hnonempty
  have hnatDegree : (SparsePolyZp.toPoly p poly).natDegree =
      poly[0].1.deg := Polynomial.natDegree_eq_of_degree_eq_some hdegreeEq
  have hwordNat : poly[0].1.deg.toUInt64.toNat = poly[0].1.deg := by
    change (OfNat.ofNat poly[0].1.deg : UInt64).toNat = poly[0].1.deg
    rw [UInt64.toNat_ofNat, Nat.mod_eq_of_lt]
    omega
  have hget : get_deg poly = poly[0].1.deg.toUInt64.toInt64 := by
    simp [get_deg, Array.isEmpty_iff, hne, getElem!_pos poly 0 hnonempty]
  rw [hget]
  change poly[0].1.deg.toUInt64.toNat = _
  rw [hwordNat, hnatDegree]

/-- The source expression `(2 * d).toInt64` denotes mathematical `2*d`
under the DDF loop's explicit no-overflow budget. -/
theorem strict_twice_degree_toNatClampNeg (d : UInt64)
    (hbound : d.toNat < 2 ^ 62) :
    ((2 * d).toInt64).toNatClampNeg = 2 * d.toNat := by
  have hproduct64 : 2 * d.toNat < 2 ^ 64 := by omega
  have hproduct63 : 2 * d.toNat < 2 ^ 63 := by omega
  have htoNat : (2 * d).toNat = 2 * d.toNat := by
    rw [UInt64.toNat_mul]
    norm_num
    exact Nat.mod_eq_of_lt hproduct64
  rw [UInt64_toInt64_toNatClampNeg_eq_toNat_of_lt (by
    rw [htoNat]
    exact hproduct63), htoNat]

/-- Taking the generated recursive branch implies the corresponding L2
degree guard is false. -/
theorem strict_ddf_active_degree_ge (p : Nat) [Fact (Nat.Prime p)]
    (d : UInt64) (fStar : SparsePolyZp)
    (hd : d.toNat < 2 ^ 62)
    (hdPos : 0 < d.toNat)
    (hfCanonical : SparsePolyZp.Canonical p fStar)
    (hfNonempty : 0 < fStar.size)
    (hfDegree : (SparsePolyZp.toPoly p fStar).natDegree < 2 ^ 63)
    (hactive : ¬get_deg fStar < (2 * d).toInt64) :
    2 * d.toNat ≤ (SparsePolyZp.toPoly p fStar).natDegree := by
  have hleft := strict_get_deg_toNatClampNeg p fStar hfCanonical
    hfNonempty hfDegree
  have hright := strict_twice_degree_toNatClampNeg d hd
  have hactiveInt : ¬(get_deg fStar).toInt < (2 * d).toInt64.toInt := by
    simpa only [Int64.lt_iff_toInt_lt] using hactive
  have hleInt : (2 * d).toInt64.toInt ≤ (get_deg fStar).toInt :=
    Int.not_lt.mp hactiveInt
  change (get_deg fStar).toInt.toNat =
    (SparsePolyZp.toPoly p fStar).natDegree at hleft
  change (2 * d).toInt64.toInt.toNat = 2 * d.toNat at hright
  have hrightIntNonneg : 0 ≤ (2 * d).toInt64.toInt := by
    have hrightNatPos : 0 < (2 * d).toInt64.toInt.toNat := by
      rw [hright]
      omega
    omega
  have hleftIntNonneg : 0 ≤ (get_deg fStar).toInt :=
    le_trans hrightIntNonneg hleInt
  omega

/-- Taking the generated termination branch implies exactly the corresponding
L2 degree bound.  This is the converse machine-boundary bridge needed to align
the two well-founded loop equations; it does not appeal to either algorithm's
result. -/
theorem strict_ddf_term_degree_lt (p : Nat) [Fact (Nat.Prime p)]
    (d : UInt64) (fStar : SparsePolyZp)
    (hd : d.toNat < 2 ^ 62)
    (hdPos : 0 < d.toNat)
    (hfCanonical : SparsePolyZp.Canonical p fStar)
    (hfNonempty : 0 < fStar.size)
    (hfDegree : (SparsePolyZp.toPoly p fStar).natDegree < 2 ^ 63)
    (hterm : get_deg fStar < (2 * d).toInt64) :
    (SparsePolyZp.toPoly p fStar).natDegree < 2 * d.toNat := by
  have hleft := strict_get_deg_toNatClampNeg p fStar hfCanonical
    hfNonempty hfDegree
  have hright := strict_twice_degree_toNatClampNeg d hd
  have htermInt : (get_deg fStar).toInt < (2 * d).toInt64.toInt := by
    simpa only [Int64.lt_iff_toInt_lt] using hterm
  change (get_deg fStar).toInt.toNat =
    (SparsePolyZp.toPoly p fStar).natDegree at hleft
  change (2 * d).toInt64.toInt.toNat = 2 * d.toNat at hright
  have hrightIntPos : 0 < (2 * d).toInt64.toInt := by
    have hrightNatPos : 0 < (2 * d).toInt64.toInt.toNat := by
      rw [hright]
      omega
    omega
  omega

/-- Full representation-and-mathematical invariant for the generated DDF
loop.  The final seven fields are exactly P0–P6 of `ddfLoop_correct`; the
preceding fields justify every machine-word and sparse-array operation. -/
structure DDFLoopInvariant (this : DenseUPolyZp)
    (original : Polynomial (ZMod this._p.toNat))
    (d : UInt64) (fStar h : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) (prime : UInt64) : Prop where
  prime_eq : prime = this._p
  d_bound : d.toNat < 2 ^ 62
  fStar_canonical : SparsePolyZp.Canonical this._p.toNat fStar
  h_canonical : SparsePolyZp.Canonical this._p.toNat h
  fStar_degree_bound : ∀ term ∈ fStar.toList, term.1.deg < 2 ^ 62
  h_degree_bound : ∀ term ∈ h.toList, term.1.deg < 2 ^ 62
  result_canonical : ∀ item ∈ result.toList,
    SparsePolyZp.Canonical this._p.toNat item.1
  result_degree_positive : ∀ item ∈ result.toList,
    0 < (SparsePolyZp.toPoly this._p.toNat item.1).natDegree
  result_index_positive : ∀ item ∈ result.toList, 0 < item.2.toNat
  p0 : 1 ≤ d.toNat
  p1 : original = SparsePolyZp.toPoly this._p.toNat fStar *
    ((ddfResultToL2 this._p.toNat result).map Prod.fst).prod
  p2 : SparsePolyZp.toPoly this._p.toNat fStar ∣
    (SparsePolyZp.toPoly this._p.toNat h -
      Polynomial.X ^ (this._p.toNat ^ (d.toNat - 1)))
  p3 : (SparsePolyZp.toPoly this._p.toNat fStar).Monic
  p4 : Squarefree (SparsePolyZp.toPoly this._p.toNat fStar)
  p5 : ∀ q : Polynomial (ZMod this._p.toNat),
    Irreducible q → q ∣ SparsePolyZp.toPoly this._p.toNat fStar →
      d.toNat ≤ q.natDegree
  p6 : ∀ item ∈ ddfResultToL2 this._p.toNat result,
    item.1 ∣ original ∧ item.1.Monic ∧
      (∀ q : Polynomial (ZMod this._p.toNat),
        Irreducible q → q ∣ item.1 → q.natDegree = item.2)

/-- The exact C++ initial state `d = 1`, `fStar = f`, `h = X`, empty
accumulator satisfies every representation condition and P0–P6. -/
theorem DDFLoopInvariant.initial
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp) (q : UInt64) (hq : q = this._p)
    (hfCanonical : SparsePolyZp.Canonical this._p.toNat f)
    (hfDegree : ∀ term ∈ f.toList, term.1.deg < 2 ^ 62)
    (hfMonic : (SparsePolyZp.toPoly this._p.toNat f).Monic)
    (hfSquarefree : Squarefree (SparsePolyZp.toPoly this._p.toNat f)) :
    DDFLoopInvariant this (SparsePolyZp.toPoly this._p.toNat f) 1 f
      #[(UMonomial.mk (1 : Int64),
        Generated.StrictDDF.__make_zp_ir (1 : Int64) q)] #[] q := by
  have hqNat : q.toNat = this._p.toNat := by rw [hq]
  have hx := Refinement.strict_singleton_x_data
    (p := this._p.toNat) q hqNat
  have hxCanonical : SparsePolyZp.Canonical this._p.toNat
      (#[(UMonomial.mk (1 : Int64),
        Generated.StrictDDF.__make_zp_ir (1 : Int64) q)] : SparsePolyZp) := by
    apply (canonicalRep_iff_canonical _).mp
    simpa [Generated.StrictDDF.__make_zp_ir] using hx.1
  have hxSemantic : SparsePolyZp.toPoly this._p.toNat
      (#[(UMonomial.mk (1 : Int64),
        Generated.StrictDDF.__make_zp_ir (1 : Int64) q)] : SparsePolyZp) =
      Polynomial.X := by
    simpa [Generated.StrictDDF.__make_zp_ir] using hx.2
  refine ⟨hq, ?_, hfCanonical, hxCanonical, hfDegree, ?_, ?_, ?_, ?_,
    ?_, ?_, ?_, hfMonic, hfSquarefree, ?_, ?_⟩
  · change (1 : Nat) < 2 ^ 62
    norm_num
  · intro term hterm
    have htermEq : term =
        (UMonomial.mk (1 : Int64),
          Generated.StrictDDF.__make_zp_ir (1 : Int64) q) := by
      simpa using hterm
    subst term
    change (1 : Nat) < 2 ^ 62
    norm_num
  · intro item hitem
    simp at hitem
  · intro item hitem
    simp at hitem
  · intro item hitem
    simp at hitem
  · change (1 : Nat) ≤ 1
    exact le_rfl
  · simp [ddfResultToL2]
  · rw [hxSemantic]
    simp
  · intro irreducible hirreducible _
    exact Irreducible.natDegree_pos hirreducible
  · intro item hitem
    simp [ddfResultToL2] at hitem

/-- The concrete no-split recursive call advances the unsigned counter
without wraparound and strictly decreases the generated raw measure. -/
theorem strict_ddf_noSplit_machine_step
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat))
    (d : UInt64) (fStar h : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) (prime : UInt64)
    (hinvariant : DDFLoopInvariant this original d fStar h result prime)
    (hactive : ¬get_deg fStar < (2 * d).toInt64) :
    (d + 1).toNat = d.toNat + 1 ∧
      (d + 1).toNat < 2 ^ 62 ∧
      Generated.StrictDDF.ddfWellFoundedMeasure fStar (d + 1) <
        Generated.StrictDDF.ddfWellFoundedMeasure fStar d := by
  have hfNonzero : SparsePolyZp.toPoly this._p.toNat fStar ≠ 0 :=
    hinvariant.p3.ne_zero
  have hfNonempty :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      this._p.toNat fStar hfNonzero
  have hfDegree : (SparsePolyZp.toPoly this._p.toNat fStar).natDegree <
      2 ^ 62 := canonical_natDegree_lt_of_terms_lt this._p.toNat fStar
        hinvariant.fStar_canonical hfNonzero (2 ^ 62)
        hinvariant.fStar_degree_bound
  have hactiveNat := strict_ddf_active_degree_ge this._p.toNat d fStar
    hinvariant.d_bound (lt_of_lt_of_le hinvariant.p0 (Nat.le_refl _))
    hinvariant.fStar_canonical hfNonempty (lt_trans hfDegree (by norm_num))
    hactive
  have hdIncrement :=
    Refinement.StrictSquarefreeZp.UInt64_toNat_add_one_of_lt d (by
      have : d.toNat + 1 < UInt64.size := by
        simpa [UInt64.size] using
          (show d.toNat + 1 < 2 ^ 64 by omega)
      exact this)
  have hdNextBound : (d + 1).toNat < 2 ^ 62 := by
    rw [hdIncrement]
    omega
  have hfNotEmpty : fStar.isEmpty = false := by
    simp [Array.isEmpty, Nat.ne_of_gt hfNonempty]
  have hgetDegree := strict_get_deg_toNatClampNeg this._p.toNat fStar
    hinvariant.fStar_canonical hfNonempty (lt_trans hfDegree (by norm_num))
  refine ⟨hdIncrement, hdNextBound, ?_⟩
  simp only [Generated.StrictDDF.ddfWellFoundedMeasure, hfNotEmpty,
    Bool.false_eq_true, ↓reduceIte, Int64.toNat]
  rw [hgetDegree, hdIncrement]
  omega

/-- Full no-split transition of the generated DDF loop.  Its hypotheses are
exactly the successful arithmetic-call observations; the
conclusion re-establishes the concrete representation conditions and L2
P0–P6, together with the generated well-founded decrease. -/
theorem DDFLoopInvariant.noSplit
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat))
    (d : UInt64) (fStar h : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) (prime : UInt64)
    (hPow gdRaw : SparsePolyZp)
    (hinvariant : DDFLoopInvariant this original d fStar h result prime)
    (hactive : ¬get_deg fStar < (2 * d).toInt64)
    (hPowCanonical : SparsePolyZp.Canonical this._p.toNat hPow)
    (hPowSemantic : SparsePolyZp.toPoly this._p.toNat hPow =
      SparsePolyZp.toPoly this._p.toNat h ^ this._p.toNat %ₘ
        SparsePolyZp.toPoly this._p.toNat fStar)
    (hgdCanonical : SparsePolyZp.Canonical this._p.toNat gdRaw)
    (hgdSemantic : SparsePolyZp.toPoly this._p.toNat gdRaw = normalize
      (EuclideanDomain.gcd
        (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
        (SparsePolyZp.toPoly this._p.toNat fStar)))
    (hnoSplit : (!gdRaw.isEmpty && get_deg gdRaw > 0) = false) :
    DDFLoopInvariant this original (d + 1) fStar hPow result prime ∧
      Generated.StrictDDF.ddfWellFoundedMeasure fStar (d + 1) <
        Generated.StrictDDF.ddfWellFoundedMeasure fStar d := by
  rcases strict_ddf_noSplit_machine_step this original d fStar h result
      prime hinvariant hactive with ⟨hdIncrement, hdNextBound, hmeasure⟩
  have hfNonzero : SparsePolyZp.toPoly this._p.toNat fStar ≠ 0 :=
    hinvariant.p3.ne_zero
  have hfDegree : (SparsePolyZp.toPoly this._p.toNat fStar).natDegree <
      2 ^ 62 := canonical_natDegree_lt_of_terms_lt this._p.toNat fStar
        hinvariant.fStar_canonical hfNonzero (2 ^ 62)
        hinvariant.fStar_degree_bound
  have hPowDegreeLe :
      (SparsePolyZp.toPoly this._p.toNat hPow).natDegree ≤
        (SparsePolyZp.toPoly this._p.toNat fStar).natDegree := by
    rw [hPowSemantic]
    exact Polynomial.natDegree_modByMonic_le _ hinvariant.p3
  have hPowDegree :
      (SparsePolyZp.toPoly this._p.toNat hPow).natDegree < 2 ^ 62 :=
    lt_of_le_of_lt hPowDegreeLe hfDegree
  have hPowTerms : ∀ term ∈ hPow.toList, term.1.deg < 2 ^ 62 := by
    intro term hterm
    exact lt_of_le_of_lt
      (canonical_term_degree_le_natDegree this._p.toNat hPow
        hPowCanonical term hterm) hPowDegree
  have hcongNext : SparsePolyZp.toPoly this._p.toNat fStar ∣
      (SparsePolyZp.toPoly this._p.toNat hPow -
        Polynomial.X ^ (this._p.toNat ^ ((d + 1).toNat - 1))) := by
    rw [hdIncrement, Nat.add_sub_cancel]
    rw [hPowSemantic]
    exact ddf_h_cong_step
      (SparsePolyZp.toPoly this._p.toNat h)
      (SparsePolyZp.toPoly this._p.toNat fStar) d.toNat
      hinvariant.p0 hinvariant.p3 hinvariant.p2
  have hgcdRawNonzero : EuclideanDomain.gcd
      (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
      (SparsePolyZp.toPoly this._p.toNat fStar) ≠ 0 := by
    intro hzero
    have hdiv := EuclideanDomain.gcd_dvd_right
      (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
      (SparsePolyZp.toPoly this._p.toNat fStar)
    rw [hzero] at hdiv
    exact hfNonzero (zero_dvd_iff.mp hdiv)
  have hgdNonzero : SparsePolyZp.toPoly this._p.toNat gdRaw ≠ 0 := by
    rw [hgdSemantic]
    exact mt normalize_eq_zero.mp hgcdRawNonzero
  have hgdDvd : SparsePolyZp.toPoly this._p.toNat gdRaw ∣
      SparsePolyZp.toPoly this._p.toNat fStar := by
    rw [hgdSemantic]
    exact normalize_dvd_iff.mpr (EuclideanDomain.gcd_dvd_right _ _)
  have hgdDegreeLe :
      (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree ≤
        (SparsePolyZp.toPoly this._p.toNat fStar).natDegree :=
    Polynomial.natDegree_le_of_dvd hgdDvd hfNonzero
  have hgdDegree :
      (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree < 2 ^ 63 :=
    lt_of_le_of_lt hgdDegreeLe (lt_trans hfDegree (by norm_num))
  have hgdDegreeZero :
      (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree = 0 := by
    apply Nat.eq_zero_of_not_pos
    intro hpositive
    have hgetPositive :=
      (strict_get_deg_pos_iff_natDegree_pos this._p.toNat gdRaw
        hgdCanonical hgdDegree).mpr hpositive
    have hgdNonempty :=
      Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
        this._p.toNat gdRaw hgdNonzero
    have hnotEmpty : gdRaw.isEmpty = false := by
      simp [Array.isEmpty, Nat.ne_of_gt hgdNonempty]
    simp [hnotEmpty, hgetPositive] at hnoSplit
  have hp5Next : ∀ q : Polynomial (ZMod this._p.toNat),
      Irreducible q → q ∣ SparsePolyZp.toPoly this._p.toNat fStar →
        (d + 1).toNat ≤ q.natDegree := by
    intro q hq hqfs
    rw [hdIncrement]
    by_contra hnot
    have hdegreeEq : q.natDegree = d.toNat := by
      have := hinvariant.p5 q hq hqfs
      omega
    have hcongD : SparsePolyZp.toPoly this._p.toNat fStar ∣
        (SparsePolyZp.toPoly this._p.toNat hPow -
          Polynomial.X ^ (this._p.toNat ^ d.toNat)) := by
      simpa [hdIncrement] using hcongNext
    have hqgd := (ddf_gd_irred_characterization
      (SparsePolyZp.toPoly this._p.toNat fStar)
      (SparsePolyZp.toPoly this._p.toNat hPow) d.toNat hinvariant.p0
      hinvariant.p3 hinvariant.p4 hcongD hinvariant.p5 q hq).mpr
        ⟨hqfs, hdegreeEq⟩
    have hqgdRaw : q ∣ SparsePolyZp.toPoly this._p.toNat gdRaw := by
      rw [hgdSemantic]
      exact hqgd
    have hle := Polynomial.natDegree_le_of_dvd hqgdRaw hgdNonzero
    rw [hgdDegreeZero] at hle
    have hqPositive := Irreducible.natDegree_pos hq
    omega
  refine ⟨⟨hinvariant.prime_eq, hdNextBound,
    hinvariant.fStar_canonical, hPowCanonical,
    hinvariant.fStar_degree_bound, hPowTerms, hinvariant.result_canonical,
    hinvariant.result_degree_positive, hinvariant.result_index_positive,
    ?_, hinvariant.p1, hcongNext, hinvariant.p3, hinvariant.p4,
    hp5Next, hinvariant.p6⟩, hmeasure⟩
  rw [hdIncrement]
  omega

/-- Full split transition of the generated DDF loop after the concrete GCD,
make-monic, exact-division, normalization, and modular-reduction calls have
returned.  No L2 operation is used as an implementation; the semantic
equalities below are precisely the refinement results of those raw calls. -/
theorem DDFLoopInvariant.split
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat))
    (d : UInt64) (fStar h : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) (prime : UInt64)
    (hPow gd fNext hNext : SparsePolyZp)
    (hinvariant : DDFLoopInvariant this original d fStar h result prime)
    (hactive : ¬get_deg fStar < (2 * d).toInt64)
    (hPowCanonical : SparsePolyZp.Canonical this._p.toNat hPow)
    (hPowSemantic : SparsePolyZp.toPoly this._p.toNat hPow =
      SparsePolyZp.toPoly this._p.toNat h ^ this._p.toNat %ₘ
        SparsePolyZp.toPoly this._p.toNat fStar)
    (hgdCanonical : SparsePolyZp.Canonical this._p.toNat gd)
    (hgdSemantic : SparsePolyZp.toPoly this._p.toNat gd = normalize
      (EuclideanDomain.gcd
        (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
        (SparsePolyZp.toPoly this._p.toNat fStar)))
    (hgdPositive : 0 < (SparsePolyZp.toPoly this._p.toNat gd).natDegree)
    (hfNextCanonical : SparsePolyZp.Canonical this._p.toNat fNext)
    (hfNextSemantic : SparsePolyZp.toPoly this._p.toNat fNext =
      SparsePolyZp.toPoly this._p.toNat fStar /ₘ
        SparsePolyZp.toPoly this._p.toNat gd)
    (hNextCanonical : SparsePolyZp.Canonical this._p.toNat hNext)
    (hNextSemantic : SparsePolyZp.toPoly this._p.toNat hNext =
      SparsePolyZp.toPoly this._p.toNat hPow %ₘ
        SparsePolyZp.toPoly this._p.toNat fNext) :
    DDFLoopInvariant this original (d + 1) fNext hNext
        (result.push (gd, d)) prime ∧
      Generated.StrictDDF.ddfWellFoundedMeasure fNext (d + 1) <
        Generated.StrictDDF.ddfWellFoundedMeasure fStar d := by
  have hfNonzero : SparsePolyZp.toPoly this._p.toNat fStar ≠ 0 :=
    hinvariant.p3.ne_zero
  have hfNonempty :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      this._p.toNat fStar hfNonzero
  have hfDegree : (SparsePolyZp.toPoly this._p.toNat fStar).natDegree <
      2 ^ 62 := canonical_natDegree_lt_of_terms_lt this._p.toNat fStar
        hinvariant.fStar_canonical hfNonzero (2 ^ 62)
        hinvariant.fStar_degree_bound
  have hactiveNat := strict_ddf_active_degree_ge this._p.toNat d fStar
    hinvariant.d_bound (lt_of_lt_of_le hinvariant.p0 (Nat.le_refl _))
    hinvariant.fStar_canonical hfNonempty (lt_trans hfDegree (by norm_num))
    hactive
  have hdIncrement :=
    Refinement.StrictSquarefreeZp.UInt64_toNat_add_one_of_lt d (by
      simpa [UInt64.size] using
        (show d.toNat + 1 < 2 ^ 64 by omega))
  have hdNextBound : (d + 1).toNat < 2 ^ 62 := by
    rw [hdIncrement]
    omega
  have hcongD : SparsePolyZp.toPoly this._p.toNat fStar ∣
      (SparsePolyZp.toPoly this._p.toNat hPow -
        Polynomial.X ^ (this._p.toNat ^ d.toNat)) := by
    rw [hPowSemantic]
    exact ddf_h_cong_step
      (SparsePolyZp.toPoly this._p.toNat h)
      (SparsePolyZp.toPoly this._p.toNat fStar) d.toNat
      hinvariant.p0 hinvariant.p3 hinvariant.p2
  have hgcdRawNonzero : EuclideanDomain.gcd
      (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
      (SparsePolyZp.toPoly this._p.toNat fStar) ≠ 0 := by
    intro hzero
    have hdiv := EuclideanDomain.gcd_dvd_right
      (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
      (SparsePolyZp.toPoly this._p.toNat fStar)
    rw [hzero] at hdiv
    exact hfNonzero (zero_dvd_iff.mp hdiv)
  have hgdMonic : (SparsePolyZp.toPoly this._p.toNat gd).Monic := by
    rw [hgdSemantic]
    exact Polynomial.monic_normalize hgcdRawNonzero
  have hgdDvd : SparsePolyZp.toPoly this._p.toNat gd ∣
      SparsePolyZp.toPoly this._p.toNat fStar := by
    rw [hgdSemantic]
    exact normalize_dvd_iff.mpr (EuclideanDomain.gcd_dvd_right _ _)
  have hF3 : SparsePolyZp.toPoly this._p.toNat fStar =
      SparsePolyZp.toPoly this._p.toNat gd *
        SparsePolyZp.toPoly this._p.toNat fNext := by
    rw [hfNextSemantic]
    exact (ddf_monic_divByMonic_mul_eq
      (SparsePolyZp.toPoly this._p.toNat fStar)
      (SparsePolyZp.toPoly this._p.toNat gd) hgdMonic hgdDvd).symm
  have hfNextMonic :
      (SparsePolyZp.toPoly this._p.toNat fNext).Monic := by
    rw [hfNextSemantic]
    exact Refinement.StrictSquarefreeZp.divByMonic_monic_of_monic_of_dvd
      (SparsePolyZp.toPoly this._p.toNat fStar)
      (SparsePolyZp.toPoly this._p.toNat gd) hinvariant.p3 hgdMonic hgdDvd
  have hfNextNonzero : SparsePolyZp.toPoly this._p.toNat fNext ≠ 0 :=
    hfNextMonic.ne_zero
  have hfNextDegreeLt :
      (SparsePolyZp.toPoly this._p.toNat fNext).natDegree <
        (SparsePolyZp.toPoly this._p.toNat fStar).natDegree := by
    rw [hfNextSemantic]
    exact ddf_natDegree_divByMonic_lt
      (SparsePolyZp.toPoly this._p.toNat fStar)
      (SparsePolyZp.toPoly this._p.toNat gd) hgdMonic hgdDvd
      hgdPositive hfNonzero
  have hfNextDegree :
      (SparsePolyZp.toPoly this._p.toNat fNext).natDegree < 2 ^ 62 :=
    lt_trans hfNextDegreeLt hfDegree
  have hfNextTerms : ∀ term ∈ fNext.toList, term.1.deg < 2 ^ 62 := by
    intro term hterm
    exact lt_of_le_of_lt
      (canonical_term_degree_le_natDegree this._p.toNat fNext
        hfNextCanonical term hterm) hfNextDegree
  have hNextDegreeLe :
      (SparsePolyZp.toPoly this._p.toNat hNext).natDegree ≤
        (SparsePolyZp.toPoly this._p.toNat fNext).natDegree := by
    rw [hNextSemantic]
    exact Polynomial.natDegree_modByMonic_le _ hfNextMonic
  have hNextDegree :
      (SparsePolyZp.toPoly this._p.toNat hNext).natDegree < 2 ^ 62 :=
    lt_of_le_of_lt hNextDegreeLe hfNextDegree
  have hNextTerms : ∀ term ∈ hNext.toList, term.1.deg < 2 ^ 62 := by
    intro term hterm
    exact lt_of_le_of_lt
      (canonical_term_degree_le_natDegree this._p.toNat hNext
        hNextCanonical term hterm) hNextDegree
  have hprodNext : original = SparsePolyZp.toPoly this._p.toNat fNext *
      ((ddfResultToL2 this._p.toNat (result.push (gd, d))).map
        Prod.fst).prod := by
    have hdecodePush :
        ddfResultToL2 this._p.toNat (result.push (gd, d)) =
          ddfResultToL2 this._p.toNat result ++
            [(SparsePolyZp.toPoly this._p.toNat gd, d.toNat)] := by
      simp [ddfResultToL2, Array.toList_push]
    rw [hdecodePush]
    simp only [List.map_append, List.map_singleton, List.prod_append,
      List.prod_singleton]
    rw [hinvariant.p1, hF3]
    ring
  have hfNextDvdF : SparsePolyZp.toPoly this._p.toNat fNext ∣
      SparsePolyZp.toPoly this._p.toNat fStar := by
    exact ⟨SparsePolyZp.toPoly this._p.toNat gd, hF3.trans (mul_comm _ _)⟩
  have hcongNext : SparsePolyZp.toPoly this._p.toNat fNext ∣
      (SparsePolyZp.toPoly this._p.toNat hNext -
        Polynomial.X ^ (this._p.toNat ^ ((d + 1).toNat - 1))) := by
    rw [hdIncrement, Nat.add_sub_cancel, hNextSemantic]
    have hdivCong := dvd_trans hfNextDvdF hcongD
    have hmodDvd : SparsePolyZp.toPoly this._p.toNat fNext ∣
        (SparsePolyZp.toPoly this._p.toNat hPow -
          SparsePolyZp.toPoly this._p.toNat hPow %ₘ
            SparsePolyZp.toPoly this._p.toNat fNext) := by
      refine ⟨SparsePolyZp.toPoly this._p.toNat hPow /ₘ
        SparsePolyZp.toPoly this._p.toNat fNext, ?_⟩
      have := (Polynomial.modByMonic_add_div
        (SparsePolyZp.toPoly this._p.toNat hPow)
        (SparsePolyZp.toPoly this._p.toNat fNext)).symm
      rw [add_comm] at this
      exact sub_eq_of_eq_add this
    have hdecomp :
        (SparsePolyZp.toPoly this._p.toNat hPow %ₘ
            SparsePolyZp.toPoly this._p.toNat fNext -
          Polynomial.X ^ (this._p.toNat ^ d.toNat)) =
        -(SparsePolyZp.toPoly this._p.toNat hPow -
            SparsePolyZp.toPoly this._p.toNat hPow %ₘ
              SparsePolyZp.toPoly this._p.toNat fNext) +
          (SparsePolyZp.toPoly this._p.toNat hPow -
            Polynomial.X ^ (this._p.toNat ^ d.toNat)) := by ring
    rw [hdecomp]
    exact dvd_add (dvd_neg.mpr hmodDvd) hdivCong
  have hfNextSquarefree :
      Squarefree (SparsePolyZp.toPoly this._p.toNat fNext) :=
    Squarefree.squarefree_of_dvd hfNextDvdF hinvariant.p4
  have hp5Next : ∀ q : Polynomial (ZMod this._p.toNat),
      Irreducible q → q ∣ SparsePolyZp.toPoly this._p.toNat fNext →
        (d + 1).toNat ≤ q.natDegree := by
    intro q hq hqfn
    rw [hdIncrement]
    have hqfs := dvd_trans hqfn hfNextDvdF
    by_contra hnot
    have hdegreeEq : q.natDegree = d.toNat := by
      have := hinvariant.p5 q hq hqfs
      omega
    have hqgd := (ddf_gd_irred_characterization
      (SparsePolyZp.toPoly this._p.toNat fStar)
      (SparsePolyZp.toPoly this._p.toNat hPow) d.toNat hinvariant.p0
      hinvariant.p3 hinvariant.p4 hcongD hinvariant.p5 q hq).mpr
        ⟨hqfs, hdegreeEq⟩
    have hqgdRaw : q ∣ SparsePolyZp.toPoly this._p.toNat gd := by
      rw [hgdSemantic]
      exact hqgd
    have hqSquare : q * q ∣ SparsePolyZp.toPoly this._p.toNat fStar := by
      rw [hF3]
      exact mul_dvd_mul hqgdRaw hqfn
    exact absurd (hinvariant.p4 q hqSquare) hq.1
  have hp6Next : ∀ item ∈
      ddfResultToL2 this._p.toNat (result.push (gd, d)),
      item.1 ∣ original ∧ item.1.Monic ∧
        (∀ q : Polynomial (ZMod this._p.toNat),
          Irreducible q → q ∣ item.1 → q.natDegree = item.2) := by
    intro item hitem
    simp only [ddfResultToL2, Array.toList_push, List.map_append,
      List.map_singleton, List.mem_append, List.mem_singleton] at hitem
    rcases hitem with hOld | rfl
    · exact hinvariant.p6 item hOld
    · refine ⟨dvd_trans hgdDvd ⟨_, hinvariant.p1⟩, hgdMonic, ?_⟩
      intro q hq hqgd
      exact ((ddf_gd_irred_characterization
        (SparsePolyZp.toPoly this._p.toNat fStar)
        (SparsePolyZp.toPoly this._p.toNat hPow) d.toNat hinvariant.p0
        hinvariant.p3 hinvariant.p4 hcongD hinvariant.p5 q hq).mp (by
          rw [← hgdSemantic]
          exact hqgd)).2
  have hfNextNonempty :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      this._p.toNat fNext hfNextNonzero
  have hfNotEmpty : fStar.isEmpty = false := by
    simp [Array.isEmpty, Nat.ne_of_gt hfNonempty]
  have hfNextNotEmpty : fNext.isEmpty = false := by
    simp [Array.isEmpty, Nat.ne_of_gt hfNextNonempty]
  have hgetF := strict_get_deg_toNatClampNeg this._p.toNat fStar
    hinvariant.fStar_canonical hfNonempty (lt_trans hfDegree (by norm_num))
  have hgetNext := strict_get_deg_toNatClampNeg this._p.toNat fNext
    hfNextCanonical hfNextNonempty (lt_trans hfNextDegree (by norm_num))
  have hmeasure : Generated.StrictDDF.ddfWellFoundedMeasure fNext (d + 1) <
      Generated.StrictDDF.ddfWellFoundedMeasure fStar d := by
    simp only [Generated.StrictDDF.ddfWellFoundedMeasure, hfNotEmpty,
      hfNextNotEmpty, Bool.false_eq_true, ↓reduceIte, Int64.toNat]
    rw [hgetF, hgetNext, hdIncrement]
    omega
  refine ⟨⟨hinvariant.prime_eq, hdNextBound, hfNextCanonical,
    hNextCanonical, hfNextTerms, hNextTerms, ?_, ?_, ?_, ?_, hprodNext,
    hcongNext, hfNextMonic, hfNextSquarefree, hp5Next, hp6Next⟩,
    hmeasure⟩
  · intro item hitem
    simp only [Array.toList_push, List.mem_append, List.mem_singleton] at hitem
    rcases hitem with hOld | rfl
    · exact hinvariant.result_canonical item hOld
    · exact hgdCanonical
  · intro item hitem
    simp only [Array.toList_push, List.mem_append, List.mem_singleton] at hitem
    rcases hitem with hOld | rfl
    · exact hinvariant.result_degree_positive item hOld
    · exact hgdPositive
  · intro item hitem
    simp only [Array.toList_push, List.mem_append, List.mem_singleton] at hitem
    rcases hitem with hOld | rfl
    · exact hinvariant.result_index_positive item hOld
    · exact hinvariant.p0
  · rw [hdIncrement]
    omega

private lemma modByMonic_idem {p : Nat} [Fact (Nat.Prime p)]
    (a m : Polynomial (ZMod p))
    (hm : m.Monic) : (a %ₘ m) %ₘ m = a %ₘ m :=
  (Polynomial.modByMonic_eq_self_iff hm).mpr
    (Polynomial.degree_modByMonic_lt a hm)

private lemma mul_modByMonic_congr {p : Nat} [Fact (Nat.Prime p)]
    {a a' b b' m : Polynomial (ZMod p)}
    (ha : a %ₘ m = a' %ₘ m) (hb : b %ₘ m = b' %ₘ m) :
    (a * b) %ₘ m = (a' * b') %ₘ m := by
  calc
    (a * b) %ₘ m = (a %ₘ m) * (b %ₘ m) %ₘ m :=
      Polynomial.mul_modByMonic _ _ _
    _ = (a' %ₘ m) * (b' %ₘ m) %ₘ m := by rw [ha, hb]
    _ = (a' * b') %ₘ m := (Polynomial.mul_modByMonic _ _ _).symm

private lemma pow_modByMonic_congr {p : Nat} [Fact (Nat.Prime p)]
    {a b m : Polynomial (ZMod p)} (h : a %ₘ m = b %ₘ m) :
    ∀ n : Nat, (a ^ n) %ₘ m = (b ^ n) %ₘ m := by
  intro n
  induction n with
  | zero => simp
  | succ n ih =>
      rw [pow_succ, pow_succ]
      exact mul_modByMonic_congr ih h

open Generated.StrictDDF (__upoly_mod_ir __upoly_powmod_ir _loop___upoly_powmod_0_ir)

private theorem mulMod_spec (p : UInt64) [Fact (Nat.Prime p.toNat)] (m a b : SparsePolyZp)
    (hm : SparsePolyZp.Canonical p.toNat m) (hs : 0 < m.size)
    (hmonic : (SparsePolyZp.toPoly p.toNat m).Monic)
    (ha : SparsePolyZp.Canonical p.toNat a) (hb : SparsePolyZp.Canonical p.toNat b) :
    SparsePolyZp.Canonical p.toNat (__upoly_mod_ir (a * b) m) ∧
      SparsePolyZp.toPoly p.toNat (__upoly_mod_ir (a * b) m) =
        (SparsePolyZp.toPoly p.toNat a * SparsePolyZp.toPoly p.toNat b) %ₘ
          SparsePolyZp.toPoly p.toNat m := by
  have hp := (Fact.out : Nat.Prime p.toNat).pos
  have hc := SparsePolyZp.Canonical.mul p.toNat hp a b ha hb
  refine ⟨Pass8SparseDivision.remainder_canonical p.toNat _ _ hc hm, ?_⟩
  have hrem := congrArg Prod.snd
    (Pass8SparseDivision.divmod_eq_div_modByMonic p (a * b) m hc hm hs hmonic)
  change SparsePolyZp.toPoly p.toNat (__upoly_mod_ir (a * b) m) =
    SparsePolyZp.toPoly p.toNat (a * b) %ₘ SparsePolyZp.toPoly p.toNat m at hrem
  rw [hrem, SparsePolyZp.toPoly_mul _ hp _ _ ha.1 hb.1]

private theorem pass8PowmodLoop_refines (p : UInt64) [Fact (Nat.Prime p.toNat)] (modulus : SparsePolyZp)
    (hm : SparsePolyZp.Canonical p.toNat modulus) (hs : 0 < modulus.size)
    (hmonic : (SparsePolyZp.toPoly p.toNat modulus).Monic)
    (e : Nat) (base result : SparsePolyZp)
    (hb : SparsePolyZp.Canonical p.toNat base) (hr : SparsePolyZp.Canonical p.toNat result)
    (hrReduced : SparsePolyZp.toPoly p.toNat result %ₘ SparsePolyZp.toPoly p.toNat modulus =
      SparsePolyZp.toPoly p.toNat result) :
    let output := (_loop___upoly_powmod_0_ir (e : Int) base result modulus).2
    SparsePolyZp.Canonical p.toNat output ∧
      SparsePolyZp.toPoly p.toNat output =
        (SparsePolyZp.toPoly p.toNat result * SparsePolyZp.toPoly p.toNat base ^ e) %ₘ
          SparsePolyZp.toPoly p.toNat modulus := by
  dsimp only
  by_cases he : 0 < e
  · let k := e / 2
    let r := e % 2
    let nextBase := if 0 < k then __upoly_mod_ir (base * base) modulus else base
    let nextResult := if r ≠ 0 then __upoly_mod_ir (result * base) modulus else result
    have hstep : (_loop___upoly_powmod_0_ir (e : Int) base result modulus).2 =
        (_loop___upoly_powmod_0_ir (k : Int) nextBase nextResult modulus).2 := by
      rw [_loop___upoly_powmod_0_ir]
      have hpos : (0 : Int) < (e : Int) := by exact_mod_cast he
      rw [dif_pos (show (0 : Int32).toInt < (e : Int) from hpos)]
      have hdiv : (e : Int) / (2 : Int32).toInt = (k : Int) := rfl
      have hmod : (e : Int) % (2 : Int32).toInt = (r : Int) := rfl
      simp only [hdiv, hmod, Int32.toInt_zero, nextBase, nextResult,
        Int.natCast_pos, bne_iff_ne, Int.natCast_ne_zero]
    have hbase : SparsePolyZp.Canonical p.toNat nextBase ∧
        (SparsePolyZp.toPoly p.toNat nextBase ^ k) %ₘ
            SparsePolyZp.toPoly p.toNat modulus =
          ((SparsePolyZp.toPoly p.toNat base ^ 2) ^ k) %ₘ
            SparsePolyZp.toPoly p.toNat modulus := by
      dsimp only [nextBase]
      split
      · obtain ⟨hc, hmul⟩ := mulMod_spec p modulus base base hm hs hmonic hb hb
        refine ⟨hc, pow_modByMonic_congr ?_ k⟩
        rw [hmul, modByMonic_idem _ _ hmonic, pow_two]
      · rename_i hn
        have hzero : k = 0 := Nat.eq_zero_of_not_pos hn
        simp [hzero, hb]
    have hresult : SparsePolyZp.Canonical p.toNat nextResult ∧
        SparsePolyZp.toPoly p.toNat nextResult %ₘ SparsePolyZp.toPoly p.toNat modulus =
          SparsePolyZp.toPoly p.toNat nextResult ∧
        SparsePolyZp.toPoly p.toNat nextResult %ₘ SparsePolyZp.toPoly p.toNat modulus =
          (SparsePolyZp.toPoly p.toNat result * SparsePolyZp.toPoly p.toNat base ^ r) %ₘ
            SparsePolyZp.toPoly p.toNat modulus := by
      dsimp only [nextResult]
      split
      · rename_i hn
        have hone : r = 1 := by dsimp [r] at hn ⊢; omega
        obtain ⟨hc, hmul⟩ := mulMod_spec p modulus result base hm hs hmonic hr hb
        refine ⟨hc, ?_, ?_⟩
        · rw [hmul, modByMonic_idem _ _ hmonic]
        · rw [hmul, modByMonic_idem _ _ hmonic, hone, pow_one]
      · rename_i hn
        have hzero : r = 0 := not_ne_iff.mp hn
        exact ⟨hr, hrReduced, by simp [hzero]⟩
    rw [hstep]
    obtain ⟨hc, hrec⟩ := pass8PowmodLoop_refines p modulus hm hs hmonic k nextBase nextResult
      hbase.1 hresult.1 hresult.2.1
    refine ⟨hc, hrec.trans ?_⟩
    calc
      _ = ((SparsePolyZp.toPoly p.toNat result * SparsePolyZp.toPoly p.toNat base ^ r) *
              (SparsePolyZp.toPoly p.toNat base ^ 2) ^ k) %ₘ
                SparsePolyZp.toPoly p.toNat modulus := mul_modByMonic_congr hresult.2.2 hbase.2
      _ = _ := by
        have heq : e = 2 * k + r := by dsimp [k, r]; omega
        rw [heq, pow_add, pow_mul]
        congr 1 <;> ring
  · have hz : e = 0 := Nat.eq_zero_of_not_pos he
    subst e
    rw [_loop___upoly_powmod_0_ir]
    simp [hr, hrReduced]
termination_by e
decreasing_by exact Nat.div_lt_self he (by decide)

private lemma singletonOne_refines (q : UInt64)
    [Fact (Nat.Prime q.toNat)] :
    SparsePolyZp.Canonical q.toNat
        (#[(UMonomial.mk 0,
          Generated.StrictDDF.__make_zp_ir 1 q)] : SparsePolyZp) ∧
      SparsePolyZp.toPoly q.toNat
        (#[(UMonomial.mk 0,
          Generated.StrictDDF.__make_zp_ir 1 q)] : SparsePolyZp) = 1 := by
  have hqgt : 1 < q.toNat := (Fact.out : Nat.Prime q.toNat).one_lt
  have hmod : (1 : Int) % (q.toNat : Int) = 1 := by
    apply Int.emod_eq_of_lt
    · norm_num
    · exact_mod_cast hqgt
  simp [SparsePolyZp.Canonical, SparsePolyZp.WellFormed_arr,
    SparsePolyZp.AllReduced, SparsePolyZp.toPoly, listSum,
    Generated.StrictDDF.__make_zp_ir, Zp.Reduced, Zp.ofInt, Zp.toZMod,
    hmod, hqgt]

private theorem pass8Powmod_refines
    (p : UInt64) [Fact (Nat.Prime p.toNat)] (base : SparsePolyZp) (e : Nat)
    (modulus : SparsePolyZp)
    (hbase : SparsePolyZp.Canonical p.toNat base)
    (hm : SparsePolyZp.Canonical p.toNat modulus)
    (hs : 0 < modulus.size) (hmonic : (SparsePolyZp.toPoly p.toNat modulus).Monic)
    (hdegree : 0 < (SparsePolyZp.toPoly p.toNat modulus).natDegree) :
    SparsePolyZp.Canonical p.toNat (__upoly_powmod_ir base (e : Int) modulus hs) ∧
      SparsePolyZp.toPoly p.toNat (__upoly_powmod_ir base (e : Int) modulus hs) =
        SparsePolyZp.toPoly p.toNat base ^ e %ₘ SparsePolyZp.toPoly p.toNat modulus := by
  have hprime : modulus[0].2.prime = p := by
    exact UInt64.toNat_inj.mp (hm.1 _ (Array.getElem_mem_toList hs)).1
  let one : SparsePolyZp := #[(UMonomial.mk 0, Generated.StrictDDF.__make_zp_ir 1 p)]
  have hone : SparsePolyZp.Canonical p.toNat one ∧ SparsePolyZp.toPoly p.toNat one = 1 :=
    singletonOne_refines p
  have honeReduced : SparsePolyZp.toPoly p.toNat one %ₘ SparsePolyZp.toPoly p.toNat modulus =
      SparsePolyZp.toPoly p.toNat one := by
    rw [hone.2]
    apply (Polynomial.modByMonic_eq_self_iff hmonic).mpr
    simp [Polynomial.degree_eq_natDegree hmonic.ne_zero, hdegree]
  let reduced := __upoly_mod_ir base modulus
  have hcanonical : SparsePolyZp.Canonical p.toNat reduced :=
    Pass8SparseDivision.remainder_canonical p.toNat base modulus hbase hm
  have hmod :
      SparsePolyZp.toPoly p.toNat reduced =
        SparsePolyZp.toPoly p.toNat base %ₘ SparsePolyZp.toPoly p.toNat modulus :=
    congrArg Prod.snd (Pass8SparseDivision.divmod_eq_div_modByMonic p base modulus
      hbase hm hs hmonic)
  obtain ⟨hc, hval⟩ :=
    pass8PowmodLoop_refines p modulus hm hs hmonic e reduced one hcanonical hone.1 honeReduced
  rw [__upoly_powmod_ir, hprime]
  refine ⟨hc, hval.trans ?_⟩
  rw [hone.2, one_mul]
  exact pow_modByMonic_congr (by rw [hmod, modByMonic_idem _ _ hmonic]) e

/-- End-to-end semantic refinement of the generated Pass 8 powmod call. -/
theorem strictPowmodIR_refines
    (p : UInt64) [Fact (Nat.Prime p.toNat)] (base : SparsePolyZp) (e : Nat)
    (modulus : SparsePolyZp)
    (hbase : SparsePolyZp.Canonical p.toNat base)
    (hm : SparsePolyZp.Canonical p.toNat modulus)
    (hs : 0 < modulus.size) (hmonic : (SparsePolyZp.toPoly p.toNat modulus).Monic)
    (hdegree : 0 < (SparsePolyZp.toPoly p.toNat modulus).natDegree) :
    ∃ output, strictPowmodIR base (e : Int) modulus = .ok output ∧
      SparsePolyZp.Canonical p.toNat output ∧
      SparsePolyZp.toPoly p.toNat output =
        SparsePolyZp.toPoly p.toNat base ^ e %ₘ SparsePolyZp.toPoly p.toNat modulus := by
  exact ⟨_, by simp only [strictPowmodIR, dif_pos hs],
    pass8Powmod_refines p base e modulus hbase hm hs hmonic hdegree⟩

/-- Execute and refine the common powmod/subtract-X/public-GCD prefix of one
active generated DDF iteration.  Every returned witness is identified by an
actual `.ok` execution equation. -/
theorem strictDDFRawPrefix
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat))
    (d : UInt64) (fStar h : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) (prime : UInt64)
    (hinvariant : DDFLoopInvariant this original d fStar h result prime)
    (hactive : ¬get_deg fStar < (2 * d).toInt64) :
    ∃ hPow gdRaw,
      strictPowmodIR h (prime.toNat : Int) fStar = .ok hPow ∧
      strictDDFGCDIR (Generated.StrictDDF.__upoly_subtract_x_ir hPow prime) fStar =
        .ok gdRaw ∧
      SparsePolyZp.Canonical this._p.toNat hPow ∧
      SparsePolyZp.toPoly this._p.toNat hPow =
        SparsePolyZp.toPoly this._p.toNat h ^ this._p.toNat %ₘ
          SparsePolyZp.toPoly this._p.toNat fStar ∧
      SparsePolyZp.Canonical this._p.toNat gdRaw ∧
      SparsePolyZp.toPoly this._p.toNat gdRaw = normalize
        (EuclideanDomain.gcd
          (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
          (SparsePolyZp.toPoly this._p.toNat fStar)) := by
  have hprime : prime = this._p := hinvariant.prime_eq
  subst prime
  have hfNonzero : SparsePolyZp.toPoly this._p.toNat fStar ≠ 0 :=
    hinvariant.p3.ne_zero
  have hfNonempty :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      this._p.toNat fStar hfNonzero
  have hfDegree : (SparsePolyZp.toPoly this._p.toNat fStar).natDegree <
      2 ^ 62 := canonical_natDegree_lt_of_terms_lt this._p.toNat fStar
        hinvariant.fStar_canonical hfNonzero (2 ^ 62)
        hinvariant.fStar_degree_bound
  have hactiveNat := strict_ddf_active_degree_ge this._p.toNat d fStar
    hinvariant.d_bound (lt_of_lt_of_le hinvariant.p0 (Nat.le_refl _))
    hinvariant.fStar_canonical hfNonempty (lt_trans hfDegree (by norm_num))
    hactive
  have hfPositive : 0 <
      (SparsePolyZp.toPoly this._p.toNat fStar).natDegree := by
    have := hinvariant.p0
    omega
  rcases strictPowmodIR_refines this._p h this._p.toNat fStar
      hinvariant.h_canonical
      hinvariant.fStar_canonical hfNonempty hinvariant.p3 hfPositive with
    ⟨hPow, hpowRun, hPowCanonical, hPowSemanticRaw⟩
  have hPowSemantic : SparsePolyZp.toPoly this._p.toNat hPow =
      SparsePolyZp.toPoly this._p.toNat h ^ this._p.toNat %ₘ
        SparsePolyZp.toPoly this._p.toNat fStar := by
    exact hPowSemanticRaw
  have hPowDegreeLe :
      (SparsePolyZp.toPoly this._p.toNat hPow).natDegree ≤
        (SparsePolyZp.toPoly this._p.toNat fStar).natDegree := by
    rw [hPowSemantic]
    exact Polynomial.natDegree_modByMonic_le _ hinvariant.p3
  have hPowDegree :
      (SparsePolyZp.toPoly this._p.toNat hPow).natDegree < 2 ^ 62 :=
    lt_of_le_of_lt hPowDegreeLe hfDegree
  have hPowTerms : ∀ term ∈ hPow.toList, term.1.deg < 2 ^ 63 := by
    intro term hterm
    exact lt_trans (lt_of_le_of_lt
      (canonical_term_degree_le_natDegree this._p.toNat hPow
        hPowCanonical term hterm) hPowDegree) (by norm_num)
  have hsubtractCanonical := __upoly_subtract_x_ir_canonical hPow this._p
    rfl hPowCanonical hPowTerms
  have hsubtractSemantic := strict_upoly_subtract_x_refines
    hPow this._p rfl ((canonicalRep_iff_canonical hPow).mpr
      hPowCanonical) hPowTerms
  rcases strictDDFGCDIR_refines this._p
      (Generated.StrictDDF.__upoly_subtract_x_ir hPow this._p) fStar
      hsubtractCanonical hinvariant.fStar_canonical with
    ⟨gdRaw, hgcdRun, hgdCanonical, hgdSemanticRaw⟩
  refine ⟨hPow, gdRaw, hpowRun, hgcdRun, hPowCanonical,
    hPowSemantic, hgdCanonical, ?_⟩
  rw [hgdSemanticRaw]
  simpa using congrArg (fun poly => normalize
    (EuclideanDomain.gcd poly
      (SparsePolyZp.toPoly this._p.toNat fStar))) hsubtractSemantic

/-- Execute the concrete suffix of a split DDF iteration.  In particular the
factor is not supplied by a specification: `makeMonic` takes its proved
early-return branch, and quotient/remainder witnesses come from Pass 8 division. -/
theorem strictDDFRawSplitSuffix
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat))
    (d : UInt64) (fStar h : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) (prime : UInt64)
    (hPow gdRaw : SparsePolyZp)
    (hinvariant : DDFLoopInvariant this original d fStar h result prime)
    (hactive : ¬get_deg fStar < (2 * d).toInt64)
    (hPowCanonical : SparsePolyZp.Canonical this._p.toNat hPow)
    (hPowSemantic : SparsePolyZp.toPoly this._p.toNat hPow =
      SparsePolyZp.toPoly this._p.toNat h ^ this._p.toNat %ₘ
        SparsePolyZp.toPoly this._p.toNat fStar)
    (hgdCanonical : SparsePolyZp.Canonical this._p.toNat gdRaw)
    (hgdSemantic : SparsePolyZp.toPoly this._p.toNat gdRaw = normalize
      (EuclideanDomain.gcd
        (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
        (SparsePolyZp.toPoly this._p.toNat fStar)))
    (hsplit : (!gdRaw.isEmpty && get_deg gdRaw > 0) = true) :
    ∃ quotient hNext,
      strictMakeMonicIR gdRaw = .ok gdRaw ∧
      strictExactDivIR fStar gdRaw = .ok quotient ∧
      SparsePolyZp.normalization quotient = quotient ∧
      strictModIR hPow (SparsePolyZp.normalization quotient) = .ok hNext ∧
      SparsePolyZp.Canonical this._p.toNat quotient ∧
      SparsePolyZp.toPoly this._p.toNat quotient =
        SparsePolyZp.toPoly this._p.toNat fStar /ₘ
          SparsePolyZp.toPoly this._p.toNat gdRaw ∧
      SparsePolyZp.Canonical this._p.toNat hNext ∧
      SparsePolyZp.toPoly this._p.toNat hNext =
        SparsePolyZp.toPoly this._p.toNat hPow %ₘ
          SparsePolyZp.toPoly this._p.toNat quotient ∧
      DDFLoopInvariant this original (d + 1) quotient hNext
        (result.push (gdRaw, d)) prime ∧
      Generated.StrictDDF.ddfWellFoundedMeasure quotient (d + 1) <
        Generated.StrictDDF.ddfWellFoundedMeasure fStar d := by
  have hfNonzero : SparsePolyZp.toPoly this._p.toNat fStar ≠ 0 :=
    hinvariant.p3.ne_zero
  have hfDegree : (SparsePolyZp.toPoly this._p.toNat fStar).natDegree <
      2 ^ 62 := canonical_natDegree_lt_of_terms_lt this._p.toNat fStar
        hinvariant.fStar_canonical hfNonzero (2 ^ 62)
        hinvariant.fStar_degree_bound
  have hgcdRawNonzero : EuclideanDomain.gcd
      (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
      (SparsePolyZp.toPoly this._p.toNat fStar) ≠ 0 := by
    intro hzero
    have hright := EuclideanDomain.gcd_dvd_right
      (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
      (SparsePolyZp.toPoly this._p.toNat fStar)
    rw [hzero] at hright
    exact hfNonzero (zero_dvd_iff.mp hright)
  have hgdNonzero : SparsePolyZp.toPoly this._p.toNat gdRaw ≠ 0 := by
    rw [hgdSemantic]
    exact mt normalize_eq_zero.mp hgcdRawNonzero
  have hgdMonic : (SparsePolyZp.toPoly this._p.toNat gdRaw).Monic := by
    rw [hgdSemantic]
    exact Polynomial.monic_normalize hgcdRawNonzero
  have hgdDvd : SparsePolyZp.toPoly this._p.toNat gdRaw ∣
      SparsePolyZp.toPoly this._p.toNat fStar := by
    rw [hgdSemantic]
    exact normalize_dvd_iff.mpr (EuclideanDomain.gcd_dvd_right _ _)
  have hgdDegreeLe :
      (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree ≤
        (SparsePolyZp.toPoly this._p.toNat fStar).natDegree :=
    Polynomial.natDegree_le_of_dvd hgdDvd hfNonzero
  have hgdDegree :
      (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree < 2 ^ 63 :=
    lt_of_le_of_lt hgdDegreeLe (lt_trans hfDegree (by norm_num))
  have hsplitParts : gdRaw.isEmpty = false ∧ get_deg gdRaw > 0 := by
    simpa using hsplit
  have hgdPositive :
      0 < (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree :=
    (strict_get_deg_pos_iff_natDegree_pos this._p.toNat gdRaw
      hgdCanonical hgdDegree).mp hsplitParts.2
  have hgdNonempty :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      this._p.toNat gdRaw hgdNonzero
  have hmonicRun := strictMakeMonicIR_eq_of_monic this gdRaw
    hgdCanonical hgdNonempty hgdMonic
  rcases strictExactDivIR_refines this._p fStar gdRaw
      hinvariant.fStar_canonical hgdCanonical hgdNonempty hgdMonic with
    ⟨quotient, hdivRun, hquotientCanonical, hquotientSemantic⟩
  have hnormalization : SparsePolyZp.normalization quotient = quotient :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_normalization_eq_of_canonical
      this._p.toNat quotient hquotientCanonical
  have hfNextMonic :
      (SparsePolyZp.toPoly this._p.toNat quotient).Monic := by
    rw [hquotientSemantic]
    exact Refinement.StrictSquarefreeZp.divByMonic_monic_of_monic_of_dvd
      (SparsePolyZp.toPoly this._p.toNat fStar)
      (SparsePolyZp.toPoly this._p.toNat gdRaw) hinvariant.p3
      hgdMonic hgdDvd
  have hfNextNonempty :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      this._p.toNat quotient hfNextMonic.ne_zero
  rcases strictModIR_refines_modByMonic this._p hPow quotient
      hPowCanonical
      hquotientCanonical hfNextNonempty hfNextMonic with
    ⟨hNext, hmodRun, hNextCanonical, hNextSemantic⟩
  have hmodGenerated : strictModIR hPow (SparsePolyZp.normalization quotient) =
        .ok hNext := by
    rw [hnormalization]
    exact hmodRun
  have hstep := DDFLoopInvariant.split this original d fStar h result prime
    hPow gdRaw quotient hNext hinvariant hactive hPowCanonical hPowSemantic
    hgdCanonical hgdSemantic hgdPositive hquotientCanonical
    hquotientSemantic hNextCanonical hNextSemantic
  exact ⟨quotient, hNext, hmonicRun, hdivRun, hnormalization,
    hmodGenerated, hquotientCanonical, hquotientSemantic, hNextCanonical,
    hNextSemantic, hstep.1, hstep.2⟩

/-- The generated boolean no-split test is the L2 zero-degree branch for the
concrete normalized GCD result. -/
theorem strictDDFRawNoSplit_degree_zero
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat))
    (d : UInt64) (fStar h : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) (prime : UInt64)
    (hPow gdRaw : SparsePolyZp)
    (hinvariant : DDFLoopInvariant this original d fStar h result prime)
    (hgdCanonical : SparsePolyZp.Canonical this._p.toNat gdRaw)
    (hgdSemantic : SparsePolyZp.toPoly this._p.toNat gdRaw = normalize
      (EuclideanDomain.gcd
        (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
        (SparsePolyZp.toPoly this._p.toNat fStar)))
    (hnoSplit : (!gdRaw.isEmpty && get_deg gdRaw > 0) = false) :
    (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree = 0 := by
  have hfNonzero : SparsePolyZp.toPoly this._p.toNat fStar ≠ 0 :=
    hinvariant.p3.ne_zero
  have hfDegree : (SparsePolyZp.toPoly this._p.toNat fStar).natDegree <
      2 ^ 62 := canonical_natDegree_lt_of_terms_lt this._p.toNat fStar
        hinvariant.fStar_canonical hfNonzero (2 ^ 62)
        hinvariant.fStar_degree_bound
  have hgcdRawNonzero : EuclideanDomain.gcd
      (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
      (SparsePolyZp.toPoly this._p.toNat fStar) ≠ 0 := by
    intro hzero
    have hright := EuclideanDomain.gcd_dvd_right
      (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
      (SparsePolyZp.toPoly this._p.toNat fStar)
    rw [hzero] at hright
    exact hfNonzero (zero_dvd_iff.mp hright)
  have hgdNonzero : SparsePolyZp.toPoly this._p.toNat gdRaw ≠ 0 := by
    rw [hgdSemantic]
    exact mt normalize_eq_zero.mp hgcdRawNonzero
  have hgdDvd : SparsePolyZp.toPoly this._p.toNat gdRaw ∣
      SparsePolyZp.toPoly this._p.toNat fStar := by
    rw [hgdSemantic]
    exact normalize_dvd_iff.mpr (EuclideanDomain.gcd_dvd_right _ _)
  have hgdDegreeLe :
      (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree ≤
        (SparsePolyZp.toPoly this._p.toNat fStar).natDegree :=
    Polynomial.natDegree_le_of_dvd hgdDvd hfNonzero
  have hgdDegree :
      (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree < 2 ^ 63 :=
    lt_of_le_of_lt hgdDegreeLe (lt_trans hfDegree (by norm_num))
  apply Nat.eq_zero_of_not_pos
  intro hpositive
  have hgetPositive :=
    (strict_get_deg_pos_iff_natDegree_pos this._p.toNat gdRaw
      hgdCanonical hgdDegree).mpr hpositive
  have hgdNonempty :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      this._p.toNat gdRaw hgdNonzero
  have hnotEmpty : gdRaw.isEmpty = false := by
    simp [Array.isEmpty, Nat.ne_of_gt hgdNonempty]
  simp [hnotEmpty, hgetPositive] at hnoSplit

/-- L2 decoding of the generated DDF loop's epilogue.  The raw loop returns
the residual polynomial separately; the public C++ entry appends it exactly
when it has positive degree. -/
noncomputable def ddfRawFinishToL2 (p : Nat) (fStar : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64)) :
    List (Polynomial (ZMod p) × Nat) :=
  if 0 < (SparsePolyZp.toPoly p fStar).natDegree then
    ddfResultToL2 p result ++
      [(SparsePolyZp.toPoly p fStar,
        (SparsePolyZp.toPoly p fStar).natDegree)]
  else
    ddfResultToL2 p result

@[simp] theorem ddfResultToL2_push (p : Nat)
    (result : Array (SparsePolyZp × UInt64))
    (factor : SparsePolyZp) (d : UInt64) :
    ddfResultToL2 p (result.push (factor, d)) =
      ddfResultToL2 p result ++
        [(SparsePolyZp.toPoly p factor, d.toNat)] := by
  simp [ddfResultToL2, Array.toList_push]

open Generated.StrictDDF (ddfWellFoundedMeasure _loop___ddf_Zp_0_ir __ddf_Zp_ir)

private structure DDFProofState (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat)) where
  d : UInt64
  fStar : SparsePolyZp
  h : SparsePolyZp
  result : Array (SparsePolyZp × UInt64)
  valid : DDFLoopInvariant this original d fStar h result this._p

private def ddfProofStateMeasure {this : DenseUPolyZp} [Fact (Nat.Prime this._p.toNat)]
    {original : Polynomial (ZMod this._p.toNat)} (state : DDFProofState this original) : Nat :=
  ddfWellFoundedMeasure state.fStar state.d

/-- Follow the emitted Pass 8 loop, proving its recursive guard on every
reachable state so the fallback cannot contribute an output. -/
private theorem pass8Loop_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat)) :
    ∀ state : DDFProofState this original,
      ∃ finalState : DDFProofState this original,
        _loop___ddf_Zp_0_ir state.d state.fStar state.h state.result this._p =
          .ok (0, finalState.fStar, finalState.result) ∧
        get_deg finalState.fStar < (2 * finalState.d).toInt64 ∧
        ddfLoop (SparsePolyZp.toPoly this._p.toNat state.h)
            (SparsePolyZp.toPoly this._p.toNat state.fStar) state.d.toNat
            (ddfResultToL2 this._p.toNat state.result) =
          ddfRawFinishToL2 this._p.toNat finalState.fStar finalState.result := by
  suffices hstrong : ∀ n state,
      ddfProofStateMeasure state = n →
      ∃ finalState : DDFProofState this original,
        _loop___ddf_Zp_0_ir state.d state.fStar state.h state.result this._p =
          .ok (0, finalState.fStar, finalState.result) ∧
        get_deg finalState.fStar < (2 * finalState.d).toInt64 ∧
        ddfLoop (SparsePolyZp.toPoly this._p.toNat state.h)
            (SparsePolyZp.toPoly this._p.toNat state.fStar) state.d.toNat
            (ddfResultToL2 this._p.toNat state.result) =
          ddfRawFinishToL2 this._p.toNat finalState.fStar finalState.result by
    intro state
    exact hstrong (ddfProofStateMeasure state) state rfl
  intro n
  induction n using Nat.strongRecOn with
  | ind n ih =>
      intro state hmeasureEq
      rcases state with ⟨d, fStar, h, result, hinvariant⟩
      have hfNonzero : SparsePolyZp.toPoly this._p.toNat fStar ≠ 0 :=
        hinvariant.p3.ne_zero
      have hfNonempty :=
        Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
          this._p.toNat fStar hfNonzero
      have hfDegree : (SparsePolyZp.toPoly this._p.toNat fStar).natDegree <
          2 ^ 62 := canonical_natDegree_lt_of_terms_lt this._p.toNat fStar
            hinvariant.fStar_canonical hfNonzero (2 ^ 62)
            hinvariant.fStar_degree_bound
      have hfit : (2 : UInt64) * d ≤ 9223372036854775807 := by
        rw [UInt64.le_iff_toNat_le, UInt64.toNat_mul]
        apply Nat.le_trans (Nat.mod_le _ _)
        have bound := hinvariant.d_bound
        change 2 * d.toNat ≤ 9223372036854775807
        omega
      by_cases hterm : get_deg fStar < (2 * d).toInt64
      · have htermNat := strict_ddf_term_degree_lt this._p.toNat d fStar
          hinvariant.d_bound (lt_of_lt_of_le hinvariant.p0 (Nat.le_refl _))
          hinvariant.fStar_canonical hfNonempty
          (lt_trans hfDegree (by norm_num)) hterm
        refine ⟨⟨d, fStar, h, result, hinvariant⟩, ?_, hterm, ?_⟩
        · rw [_loop___ddf_Zp_0_ir]
          simp only [if_pos hfit, if_pos hterm]
        · rw [ddfLoop]
          simp only [dif_pos htermNat]
          by_cases hpositive :
              0 < (SparsePolyZp.toPoly this._p.toNat fStar).natDegree
          · simp [ddfRawFinishToL2, hpositive]
          · simp [ddfRawFinishToL2, hpositive]
      · have hactiveNat := strict_ddf_active_degree_ge this._p.toNat d
          fStar hinvariant.d_bound
          (lt_of_lt_of_le hinvariant.p0 (Nat.le_refl _))
          hinvariant.fStar_canonical hfNonempty
          (lt_trans hfDegree (by norm_num)) hterm
        rcases strictDDFRawPrefix this original d fStar h result
            this._p hinvariant hterm with
          ⟨hPow, gdRaw, hpowRun, hgcdRun, hPowCanonical, hPowSemantic,
            hgdCanonical, hgdSemantic⟩
        have hPowPass8 : Generated.StrictDDF.__upoly_powmod_ir h (this._p.toNat : Int) fStar hfNonempty = hPow := by
          simpa only [strictPowmodIR, dif_pos hfNonempty, Except.ok.injEq] using hpowRun
        have hGCDPass8 : polynomial_GCD
            (Generated.StrictDDF.__upoly_subtract_x_ir hPow this._p) fStar = gdRaw := by
          simpa only [strictDDFGCDIR, Except.ok.injEq] using hgcdRun
        by_cases hsplit : (!gdRaw.isEmpty && get_deg gdRaw > 0) = true
        · rcases strictDDFRawSplitSuffix this original d fStar h
              result this._p hPow gdRaw hinvariant hterm hPowCanonical
              hPowSemantic hgdCanonical hgdSemantic hsplit with
            ⟨quotient, hNext, hmonicRun, hdivRun, hnormalization,
              hmodRun, hquotientCanonical, hquotientSemantic,
              hNextCanonical, hNextSemantic, hnextInvariant, hdecrease⟩
          have hgdPositive :
              0 < (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree := by
            have hparts : gdRaw.isEmpty = false ∧ get_deg gdRaw > 0 := by
              simpa using hsplit
            have hgdDegreeLe :
                (SparsePolyZp.toPoly this._p.toNat gdRaw).natDegree ≤
                  (SparsePolyZp.toPoly this._p.toNat fStar).natDegree := by
              rw [hgdSemantic]
              exact Polynomial.natDegree_le_of_dvd
                (normalize_dvd_iff.mpr (EuclideanDomain.gcd_dvd_right _ _))
                hfNonzero
            exact (strict_get_deg_pos_iff_natDegree_pos this._p.toNat gdRaw
              hgdCanonical (lt_of_le_of_lt hgdDegreeLe
                (lt_trans hfDegree (by norm_num)))).mp hparts.2
          have hdIncrement : (d + 1).toNat = d.toNat + 1 :=
            Refinement.StrictSquarefreeZp.UInt64_toNat_add_one_of_lt d (by
              simpa [UInt64.size] using
                (show d.toNat + 1 < 2 ^ 64 by omega))
          let nextState : DDFProofState this original :=
            ⟨d + 1, quotient, hNext, result.push (gdRaw, d), hnextInvariant⟩
          rcases ih (ddfProofStateMeasure nextState)
              (by simpa [nextState, ddfProofStateMeasure]
                using hdecrease.trans_le (Nat.le_of_eq hmeasureEq))
              nextState rfl with
            ⟨finalState, hrecursiveRun, hfinalTerm, hrecursiveSemantic⟩
          refine ⟨finalState, ?_, hfinalTerm, ?_⟩
          · have hGdNotEmpty : 0 < gdRaw.size := by
              have hparts : gdRaw.isEmpty = false ∧ get_deg gdRaw > 0 := by simpa using hsplit
              by_contra hn
              simpa [Array.isEmpty_iff_size_eq_zero.mpr (Nat.eq_zero_of_not_pos hn)] using hparts.1
            have hMonicPass8 : (Generated.StrictDDF.__upoly_make_monic_ir gdRaw hGdNotEmpty).2 = gdRaw := by
              simpa only [strictMakeMonicIR, dif_pos hGdNotEmpty, Except.ok.injEq] using hmonicRun
            have hQuotPass8 : pair_vec_div SparsePolyZp.empty fStar gdRaw
                (SparsePolyZp.comp fStar) = quotient := by
              simpa only [strictExactDivIR, Except.ok.injEq] using hdivRun
            have hModPass8 : Generated.StrictDDF.__upoly_mod_ir hPow quotient = hNext := by
              simpa only [strictModIR, Except.ok.injEq, hnormalization] using hmodRun
            have hDecPass8 : ddfWellFoundedMeasure quotient (d+1) <
                ddfWellFoundedMeasure fStar d := hdecrease
            rw [_loop___ddf_Zp_0_ir]
            simp only [if_pos hfit, if_neg hterm, dif_pos hfNonempty, hPowPass8, hGCDPass8, dif_pos hsplit,
              hMonicPass8, hQuotPass8, hnormalization, hModPass8, id_eq, dif_pos hDecPass8]
            exact hrecursiveRun
          · rw [ddfLoop]
            simp only [dif_neg (not_lt_of_ge hactiveNat)]
            rw [show (SparsePolyZp.toPoly this._p.toNat h ^
                  this._p.toNat %ₘ SparsePolyZp.toPoly this._p.toNat fStar) =
                SparsePolyZp.toPoly this._p.toNat hPow from hPowSemantic.symm]
            rw [show normalize (EuclideanDomain.gcd
                  (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
                  (SparsePolyZp.toPoly this._p.toNat fStar)) =
                SparsePolyZp.toPoly this._p.toNat gdRaw from hgdSemantic.symm]
            simp only [dif_pos hgdPositive]
            simpa [nextState, hquotientSemantic, hNextSemantic, hdIncrement]
              using hrecursiveSemantic
        · have hnoSplit :
              (!gdRaw.isEmpty && get_deg gdRaw > 0) = false := by
            cases hb : (!gdRaw.isEmpty && get_deg gdRaw > 0) <;> simp_all
          have hstep := DDFLoopInvariant.noSplit this original d fStar h
            result this._p hPow gdRaw hinvariant hterm hPowCanonical
            hPowSemantic hgdCanonical hgdSemantic hnoSplit
          have hgdDegreeZero := strictDDFRawNoSplit_degree_zero this original
            d fStar h result this._p hPow gdRaw hinvariant hgdCanonical
            hgdSemantic hnoSplit
          have hdIncrement : (d + 1).toNat = d.toNat + 1 :=
            Refinement.StrictSquarefreeZp.UInt64_toNat_add_one_of_lt d (by
              simpa [UInt64.size] using
                (show d.toNat + 1 < 2 ^ 64 by omega))
          let nextState : DDFProofState this original :=
            ⟨d + 1, fStar, hPow, result, hstep.1⟩
          rcases ih (ddfProofStateMeasure nextState)
              (by simpa [nextState, ddfProofStateMeasure]
                using hstep.2.trans_le (Nat.le_of_eq hmeasureEq))
              nextState rfl with
            ⟨finalState, hrecursiveRun, hfinalTerm, hrecursiveSemantic⟩
          refine ⟨finalState, ?_, hfinalTerm, ?_⟩
          · have hDecPass8 : ddfWellFoundedMeasure fStar (d+1) <
                ddfWellFoundedMeasure fStar d := hstep.2
            rw [_loop___ddf_Zp_0_ir]
            simp only [if_pos hfit, if_neg hterm, dif_pos hfNonempty, hPowPass8, hGCDPass8, hnoSplit, Bool.false_eq_true,
              ↓reduceDIte, dif_pos hDecPass8]
            exact hrecursiveRun
          · rw [ddfLoop]
            simp only [dif_neg (not_lt_of_ge hactiveNat)]
            rw [show (SparsePolyZp.toPoly this._p.toNat h ^
                  this._p.toNat %ₘ SparsePolyZp.toPoly this._p.toNat fStar) =
                SparsePolyZp.toPoly this._p.toNat hPow from hPowSemantic.symm]
            rw [show normalize (EuclideanDomain.gcd
                  (SparsePolyZp.toPoly this._p.toNat hPow - Polynomial.X)
                  (SparsePolyZp.toPoly this._p.toNat fStar)) =
                SparsePolyZp.toPoly this._p.toNat gdRaw from hgdSemantic.symm]
            rw [hgdDegreeZero]
            simp only [dif_neg (Nat.not_lt.mpr (Nat.zero_le _))]
            simpa [nextState, hdIncrement] using hrecursiveSemantic


theorem strictDDFEntryIR_refines_ddf
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp)
    (hfPrime : f[0]!.2.prime = this._p)
    (hfCanonical : SparsePolyZp.Canonical this._p.toNat f)
    (hfDegree : ∀ term ∈ f.toList, term.1.deg < 2 ^ 62)
    (hfMonic : (SparsePolyZp.toPoly this._p.toNat f).Monic)
    (hfSquarefree : Squarefree (SparsePolyZp.toPoly this._p.toNat f)) :
    ∃ output,
      Generated.StrictDDF.__ddf_Zp_raw_ir f = .ok output ∧
      ddfResultToL2 this._p.toNat output =
        ddf (SparsePolyZp.toPoly this._p.toNat f) ∧
      (∀ item ∈ output.toList,
        SparsePolyZp.Canonical this._p.toNat item.1) ∧
      (∀ item ∈ output.toList,
        0 < (SparsePolyZp.toPoly this._p.toNat item.1).natDegree) ∧
      ∀ item ∈ output.toList, 0 < item.2.toNat := by
  have hfNonzero : SparsePolyZp.toPoly this._p.toNat f ≠ 0 :=
    hfMonic.ne_zero
  have hfNonempty : 0 < f.size :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      this._p.toNat f hfNonzero
  have hfNotEmpty : f.isEmpty = false := by
    simp [Array.isEmpty, Nat.ne_of_gt hfNonempty]
  let initialH : SparsePolyZp :=
    #[(UMonomial.mk (1 : Int64),
      Generated.StrictDDF.__make_zp_ir (1 : Int64) this._p)]
  have hinitial : DDFLoopInvariant this
      (SparsePolyZp.toPoly this._p.toNat f) 1 f initialH #[] this._p := by
    simpa [initialH] using DDFLoopInvariant.initial this f this._p rfl
      hfCanonical hfDegree hfMonic hfSquarefree
  rcases pass8Loop_refines this
      (SparsePolyZp.toPoly this._p.toNat f) ⟨1, f, initialH, #[], hinitial⟩ with
    ⟨finalState, hloopRun, hfinalTerm, hloopSemantic⟩
  have hfinalNonzero :
      SparsePolyZp.toPoly this._p.toNat finalState.fStar ≠ 0 :=
    finalState.valid.p3.ne_zero
  have hfinalNonempty : 0 < finalState.fStar.size :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
      this._p.toNat finalState.fStar hfinalNonzero
  have hfinalDegree :
      (SparsePolyZp.toPoly this._p.toNat finalState.fStar).natDegree <
        2 ^ 62 :=
    canonical_natDegree_lt_of_terms_lt this._p.toNat finalState.fStar
      finalState.valid.fStar_canonical hfinalNonzero (2 ^ 62)
      finalState.valid.fStar_degree_bound
  have hdegreeWord := strict_get_deg_toUInt64_toNat this._p.toNat
    finalState.fStar finalState.valid.fStar_canonical hfinalNonempty
    (lt_trans hfinalDegree (by norm_num))
  have hpositiveIff := strict_get_deg_pos_iff_natDegree_pos this._p.toNat
    finalState.fStar finalState.valid.fStar_canonical
    (lt_trans hfinalDegree (by norm_num))
  have hfinalNotEmpty : finalState.fStar.isEmpty = false := by
    simp [Array.isEmpty, Nat.ne_of_gt hfinalNonempty]
  have hmonicRun := strictMakeMonicIR_eq_of_monic this finalState.fStar
    finalState.valid.fStar_canonical hfinalNonempty finalState.valid.p3
  have hx := Refinement.strict_singleton_x_data
    (p := this._p.toNat) this._p rfl
  have hinitialSemantic : SparsePolyZp.toPoly this._p.toNat initialH =
      Polynomial.X := by
    simpa [initialH, Generated.StrictDDF.__make_zp_ir] using hx.2
  have hddfSemantic :
      ddf (SparsePolyZp.toPoly this._p.toNat f) =
        ddfRawFinishToL2 this._p.toNat finalState.fStar
          finalState.result := by
    simpa [ddf, hinitialSemantic, ddfResultToL2] using hloopSemantic
  by_cases hpositive :
      0 < (SparsePolyZp.toPoly this._p.toNat finalState.fStar).natDegree
  · have hguard :
        (!finalState.fStar.isEmpty && get_deg finalState.fStar > 0) = true := by
      simp [hfinalNotEmpty, hpositiveIff.mpr hpositive]
    refine ⟨finalState.result.push
        (finalState.fStar, (get_deg finalState.fStar).toUInt64), ?_, ?_,
          ?_, ?_, ?_⟩
    · have hmonicPass8 : (Generated.StrictDDF.__upoly_make_monic_ir finalState.fStar hfinalNonempty).2 =
            finalState.fStar := by
        simpa only [strictMakeMonicIR, dif_pos hfinalNonempty, Except.ok.injEq] using hmonicRun
      rw [Generated.StrictDDF.__ddf_Zp_raw_ir, dif_pos hfNonempty, __ddf_Zp_ir]
      rw [getElem!_pos f 0 hfNonempty] at hfPrime
      simp only [hfPrime]
      have hloop : _loop___ddf_Zp_0_ir 1 f initialH #[] this._p =
          .ok (0, finalState.fStar, finalState.result) := hloopRun
      dsimp only [initialH] at hloop
      rw [hloop]
      simp [hguard, hmonicPass8]
      exact Int64.le_iff_toInt_le.mpr
        (Int.le_of_lt (Int64.lt_iff_toInt_lt.mp (hpositiveIff.mpr hpositive)))
    · rw [ddfResultToL2_push, hdegreeWord, hddfSemantic]
      simp [ddfRawFinishToL2, hpositive]
    · intro item hitem
      rw [Array.toList_push, List.mem_append] at hitem
      rcases hitem with hprevious | hlast
      · exact finalState.valid.result_canonical item hprevious
      · simp only [List.mem_singleton] at hlast
        rw [hlast]
        exact finalState.valid.fStar_canonical
    · intro item hitem
      rw [Array.toList_push, List.mem_append] at hitem
      rcases hitem with hprevious | hlast
      · exact finalState.valid.result_degree_positive item hprevious
      · simp only [List.mem_singleton] at hlast
        rw [hlast]
        exact hpositive
    · intro item hitem
      rw [Array.toList_push, List.mem_append] at hitem
      rcases hitem with hprevious | hlast
      · exact finalState.valid.result_index_positive item hprevious
      · simp only [List.mem_singleton] at hlast
        rw [hlast, hdegreeWord]
        exact hpositive
  · have hguard :
        (!finalState.fStar.isEmpty && get_deg finalState.fStar > 0) = false := by
      simp [hfinalNotEmpty, (not_congr hpositiveIff).mpr hpositive]
    refine ⟨finalState.result, ?_, ?_, finalState.valid.result_canonical,
      finalState.valid.result_degree_positive,
      finalState.valid.result_index_positive⟩
    · rw [Generated.StrictDDF.__ddf_Zp_raw_ir, dif_pos hfNonempty, __ddf_Zp_ir]
      rw [getElem!_pos f 0 hfNonempty] at hfPrime
      simp only [hfPrime]
      have hloop : _loop___ddf_Zp_0_ir 1 f initialH #[] this._p =
          .ok (0, finalState.fStar, finalState.result) := hloopRun
      dsimp only [initialH] at hloop
      rw [hloop]
      simp [hguard]
    · rw [hddfSemantic]
      simp [ddfRawFinishToL2, hpositive]


/-- Public refinement contract named after the exact cpp2lean-generated C++
entry point.  It proves both representation safety and L2 polynomial
semantics for the generated implementation. -/
theorem __upoly_subtract_x_ir_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (h : SparsePolyZp)
    (hcanonical : SparsePolyZp.Canonical this._p.toNat h)
    (hdegree : ∀ x ∈ h.toList, x.1.deg < 2 ^ 63) :
    SparsePolyZp.Canonical this._p.toNat
        (Generated.StrictDDF.__upoly_subtract_x_ir h this._p) ∧
      SparsePolyZp.toPoly this._p.toNat
          (Generated.StrictDDF.__upoly_subtract_x_ir h this._p) =
        SparsePolyZp.toPoly this._p.toNat h - Polynomial.X := by
  refine ⟨__upoly_subtract_x_ir_canonical h this._p rfl hcanonical hdegree,
    ?_⟩
  exact strict_upoly_subtract_x_refines h this._p rfl
    ((canonicalRep_iff_canonical h).mpr hcanonical) hdegree

/-- Compatibility projection of `__upoly_subtract_x_ir_refines`. -/
theorem strictSubtractXIR_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (h : SparsePolyZp)
    (hcanonical : SparsePolyZp.Canonical this._p.toNat h)
    (hdegree : ∀ x ∈ h.toList, x.1.deg < 2 ^ 63) :
    SparsePolyZp.toPoly this._p.toNat
        (Generated.StrictDDF.__upoly_subtract_x_ir h this._p) =
      SparsePolyZp.toPoly this._p.toNat h - Polynomial.X := by
  exact (__upoly_subtract_x_ir_refines this h hcanonical hdegree).2

/-- Representation half of the generated subtract-X refinement.  This is the
coefficient invariant consumed by the raw sparse-to-dense GCD constructor. -/
theorem strictSubtractXIR_allReduced
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (h : SparsePolyZp)
    (hcanonical : SparsePolyZp.Canonical this._p.toNat h)
    (hdegree : ∀ x ∈ h.toList, x.1.deg < 2 ^ 31) :
    SparsePolyZp.AllReduced this._p.toNat
      (Generated.StrictDDF.__upoly_subtract_x_ir h this._p).toList := by
  have hdegree64 : ∀ x ∈ h.toList, x.1.deg < 2 ^ 63 := by
    intro x hx
    exact lt_trans (hdegree x hx) (by norm_num)
  exact (__upoly_subtract_x_ir_canonical h this._p rfl hcanonical hdegree64).1

end StrictDDF

end Refinement
