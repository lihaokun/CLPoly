import CLPoly.Refinement.Pass8Requirements

/-! Follow both root calls in the generated squarefree recursion, including
the Yun remainder and the guarded factor normalization inside Yun. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements

open CLPoly.Math
open Generated.StrictSquarefreeZp
open Refinement.StrictSquarefreeEntry
open CLPoly.Impl.StrictPolynomialGCDRefinement
open CLPoly.Impl.StrictWordArithmetic

def RootPath (f : SparsePolyZp) : Prop :=
  Requirements.rootHead f ∧
  Requirements.rootPrime (SparsePolyZp.front! f).2.prime ∧
  (∀ i : Nat, i < f.size →
    Requirements.rootDegree f[i]! ∧
    Requirements.rootQuotient f[i]! (SparsePolyZp.front! f).2.prime) ∧
  ∃ root, __extract_pth_root_ir f = .ok root ∧
    Generated.StrictDDF.Requirements.makeMonicHead root

theorem rootPath (p : Nat) [Fact (Nat.Prime p)] (f : SparsePolyZp)
    (nonempty : 0 < f.size) (canonical : SparsePolyZp.Canonical p f)
    (bound : sparseDenseLength f < 2 ^ 63)
    (ok : (pass8RootRun f).isOk = true) : RootPath f := by
  have degrees : ∀ term ∈ f.toList, term.1.deg < 2 ^ 63 := by
    intro term mem
    obtain ⟨i, hi, eq⟩ := List.mem_iff_getElem.mp mem
    have idx : i < f.size := by simpa using hi
    rw [← eq, Array.getElem_toList idx]
    exact Nat.lt_trans (sparse_degree_lt_denseLength p f canonical i idx) bound
  unfold pass8RootRun at ok
  cases run : __extract_pth_root_ir f with
  | error fault => simp [run, Except.isOk, Except.toBool] at ok
  | ok root =>
    have live : 0 < root.size := by
      by_contra bad
      simp [run, bad, Except.isOk, Except.toBool] at ok
    exact ⟨rootHead _ _ run, rootPrime p f nonempty canonical,
      fun i hi => ⟨rootDegree _, rootQuotient f i hi degrees _⟩, root, run, live⟩

/-- Follow exactly the back edges of pass8YunLoop. -/
def YunPath (ops : SQFRawOps) {source : SparsePolyZp}
    (s : YunRawState ops source) : Prop :=
  ((!s.w.isEmpty && get_deg s.w > 0) = true →
    let y := polynomial_GCD s.w s.c
    let z := (pair_vec_div SparsePolyZp.empty s.w y (SparsePolyZp.comp s.w)).normalization
    (!z.isEmpty && get_deg z > 0) = true →
      Generated.StrictDDF.Requirements.makeMonicHead z) ∧
  match step : pass8YunIteration s.multiplicity s.w s.c s.result with
  | none => True
  | some next =>
    have valid := ops.yunStep source s.multiplicity s.w s.c s.result next s.valid step
    YunPath ops ⟨next.multiplicity, next.w, next.c, next.result, valid.1⟩
termination_by yunStateMeasure s
decreasing_by exact valid.2

theorem yunPath (ops : SQFRawOps) {source : SparsePolyZp}
    (s : YunRawState ops source) : YunPath ops s := by
  rw [YunPath]
  constructor
  · intro _ y z active
    have parts : z.isEmpty = false ∧ get_deg z > 0 := by simpa using active
    have ne : 0 < z.size := by
      by_contra h
      simp [Array.eq_empty_of_size_eq_zero (Nat.eq_zero_of_not_pos h)] at parts
    exact ne
  · split
    · trivial
    · exact yunPath ops _
termination_by yunStateMeasure s
decreasing_by
  exact (ops.yunStep source s.multiplicity s.w s.c s.result _ s.valid (by assumption)).2

def SQFCalls (ops : SQFRawOps) (s : SQFRawState ops) : Prop :=
  if hd : (derivative s.f).isEmpty then RootPath s.f
  else
    let c := polynomial_GCD s.f (derivative s.f)
    let w := (pair_vec_div SparsePolyZp.empty s.f c (SparsePolyZp.comp s.f)).normalization
    let initial : YunRawState ops s.f :=
      ⟨1, w, c, #[], ops.yunInitial s.f s.valid (Bool.eq_false_iff.mpr hd)⟩
    let rem := (pass8YunLoop ops initial).state.c
    YunPath ops initial ∧ ((!rem.isEmpty && get_deg rem > 0) = true → RootPath rem)

/-- The recursive child comes from the executable step itself. -/
def SQFPath (ops : SQFRawOps) (s : SQFRawState ops) : Prop :=
  Requirements.sqfHead s.f ∧ SQFCalls ops s ∧
  match pass8SQFStep ops s with
  | .done _ => True
  | .descend child _decreases _ => SQFPath ops child
termination_by sqfStateMeasure s
decreasing_by exact _decreases

theorem sqfStatePath (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (s : SQFRawState (strictSQFRawOps this cfg)) :
    SQFPath (strictSQFRawOps this cfg) s := by
  have entry : EntryInvariant this s.f := s.valid
  rw [SQFPath]
  refine ⟨sqfHead this s.f entry, ?_, ?_⟩
  · unfold SQFCalls
    split
    next h =>
      exact rootPath this._p.toNat s.f entry.nonempty entry.canonical entry.denseBound
        ((strictSQFRawOps this cfg).derivativeZeroStep s.f s.valid h).choose
    next h =>
      intro c w initial rem
      refine ⟨yunPath _ initial, fun active => ?_⟩
      have valid := (pass8YunLoop (strictSQFRawOps this cfg) initial).state.valid
      exact rootPath this._p.toNat rem
        (StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
          this._p.toNat rem valid.cMonic.ne_zero) valid.cCanonical valid.cBound
        ((strictSQFRawOps this cfg).remainderRootStep s.f _ _ _ _ s.valid
          (Bool.eq_false_iff.mpr h) valid (pass8YunLoop _ initial).done active).choose
  · split
    · trivial
    · exact sqfStatePath this cfg _
termination_by sqfStateMeasure s
decreasing_by assumption

theorem sqfEntry (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (cfg : DensePreinvConfigured this) (f : SparsePolyZp)
    (entry : EntryInvariant this f) :
    SQFPath (strictSQFRawOps this cfg) ⟨f, entry⟩ ∧ ∃ factors,
      __squarefree_Zp_raw_ir (strictSQFRawOps this cfg) f (fun _ => entry) = .ok factors ∧
      toPolyList factors this._p.toNat =
        sqfZp (SparsePolyZp.toPoly this._p.toNat f) := by
  obtain ⟨factors, run, semantic, _⟩ :=
    __squarefree_Zp_raw_ir_refines_sqfZp this cfg f entry.canonical entry.monic
      entry.nonempty entry.positive entry.denseBound
  exact ⟨sqfStatePath this cfg _, factors, run, semantic⟩

end Refinement.Pass8Requirements
