import CLPoly.Generated.StrictHensel
import CLPoly.Refinement.SquarefreeZp

/-! Quotient and remainder correctness for the five-argument division used by the EEA. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

/-- State of the quotient+remainder form of the current generated VHC
`pair_vec_div` loop. -/
structure HenselDivmodVHCState where
  dividendIndex : Nat
  heap : Array Nat
  nodes : Array StrictSquarefreeZp.PairVecDivVHCNode
  quotient : SparsePolyZp
  remainder : SparsePolyZp
  resetH : Nat

def HenselDivmodVHCState.quotientState (state : HenselDivmodVHCState) :
    StrictSquarefreeZp.PairVecDivVHCIterationResult where
  dividendIndex := state.dividendIndex
  heap := state.heap
  nodes := state.nodes
  quotient := state.quotient
  resetH := state.resetH

/-- One exact body of the five-argument C++ `pair_vec_div`.  It reuses the
already strict selector, equal-degree heap consumption, quotient emission,
reset activation and reverse reinsertion.  The only additional observable
action is the source remainder push when the net frontier degree is below the
divisor leading degree. -/
def henselDivmodVHCIteration (this : DenseUPolyZp)
    (state : HenselDivmodVHCState)
    (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size) :
    RawExec HenselDivmodVHCState := do
  let consumed ← StrictSquarefreeZp.pairVecDivVHCConsumeEqualDegree this
    frontier.degree state.heap frontier.coefficient state.nodes #[]
    state.resetH state.quotient divisor
  let remainder :=
    if consumed.coefficient ≠ 0 ∧ frontier.degree < divisor[0].1.deg then
      state.remainder.push
        (UMonomial.mk frontier.degree, ⟨consumed.coefficient, this._p⟩)
    else state.remainder
  let emitted ← StrictSquarefreeZp.pairVecDivVHCEmit this frontier consumed
    state.quotient divisor hdivisor
  let reinserted ← StrictSquarefreeZp.pairVecDivVHCReinsertLin emitted.2.1.heap
    emitted.2.1.nodes consumed.lin
  return ⟨frontier.dividendIndex, reinserted.heap, reinserted.nodes,
    emitted.1, remainder, emitted.2.2⟩

/-- Strict well-founded general VHC loop for the quotient+remainder overload.
The recursive degree bound is the degree actually selected from the concrete
dividend/heap frontier, exactly as for the already verified quotient-only
entry. -/
def henselDivmodVHCOuterLoop (this : DenseUPolyZp)
    (degreeLimit : Nat) (state : HenselDivmodVHCState)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size) :
    RawExec (SparsePolyZp × SparsePolyZp) :=
  if hdone : dividend.size ≤ state.dividendIndex ∧ state.heap.size = 0 then
    .ok (state.quotient, state.remainder)
  else
    match StrictSquarefreeZp.pairVecDivVHCSelectFrontier state.dividendIndex
        dividend state.heap state.nodes with
    | .error fault => .error fault
    | .ok frontier =>
        if hdecrease : frontier.degree < degreeLimit then
          match henselDivmodVHCIteration this state frontier dividend divisor
              hdivisor with
          | .error fault => .error fault
          | .ok next =>
              henselDivmodVHCOuterLoop this frontier.degree next dividend
                divisor hdivisor
        else .error .assertionFailure
termination_by degreeLimit
decreasing_by exact hdecrease

/-- Erasing the accumulated remainder from one five-argument source
iteration gives exactly the already verified quotient-only VHC iteration.
This is a control-flow projection, not a semantic replacement: both sides
execute the same selector-independent heap body and use the same concrete
quotient emission result. -/
theorem henselDivmodVHCIteration_projects_quotient
    (this : DenseUPolyZp) (state next : HenselDivmodVHCState)
    (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
      state.dividendIndex dividend state.heap state.nodes = .ok frontier)
    (hrun : henselDivmodVHCIteration this state frontier dividend divisor
      hdivisor = .ok next) :
    ∃ projected,
      StrictSquarefreeZp.pairVecDivVHCOuterIteration this
          state.dividendIndex state.heap state.nodes state.quotient dividend
          divisor state.resetH = .ok projected ∧
      projected.dividendIndex = next.dividendIndex ∧
      projected.heap = next.heap ∧ projected.nodes = next.nodes ∧
      projected.quotient = next.quotient ∧ projected.resetH = next.resetH := by
  unfold henselDivmodVHCIteration at hrun
  unfold StrictSquarefreeZp.pairVecDivVHCOuterIteration
  simp only [hdivisor, ↓reduceDIte, hselect, Bind.bind, Except.bind]
  cases hconsume : StrictSquarefreeZp.pairVecDivVHCConsumeEqualDegree this
      frontier.degree state.heap frontier.coefficient state.nodes #[]
      state.resetH state.quotient divisor with
  | error fault => simp [hconsume, bind, Except.bind] at hrun
  | ok consumed =>
      simp only [hconsume, bind, Except.bind] at hrun ⊢
      cases hemit : StrictSquarefreeZp.pairVecDivVHCEmit this frontier consumed
          state.quotient divisor hdivisor with
      | error fault => simp [hemit, bind, Except.bind] at hrun
      | ok emitted =>
          simp only [hemit, bind, Except.bind] at hrun ⊢
          cases hreinsert : StrictSquarefreeZp.pairVecDivVHCReinsertLin
              emitted.2.1.heap emitted.2.1.nodes consumed.lin with
          | error fault => simp [hreinsert, bind, Except.bind] at hrun
          | ok reinserted =>
              simp only [hreinsert, bind, Except.bind] at hrun ⊢
              have hnext :
                  HenselDivmodVHCState.mk frontier.dividendIndex
                    reinserted.heap reinserted.nodes emitted.1
                    (if consumed.coefficient ≠ 0 ∧
                        frontier.degree < divisor[0].1.deg then
                      state.remainder.push
                        (UMonomial.mk frontier.degree,
                          ⟨consumed.coefficient, this._p⟩)
                    else state.remainder)
                    emitted.2.2 = next := by
                exact Except.ok.inj hrun
              subst next
              exact ⟨_, rfl, rfl, rfl, rfl, rfl, rfl⟩

theorem henselDivmodVHCIteration_projects_quotientState
    (this : DenseUPolyZp) (state next : HenselDivmodVHCState)
    (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
      state.dividendIndex dividend state.heap state.nodes = .ok frontier)
    (hrun : henselDivmodVHCIteration this state frontier dividend divisor
      hdivisor = .ok next) :
    StrictSquarefreeZp.pairVecDivVHCOuterIteration this state.dividendIndex
        state.heap state.nodes state.quotient dividend divisor state.resetH =
      .ok next.quotientState := by
  rcases henselDivmodVHCIteration_projects_quotient this state next frontier
      dividend divisor hdivisor hselect hrun with
    ⟨projected, hprojected, hindex, hheap, hnodes, hquotient, hreset⟩
  have heq : projected = next.quotientState := by
    cases projected
    cases next
    simp_all [HenselDivmodVHCState.quotientState]
  simpa [heq] using hprojected

/-- Conversely, every successful quotient-only body lifts to the exact
five-argument body by recording the source remainder push.  No operation is
re-executed semantically: the proof unfolds the shared consume, emit, and
reinsertion calls. -/
theorem henselDivmodVHCIteration_succeeds_of_quotient
    (this : DenseUPolyZp) (state : HenselDivmodVHCState)
    (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (projected : StrictSquarefreeZp.PairVecDivVHCIterationResult)
    (hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
      state.dividendIndex dividend state.heap state.nodes = .ok frontier)
    (hrun : StrictSquarefreeZp.pairVecDivVHCOuterIteration this
      state.dividendIndex state.heap state.nodes state.quotient dividend
      divisor state.resetH = .ok projected) :
    ∃ next,
      henselDivmodVHCIteration this state frontier dividend divisor hdivisor =
          .ok next ∧
      projected.dividendIndex = next.dividendIndex ∧
      projected.heap = next.heap ∧ projected.nodes = next.nodes ∧
      projected.quotient = next.quotient ∧ projected.resetH = next.resetH := by
  unfold StrictSquarefreeZp.pairVecDivVHCOuterIteration at hrun
  simp only [hdivisor, ↓reduceDIte, hselect, bind, Except.bind] at hrun
  cases hconsume : StrictSquarefreeZp.pairVecDivVHCConsumeEqualDegree this
          frontier.degree state.heap frontier.coefficient state.nodes #[]
          state.resetH state.quotient divisor with
  | error fault => simp [hconsume, bind, Except.bind] at hrun
  | ok consumed =>
      simp only [hconsume, bind, Except.bind] at hrun
      cases hemit : StrictSquarefreeZp.pairVecDivVHCEmit this frontier
          consumed state.quotient divisor hdivisor with
      | error fault => simp [hemit, bind, Except.bind] at hrun
      | ok emitted =>
          simp only [hemit, bind, Except.bind] at hrun
          cases hreinsert : StrictSquarefreeZp.pairVecDivVHCReinsertLin
              emitted.2.1.heap emitted.2.1.nodes consumed.lin with
          | error fault => simp [hreinsert, bind, Except.bind] at hrun
          | ok reinserted =>
              simp only [hreinsert, bind, Except.bind] at hrun
              rw [← Except.ok.inj hrun]
              refine ⟨⟨frontier.dividendIndex, reinserted.heap,
                reinserted.nodes, emitted.1,
                if consumed.coefficient ≠ 0 ∧
                    frontier.degree < divisor[0].1.deg then
                  state.remainder.push (UMonomial.mk frontier.degree,
                    ⟨consumed.coefficient, this._p⟩)
                else state.remainder,
                emitted.2.2⟩, ?_, rfl, rfl, rfl, rfl, rfl⟩
              simp [henselDivmodVHCIteration, hconsume, hemit, hreinsert,
                bind, Except.bind]
              rfl

/-- A complete successful quotient-only VHC run lifts to a successful
five-argument quotient-and-remainder run with the identical concrete quotient.
The induction follows the same selected frontier and the same well-founded
degree decrease. -/
theorem henselDivmodVHCOuterLoop_succeeds_of_quotient
    (this : DenseUPolyZp) (dividend divisor : SparsePolyZp)
    (hdivisor : 0 < divisor.size) (limit : Nat)
    (state : HenselDivmodVHCState) (quotient : SparsePolyZp)
    (hrun : StrictSquarefreeZp.pairVecDivVHCOuterLoop this limit
      state.dividendIndex state.heap state.nodes state.quotient dividend
      divisor state.resetH = .ok quotient) :
    ∃ output,
      henselDivmodVHCOuterLoop this limit state dividend divisor hdivisor =
          .ok output ∧
      output.1 = quotient := by
  induction limit using Nat.strong_induction_on generalizing state quotient with
  | h limit ih =>
      rw [StrictSquarefreeZp.pairVecDivVHCOuterLoop] at hrun
      rw [henselDivmodVHCOuterLoop]
      by_cases hdone : dividend.size ≤ state.dividendIndex ∧
          state.heap.size = 0
      · rw [dif_pos hdone] at hrun ⊢
        have hquotient : state.quotient = quotient := Except.ok.inj hrun
        exact ⟨(state.quotient, state.remainder), rfl, hquotient⟩
      · rw [dif_neg hdone] at hrun ⊢
        cases hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
            state.dividendIndex dividend state.heap state.nodes with
        | error fault => simp [hselect] at hrun
        | ok frontier =>
            rw [hselect] at hrun
            simp only at hrun ⊢
            by_cases hdecrease : frontier.degree < limit
            · rw [dif_pos hdecrease] at hrun ⊢
              cases hiteration :
                  StrictSquarefreeZp.pairVecDivVHCOuterIteration this
                    state.dividendIndex state.heap state.nodes state.quotient
                    dividend divisor state.resetH with
              | error fault => simp [hiteration] at hrun
              | ok projected =>
                  rw [hiteration] at hrun
                  simp only at hrun
                  rcases henselDivmodVHCIteration_succeeds_of_quotient this
                      state frontier dividend divisor hdivisor projected hselect
                      hiteration with
                    ⟨next, hnextRun, hindex, hheap, hnodes, hquotient,
                      hreset⟩
                  rw [hnextRun]
                  simp only
                  rw [hindex, hheap, hnodes, hquotient, hreset] at hrun
                  rcases ih frontier.degree hdecrease next quotient hrun with
                    ⟨output, houtput, houtputQuotient⟩
                  exact ⟨output, houtput, houtputQuotient⟩
            · rw [dif_neg hdecrease] at hrun
              contradiction

/-- Fresh-output general branch of the C++ five-argument `pair_vec_div`
overload used by Hensel EEA. -/
def henselDivmodVHCGeneralBranchIR (this : DenseUPolyZp)
    (dividend divisor : SparsePolyZp) :
    RawExec (SparsePolyZp × SparsePolyZp) :=
  if hdividend : 0 < dividend.size then
    if hdivisor : 1 < divisor.size then
      let nodes := StrictSquarefreeZp.pairVecDivVHCInit divisor
      let state : HenselDivmodVHCState :=
        ⟨0, #[], nodes, #[], #[], divisor.size - 1⟩
      henselDivmodVHCOuterLoop this (dividend[0].1.deg + 1) state dividend
        divisor (by omega)
    else
      .error .assertionFailure
  else
    .error .assertionFailure

/-- The concrete general five-argument entry is total on canonical nonempty
inputs with a genuine divisor tail.  Its quotient execution is exactly the
already verified source VHC path; the additional output is accumulated by the
same bodies. -/
theorem henselDivmodVHCGeneralBranchIR_succeeds
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend divisor : SparsePolyZp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hdivisorCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      divisor)
    (hdividend : 0 < dividend.size) (hdivisor : 1 < divisor.size) :
    ∃ output, henselDivmodVHCGeneralBranchIR this dividend divisor =
      .ok output := by
  rcases StrictSquarefreeZp.pairVecDivGeneralBranchIR_succeeds this dividend
      divisor hcfg hdividendCanonical hdivisorCanonical hdividend hdivisor with
    ⟨quotient, hquotient⟩
  let nodes := StrictSquarefreeZp.pairVecDivVHCInit divisor
  let state : HenselDivmodVHCState :=
    ⟨0, #[], nodes, #[], #[], divisor.size - 1⟩
  have hquotientRun : StrictSquarefreeZp.pairVecDivVHCOuterLoop this
      (dividend[0].1.deg + 1) 0 #[] nodes #[] dividend divisor
        (divisor.size - 1) = .ok quotient := by
    simpa [StrictSquarefreeZp.pairVecDivGeneralBranchIR, hdividend, hdivisor,
      nodes] using hquotient
  rcases henselDivmodVHCOuterLoop_succeeds_of_quotient this dividend divisor
      (by omega) (dividend[0].1.deg + 1) state quotient (by
        simpa [state] using hquotientRun) with
    ⟨output, houtput, houtputQuotient⟩
  refine ⟨output, ?_⟩
  simpa [henselDivmodVHCGeneralBranchIR, hdividend, hdivisor, state, nodes]
    using houtput

/-- Exact source-order single-term-divisor loop for the five-argument
overload.  Over `Zp`, coefficient division sets its remainder output to zero,
so only monomials not divisible by the divisor monomial are appended to the
polynomial remainder. -/
def henselDivmodVHCSingleLoopIR (this : DenseUPolyZp) (index : Nat)
    (quotient remainder dividend : SparsePolyZp)
    (divisor : UMonomial × Zp) (valid : this._p ≠ 0 ∧ divisor.2.val ≠ 0) : SparsePolyZp × SparsePolyZp :=
  if h : index < dividend.size then
    match StrictSquarefreeZp.pairVecDivSingleTermIR this divisor valid
        dividend[index] with
    | some term =>
        henselDivmodVHCSingleLoopIR this (index + 1)
          (quotient.push term) remainder dividend divisor valid
    | none =>
        henselDivmodVHCSingleLoopIR this (index + 1) quotient
          (remainder.push dividend[index]) dividend divisor valid
  else
    (quotient, remainder)
termination_by dividend.size - index
decreasing_by all_goals omega

/-- Erasing the separately accumulated remainder gives the already checked
single-output source loop. -/
theorem henselDivmodVHCSingleLoopIR_fst
    (this : DenseUPolyZp) (index : Nat)
    (quotient remainder dividend : SparsePolyZp)
    (divisor : UMonomial × Zp) (valid : this._p ≠ 0 ∧ divisor.2.val ≠ 0) :
    (henselDivmodVHCSingleLoopIR this index quotient remainder dividend
      divisor valid).1 =
      StrictSquarefreeZp.pairVecDivSingleLoopIR this index quotient dividend
        divisor valid := by
  rw [henselDivmodVHCSingleLoopIR,
    StrictSquarefreeZp.pairVecDivSingleLoopIR]
  split
  next hmore =>
    cases hterm : StrictSquarefreeZp.pairVecDivSingleTermIR this divisor valid
        dividend[index] with
    | none =>
        simp only [hterm]
        exact henselDivmodVHCSingleLoopIR_fst this (index + 1) quotient
          (remainder.push dividend[index]) dividend divisor valid
    | some term =>
        simp only [hterm]
        exact henselDivmodVHCSingleLoopIR_fst this (index + 1)
          (quotient.push term) remainder dividend divisor valid
  next hdone => rfl
termination_by dividend.size - index
decreasing_by all_goals omega

def henselDivmodVHCSingleRemainderTermIR (this : DenseUPolyZp)
    (divisor : UMonomial × Zp) (valid : this._p ≠ 0 ∧ divisor.2.val ≠ 0)
    (term : UMonomial × Zp) : Option (UMonomial × Zp) :=
  match StrictSquarefreeZp.pairVecDivSingleTermIR this divisor valid term with
  | some _ => none
  | none => some term

theorem henselDivmodVHCSingleLoopIR_snd_toList
    (this : DenseUPolyZp) (index : Nat)
    (quotient remainder dividend : SparsePolyZp)
    (divisor : UMonomial × Zp) (valid : this._p ≠ 0 ∧ divisor.2.val ≠ 0) :
    (henselDivmodVHCSingleLoopIR this index quotient remainder dividend
      divisor valid).2.toList =
      remainder.toList ++ (dividend.toList.drop index).filterMap
        (henselDivmodVHCSingleRemainderTermIR this divisor valid) := by
  rw [henselDivmodVHCSingleLoopIR]
  split
  next hmore =>
    have hdrop := List.drop_eq_getElem_cons
      (l := dividend.toList) (i := index) (by simpa using hmore)
    rw [hdrop, List.filterMap_cons, Array.getElem_toList hmore]
    cases hterm : StrictSquarefreeZp.pairVecDivSingleTermIR this divisor valid
        dividend[index] with
    | none =>
        simp only [hterm, henselDivmodVHCSingleRemainderTermIR]
        rw [henselDivmodVHCSingleLoopIR_snd_toList]
        simp [List.append_assoc, henselDivmodVHCSingleRemainderTermIR]
    | some term =>
        simp only [hterm, henselDivmodVHCSingleRemainderTermIR]
        exact henselDivmodVHCSingleLoopIR_snd_toList this (index + 1)
          (quotient.push term) remainder dividend divisor valid
  next hdone =>
    have hindex : dividend.toList.length ≤ index := by simpa using hdone
    rw [List.drop_eq_nil_iff.mpr hindex]
    simp
termination_by dividend.size - index
decreasing_by all_goals omega

theorem henselDivmodVHCSingleRemainderTermIR_some_degree_lt
    (this : DenseUPolyZp) (divisor term output : UMonomial × Zp)
    (valid : this._p ≠ 0 ∧ divisor.2.val ≠ 0)
    (hrun : henselDivmodVHCSingleRemainderTermIR this divisor valid term =
      some output) :
    output = term ∧ term.1.deg < divisor.1.deg := by
  unfold henselDivmodVHCSingleRemainderTermIR at hrun
  cases hquotient : StrictSquarefreeZp.pairVecDivSingleTermIR this divisor valid term
      with
  | some quotient => simp [hquotient] at hrun
  | none =>
      simp only [hquotient, Option.some.injEq] at hrun
      have hdegree : term.1.deg < divisor.1.deg := by
        unfold StrictSquarefreeZp.pairVecDivSingleTermIR at hquotient
        split at hquotient
        next hdivides => simp at hquotient
        next hnotDivides => omega
      exact ⟨hrun.symm, hdegree⟩

theorem listSum_henselDivmodVHCSingleTerms
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (divisor : UMonomial × Zp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdivisorReduced : CLPoly.Math.Zp.Reduced this._p.toNat divisor.2)
    (hdivisorNonzero : divisor.2.val ≠ 0) :
    ∀ terms : List (UMonomial × Zp),
      (∀ term ∈ terms, CLPoly.Math.Zp.Reduced this._p.toNat term.2) →
      (∀ term ∈ terms, term.2.val ≠ 0) →
      CLPoly.Math.listSum this._p.toNat
            (terms.filterMap
              (StrictSquarefreeZp.pairVecDivSingleTermIR this divisor ⟨hcfg.1, hdivisorNonzero⟩)) *
          Polynomial.monomial divisor.1.deg
            (CLPoly.Math.Zp.toZMod this._p.toNat divisor.2) +
        CLPoly.Math.listSum this._p.toNat
          (terms.filterMap
            (henselDivmodVHCSingleRemainderTermIR this divisor ⟨hcfg.1, hdivisorNonzero⟩)) =
        CLPoly.Math.listSum this._p.toNat terms := by
  intro terms hreduced hnonzero
  induction terms with
  | nil => simp [CLPoly.Math.listSum]
  | cons term rest ih =>
      have htermReduced := hreduced term List.mem_cons_self
      have htermNonzero := hnonzero term List.mem_cons_self
      have hrestReduced : ∀ item ∈ rest,
          CLPoly.Math.Zp.Reduced this._p.toNat item.2 := by
        intro item hitem
        exact hreduced item (List.mem_cons_of_mem term hitem)
      have hrestNonzero : ∀ item ∈ rest, item.2.val ≠ 0 := by
        intro item hitem
        exact hnonzero item (List.mem_cons_of_mem term hitem)
      have ih' := ih hrestReduced hrestNonzero
      unfold henselDivmodVHCSingleRemainderTermIR at ih' ⊢
      cases hrun : StrictSquarefreeZp.pairVecDivSingleTermIR this divisor ⟨hcfg.1, hdivisorNonzero⟩ term
          with
      | none =>
          simp only [List.filterMap_cons, hrun, CLPoly.Math.listSum_cons,
            zero_mul, zero_add]
          rw [CLPoly.Math.listSum_cons, CLPoly.Math.listSum_cons]
          rw [← ih']
          ac_rfl
      | some output =>
          have htermMul :=
            StrictSquarefreeZp.pairVecDivSingleTermIR_monomial_mul this divisor
              term output hcfg hdivisorReduced htermReduced hdivisorNonzero
              htermNonzero hrun
          simp only [List.filterMap_cons, hrun]
          rw [CLPoly.Math.listSum_cons, add_mul, htermMul,
            CLPoly.Math.listSum_cons]
          rw [← ih']
          ac_rfl

theorem henselDivmodVHCSingleLoopIR_equation
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend : SparsePolyZp) (divisor : UMonomial × Zp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdivisorReduced : CLPoly.Math.Zp.Reduced this._p.toNat divisor.2)
    (hdivisorNonzero : divisor.2.val ≠ 0)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend) :
    let output := henselDivmodVHCSingleLoopIR this 0 #[] #[] dividend divisor ⟨hcfg.1, hdivisorNonzero⟩
    CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1 *
          Polynomial.monomial divisor.1.deg
            (CLPoly.Math.Zp.toZMod this._p.toNat divisor.2) +
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.2 =
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat dividend := by
  dsimp only
  unfold CLPoly.Math.SparsePolyZp.toPoly
  rw [henselDivmodVHCSingleLoopIR_fst,
    StrictSquarefreeZp.pairVecDivSingleLoopIR_toList,
    henselDivmodVHCSingleLoopIR_snd_toList]
  simp only [List.drop_zero, List.nil_append]
  exact listSum_henselDivmodVHCSingleTerms this divisor hcfg hdivisorReduced
    hdivisorNonzero dividend.toList hdividendCanonical.1
      hdividendCanonical.2.2

theorem henselDivmodVHCSingleLoopIR_remainderCanonical
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend : SparsePolyZp) (divisor : UMonomial × Zp)
    (valid : this._p ≠ 0 ∧ divisor.2.val ≠ 0)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend) :
    CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      (henselDivmodVHCSingleLoopIR this 0 #[] #[] dividend divisor valid).2 := by
  rw [CLPoly.Math.SparsePolyZp.Canonical,
    CLPoly.Math.SparsePolyZp.WellFormed_arr,
    henselDivmodVHCSingleLoopIR_snd_toList]
  simp only [List.drop_zero, List.nil_append]
  refine ⟨?_, ?_, ?_⟩
  · intro output houtput
    rw [List.mem_filterMap] at houtput
    rcases houtput with ⟨term, hterm, hrun⟩
    have houtputEq :=
      (henselDivmodVHCSingleRemainderTermIR_some_degree_lt this divisor
        term output valid hrun).1
    rw [houtputEq]
    exact hdividendCanonical.1 term hterm
  · rw [List.isChain_iff_pairwise]
    apply List.Pairwise.filterMap
      (R := fun left right : UMonomial × Zp => left.1.deg > right.1.deg)
      (S := fun left right : UMonomial × Zp => left.1.deg > right.1.deg)
      (henselDivmodVHCSingleRemainderTermIR this divisor valid)
    · intro left right horder leftOut hleft rightOut hright
      rcases henselDivmodVHCSingleRemainderTermIR_some_degree_lt this divisor
          left leftOut valid hleft with ⟨rfl, hleftDegree⟩
      rcases henselDivmodVHCSingleRemainderTermIR_some_degree_lt this divisor
          right rightOut valid hright with ⟨rfl, hrightDegree⟩
      exact horder
    · exact List.isChain_iff_pairwise.mp hdividendCanonical.2.1
  · intro output houtput
    rw [List.mem_filterMap] at houtput
    rcases houtput with ⟨term, hterm, hrun⟩
    have houtputEq :=
      (henselDivmodVHCSingleRemainderTermIR_some_degree_lt this divisor
        term output valid hrun).1
    rw [houtputEq]
    exact hdividendCanonical.2.2 term hterm

def henselDivmodVHCSingleBranchIR (this : DenseUPolyZp)
    (dividend divisor : SparsePolyZp) :
    RawExec (SparsePolyZp × SparsePolyZp) :=
  if hone : divisor.size = 1 then
    if valid : this._p ≠ 0 ∧ divisor[0].2.val ≠ 0 then
      .ok (henselDivmodVHCSingleLoopIR this 0 #[] #[] dividend divisor[0] valid)
    else .error .assertionFailure
  else
    .error .assertionFailure

/-- Complete non-aliasing five-argument `pair_vec_div` entry in source branch
order: reject zero divisor, clear both outputs, return for zero dividend,
execute the one-term loop, otherwise enter the well-founded VHC path. -/
def henselDivmodVHCIR (this : DenseUPolyZp)
    (dividend divisor : SparsePolyZp) :
    RawExec (SparsePolyZp × SparsePolyZp) :=
  if hdivisorEmpty : divisor.size = 0 then
    .error .assertionFailure
  else if hdividendEmpty : dividend.size = 0 then
    .ok (#[], #[])
  else if hsingle : divisor.size = 1 then
    henselDivmodVHCSingleBranchIR this dividend divisor
  else
    henselDivmodVHCGeneralBranchIR this dividend divisor

/-- Totality of the complete concrete Hensel EEA division operation on a
canonical nonzero divisor. -/
theorem henselDivmodVHCIR_succeeds
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend divisor : SparsePolyZp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hdivisorCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      divisor)
    (hdivisor : 0 < divisor.size) :
    ∃ output, henselDivmodVHCIR this dividend divisor = .ok output := by
  by_cases hdividend : dividend.size = 0
  · exact ⟨(#[], #[]), by
      simp [henselDivmodVHCIR, Nat.ne_of_gt hdivisor, hdividend]⟩
  · by_cases hsingle : divisor.size = 1
    · have hlead := hdivisorCanonical.2.2 divisor[0] (Array.getElem_mem_toList hdivisor)
      exact ⟨henselDivmodVHCSingleLoopIR this 0 #[] #[] dividend
          divisor[0] ⟨hcfg.1, hlead⟩, by
        simp [henselDivmodVHCIR, Nat.ne_of_gt hdivisor, hdividend, hsingle,
          henselDivmodVHCSingleBranchIR, hcfg.1, hlead]⟩
    · have hgeneral : 1 < divisor.size := by omega
      rcases henselDivmodVHCGeneralBranchIR_succeeds this dividend divisor hcfg
          hdividendCanonical hdivisorCanonical (Nat.pos_of_ne_zero hdividend)
          hgeneral with ⟨output, houtput⟩
      exact ⟨output, by
        simpa [henselDivmodVHCIR, Nat.ne_of_gt hdivisor, hdividend, hsingle]
          using houtput⟩

def strictHenselEEAMulCoefficientIR (this : DenseUPolyZp) (hmod : this._p ≠ 0)
    (left right : Zp) : Zp :=
  { val := Generated.StrictGCD.dense_upoly_zp_nmod_mul_ir this
      left.val right.val hmod,
    prime := this._p }

def strictHenselEEAScaleNormalizeIR (this : DenseUPolyZp)
    (coefficient : Zp) (f : SparsePolyZp) : RawExec SparsePolyZp :=
  if hmod : this._p ≠ 0 then
    .ok (SparsePolyZp.normalization (f.map fun term =>
      (term.1, strictHenselEEAMulCoefficientIR this hmod term.2 coefficient)))
  else .error .assertionFailure

def strictHenselEEARawOps (this : DenseUPolyZp) :
    Generated.StrictHensel.HenselEEARawOps where
  divmod := henselDivmodVHCIR this
  inverse := fun coefficient =>
    if valid : this._p ≠ 0 ∧ coefficient.val ≠ 0 then .ok
      { val := Generated.StrictGCD.dense_upoly_zp_nmod_inv_ir this
          coefficient.val valid.1 valid.2,
        prime := this._p }
    else .error .assertionFailure
  scaleNormalize := strictHenselEEAScaleNormalizeIR this

/-- The terminal EEA inverse call is the generated C++ `inv_prime` path, and
its returned runtime coefficient is the field inverse of the concrete
nonzero leading coefficient. -/
theorem strictHenselEEARawOps_inverse_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (coefficient : Zp)
    (hreduced : CLPoly.Math.Zp.Reduced this._p.toNat coefficient)
    (hnonzero : coefficient.val ≠ 0) :
    ∃ inverse,
      (strictHenselEEARawOps this).inverse coefficient = .ok inverse ∧
      CLPoly.Math.Zp.Reduced this._p.toNat inverse ∧
      CLPoly.Math.Zp.toZMod this._p.toNat inverse *
          CLPoly.Math.Zp.toZMod this._p.toNat coefficient = 1 := by
  have hmod := CLPoly.Impl.StrictWordArithmetic.word_ne_zero (Fact.out : Nat.Prime this._p.toNat).pos
  let inverse : Zp :=
    { val := Generated.StrictGCD.dense_upoly_zp_nmod_inv_ir this
        coefficient.val hmod hnonzero,
      prime := this._p }
  have hpositive : 0 < coefficient.val.toNat := by
    exact Nat.pos_of_ne_zero (fun hzero => hnonzero
      (UInt64.toNat_inj.mp (by simpa using hzero)))
  have hcorrect :=
    CLPoly.Impl.StrictWordArithmetic.dense_upoly_zp_nmod_inv_ir_correct this
      coefficient.val (Fact.out : Nat.Prime this._p.toNat) hpositive
      hreduced.2
  dsimp only at hcorrect
  refine ⟨inverse, by simp [strictHenselEEARawOps, hmod, hnonzero, inverse], ⟨rfl, hcorrect.1⟩, ?_⟩
  simpa [inverse, CLPoly.Math.Zp.toZMod, hreduced.1] using hcorrect.2

/-- The remainder component of a successful iteration is exactly the source
push decision at the selected frontier degree. -/
theorem henselDivmodVHCIteration_remainder
    (this : DenseUPolyZp) (state next : HenselDivmodVHCState)
    (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (hrun : henselDivmodVHCIteration this state frontier dividend divisor
      hdivisor = .ok next) :
    ∃ consumed,
      StrictSquarefreeZp.pairVecDivVHCConsumeEqualDegree this frontier.degree
          state.heap frontier.coefficient state.nodes #[] state.resetH
          state.quotient divisor = .ok consumed ∧
      next.remainder =
        if consumed.coefficient ≠ 0 ∧
            frontier.degree < divisor[0].1.deg then
          state.remainder.push
            (UMonomial.mk frontier.degree,
              ⟨consumed.coefficient, this._p⟩)
        else state.remainder := by
  unfold henselDivmodVHCIteration at hrun
  cases hconsume : StrictSquarefreeZp.pairVecDivVHCConsumeEqualDegree this
      frontier.degree state.heap frontier.coefficient state.nodes #[]
      state.resetH state.quotient divisor with
  | error fault => simp [hconsume, bind, Except.bind] at hrun
  | ok consumed =>
      simp only [hconsume, bind, Except.bind] at hrun
      cases hemit : StrictSquarefreeZp.pairVecDivVHCEmit this frontier consumed
          state.quotient divisor hdivisor with
      | error fault => simp [hemit, bind, Except.bind] at hrun
      | ok emitted =>
          simp only [hemit, bind, Except.bind] at hrun
          cases hreinsert : StrictSquarefreeZp.pairVecDivVHCReinsertLin
              emitted.2.1.heap emitted.2.1.nodes consumed.lin with
          | error fault => simp [hreinsert, bind, Except.bind] at hrun
          | ok reinserted =>
              simp only [hreinsert, bind, Except.bind] at hrun
              have hnext :
                  HenselDivmodVHCState.mk frontier.dividendIndex
                    reinserted.heap reinserted.nodes emitted.1
                    (if consumed.coefficient ≠ 0 ∧
                        frontier.degree < divisor[0].1.deg then
                      state.remainder.push
                        (UMonomial.mk frontier.degree,
                          ⟨consumed.coefficient, this._p⟩)
                    else state.remainder)
                    emitted.2.2 = next := Except.ok.inj hrun
              subst next
              exact ⟨consumed, rfl, rfl⟩

/-- A successful quotient-and-remainder VHC run has exactly the quotient of
the already verified quotient-only source loop.  The proof follows the actual
well-founded calls and erases only the separately accumulated remainder. -/
theorem henselDivmodVHCOuterLoop_projects_quotient
    (this : DenseUPolyZp) (dividend divisor : SparsePolyZp)
    (hdivisor : 0 < divisor.size) (limit : Nat)
    (state : HenselDivmodVHCState) (output : SparsePolyZp × SparsePolyZp)
    (hrun : henselDivmodVHCOuterLoop this limit state dividend divisor
      hdivisor = .ok output) :
    StrictSquarefreeZp.pairVecDivVHCOuterLoop this limit
        state.dividendIndex state.heap state.nodes state.quotient dividend
        divisor state.resetH = .ok output.1 := by
  induction limit using Nat.strong_induction_on generalizing state output with
  | h limit ih =>
      rw [henselDivmodVHCOuterLoop] at hrun
      rw [StrictSquarefreeZp.pairVecDivVHCOuterLoop]
      by_cases hdone : dividend.size ≤ state.dividendIndex ∧
          state.heap.size = 0
      · rw [dif_pos hdone] at hrun ⊢
        exact congrArg Except.ok (congrArg Prod.fst (Except.ok.inj hrun))
      · rw [dif_neg hdone] at hrun ⊢
        cases hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
            state.dividendIndex dividend state.heap state.nodes with
        | error fault => simp [hselect] at hrun
        | ok frontier =>
            rw [hselect] at hrun
            simp only at hrun ⊢
            by_cases hdecrease : frontier.degree < limit
            · rw [dif_pos hdecrease] at hrun ⊢
              cases hiteration : henselDivmodVHCIteration this state frontier
                  dividend divisor hdivisor with
              | error fault => simp [hiteration] at hrun
              | ok next =>
                  rw [hiteration] at hrun
                  simp only at hrun
                  rcases henselDivmodVHCIteration_projects_quotient this state
                      next frontier dividend divisor hdivisor hselect hiteration
                      with ⟨projected, hprojected, hindex, hheap, hnodes,
                        hquotient, hreset⟩
                  rw [hprojected]
                  simp only
                  rw [hindex, hheap, hnodes, hquotient, hreset]
                  exact ih frontier.degree hdecrease next output hrun
            · rw [dif_neg hdecrease] at hrun
              contradiction

/-- The quotient produced by the five-argument loop inherits the proved
high-coefficient product semantics of the same concrete VHC execution.  No
quotient is supplied to the program: it is projected from the successful
quotient-and-remainder run. -/
theorem henselDivmodVHCOuterLoop_productAgreesAbove_lead_of_success
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (globalLimit degreeLimit : Nat) (state : HenselDivmodVHCState)
    (dividend divisor : SparsePolyZp) (output : SparsePolyZp × SparsePolyZp)
    (owners : Nat → Finset Nat) (hdivisor : 0 < divisor.size)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hcanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      state.quotient)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hdivisorCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      divisor)
    (hquotientReady : ∀ frontier :
        StrictSquarefreeZp.PairVecDivVHCFrontier,
      StrictSquarefreeZp.pairVecDivVHCSelectFrontier state.dividendIndex
          dividend state.heap state.nodes = .ok frontier →
      StrictSquarefreeZp.PairVecDivVHCQuotientAbove frontier.degree
        divisor[0].1.deg state.quotient)
    (hremaining : StrictSquarefreeZp.PairVecDivVHCRemainingDividendBelow
      globalLimit state.dividendIndex dividend)
    (hbelow : StrictSquarefreeZp.PairVecDivVHCAllActiveNodesBelow globalLimit
      state.nodes)
    (hdenotes : ∀ (i : Nat)
        (node : StrictSquarefreeZp.PairVecDivVHCNode),
      state.nodes[i]? = some node → node.mono ≠ none →
        StrictSquarefreeZp.PairVecDivVHCNodeDenotes state.quotient divisor node)
    (hfixed : StrictSquarefreeZp.PairVecDivVHCNodeDivisorIndicesFixed
      state.nodes)
    (hready : StrictSquarefreeZp.PairVecDivVHCResetReady state.resetH
      state.quotient.size state.nodes)
    (hownership : StrictSquarefreeZp.PairVecDivVHCHeapChainOwnership
      state.heap owners state.nodes)
    (hcovered : StrictSquarefreeZp.PairVecDivVHCStateCovered state.heap
      state.nodes #[] state.resetH)
    (hsize : state.nodes.size = divisor.size - 1)
    (hhomogeneous : StrictSquarefreeZp.PairVecDivVHCHeapChainsHomogeneous
      state.heap owners state.nodes)
    (hordered : StrictSquarefreeZp.PairVecDivVHCHeapOrdered state.heap
      state.nodes)
    (hprefix : StrictSquarefreeZp.PairVecDivVHCCursorPrefixAbove degreeLimit
      state.nodes state.quotient divisor)
    (hprocessed : StrictSquarefreeZp.PairVecDivVHCQuotientLeadAbove degreeLimit
      divisor[0].1.deg state.quotient)
    (hconsumed : StrictSquarefreeZp.PairVecDivVHCConsumedDividendAbove
      degreeLimit state.dividendIndex dividend)
    (hagrees : StrictSquarefreeZp.PairVecDivVHCProductAgreesAbove
      this._p.toNat degreeLimit state.quotient dividend divisor)
    (hrun : henselDivmodVHCOuterLoop this degreeLimit state dividend divisor
      hdivisor = .ok output) :
    StrictSquarefreeZp.PairVecDivVHCProductAgreesAbove this._p.toNat
      divisor[0].1.deg output.1 dividend divisor := by
  have hquotientRun := henselDivmodVHCOuterLoop_projects_quotient this dividend
    divisor hdivisor degreeLimit state output hrun
  exact StrictSquarefreeZp.pairVecDivVHCOuterLoop_productAgreesAbove_lead_of_success
    this globalLimit degreeLimit state.dividendIndex state.heap state.nodes
    state.quotient dividend divisor output.1 state.resetH owners hdivisor hcfg
    hcanonical hdividendCanonical hdivisorCanonical hquotientReady hremaining
    hbelow hdenotes hfixed hready hownership hcovered hsize hhomogeneous
    hordered hprefix hprocessed hconsumed hagrees hquotientRun

/-- Concrete reachable prefixes of the double-output VHC loop. -/
inductive HenselDivmodVHCPrefix (this : DenseUPolyZp)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (initialLimit : Nat) (initial : HenselDivmodVHCState) :
    Nat → HenselDivmodVHCState → Prop
  | refl : HenselDivmodVHCPrefix this dividend divisor hdivisor initialLimit
      initial initialLimit initial
  | step (limit : Nat) (state next : HenselDivmodVHCState)
      (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
      (hprefix : HenselDivmodVHCPrefix this dividend divisor hdivisor
        initialLimit initial limit state)
      (hnotDone : ¬ (dividend.size ≤ state.dividendIndex ∧
        state.heap.size = 0))
      (hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
        state.dividendIndex dividend state.heap state.nodes = .ok frontier)
      (hdecrease : frontier.degree < limit)
      (hiteration : henselDivmodVHCIteration this state frontier dividend
        divisor hdivisor = .ok next) :
      HenselDivmodVHCPrefix this dividend divisor hdivisor initialLimit initial
        frontier.degree next

/-- Raw safety for every state reached by successful concrete VHC bodies. -/
structure HenselDivmodVHCExecutionInvariant (this : DenseUPolyZp)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (initialLimit : Nat) (initial : HenselDivmodVHCState) : Prop where
  frontierReady : ∀ limit state,
    HenselDivmodVHCPrefix this dividend divisor hdivisor initialLimit initial
      limit state →
    ¬ (dividend.size ≤ state.dividendIndex ∧ state.heap.size = 0) →
    ∃ frontier,
      StrictSquarefreeZp.pairVecDivVHCSelectFrontier state.dividendIndex
        dividend state.heap state.nodes = .ok frontier ∧
      frontier.degree < limit
  iterationReady : ∀ limit state frontier,
    HenselDivmodVHCPrefix this dividend divisor hdivisor initialLimit initial
      limit state →
    StrictSquarefreeZp.pairVecDivVHCSelectFrontier state.dividendIndex
        dividend state.heap state.nodes = .ok frontier →
    frontier.degree < limit →
    ∃ next, henselDivmodVHCIteration this state frontier dividend divisor
      hdivisor = .ok next

def HenselDivmodVHCRemainderBelow (leadDegree : Nat)
    (remainder : SparsePolyZp) : Prop :=
  ∀ term ∈ remainder.toList, term.1.deg < leadDegree

/-- Remainder terms already emitted by a descending VHC prefix are at or
above the next strict frontier bound. -/
def HenselDivmodVHCRemainderAbove (degreeLimit : Nat)
    (remainder : SparsePolyZp) : Prop :=
  ∀ term ∈ remainder.toList, degreeLimit ≤ term.1.deg

/-- Coefficient agreement for the processed low-degree interval. -/
def HenselDivmodVHCRemainderAgreesAbove (p degreeLimit leadDegree : Nat)
    (remainder quotient dividend divisor : SparsePolyZp) : Prop :=
  ∀ degree, degreeLimit ≤ degree → degree < leadDegree →
    (CLPoly.Math.SparsePolyZp.toPoly p remainder).coeff degree =
      (CLPoly.Math.SparsePolyZp.toPoly p dividend -
        CLPoly.Math.SparsePolyZp.toPoly p quotient *
          CLPoly.Math.SparsePolyZp.toPoly p divisor).coeff degree

theorem HenselDivmodVHCRemainderBelow.empty (leadDegree : Nat) :
    HenselDivmodVHCRemainderBelow leadDegree #[] := by
  intro term hterm
  simp at hterm

theorem henselDivmodVHCSingleLoopIR_remainderBelow
    (this : DenseUPolyZp) (dividend : SparsePolyZp)
    (divisor : UMonomial × Zp) (valid : this._p ≠ 0 ∧ divisor.2.val ≠ 0) :
    HenselDivmodVHCRemainderBelow divisor.1.deg
      (henselDivmodVHCSingleLoopIR this 0 #[] #[] dividend divisor valid).2 := by
  intro term hterm
  rw [henselDivmodVHCSingleLoopIR_snd_toList] at hterm
  simp only [List.drop_zero, List.nil_append, List.mem_filterMap] at hterm
  rcases hterm with ⟨source, hsource, hrun⟩
  rcases henselDivmodVHCSingleRemainderTermIR_some_degree_lt this divisor
      source term valid hrun with ⟨rfl, hdegree⟩
  exact hdegree

/-- Full semantic contract of the concrete one-term-divisor source branch. -/
theorem henselDivmodVHCSingleBranchIR_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend divisor : SparsePolyZp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hdivisorCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      divisor)
    (hdivisorSize : divisor.size = 1) :
    ∃ output,
      henselDivmodVHCSingleBranchIR this dividend divisor = .ok output ∧
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat output.1 ∧
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat output.2 ∧
      HenselDivmodVHCRemainderBelow divisor[0].1.deg output.2 ∧
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1 *
            CLPoly.Math.SparsePolyZp.toPoly this._p.toNat divisor +
          CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.2 =
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat dividend := by
  rcases Array.size_eq_one_iff.mp hdivisorSize with ⟨divisorTerm, rfl⟩
  have hdivisorMem : divisorTerm ∈
      (#[divisorTerm] : SparsePolyZp).toList := by simp
  have hdivisorReduced := hdivisorCanonical.1 divisorTerm hdivisorMem
  have hdivisorNonzero := hdivisorCanonical.2.2 divisorTerm hdivisorMem
  let output := henselDivmodVHCSingleLoopIR this 0 #[] #[] dividend
    divisorTerm ⟨hcfg.1, hdivisorNonzero⟩
  refine ⟨output, by simp [henselDivmodVHCSingleBranchIR, hcfg.1, hdivisorNonzero, output], ?_, ?_,
    ?_, ?_⟩
  · dsimp only [output]
    rw [henselDivmodVHCSingleLoopIR_fst]
    exact StrictSquarefreeZp.pairVecDivSingleLoopIR_zero_canonical this
      dividend divisorTerm hcfg hdividendCanonical hdivisorReduced
      hdivisorNonzero
  · exact henselDivmodVHCSingleLoopIR_remainderCanonical this dividend
      divisorTerm ⟨hcfg.1, hdivisorNonzero⟩ hdividendCanonical
  · exact henselDivmodVHCSingleLoopIR_remainderBelow this dividend
      divisorTerm ⟨hcfg.1, hdivisorNonzero⟩
  · have hequation := henselDivmodVHCSingleLoopIR_equation this dividend
      divisorTerm hcfg hdivisorReduced hdivisorNonzero hdividendCanonical
    simpa [output, CLPoly.Math.SparsePolyZp.toPoly, CLPoly.Math.listSum]
      using hequation

theorem HenselDivmodVHCRemainderBelow.coeff_eq_zero_at_or_above
    (p leadDegree degree : Nat) (remainder : SparsePolyZp)
    (hbelow : HenselDivmodVHCRemainderBelow leadDegree remainder)
    (hdegree : leadDegree ≤ degree) :
    (CLPoly.Math.SparsePolyZp.toPoly p remainder).coeff degree = 0 := by
  unfold CLPoly.Math.SparsePolyZp.toPoly
  apply StrictSquarefreeZp.listSum_coeff_zero_of_degree_absent
  intro term hterm hequal
  have := hbelow term hterm
  omega

theorem HenselDivmodVHCRemainderAbove.empty (degreeLimit : Nat) :
    HenselDivmodVHCRemainderAbove degreeLimit #[] := by
  intro term hterm
  simp at hterm

theorem HenselDivmodVHCRemainderAbove.push
    (degreeLimit frontierDegree : Nat) (remainder : SparsePolyZp)
    (coefficient : Zp)
    (habove : HenselDivmodVHCRemainderAbove degreeLimit remainder)
    (hdecrease : frontierDegree < degreeLimit) :
    HenselDivmodVHCRemainderAbove frontierDegree
      (remainder.push (UMonomial.mk frontierDegree, coefficient)) := by
  intro term hterm
  simp only [Array.toList_push, List.mem_append, List.mem_singleton] at hterm
  rcases hterm with hold | hnew
  · exact Nat.le_trans (Nat.le_of_lt hdecrease) (habove term hold)
  · subst term
    exact Nat.le_refl _

theorem HenselDivmodVHCRemainderAbove.coeff_eq_zero_below
    (p degreeLimit degree : Nat) (remainder : SparsePolyZp)
    (habove : HenselDivmodVHCRemainderAbove degreeLimit remainder)
    (hdegree : degree < degreeLimit) :
    (CLPoly.Math.SparsePolyZp.toPoly p remainder).coeff degree = 0 := by
  unfold CLPoly.Math.SparsePolyZp.toPoly
  apply StrictSquarefreeZp.listSum_coeff_zero_of_degree_absent
  intro term hterm hequal
  have := habove term hterm
  omega

/-- A degree skipped by the concrete VHC frontier selector is also absent
from the actual division residual.  Both zero coefficients come from the
generated dividend cursor and heap/product invariants; no division
specification is consulted. -/
theorem henselDivmodVHCResidual_coeff_eq_zero_of_gap
    (p degreeLimit targetDegree dividendIndex resetH : Nat)
    (dividend quotient divisor : SparsePolyZp)
    (heap : Array Nat)
    (nodes : Array StrictSquarefreeZp.PairVecDivVHCNode)
    (owners : Nat → Finset Nat)
    (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
    (hdivisor : 0 < divisor.size)
    (hsize : nodes.size = divisor.size - 1)
    (hfixed : StrictSquarefreeZp.PairVecDivVHCNodeDivisorIndicesFixed nodes)
    (hstate : StrictSquarefreeZp.PairVecDivVHCStateCovered heap nodes #[]
      resetH)
    (hownership : StrictSquarefreeZp.PairVecDivVHCHeapChainOwnership heap
      owners nodes)
    (hhomogeneous : StrictSquarefreeZp.PairVecDivVHCHeapChainsHomogeneous heap
      owners nodes)
    (hresetReady : StrictSquarefreeZp.PairVecDivVHCResetReady resetH
      quotient.size nodes)
    (hordered : StrictSquarefreeZp.PairVecDivVHCHeapOrdered heap nodes)
    (hdenotes : ∀ (i : Nat)
      (node : StrictSquarefreeZp.PairVecDivVHCNode),
      nodes[i]? = some node → node.mono ≠ none →
        StrictSquarefreeZp.PairVecDivVHCNodeDenotes quotient divisor node)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical p dividend)
    (hconsumed : StrictSquarefreeZp.PairVecDivVHCConsumedDividendAbove
      degreeLimit dividendIndex dividend)
    (hquotientCanonical : CLPoly.Math.SparsePolyZp.Canonical p quotient)
    (hprefix : StrictSquarefreeZp.PairVecDivVHCCursorPrefixAbove degreeLimit
      nodes quotient divisor)
    (hprocessed : StrictSquarefreeZp.PairVecDivVHCQuotientLeadAbove
      degreeLimit divisor[0].1.deg quotient)
    (hfrontier : frontier.degree < targetDegree)
    (htarget : targetDegree < degreeLimit)
    (hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier dividendIndex
      dividend heap nodes = .ok frontier) :
    (CLPoly.Math.SparsePolyZp.toPoly p dividend -
      CLPoly.Math.SparsePolyZp.toPoly p quotient *
        CLPoly.Math.SparsePolyZp.toPoly p divisor).coeff targetDegree = 0 := by
  rw [Polynomial.coeff_sub,
    StrictSquarefreeZp.pairVecDivVHCDividend_coeff_eq_zero_of_gap p
      degreeLimit targetDegree dividendIndex dividend heap nodes frontier
      hdividendCanonical hconsumed hfrontier htarget hselect,
    StrictSquarefreeZp.pairVecDivVHCProduct_coeff_eq_zero_of_gap p
      degreeLimit targetDegree dividendIndex resetH dividend quotient divisor
      heap nodes owners frontier hdivisor hsize hfixed hstate hownership
      hhomogeneous hresetReady hordered hdenotes hquotientCanonical hprefix
      hprocessed hfrontier htarget hselect]
  simp

/-- At a concrete terminal VHC state the residual vanishes at every degree
below the current well-founded bound.  This combines exhaustion of the real
dividend cursor with exhaustion of the real product heap. -/
theorem henselDivmodVHCResidual_coeff_eq_zero_of_done
    (p degreeLimit targetDegree dividendIndex resetH : Nat)
    (dividend quotient divisor : SparsePolyZp)
    (nodes : Array StrictSquarefreeZp.PairVecDivVHCNode)
    (owners : Nat → Finset Nat)
    (hdivisor : 0 < divisor.size)
    (hsize : nodes.size = divisor.size - 1)
    (hfixed : StrictSquarefreeZp.PairVecDivVHCNodeDivisorIndicesFixed nodes)
    (hstate : StrictSquarefreeZp.PairVecDivVHCStateCovered #[] nodes #[]
      resetH)
    (hownership : StrictSquarefreeZp.PairVecDivVHCHeapChainOwnership #[]
      owners nodes)
    (hresetReady : StrictSquarefreeZp.PairVecDivVHCResetReady resetH
      quotient.size nodes)
    (hprefix : StrictSquarefreeZp.PairVecDivVHCCursorPrefixAbove degreeLimit
      nodes quotient divisor)
    (hprocessed : StrictSquarefreeZp.PairVecDivVHCQuotientLeadAbove
      degreeLimit divisor[0].1.deg quotient)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical p dividend)
    (hconsumed : StrictSquarefreeZp.PairVecDivVHCConsumedDividendAbove
      degreeLimit dividendIndex dividend)
    (hdone : dividend.size ≤ dividendIndex)
    (htarget : targetDegree < degreeLimit) :
    (CLPoly.Math.SparsePolyZp.toPoly p dividend -
      CLPoly.Math.SparsePolyZp.toPoly p quotient *
        CLPoly.Math.SparsePolyZp.toPoly p divisor).coeff targetDegree = 0 := by
  rw [Polynomial.coeff_sub,
    StrictSquarefreeZp.pairVecDivVHCDividend_coeff_eq_zero_of_done p
      degreeLimit targetDegree dividendIndex dividend hdividendCanonical
      hconsumed hdone htarget,
    StrictSquarefreeZp.pairVecDivVHCProduct_coeff_eq_zero_of_done p
      degreeLimit targetDegree resetH quotient divisor nodes owners hdivisor
      hsize hfixed hstate hownership hresetReady hprefix hprocessed htarget]
  simp

theorem henselDivmodRemainderPush_coeff
    (p degree : Nat) (remainder : SparsePolyZp) (coefficient : Zp)
    (habsent :
      (CLPoly.Math.SparsePolyZp.toPoly p remainder).coeff degree = 0) :
    (CLPoly.Math.SparsePolyZp.toPoly p
      (remainder.push (UMonomial.mk degree, coefficient))).coeff degree =
        CLPoly.Math.Zp.toZMod p coefficient := by
  unfold CLPoly.Math.SparsePolyZp.toPoly at habsent ⊢
  rw [Array.toList_push, CLPoly.Math.listSum_append,
    Polynomial.coeff_add, habsent]
  simp [CLPoly.Math.listSum, CLPoly.Math.Zp.toZMod]

theorem henselDivmodRemainderPush_coeff_ne
    (p degree frontierDegree : Nat) (remainder : SparsePolyZp)
    (coefficient : Zp) (hne : degree ≠ frontierDegree) :
    (CLPoly.Math.SparsePolyZp.toPoly p
      (remainder.push (UMonomial.mk frontierDegree, coefficient))).coeff
        degree =
      (CLPoly.Math.SparsePolyZp.toPoly p remainder).coeff degree := by
  unfold CLPoly.Math.SparsePolyZp.toPoly
  rw [Array.toList_push, CLPoly.Math.listSum_append,
    Polynomial.coeff_add]
  simp [CLPoly.Math.listSum, Polynomial.coeff_monomial, Ne.symm hne]

/-- Pure interval-extension step used by the below-leading-degree phase.  It
combines the exact source push decision with a selected residual coefficient
and the zero residual gap above the selected frontier. -/
theorem henselDivmodRemainderStep_preserves
    (p degreeLimit frontierDegree leadDegree : Nat)
    (remainder nextRemainder quotient dividend divisor : SparsePolyZp)
    (coefficient : UInt64) (prime : UInt64)
    (hdecrease : frontierDegree < degreeLimit)
    (hbelowLead : frontierDegree < leadDegree)
    (habove : HenselDivmodVHCRemainderAbove degreeLimit remainder)
    (hagrees : HenselDivmodVHCRemainderAgreesAbove p degreeLimit leadDegree
      remainder quotient dividend divisor)
    (hfrontierResidual : (coefficient.toNat : ZMod p) =
      (CLPoly.Math.SparsePolyZp.toPoly p dividend -
        CLPoly.Math.SparsePolyZp.toPoly p quotient *
          CLPoly.Math.SparsePolyZp.toPoly p divisor).coeff frontierDegree)
    (hgap : ∀ degree, frontierDegree < degree → degree < degreeLimit →
      (CLPoly.Math.SparsePolyZp.toPoly p dividend -
        CLPoly.Math.SparsePolyZp.toPoly p quotient *
          CLPoly.Math.SparsePolyZp.toPoly p divisor).coeff degree = 0)
    (hnext : nextRemainder =
      if coefficient ≠ 0 then
        remainder.push
          (UMonomial.mk frontierDegree, ⟨coefficient, prime⟩)
      else remainder) :
    HenselDivmodVHCRemainderAbove frontierDegree nextRemainder ∧
      HenselDivmodVHCRemainderAgreesAbove p frontierDegree leadDegree
        nextRemainder quotient dividend divisor := by
  by_cases hcoefficient : coefficient ≠ 0
  · rw [hnext, if_pos hcoefficient]
    refine ⟨HenselDivmodVHCRemainderAbove.push degreeLimit frontierDegree
      remainder ⟨coefficient, prime⟩ habove hdecrease, ?_⟩
    intro degree hfrontier hlead
    by_cases hequal : degree = frontierDegree
    · subst degree
      rw [henselDivmodRemainderPush_coeff p frontierDegree remainder
        ⟨coefficient, prime⟩
        (HenselDivmodVHCRemainderAbove.coeff_eq_zero_below p degreeLimit
          frontierDegree remainder habove hdecrease)]
      exact hfrontierResidual
    · rw [henselDivmodRemainderPush_coeff_ne p degree frontierDegree remainder
        ⟨coefficient, prime⟩ hequal]
      by_cases hold : degreeLimit ≤ degree
      · exact hagrees degree hold hlead
      · rw [HenselDivmodVHCRemainderAbove.coeff_eq_zero_below p degreeLimit
            degree remainder habove (by omega),
          hgap degree (by omega) (by omega)]
  · have hzero : coefficient = 0 := by
      simpa only [not_ne_iff] using hcoefficient
    subst coefficient
    rw [hnext, if_neg (by simp)]
    refine ⟨?_, ?_⟩
    · intro term hterm
      exact Nat.le_trans (Nat.le_of_lt hdecrease) (habove term hterm)
    · intro degree hfrontier hlead
      by_cases hequal : degree = frontierDegree
      · subst degree
        rw [HenselDivmodVHCRemainderAbove.coeff_eq_zero_below p degreeLimit
          frontierDegree remainder habove hdecrease]
        simpa using hfrontierResidual
      · by_cases hold : degreeLimit ≤ degree
        · exact hagrees degree hold hlead
        · rw [HenselDivmodVHCRemainderAbove.coeff_eq_zero_below p degreeLimit
              degree remainder habove (by omega),
            hgap degree (by omega) (by omega)]

/-- Exact trace of the double-output VHC source loop. -/
inductive HenselDivmodVHCCorrect (this : DenseUPolyZp)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size) :
    Nat → HenselDivmodVHCState → SparsePolyZp × SparsePolyZp → Prop
  | done (limit : Nat) (state : HenselDivmodVHCState)
      (hdone : dividend.size ≤ state.dividendIndex ∧ state.heap.size = 0) :
      HenselDivmodVHCCorrect this dividend divisor hdivisor limit state
        (state.quotient, state.remainder)
  | step (limit : Nat) (state next : HenselDivmodVHCState)
      (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
      (output : SparsePolyZp × SparsePolyZp)
      (hnotDone : ¬ (dividend.size ≤ state.dividendIndex ∧
        state.heap.size = 0))
      (hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
        state.dividendIndex dividend state.heap state.nodes = .ok frontier)
      (hdecrease : frontier.degree < limit)
      (hiteration : henselDivmodVHCIteration this state frontier dividend
        divisor hdivisor = .ok next)
      (htail : HenselDivmodVHCCorrect this dividend divisor hdivisor
        frontier.degree next output) :
      HenselDivmodVHCCorrect this dividend divisor hdivisor limit state output

theorem HenselDivmodVHCCorrect.remainderBelow
    (this : DenseUPolyZp) (dividend divisor : SparsePolyZp)
    (hdivisor : 0 < divisor.size) (limit : Nat)
    (state : HenselDivmodVHCState) (output : SparsePolyZp × SparsePolyZp)
    (hcorrect : HenselDivmodVHCCorrect this dividend divisor hdivisor limit
      state output)
    (hbelow : HenselDivmodVHCRemainderBelow divisor[0].1.deg
      state.remainder) :
    HenselDivmodVHCRemainderBelow divisor[0].1.deg output.2 := by
  induction hcorrect with
  | done limit state hdone => exact hbelow
  | step limit state next frontier output hnotDone hselect hdecrease
      hiteration htail ih =>
      rcases henselDivmodVHCIteration_remainder this state next frontier
          dividend divisor hdivisor hiteration with
        ⟨consumed, hconsume, hremainder⟩
      apply ih
      rw [hremainder]
      by_cases hpush : consumed.coefficient ≠ 0 ∧
          frontier.degree < divisor[0].1.deg
      · rw [if_pos hpush]
        intro term hterm
        simp only [Array.toList_push, List.mem_append,
          List.mem_singleton] at hterm
        rcases hterm with hold | hnew
        · exact hbelow term hold
        · subst term
          exact hpush.2
      · rw [if_neg hpush]
        exact hbelow

/-- No product with the divisor leading monomial can contribute below its
degree, independently of the current quotient contents. -/
theorem henselQuotient_mul_lead_coeff_eq_zero_below
    (p degree leadDegree : Nat) (quotient : SparsePolyZp)
    (leadCoefficient : Zp) (hbelow : degree < leadDegree) :
    (CLPoly.Math.SparsePolyZp.toPoly p quotient *
      Polynomial.monomial leadDegree
        (CLPoly.Math.Zp.toZMod p leadCoefficient)).coeff degree = 0 := by
  unfold CLPoly.Math.SparsePolyZp.toPoly
  rw [show Polynomial.monomial leadDegree
        (CLPoly.Math.Zp.toZMod p leadCoefficient) =
      CLPoly.Math.listSum p [(⟨leadDegree⟩, leadCoefficient)] by
    simp [CLPoly.Math.listSum, CLPoly.Math.Zp.toZMod]]
  rw [← StrictSquarefreeZp.pairVecDivVHCListProductCoeffValue_eq_coeff p
    degree quotient.toList [(⟨leadDegree⟩, leadCoefficient)]]
  induction quotient.toList with
  | nil => simp [StrictSquarefreeZp.pairVecDivVHCListProductCoeffValue]
  | cons term terms ih =>
      have hdegree : term.1.deg + leadDegree ≠ degree := by omega
      simp [StrictSquarefreeZp.pairVecDivVHCListProductCoeffValue, hdegree, ih]

/-- At a below-leading-degree frontier, the coefficient physically consumed
by the five-argument loop is the full polynomial residual coefficient, and
the next remainder is exactly the source's conditional push of that value. -/
theorem henselDivmodVHCIteration_below_lead_residual
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (degreeLimit : Nat) (state next : HenselDivmodVHCState)
    (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
    (dividend divisor : SparsePolyZp)
    (owners : Nat → Finset Nat) (hdivisor : 0 < divisor.size)
    (hsize : state.nodes.size = divisor.size - 1)
    (hstate : StrictSquarefreeZp.PairVecDivVHCStateCovered state.heap
      state.nodes #[] state.resetH)
    (hownership : StrictSquarefreeZp.PairVecDivVHCHeapChainOwnership
      state.heap owners state.nodes)
    (hhomogeneous : StrictSquarefreeZp.PairVecDivVHCHeapChainsHomogeneous
      state.heap owners state.nodes)
    (hordered : StrictSquarefreeZp.PairVecDivVHCHeapOrdered state.heap
      state.nodes)
    (hdenotes : ∀ (i : Nat)
        (node : StrictSquarefreeZp.PairVecDivVHCNode),
      state.nodes[i]? = some node → node.mono ≠ none →
        StrictSquarefreeZp.PairVecDivVHCNodeDenotes state.quotient divisor node)
    (hfixed : StrictSquarefreeZp.PairVecDivVHCNodeDivisorIndicesFixed
      state.nodes)
    (hresetReady : StrictSquarefreeZp.PairVecDivVHCResetReady state.resetH
      state.quotient.size state.nodes)
    (hprefix : StrictSquarefreeZp.PairVecDivVHCCursorPrefixAbove degreeLimit
      state.nodes state.quotient divisor)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hquotientCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      state.quotient)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hconsumed : StrictSquarefreeZp.PairVecDivVHCConsumedDividendAbove
      degreeLimit state.dividendIndex dividend)
    (hdecrease : frontier.degree < degreeLimit)
    (hbelowLead : frontier.degree < divisor[0].1.deg)
    (hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
      state.dividendIndex dividend state.heap state.nodes = .ok frontier)
    (hrun : henselDivmodVHCIteration this state frontier dividend divisor
      hdivisor = .ok next) :
    ∃ consumed,
      StrictSquarefreeZp.pairVecDivVHCConsumeEqualDegree this frontier.degree
          state.heap frontier.coefficient state.nodes #[] state.resetH
          state.quotient divisor = .ok consumed ∧
      (consumed.coefficient.toNat : ZMod this._p.toNat) =
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat dividend).coeff
            frontier.degree -
          (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat state.quotient *
            CLPoly.Math.SparsePolyZp.toPoly this._p.toNat divisor).coeff
              frontier.degree ∧
      next.remainder =
        if consumed.coefficient ≠ 0 then
          state.remainder.push
            (UMonomial.mk frontier.degree,
              ⟨consumed.coefficient, this._p⟩)
        else state.remainder := by
  rcases henselDivmodVHCIteration_remainder this state next frontier dividend
      divisor hdivisor hrun with ⟨consumed, hconsume, hremainder⟩
  rcases henselDivmodVHCIteration_projects_quotient this state next frontier
      dividend divisor hdivisor hselect hrun with
    ⟨projected, hprojected, hindex, hheap, hnodes, hquotient, hreset⟩
  rcases StrictSquarefreeZp.pairVecDivVHCOuterIteration_residual_coefficient_toPoly
      this degreeLimit state.dividendIndex state.heap state.nodes
      state.quotient dividend divisor state.resetH frontier projected owners
      hdivisor hsize hstate hownership hhomogeneous hordered hdenotes hfixed
      hresetReady hprefix hcfg hquotientCanonical hdividendCanonical hconsumed
      hdecrease hselect hprojected with
    ⟨residualConsumed, hresidualConsume, hresidual⟩
  have hconsumedEq : residualConsumed = consumed := by
    rw [hconsume] at hresidualConsume
    exact (Except.ok.inj hresidualConsume).symm
  subst residualConsumed
  have hdivisorPoly :=
    StrictSquarefreeZp.sparsePolyZp_toPoly_eq_head_add_tail this._p.toNat
      divisor hdivisor
  have hleadZero := henselQuotient_mul_lead_coeff_eq_zero_below this._p.toNat
    frontier.degree divisor[0].1.deg state.quotient divisor[0].2 hbelowLead
  refine ⟨consumed, hconsume, ?_, ?_⟩
  · rw [hdivisorPoly, mul_add, Polynomial.coeff_add, hleadZero, zero_add]
    exact hresidual
  · rw [hremainder]
    by_cases hcoefficient : consumed.coefficient ≠ 0
    · simp [hcoefficient, hbelowLead]
    · simp [hcoefficient]

/-- Operational facts carried by a reachable state of the concrete
quotient-and-remainder VHC loop.  Every field describes the generated cursor,
heap, node chains, or quotient prefix; the structure contains no expected
result and no semantic division oracle. -/
structure HenselDivmodVHCOperationalInvariant (p degreeLimit : Nat)
    (state : HenselDivmodVHCState) (dividend divisor : SparsePolyZp)
    (hdivisor : 0 < divisor.size) : Prop where
  quotientCanonical : CLPoly.Math.SparsePolyZp.Canonical p state.quotient
  size : state.nodes.size = divisor.size - 1
  fixed : StrictSquarefreeZp.PairVecDivVHCNodeDivisorIndicesFixed state.nodes
  covered : StrictSquarefreeZp.PairVecDivVHCStateCovered state.heap state.nodes
    #[] state.resetH
  heapChains : ∃ owners : Nat → Finset Nat,
    StrictSquarefreeZp.PairVecDivVHCHeapChainOwnership state.heap owners
        state.nodes ∧
      StrictSquarefreeZp.PairVecDivVHCHeapChainsHomogeneous state.heap owners
        state.nodes
  ordered : StrictSquarefreeZp.PairVecDivVHCHeapOrdered state.heap state.nodes
  denotes : ∀ (i : Nat) (node : StrictSquarefreeZp.PairVecDivVHCNode),
    state.nodes[i]? = some node → node.mono ≠ none →
      StrictSquarefreeZp.PairVecDivVHCNodeDenotes state.quotient divisor node
  resetReady : StrictSquarefreeZp.PairVecDivVHCResetReady state.resetH
    state.quotient.size state.nodes
  cursorPrefix : StrictSquarefreeZp.PairVecDivVHCCursorPrefixAbove degreeLimit
    state.nodes state.quotient divisor
  quotientProcessed : StrictSquarefreeZp.PairVecDivVHCQuotientLeadAbove
    degreeLimit divisor[0].1.deg state.quotient
  dividendConsumed : StrictSquarefreeZp.PairVecDivVHCConsumedDividendAbove
    degreeLimit state.dividendIndex dividend

/-- The complete raw representation needed to transport the operational core
through another concrete body.  The extra facts are heap/frontier bounds, not
semantic predictions about the output. -/
structure HenselDivmodVHCFullOperationalInvariant
    (this : DenseUPolyZp) (globalLimit degreeLimit : Nat)
    (state : HenselDivmodVHCState) (dividend divisor : SparsePolyZp)
    (hdivisor : 0 < divisor.size) : Prop where
  core : HenselDivmodVHCOperationalInvariant this._p.toNat degreeLimit state
    dividend divisor hdivisor
  divisorCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat divisor
  quotientReady : ∀ frontier : StrictSquarefreeZp.PairVecDivVHCFrontier,
    StrictSquarefreeZp.pairVecDivVHCSelectFrontier state.dividendIndex dividend
        state.heap state.nodes = .ok frontier →
      StrictSquarefreeZp.PairVecDivVHCQuotientAbove frontier.degree
        divisor[0].1.deg state.quotient
  remaining : StrictSquarefreeZp.PairVecDivVHCRemainingDividendBelow
    globalLimit state.dividendIndex dividend
  activeBelow : StrictSquarefreeZp.PairVecDivVHCAllActiveNodesBelow globalLimit
    state.nodes

theorem HenselDivmodVHCFullOperationalInvariant.step
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (globalLimit degreeLimit : Nat) (state next : HenselDivmodVHCState)
    (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hinvariant : HenselDivmodVHCFullOperationalInvariant this globalLimit
      degreeLimit state dividend divisor hdivisor)
    (hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
      state.dividendIndex dividend state.heap state.nodes = .ok frontier)
    (hdecrease : frontier.degree < degreeLimit)
    (hiteration : henselDivmodVHCIteration this state frontier dividend divisor
      hdivisor = .ok next) :
    HenselDivmodVHCFullOperationalInvariant this globalLimit frontier.degree
      next dividend divisor hdivisor := by
  let projected := next.quotientState
  have hprojected : StrictSquarefreeZp.pairVecDivVHCOuterIteration this
      state.dividendIndex state.heap state.nodes state.quotient dividend divisor
      state.resetH = .ok projected := by
    exact henselDivmodVHCIteration_projects_quotientState this state next
      frontier dividend divisor hdivisor hselect hiteration
  rcases hinvariant.core.heapChains with
    ⟨owners, hownership, hhomogeneous⟩
  have hcoveredNodes := hinvariant.core.covered.covered_with state.heap
    state.nodes #[] state.resetH owners hownership
  have hnextCore :=
    StrictSquarefreeZp.pairVecDivVHCOuterIteration_preserves_heapChainsOwned
      this globalLimit state.dividendIndex state.heap state.nodes
      state.quotient dividend divisor state.resetH projected owners hdivisor
      hcfg hinvariant.core.quotientCanonical hdividendCanonical
      hinvariant.divisorCanonical hinvariant.quotientReady hinvariant.remaining
      hinvariant.activeBelow hinvariant.core.denotes hinvariant.core.fixed
      hinvariant.core.resetReady hownership hprojected
  rcases hnextCore with
    ⟨hnextCanonical, hnextOwned, hnextRemaining, hnextBelow, hnextDenotes,
      hnextFixed, hnextReady⟩
  have hnextState :=
    StrictSquarefreeZp.pairVecDivVHCOuterIteration_preserves_stateCovered this
      this._p.toNat globalLimit state.dividendIndex state.heap state.nodes
      state.quotient dividend divisor state.resetH frontier projected hdivisor
      hselect hinvariant.core.quotientCanonical hinvariant.activeBelow
      hinvariant.core.denotes hinvariant.core.fixed hinvariant.core.resetReady
      hinvariant.core.covered hprojected
  rcases
      StrictSquarefreeZp.pairVecDivVHCOuterIteration_preserves_heapChainsHomogeneous
        this this._p.toNat globalLimit state.dividendIndex state.heap state.nodes
        state.quotient dividend divisor state.resetH frontier projected owners
        hdivisor hinvariant.core.quotientCanonical hinvariant.activeBelow
        hinvariant.core.denotes hinvariant.core.fixed
        hinvariant.core.resetReady hownership hhomogeneous hselect hprojected
      with ⟨nextOwners, hnextOwnership, hnextHomogeneous⟩
  have hnextOrdered :=
    StrictSquarefreeZp.pairVecDivVHCOuterIteration_preserves_heapOrdered this
      this._p.toNat globalLimit state.dividendIndex state.heap state.nodes
      state.quotient dividend divisor state.resetH frontier projected owners
      hdivisor hinvariant.core.quotientCanonical hinvariant.activeBelow
      hinvariant.core.denotes hinvariant.core.fixed hinvariant.core.resetReady
      hownership hinvariant.core.ordered hselect hprojected
  have hnextStrict :=
    StrictSquarefreeZp.pairVecDivVHCOuterIteration_frontierBelow this
      this._p.toNat globalLimit state.dividendIndex state.heap state.nodes
      state.quotient dividend divisor state.resetH frontier projected owners
      hdivisor hselect hinvariant.core.quotientCanonical hdividendCanonical
      hinvariant.divisorCanonical hinvariant.activeBelow
      hinvariant.core.denotes hinvariant.core.fixed hinvariant.core.resetReady
      hownership hcoveredNodes hhomogeneous hinvariant.core.ordered hprojected
  have hnextQuotientReady : ∀ nextFrontier :
      StrictSquarefreeZp.PairVecDivVHCFrontier,
      StrictSquarefreeZp.pairVecDivVHCSelectFrontier next.dividendIndex dividend
          next.heap next.nodes = .ok nextFrontier →
        StrictSquarefreeZp.PairVecDivVHCQuotientAbove nextFrontier.degree
          divisor[0].1.deg next.quotient := by
    intro nextFrontier hnextSelect
    have hnextDegree :=
      StrictSquarefreeZp.pairVecDivVHCSelectFrontier_degree_lt frontier.degree
        next.dividendIndex dividend next.heap next.nodes nextFrontier (by
          simpa [projected, HenselDivmodVHCState.quotientState] using hnextStrict)
        hnextSelect
    have habove :=
      StrictSquarefreeZp.pairVecDivVHCOuterIteration_preserves_quotientAbove_of_lt
        this state.dividendIndex nextFrontier.degree state.heap state.nodes
        state.quotient dividend divisor state.resetH frontier projected
        hdivisor (hinvariant.quotientReady frontier hselect) hnextDegree hselect
        hprojected
    simpa [projected, HenselDivmodVHCState.quotientState] using habove
  have hnextPrefix :=
    StrictSquarefreeZp.pairVecDivVHCOuterIteration_preserves_cursorPrefixAbove
      this this._p.toNat globalLimit degreeLimit state.dividendIndex state.heap
      state.nodes state.quotient dividend divisor state.resetH frontier
      projected owners hdivisor hselect hdecrease
      hinvariant.core.quotientCanonical hinvariant.activeBelow
      hinvariant.core.denotes hinvariant.core.fixed hinvariant.core.resetReady
      hinvariant.core.covered hownership hhomogeneous
      hinvariant.core.cursorPrefix hprojected
  have hnextProcessed :=
    StrictSquarefreeZp.pairVecDivVHCOuterIteration_preserves_quotientLeadAbove
      this degreeLimit state.dividendIndex state.heap state.nodes
      state.quotient dividend divisor state.resetH frontier projected hdivisor
      hinvariant.core.quotientProcessed hdecrease hselect hprojected
  have hnextConsumed :=
    StrictSquarefreeZp.pairVecDivVHCOuterIteration_preserves_consumed_above this
      degreeLimit state.dividendIndex state.heap state.nodes state.quotient
      dividend divisor state.resetH frontier projected hdivisor
      hinvariant.core.dividendConsumed hdecrease hselect hprojected
  have hnextSize : next.nodes.size = divisor.size - 1 := by
    have := StrictSquarefreeZp.pairVecDivVHCOuterIteration_nodes_size this
      state.dividendIndex state.heap state.nodes state.quotient dividend divisor
      state.resetH frontier projected hdivisor hselect hprojected
    simpa [projected, HenselDivmodVHCState.quotientState,
      hinvariant.core.size] using this
  refine ⟨⟨?_, hnextSize, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩,
    hinvariant.divisorCanonical, hnextQuotientReady, ?_, ?_⟩
  · simpa [projected, HenselDivmodVHCState.quotientState] using
      hnextCanonical
  · simpa [projected, HenselDivmodVHCState.quotientState] using hnextFixed
  · simpa [projected, HenselDivmodVHCState.quotientState] using hnextState
  · exact ⟨nextOwners, by
      simpa [projected, HenselDivmodVHCState.quotientState] using
        hnextOwnership, by
      simpa [projected, HenselDivmodVHCState.quotientState] using
        hnextHomogeneous⟩
  · simpa [projected, HenselDivmodVHCState.quotientState] using hnextOrdered
  · simpa [projected, HenselDivmodVHCState.quotientState] using hnextDenotes
  · simpa [projected, HenselDivmodVHCState.quotientState] using hnextReady
  · simpa [projected, HenselDivmodVHCState.quotientState] using hnextPrefix
  · simpa [projected, HenselDivmodVHCState.quotientState] using
      hnextProcessed
  · simpa [projected, HenselDivmodVHCState.quotientState] using hnextConsumed
  · simpa [projected, HenselDivmodVHCState.quotientState] using
      hnextRemaining
  · simpa [projected, HenselDivmodVHCState.quotientState] using hnextBelow

theorem HenselDivmodVHCPrefix.fullOperationalInvariant
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (initialLimit : Nat) (initial : HenselDivmodVHCState)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hinitial : HenselDivmodVHCFullOperationalInvariant this initialLimit
      initialLimit initial dividend divisor hdivisor)
    (degreeLimit : Nat) (state : HenselDivmodVHCState)
    (hprefix : HenselDivmodVHCPrefix this dividend divisor hdivisor initialLimit
      initial degreeLimit state) :
    HenselDivmodVHCFullOperationalInvariant this initialLimit degreeLimit state
      dividend divisor hdivisor := by
  induction hprefix with
  | refl => exact hinitial
  | step limit state next frontier hprefix hnotDone hselect hdecrease
      hiteration ih =>
      exact ih.step this initialLimit limit state next frontier dividend divisor
        hdivisor hcfg hdividendCanonical hselect hdecrease hiteration

theorem henselDivmodVHCFreshFullOperationalInvariant
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend divisor : SparsePolyZp)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hdivisorCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      divisor)
    (hdividend : 0 < dividend.size) (hdivisor : 0 < divisor.size) :
    let limit := dividend[0].1.deg + 1
    let nodes := StrictSquarefreeZp.pairVecDivVHCInit divisor
    let state : HenselDivmodVHCState :=
      ⟨0, #[], nodes, #[], #[], divisor.size - 1⟩
    HenselDivmodVHCFullOperationalInvariant this limit limit state dividend
      divisor hdivisor := by
  dsimp only
  let nodes := StrictSquarefreeZp.pairVecDivVHCInit divisor
  rcases StrictSquarefreeZp.pairVecDivVHCInit_stateCovered divisor with
    ⟨owners, hownership0, hcovered0⟩
  have hownership : StrictSquarefreeZp.PairVecDivVHCHeapChainOwnership #[]
      owners nodes := by simpa [nodes] using hownership0
  have hstate : StrictSquarefreeZp.PairVecDivVHCStateCovered #[] nodes #[]
      (divisor.size - 1) := by
    exact ⟨owners, hownership, by simpa [nodes] using hcovered0⟩
  have hinactive : ∀ (i : Nat)
      (node : StrictSquarefreeZp.PairVecDivVHCNode),
      nodes[i]? = some node → node.mono = none := by
    intro i node hget
    have hi : i < divisor.size - 1 := by
      by_contra hnot
      rw [Array.getElem?_eq_none (by
        simpa [nodes, StrictSquarefreeZp.pairVecDivVHCInit_size] using hnot)]
        at hget
      contradiction
    rw [show nodes[i]? = some
        (StrictSquarefreeZp.pairVecDivVHCInitialNode i) by
      simpa [nodes] using
        StrictSquarefreeZp.pairVecDivVHCInit_get divisor i hi] at hget
    simp only [Option.some.injEq] at hget
    subst node
    rfl
  have hcanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      (#[] : SparsePolyZp) := by
    rw [CLPoly.Math.SparsePolyZp.Canonical,
      CLPoly.Math.SparsePolyZp.WellFormed_arr]
    refine ⟨?_, by simp, ?_⟩
    · intro term hterm
      simp at hterm
    · intro term hterm
      simp at hterm
  have hactiveBelow :
      StrictSquarefreeZp.PairVecDivVHCAllActiveNodesBelow
        (dividend[0].1.deg + 1) nodes := by
    intro i node mono hget hmono
    rw [hinactive i node hget] at hmono
    contradiction
  have hdenotes : ∀ (i : Nat)
      (node : StrictSquarefreeZp.PairVecDivVHCNode),
      nodes[i]? = some node → node.mono ≠ none →
        StrictSquarefreeZp.PairVecDivVHCNodeDenotes (#[] : SparsePolyZp)
          divisor node := by
    intro i node hget hmono
    exact (hmono (hinactive i node hget)).elim
  have hhomogeneous : StrictSquarefreeZp.PairVecDivVHCHeapChainsHomogeneous
      #[] owners nodes := by
    intro slot head mono hget
    simp at hget
  have hordered : StrictSquarefreeZp.PairVecDivVHCHeapOrdered #[] nodes := by
    intro child parent hchild
    simp at hchild
  refine ⟨⟨hcanonical, ?_, ?_, hstate, ⟨owners, hownership,
      hhomogeneous⟩, hordered, hdenotes, ?_, ?_, ?_, ?_⟩,
    hdivisorCanonical, ?_, ?_, hactiveBelow⟩
  · simpa [nodes] using StrictSquarefreeZp.pairVecDivVHCInit_size divisor
  · simpa [nodes] using
      StrictSquarefreeZp.pairVecDivVHCInit_divisorIndicesFixed divisor
  · simpa [nodes] using
      StrictSquarefreeZp.pairVecDivVHCInit_resetReady divisor
  · simpa [nodes] using
      (StrictSquarefreeZp.pairVecDivVHCInit_cursorPrefixAbove
        (dividend[0].1.deg + 1) (#[] : SparsePolyZp) divisor)
  · exact StrictSquarefreeZp.PairVecDivVHCQuotientLeadAbove.empty
      (dividend[0].1.deg + 1) divisor[0].1.deg
  · exact StrictSquarefreeZp.pairVecDivVHCConsumedDividendAbove_zero
      (dividend[0].1.deg + 1) dividend
  · intro frontier hselect
    exact StrictSquarefreeZp.PairVecDivVHCQuotientAbove.empty frontier.degree
      divisor[0].1.deg
  · exact StrictSquarefreeZp.pairVecDivVHCCanonicalInitialRemainingBelow
      this._p.toNat dividend hdividendCanonical hdividend

theorem henselDivmodVHCIteration_preserves_remainderCanonical
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (globalLimit degreeLimit : Nat) (state next : HenselDivmodVHCState)
    (frontier : StrictSquarefreeZp.PairVecDivVHCFrontier)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hinvariant : HenselDivmodVHCFullOperationalInvariant this globalLimit
      degreeLimit state dividend divisor hdivisor)
    (hremainderCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      state.remainder)
    (habove : HenselDivmodVHCRemainderAbove degreeLimit state.remainder)
    (hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
      state.dividendIndex dividend state.heap state.nodes = .ok frontier)
    (hdecrease : frontier.degree < degreeLimit)
    (hiteration : henselDivmodVHCIteration this state frontier dividend divisor
      hdivisor = .ok next) :
    CLPoly.Math.SparsePolyZp.Canonical this._p.toNat next.remainder ∧
      HenselDivmodVHCRemainderAbove frontier.degree next.remainder := by
  rcases henselDivmodVHCIteration_remainder this state next frontier dividend
      divisor hdivisor hiteration with ⟨consumed, hconsume, hremainder⟩
  have hfrontierReduced :=
    StrictSquarefreeZp.pairVecDivVHCSelectFrontier_coefficient_reduced
      this._p.toNat state.dividendIndex dividend state.heap state.nodes frontier
      (Fact.out : Nat.Prime this._p.toNat).pos hdividendCanonical hselect
  have hp : this._p ≠ 0 := by
    intro hp
    have hz : this._p.toNat = 0 := congrArg UInt64.toNat hp
    exact (Fact.out : Nat.Prime this._p.toNat).ne_zero hz
  have hcoefficientReduced :=
    StrictSquarefreeZp.pairVecDivVHCConsumeEqualDegree_coefficient_reduced this
      frontier.degree state.heap frontier.coefficient state.nodes #[]
      state.resetH state.quotient divisor consumed hp hcfg
      hinvariant.core.quotientCanonical hfrontierReduced hconsume
  rw [hremainder]
  by_cases hpush : consumed.coefficient ≠ 0 ∧
      frontier.degree < divisor[0].1.deg
  · rw [if_pos hpush]
    refine ⟨?_, HenselDivmodVHCRemainderAbove.push degreeLimit
      frontier.degree state.remainder ⟨consumed.coefficient, this._p⟩ habove
      hdecrease⟩
    exact CLPoly.Impl.StrictPolynomialGCDRefinement.canonical_push_lower
      this._p state.remainder frontier.degree consumed.coefficient
      hremainderCanonical (by
        intro term hterm
        have := habove term hterm
        omega) hcoefficientReduced hpush.1
  · rw [if_neg hpush]
    refine ⟨hremainderCanonical, ?_⟩
    intro term hterm
    exact Nat.le_trans (Nat.le_of_lt hdecrease) (habove term hterm)

theorem HenselDivmodVHCCorrect.remainderCanonical
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (initialLimit : Nat) (initial : HenselDivmodVHCState)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hraw : ∀ limit state,
      HenselDivmodVHCPrefix this dividend divisor hdivisor initialLimit initial
          limit state →
        HenselDivmodVHCFullOperationalInvariant this initialLimit limit state
          dividend divisor hdivisor)
    (limit : Nat) (state : HenselDivmodVHCState)
    (output : SparsePolyZp × SparsePolyZp)
    (hcorrect : HenselDivmodVHCCorrect this dividend divisor hdivisor limit
      state output)
    (hreachable : HenselDivmodVHCPrefix this dividend divisor hdivisor
      initialLimit initial limit state)
    (hremainderCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      state.remainder)
    (habove : HenselDivmodVHCRemainderAbove limit state.remainder) :
    CLPoly.Math.SparsePolyZp.Canonical this._p.toNat output.2 := by
  induction hcorrect with
  | done limit state hdone => exact hremainderCanonical
  | step limit state next frontier output hnotDone hselect hdecrease
      hiteration htail ih =>
      have hnextReachable : HenselDivmodVHCPrefix this dividend divisor
          hdivisor initialLimit initial frontier.degree next :=
        .step limit state next frontier hreachable hnotDone hselect hdecrease
          hiteration
      rcases henselDivmodVHCIteration_preserves_remainderCanonical this
          initialLimit limit state next frontier dividend divisor hdivisor hcfg
          hdividendCanonical (hraw limit state hreachable) hremainderCanonical
          habove hselect hdecrease hiteration with
        ⟨hnextCanonical, hnextAbove⟩
      exact ih hnextReachable hnextCanonical hnextAbove

/-- The exact generated VHC trace accumulates every low-degree residual
coefficient in its concrete remainder array.  The proof is well-founded along
the trace's selected frontier degrees.  Operational invariants are required
only for actually reachable prefixes and contain no expected quotient or
remainder. -/
theorem HenselDivmodVHCCorrect.remainderAgreesBelow
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (initialLimit : Nat) (initial : HenselDivmodVHCState)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hraw : ∀ limit state,
      HenselDivmodVHCPrefix this dividend divisor hdivisor initialLimit initial
          limit state →
        HenselDivmodVHCOperationalInvariant this._p.toNat limit state dividend
          divisor hdivisor)
    (limit : Nat) (state : HenselDivmodVHCState)
    (output : SparsePolyZp × SparsePolyZp)
    (hcorrect : HenselDivmodVHCCorrect this dividend divisor hdivisor limit
      state output)
    (hreachable : HenselDivmodVHCPrefix this dividend divisor hdivisor
      initialLimit initial limit state)
    (habove : HenselDivmodVHCRemainderAbove limit state.remainder)
    (hagrees : HenselDivmodVHCRemainderAgreesAbove this._p.toNat limit
      divisor[0].1.deg state.remainder state.quotient dividend divisor) :
    ∀ degree, degree < divisor[0].1.deg →
      (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.2).coeff degree =
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat dividend -
          CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1 *
            CLPoly.Math.SparsePolyZp.toPoly this._p.toNat divisor).coeff
              degree := by
  induction hcorrect with
  | done limit state hdone =>
      have hstate := hraw limit state hreachable
      rcases hstate.heapChains with ⟨owners, hownership, hhomogeneous⟩
      have hheapEmpty : state.heap = #[] :=
        Array.eq_empty_of_size_eq_zero hdone.2
      intro degree hlead
      by_cases hold : limit ≤ degree
      · exact hagrees degree hold hlead
      · rw [HenselDivmodVHCRemainderAbove.coeff_eq_zero_below
          this._p.toNat limit degree state.remainder habove (by omega),
        henselDivmodVHCResidual_coeff_eq_zero_of_done this._p.toNat limit
          degree state.dividendIndex state.resetH dividend state.quotient
          divisor state.nodes owners hdivisor hstate.size hstate.fixed
          (by simpa [hheapEmpty] using hstate.covered)
          (by simpa [hheapEmpty] using hownership) hstate.resetReady
          hstate.cursorPrefix hstate.quotientProcessed hdividendCanonical
          hstate.dividendConsumed hdone.1 (by omega)]
  | step limit state next frontier output hnotDone hselect hdecrease
      hiteration htail ih =>
      have hstate := hraw limit state hreachable
      have hnextReachable : HenselDivmodVHCPrefix this dividend divisor
          hdivisor initialLimit initial frontier.degree next :=
        .step limit state next frontier hreachable hnotDone hselect hdecrease
          hiteration
      rcases hstate.heapChains with ⟨owners, hownership, hhomogeneous⟩
      by_cases hbelowLead : frontier.degree < divisor[0].1.deg
      · rcases henselDivmodVHCIteration_below_lead_residual this limit state
            next frontier dividend divisor owners hdivisor hstate.size
            hstate.covered hownership hhomogeneous hstate.ordered hstate.denotes
            hstate.fixed hstate.resetReady hstate.cursorPrefix hcfg
            hstate.quotientCanonical hdividendCanonical
            hstate.dividendConsumed hdecrease hbelowLead hselect hiteration with
          ⟨consumed, hconsume, hresidual, hnextRemainder⟩
        have hgap : ∀ degree, frontier.degree < degree → degree < limit →
            (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat dividend -
              CLPoly.Math.SparsePolyZp.toPoly this._p.toNat state.quotient *
                CLPoly.Math.SparsePolyZp.toPoly this._p.toNat divisor).coeff
                  degree = 0 := by
          intro degree hfrontier hlimit
          exact henselDivmodVHCResidual_coeff_eq_zero_of_gap
            this._p.toNat limit degree state.dividendIndex state.resetH dividend
            state.quotient divisor state.heap state.nodes owners frontier
            hdivisor hstate.size hstate.fixed hstate.covered hownership
            hhomogeneous hstate.resetReady hstate.ordered hstate.denotes
            hdividendCanonical hstate.dividendConsumed
            hstate.quotientCanonical hstate.cursorPrefix
            hstate.quotientProcessed hfrontier hlimit hselect
        rcases henselDivmodRemainderStep_preserves this._p.toNat limit
            frontier.degree divisor[0].1.deg state.remainder next.remainder
            state.quotient dividend divisor consumed.coefficient this._p
            hdecrease hbelowLead habove hagrees (by
              simpa [Polynomial.coeff_sub] using hresidual) hgap
            hnextRemainder with ⟨hnextAbove, hnextAgrees⟩
        rcases henselDivmodVHCIteration_projects_quotient this state next
            frontier dividend divisor hdivisor hselect hiteration with
          ⟨projected, hprojected, hindex, hheap, hnodes, hquotient, hreset⟩
        have hprojectedEq :=
          StrictSquarefreeZp.pairVecDivVHCOuterIteration_quotient_eq_of_frontier_lt_lead
            this state.dividendIndex state.heap state.nodes state.quotient
            dividend divisor state.resetH frontier projected hdivisor
            hbelowLead hselect hprojected
        have hnextQuotient : next.quotient = state.quotient := by
          rw [← hquotient]
          exact hprojectedEq
        apply ih hnextReachable hnextAbove
        simpa [hnextQuotient] using hnextAgrees
      · rcases henselDivmodVHCIteration_remainder this state next frontier
            dividend divisor hdivisor hiteration with
          ⟨consumed, hconsume, hnextRemainder⟩
        have hnextRemainderEq : next.remainder = state.remainder := by
          rw [hnextRemainder]
          simp [hbelowLead]
        apply ih hnextReachable
        · rw [hnextRemainderEq]
          intro term hterm
          exact Nat.le_trans (Nat.le_of_lt hdecrease) (habove term hterm)
        · intro degree hfrontier hlead
          omega

/-- High-degree quotient agreement and the exact accumulated low-degree
remainder together give the standard polynomial division equation. -/
theorem henselDivmodVHCDivisionEquation
    (p leadDegree : Nat)
    (quotient remainder dividend divisor : SparsePolyZp)
    (hproduct : StrictSquarefreeZp.PairVecDivVHCProductAgreesAbove p
      leadDegree quotient dividend divisor)
    (hremainderBelow : HenselDivmodVHCRemainderBelow leadDegree remainder)
    (hremainderAgrees : ∀ degree, degree < leadDegree →
      (CLPoly.Math.SparsePolyZp.toPoly p remainder).coeff degree =
        (CLPoly.Math.SparsePolyZp.toPoly p dividend -
          CLPoly.Math.SparsePolyZp.toPoly p quotient *
            CLPoly.Math.SparsePolyZp.toPoly p divisor).coeff degree) :
    CLPoly.Math.SparsePolyZp.toPoly p dividend =
      CLPoly.Math.SparsePolyZp.toPoly p quotient *
          CLPoly.Math.SparsePolyZp.toPoly p divisor +
        CLPoly.Math.SparsePolyZp.toPoly p remainder := by
  ext degree
  rw [Polynomial.coeff_add]
  by_cases hdegree : leadDegree ≤ degree
  · rw [HenselDivmodVHCRemainderBelow.coeff_eq_zero_at_or_above p
      leadDegree degree remainder hremainderBelow hdegree, add_zero]
    exact (hproduct degree hdegree).symm
  · have hbelow : degree < leadDegree := by omega
    rw [hremainderAgrees degree hbelow, Polynomial.coeff_sub]
    abel

/-- Every successful concrete outer-loop execution determines its exact
source trace. -/
theorem henselDivmodVHCOuterLoop_correct_of_success
    (this : DenseUPolyZp) (dividend divisor : SparsePolyZp)
    (hdivisor : 0 < divisor.size) (limit : Nat)
    (state : HenselDivmodVHCState) (output : SparsePolyZp × SparsePolyZp)
    (hrun : henselDivmodVHCOuterLoop this limit state dividend divisor
      hdivisor = .ok output) :
    HenselDivmodVHCCorrect this dividend divisor hdivisor limit state output := by
  induction limit using Nat.strong_induction_on generalizing state output with
  | h limit ih =>
      rw [henselDivmodVHCOuterLoop] at hrun
      by_cases hdone : dividend.size ≤ state.dividendIndex ∧
          state.heap.size = 0
      · rw [dif_pos hdone] at hrun
        have houtput : (state.quotient, state.remainder) = output :=
          Except.ok.inj hrun
        subst output
        exact .done limit state hdone
      · rw [dif_neg hdone] at hrun
        cases hselect : StrictSquarefreeZp.pairVecDivVHCSelectFrontier
            state.dividendIndex dividend state.heap state.nodes with
        | error fault => simp [hselect] at hrun
        | ok frontier =>
            rw [hselect] at hrun
            simp only at hrun
            by_cases hdecrease : frontier.degree < limit
            · rw [dif_pos hdecrease] at hrun
              cases hiteration : henselDivmodVHCIteration this state frontier
                  dividend divisor hdivisor with
              | error fault => simp [hiteration] at hrun
              | ok next =>
                  rw [hiteration] at hrun
                  simp only at hrun
                  exact .step limit state next frontier output hdone hselect
                    hdecrease hiteration
                    (ih frontier.degree hdecrease next output hrun)
            · rw [dif_neg hdecrease] at hrun
              contradiction

/-- Entry-level semantic theorem for the fresh general five-argument VHC
branch.  All state facts are derived from initialization and actual reachable
bodies. -/
theorem henselDivmodVHCGeneralBranchIR_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend divisor : SparsePolyZp) (output : SparsePolyZp × SparsePolyZp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hdivisorCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      divisor)
    (hdividend : 0 < dividend.size) (hdivisor : 1 < divisor.size)
    (hrun : henselDivmodVHCGeneralBranchIR this dividend divisor =
      .ok output) :
    CLPoly.Math.SparsePolyZp.Canonical this._p.toNat output.1 ∧
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat output.2 ∧
      HenselDivmodVHCRemainderBelow divisor[0].1.deg output.2 ∧
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1 *
            CLPoly.Math.SparsePolyZp.toPoly this._p.toNat divisor +
          CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.2 =
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat dividend := by
  let limit := dividend[0].1.deg + 1
  let nodes := StrictSquarefreeZp.pairVecDivVHCInit divisor
  let initial : HenselDivmodVHCState :=
    ⟨0, #[], nodes, #[], #[], divisor.size - 1⟩
  have houter : henselDivmodVHCOuterLoop this limit initial dividend divisor
      (by omega) = .ok output := by
    simpa [henselDivmodVHCGeneralBranchIR, hdividend, hdivisor, limit, nodes,
      initial] using hrun
  have hinitial := henselDivmodVHCFreshFullOperationalInvariant this dividend
    divisor hdividendCanonical hdivisorCanonical hdividend (by omega)
  have hinitial' : HenselDivmodVHCFullOperationalInvariant this limit limit
      initial dividend divisor (by omega) := by
    simpa [limit, nodes, initial] using hinitial
  rcases hinitial'.core.heapChains with
    ⟨owners, hownership, hhomogeneous⟩
  have hquotientRun := henselDivmodVHCOuterLoop_projects_quotient this dividend
    divisor (by omega) limit initial output houter
  have hquotientCanonical :=
    StrictSquarefreeZp.pairVecDivVHCOuterLoop_preserves_canonical_of_success
      this limit limit initial.dividendIndex initial.heap initial.nodes
      initial.quotient dividend divisor output.1 initial.resetH owners
      (by omega) hcfg hinitial'.core.quotientCanonical hdividendCanonical
      hdivisorCanonical hinitial'.quotientReady hinitial'.remaining
      hinitial'.activeBelow hinitial'.core.denotes hinitial'.core.fixed
      hinitial'.core.resetReady hownership hinitial'.core.covered hquotientRun
  have hinitialAgrees : StrictSquarefreeZp.PairVecDivVHCProductAgreesAbove
      this._p.toNat limit initial.quotient dividend divisor := by
    intro degree hdegree
    have hpolyDegree := StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
      this._p.toNat dividend hdividendCanonical hdividend
    have hdegreeLt :
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat dividend).degree <
          degree := by
      rw [hpolyDegree]
      change dividend[0].1.deg + 1 ≤ degree at hdegree
      exact_mod_cast Nat.lt_of_succ_le hdegree
    rw [Polynomial.degree_lt_iff_coeff_zero] at hdegreeLt
    have hzero := hdegreeLt degree (Nat.le_refl degree)
    simpa [initial, CLPoly.Math.SparsePolyZp.toPoly, CLPoly.Math.listSum]
      using hzero.symm
  have hproduct :=
    henselDivmodVHCOuterLoop_productAgreesAbove_lead_of_success this limit limit
      initial dividend divisor output owners (by omega) hcfg
      hinitial'.core.quotientCanonical hdividendCanonical hdivisorCanonical
      hinitial'.quotientReady hinitial'.remaining hinitial'.activeBelow
      hinitial'.core.denotes hinitial'.core.fixed hinitial'.core.resetReady
      hownership hinitial'.core.covered hinitial'.core.size hhomogeneous
      hinitial'.core.ordered hinitial'.core.cursorPrefix
      hinitial'.core.quotientProcessed hinitial'.core.dividendConsumed
      hinitialAgrees houter
  have hcorrect := henselDivmodVHCOuterLoop_correct_of_success this dividend
    divisor (by omega) limit initial output houter
  have hremainderBelow := hcorrect.remainderBelow this dividend divisor
    (by omega) limit initial output
    (HenselDivmodVHCRemainderBelow.empty divisor[0].1.deg)
  have hfullRaw : ∀ degreeLimit state,
      HenselDivmodVHCPrefix this dividend divisor (by omega) limit initial
          degreeLimit state →
        HenselDivmodVHCFullOperationalInvariant this limit degreeLimit state
          dividend divisor (by omega) := by
    intro degreeLimit state hprefix
    exact hprefix.fullOperationalInvariant this dividend divisor (by omega)
      limit initial hcfg hdividendCanonical hinitial' degreeLimit state
  have hraw : ∀ degreeLimit state,
      HenselDivmodVHCPrefix this dividend divisor (by omega) limit initial
          degreeLimit state →
        HenselDivmodVHCOperationalInvariant this._p.toNat degreeLimit state
          dividend divisor (by omega) := by
    intro degreeLimit state hprefix
    exact (hfullRaw degreeLimit state hprefix).core
  have hremainderCanonical := hcorrect.remainderCanonical this dividend divisor
    (by omega) limit initial hcfg hdividendCanonical hfullRaw limit initial
    output HenselDivmodVHCPrefix.refl (by
      simpa [initial] using hinitial'.core.quotientCanonical)
      (HenselDivmodVHCRemainderAbove.empty limit)
  have hinitialRemainderAgrees : HenselDivmodVHCRemainderAgreesAbove
      this._p.toNat limit divisor[0].1.deg initial.remainder initial.quotient
      dividend divisor := by
    intro degree hdegree hlead
    have hpolyDegree := StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
      this._p.toNat dividend hdividendCanonical hdividend
    have hdegreeLt :
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat dividend).degree <
          degree := by
      rw [hpolyDegree]
      change dividend[0].1.deg + 1 ≤ degree at hdegree
      exact_mod_cast Nat.lt_of_succ_le hdegree
    rw [Polynomial.degree_lt_iff_coeff_zero] at hdegreeLt
    have hzero := hdegreeLt degree (Nat.le_refl degree)
    simpa [initial, CLPoly.Math.SparsePolyZp.toPoly, CLPoly.Math.listSum]
      using hzero.symm
  have hremainderAgrees := hcorrect.remainderAgreesBelow this dividend divisor
    (by omega) limit initial hcfg hdividendCanonical hraw limit initial output
    HenselDivmodVHCPrefix.refl
    (HenselDivmodVHCRemainderAbove.empty limit) hinitialRemainderAgrees
  exact ⟨hquotientCanonical, hremainderCanonical, hremainderBelow,
    (henselDivmodVHCDivisionEquation this._p.toNat divisor[0].1.deg output.1
      output.2 dividend divisor hproduct hremainderBelow
      hremainderAgrees).symm⟩

structure HenselDivmodVHCResultCorrect (p : Nat)
    (dividend divisor : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (output : SparsePolyZp × SparsePolyZp) : Prop where
  quotientCanonical : CLPoly.Math.SparsePolyZp.Canonical p output.1
  remainderCanonical : CLPoly.Math.SparsePolyZp.Canonical p output.2
  remainderBelow : HenselDivmodVHCRemainderBelow divisor[0].1.deg output.2
  equation : CLPoly.Math.SparsePolyZp.toPoly p output.1 *
        CLPoly.Math.SparsePolyZp.toPoly p divisor +
      CLPoly.Math.SparsePolyZp.toPoly p output.2 =
    CLPoly.Math.SparsePolyZp.toPoly p dividend

/-- Unified total semantic contract for the exact complete five-argument
source entry. -/
theorem henselDivmodVHCIR_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (dividend divisor : SparsePolyZp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (hdividendCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      dividend)
    (hdivisorCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat
      divisor)
    (hdivisor : 0 < divisor.size) :
    ∃ output, henselDivmodVHCIR this dividend divisor = .ok output ∧
      HenselDivmodVHCResultCorrect this._p.toNat dividend divisor hdivisor
        output := by
  by_cases hdividend : dividend.size = 0
  · have hempty : dividend = #[] := Array.size_eq_zero_iff.mp hdividend
    subst dividend
    refine ⟨(#[], #[]), by
      simp [henselDivmodVHCIR, Nat.ne_of_gt hdivisor], ?_⟩
    exact ⟨hdividendCanonical, hdividendCanonical,
      HenselDivmodVHCRemainderBelow.empty divisor[0].1.deg, by
        simp [CLPoly.Math.SparsePolyZp.toPoly, CLPoly.Math.listSum]⟩
  · by_cases hsingle : divisor.size = 1
    · rcases henselDivmodVHCSingleBranchIR_refines this dividend divisor hcfg
          hdividendCanonical hdivisorCanonical hsingle with
        ⟨output, hrun, hquotientCanonical, hremainderCanonical,
          hremainderBelow, hequation⟩
      refine ⟨output, ?_, ⟨hquotientCanonical, hremainderCanonical,
        hremainderBelow, hequation⟩⟩
      simpa [henselDivmodVHCIR, Nat.ne_of_gt hdivisor, hdividend, hsingle]
        using hrun
    · have hgeneral : 1 < divisor.size := by omega
      rcases henselDivmodVHCGeneralBranchIR_succeeds this dividend divisor hcfg
          hdividendCanonical hdivisorCanonical (Nat.pos_of_ne_zero hdividend)
          hgeneral with ⟨output, hrun⟩
      rcases henselDivmodVHCGeneralBranchIR_refines this dividend divisor output
          hcfg hdividendCanonical hdivisorCanonical
          (Nat.pos_of_ne_zero hdividend) hgeneral hrun with
        ⟨hquotientCanonical, hremainderCanonical, hremainderBelow,
          hequation⟩
      refine ⟨output, ?_, ⟨hquotientCanonical, hremainderCanonical,
        hremainderBelow, hequation⟩⟩
      simpa [henselDivmodVHCIR, Nat.ne_of_gt hdivisor, hdividend, hsingle]
        using hrun

/-- Remainder degree is an execution property, independent of canonicality:
every successful complete source call strictly bounds stored remainder terms
below the nonempty divisor lead. -/
theorem henselDivmodVHCIR_remainderBelow_of_success
    (this : DenseUPolyZp) (dividend divisor : SparsePolyZp)
    (quotient remainder : SparsePolyZp) (hdivisor : 0 < divisor.size)
    (hrun : henselDivmodVHCIR this dividend divisor =
      .ok (quotient, remainder)) :
    HenselDivmodVHCRemainderBelow divisor[0].1.deg remainder := by
  by_cases hdividend : dividend.size = 0
  · simp [henselDivmodVHCIR, Nat.ne_of_gt hdivisor, hdividend] at hrun
    rcases hrun with ⟨rfl, rfl⟩
    exact HenselDivmodVHCRemainderBelow.empty divisor[0].1.deg
  · by_cases hsingle : divisor.size = 1
    · simp only [henselDivmodVHCIR, Nat.ne_of_gt hdivisor, hdividend,
        hsingle, henselDivmodVHCSingleBranchIR, ↓reduceDIte] at hrun
      repeat
        split at hrun <;> try contradiction
      rename_i valid
      have houtput := Except.ok.inj hrun
      have hbelow := henselDivmodVHCSingleLoopIR_remainderBelow this dividend
        divisor[0] valid
      rw [houtput] at hbelow
      exact hbelow
    · have hgeneral : 1 < divisor.size := by omega
      have hdividendPos : 0 < dividend.size := Nat.pos_of_ne_zero hdividend
      have houter :
          let nodes := StrictSquarefreeZp.pairVecDivVHCInit divisor
          let state : HenselDivmodVHCState :=
            ⟨0, #[], nodes, #[], #[], divisor.size - 1⟩
          henselDivmodVHCOuterLoop this (dividend[0].1.deg + 1) state dividend
            divisor (by omega) = .ok (quotient, remainder) := by
        simpa [henselDivmodVHCIR, Nat.ne_of_gt hdivisor, hdividend, hsingle,
          henselDivmodVHCGeneralBranchIR, hdividendPos, hgeneral] using hrun
      dsimp only at houter
      let nodes := StrictSquarefreeZp.pairVecDivVHCInit divisor
      let state : HenselDivmodVHCState :=
        ⟨0, #[], nodes, #[], #[], divisor.size - 1⟩
      have hcorrect := henselDivmodVHCOuterLoop_correct_of_success this dividend
        divisor (by omega) (dividend[0].1.deg + 1) state
        (quotient, remainder) (by simpa [state, nodes] using houter)
      exact hcorrect.remainderBelow this dividend divisor (by omega)
        (dividend[0].1.deg + 1) state (quotient, remainder)
        (HenselDivmodVHCRemainderBelow.empty divisor[0].1.deg)

private theorem henselDivmodVHCRefinesAux
    (this : DenseUPolyZp) (dividend divisor : SparsePolyZp)
    (hdivisor : 0 < divisor.size) (initialLimit : Nat)
    (initial : HenselDivmodVHCState)
    (hinvariant : HenselDivmodVHCExecutionInvariant this dividend divisor
      hdivisor initialLimit initial)
    (limit : Nat) (state : HenselDivmodVHCState)
    (hprefix : HenselDivmodVHCPrefix this dividend divisor hdivisor
      initialLimit initial limit state) :
    ∃ output,
      henselDivmodVHCOuterLoop this limit state dividend divisor hdivisor =
        .ok output ∧
      HenselDivmodVHCCorrect this dividend divisor hdivisor limit state
        output := by
  rw [henselDivmodVHCOuterLoop]
  split
  · rename_i hdone
    exact ⟨_, rfl, .done limit state hdone⟩
  · rename_i hnotDone
    rcases hinvariant.frontierReady limit state hprefix hnotDone with
      ⟨frontier, hselect, hdecrease⟩
    rw [hselect]
    simp only
    rw [dif_pos hdecrease]
    rcases hinvariant.iterationReady limit state frontier hprefix hselect
        hdecrease with ⟨next, hiteration⟩
    rw [hiteration]
    rcases henselDivmodVHCRefinesAux this dividend divisor hdivisor
        initialLimit initial hinvariant frontier.degree next
        (.step limit state next frontier hprefix hnotDone hselect hdecrease
          hiteration) with ⟨output, htailRun, htailCorrect⟩
    exact ⟨output, htailRun,
      .step limit state next frontier output hnotDone hselect hdecrease
        hiteration htailCorrect⟩
termination_by limit
decreasing_by assumption

theorem henselDivmodVHCOuterLoop_refines
    (this : DenseUPolyZp) (dividend divisor : SparsePolyZp)
    (hdivisor : 0 < divisor.size) (initialLimit : Nat)
    (initial : HenselDivmodVHCState)
    (hinvariant : HenselDivmodVHCExecutionInvariant this dividend divisor
      hdivisor initialLimit initial) :
    ∃ output,
      henselDivmodVHCOuterLoop this initialLimit initial dividend divisor
          hdivisor = .ok output ∧
      HenselDivmodVHCCorrect this dividend divisor hdivisor initialLimit
        initial output :=
  henselDivmodVHCRefinesAux this dividend divisor hdivisor initialLimit initial
    hinvariant initialLimit initial .refl

end Refinement.StrictHensel
