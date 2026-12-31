import CLPoly.Refinement.Generated
import CLPoly.Refinement.VanHoeijPass8Total

set_option autoImplicit false

namespace Refinement.StrictSelectPrime

open Generated.StrictSelectPrime Generated.StrictPrimeEnumeration

/-- The remaining successful trials and RNG state passed to the iterator. -/
def Advance {State : Type} (n : Nat) (result : CandidateResult State)
    (next : Nat) (rng : State) : Prop :=
  match result with
  | .skip s => next = n ∧ rng = s
  | .factored _ factors s => 1 < factors.size ∧ next = n - 1 ∧ rng = s

/-- A finite trace ending at the actual C++ prime iterator exception. Each
edge includes a successful candidate run, including the last attempted prime. -/
inductive EnumerationExit {State : Type}
    (attempt : UInt64 → State → RawExec (CandidateResult State))
    (mode : Bool) (fault : RawFault) : Nat → UInt64 → State → Prop where
  | last {n p rng result next s} :
      0 < n → Nat.Prime p.toNat → attempt p rng = .ok result →
      Advance n result next s → nextPrimeRaw mode p = .error fault →
      EnumerationExit attempt mode fault n p rng
  | step {n p rng result next s q} :
      0 < n → Nat.Prime p.toNat → attempt p rng = .ok result →
      Advance n result next s → nextPrimeRaw mode p = .ok q →
      EnumerationExit attempt mode fault next q s →
      EnumerationExit attempt mode fault n p rng

theorem loop_error_origin {State : Type}
    (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine)
    (f : SparsePolyZZ) (degF : Int64) (lcF : ZZ)
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hbound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (mode : Bool) (limit : Nat) (fault : RawFault) :
    let callback := concreteTryCandidate engine provider
    ∀ st : LoopState State, Nat.Prime st.p.toNat →
      selectPrimeLoop (selectPrimeRawOps callback) (selectPrimeTermination callback)
        f degF lcF mode limit st = .error fault →
      EnumerationExit (callback f degF lcF) mode fault (limit - st.tried) st.p st.rng := by
  intro callback
  let motive := fun st : LoopState State => Nat.Prime st.p.toNat →
    selectPrimeLoop (selectPrimeRawOps callback) (selectPrimeTermination callback)
      f degF lcF mode limit st = .error fault →
    EnumerationExit (callback f degF lcF) mode fault (limit - st.tried) st.p st.rng
  apply selectPrimeLoop.induct (ops := selectPrimeRawOps callback)
    (termination := selectPrimeTermination callback) (f := f) (degF := degF)
    (lcF := lcF) (useLargePrime := mode) (maxTries := limit) (motive := motive)
  · intro st done _ he
    rw [selectPrimeLoop.eq_1, dif_pos done] at he
    contradiction
  · intro st _ err hc hp _
    obtain ⟨out, ho⟩ := concreteTryCandidate_succeeds engine provider f degF lcF
      hcanonical hbound st.p st.rng hp
    cases (ho.symm.trans hc)
  · intro st live s hc err hn hp he
    rw [selectPrimeLoop.eq_1, dif_neg live, hc, hn] at he
    cases he
    exact .last (next := limit - st.tried) (s := s) (by omega) hp hc ⟨rfl, rfl⟩ hn
  · intro st live s hc q hn ih hp he
    rw [selectPrimeLoop.eq_1, dif_neg live, hc, hn] at he
    exact .step (by omega) hp hc ⟨rfl, rfl⟩ hn (ih (nextPrimeRaw_prime _ _ _ hn) he)
  · intro st live fp fs s hc small _ he
    rw [selectPrimeLoop.eq_1, dif_neg live] at he
    simp only [hc, if_pos small] at he
    contradiction
  · intro st live fp fs s hc large err hn hp he
    rw [selectPrimeLoop.eq_1, dif_neg live] at he
    simp only [hc, if_neg large] at he
    split at he
    next e h =>
      rw [hn] at h
      cases h
      cases he
      exact .last (next := limit - st.tried - 1) (s := s) (by omega) hp hc
        ⟨by omega, rfl, rfl⟩ hn
    next q h => rw [hn] at h; contradiction
  · intro st live fp fs s hc large best count q hn ih hp he
    rw [selectPrimeLoop.eq_1, dif_neg live] at he
    simp only [hc, if_neg large] at he
    split at he
    next e h => rw [hn] at h; contradiction
    next q' h =>
      have eq := Except.ok.inj (h.symm.trans hn)
      subst q'
      exact .step (next := limit - (st.tried + 1)) (s := s) (by omega) hp hc
        ⟨by omega, by omega, rfl⟩ hn (ih (nextPrimeRaw_prime _ _ _ hn) he)

open Polynomial

private theorem factor_count_le {R : Type} [Field R] (qs : List (Polynomial R))
    (h : ∀ q ∈ qs, Irreducible q ∧ q.Monic) :
    qs.prod ≠ 0 ∧ qs.length ≤ qs.prod.natDegree := by
  induction qs with
  | nil => simp
  | cons q qs ih =>
    obtain ⟨hi, hm⟩ := h q (by simp)
    obtain ⟨hne, hle⟩ := ih (fun x hx => h x (by simp [hx]))
    have hpos : 0 < q.natDegree := by
      by_contra! hz
      have he := eq_one_of_monic_natDegree_zero hm (by omega)
      exact hi.not_isUnit (he ▸ isUnit_one)
    rw [List.prod_cons, List.length_cons, natDegree_mul hm.ne_zero hne]
    exact ⟨mul_ne_zero hm.ne_zero hne, by omega⟩

theorem selected_count_le {f : Polynomial Int} {sel : PrimeSelectionResult}
    (h : SelectionCorrect f sel) : sel.factors.size ≤ f.natDegree := by
  letI : Fact (Nat.Prime sel.prime.toNat) := ⟨h.goodPrime.prime⟩
  obtain ⟨hne, hle⟩ := factor_count_le _ h.quality
  have hm := h.productAssociated
  have hmap := mt hm.eq_zero_iff.mp hne
  simpa [factorArrayToL2] using
    hle.trans ((natDegree_le_of_dvd hm.symm.dvd hmap).trans natDegree_map_le)

end Refinement.StrictSelectPrime

namespace Refinement.VanHoeijPass8Pipeline

open StrictSelectPrime StrictRecombine

/-- Per-selection feasibility of the existing retry theorem. No execution
equation for the outer program or prime selection is assumed. -/
def RetryFeasible (f : SparsePolyZZ) (selection : PrimeSelectionResult) : Prop :=
  let g := SparsePolyZZ.toPoly f
  let height : Int := ((g.natDegree * 2 ^ (g.natDegree - 1) *
    (Finset.range (g.natDegree + 1)).sum (fun k => (g.coeff k).natAbs) : Nat) : Int)
  vanHoeijInputThreshold g (Int32.ofNat selection.factors.size) height <
    ((selection.prime.toNat ^ 2147483647 : Nat) : Int) ∧
  heuristicRecoveryTarget f < (selection.prime.toNat : Int) ^ 2147483647

/-- On the retry success domain the only possible entry error comes from
exhausting the machine-prime iterator, with a trace from the initial seed. -/
theorem concreteFactorSquarefree_outcome {State : Type}
    (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine)
    (initialRng : State) (mode : Bool) (f : SparsePolyZZ)
    (hinitial : Nat.Prime (if mode then
      ((18446744073709551615 : UInt64) - 58).toNat else (2 : UInt64).toNat))
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hnonempty : 0 < f.size)
    (hdegree : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (hfits : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 31)
    (hprimitive : (SparsePolyZZ.toPoly f).IsPrimitive)
    (hpositive : (0 : Int) < (SparsePolyZZ.toPoly f).leadingCoeff)
    (hruntime : ∀ (sel : PrimeSelectionResult) (hp : Nat.Prime sel.prime.toNat),
      StrictFactorZZ.concreteSelectPrime engine provider initialRng f mode = .ok sel →
      SelectionCorrect (SparsePolyZZ.toPoly f) sel → SelectionPhysical sel →
      2 ≤ sel.factors.size →
      let candidate := provider.physical sel.prime hp
      RetryFeasible f sel ∧ ∀ target, StrictHensel.HenselLiftRuntimeReadiness candidate.dense
        StrictHensel.concreteDivmodTermination candidate.mul f sel.factors target) :
    let run := concreteFactorSquarefree engine provider initialRng mode f
      hinitial hcanonical hnonempty hdegree hfits
    (∃ output, run = .ok output) ∨
    ∃ fault, run = .error fault ∧
      EnumerationExit (concreteTryCandidate engine provider f (get_deg f) (f[0]'hnonempty).2)
        mode fault 3 (if mode then (18446744073709551615 : UInt64) - 58 else 2) initialRng := by
  have hdeg : ¬ get_deg f < 2 := by
    rw [canonical_get_deg_eq_ofNat f hcanonical hnonempty, Int64.lt_iff_toInt_lt,
      Int64.toInt_ofNat_of_lt (by omega)]
    change ¬ ((SparsePolyZZ.toPoly f).natDegree : Int) < 2
    omega
  have hguard : ¬ (f.isEmpty || get_deg f < 2) = true := by
    simp [Array.isEmpty, Nat.ne_of_gt hnonempty, hdeg]
  unfold concreteFactorSquarefree Generated.Pass8VanHoeijPipeline.factorSquarefree
  rw [if_neg hguard]
  dsimp only
  split
  next fault hs =>
    right
    refine ⟨fault, rfl, ?_⟩
    unfold StrictFactorZZ.concreteSelectPrime Generated.StrictSelectPrime.__select_prime_raw_ir at hs
    rw [dif_neg hguard] at hs
    have hstart : (CheckedInt.constant (CheckedInt.neg32 1) (by decide)).toInt64.toUInt64 =
        (18446744073709551615 : UInt64) := by decide
    simp only [hstart] at hs
    let p : UInt64 := if mode then (18446744073709551615 : UInt64) - 58 else 2
    have hp : Nat.Prime p.toNat := by cases mode <;> simpa [p] using hinitial
    exact loop_error_origin engine provider f (get_deg f) (f[0]'hnonempty).2
      hcanonical (by omega) mode 3 fault
      { tried := 0, p := p, rng := initialRng, bestCount := 18446744073709551615, best := default }
      hp hs
  next sel hs =>
    left
    split
    · exact ⟨_, rfl⟩
    next hlarge =>
      have hc : 2 ≤ sel.factors.size := by
        simp only [Bool.or_eq_true, decide_eq_true_eq, not_or] at hlarge
        omega
      obtain ⟨hsel, hphys⟩ := StrictFactorZZ.concreteSelectPrime_success engine provider
        initialRng mode f hinitial hcanonical hnonempty hdegree (by omega) (by
          intro p _
          rw [SparsePolyZZ.front!, getElem!_pos f 0 hnonempty,
            sparsePolyZZ_leadingCoeff_eq_head f hcanonical hnonempty]) sel hs
      have hcount := (selected_count_le hsel).trans_lt hfits
      let hp := hsel.goodPrime.prime
      letI : Fact (Nat.Prime sel.prime.toNat) := ⟨hp⟩
      let c := provider.physical sel.prime hp
      obtain ⟨⟨hfull, hrecovery⟩, hready⟩ := hruntime sel hp hs hsel hphys hc
      obtain ⟨out, he, _⟩ := concrete_lllFactorize_succeeds c.dense c.mul rfl c.configured
        hphys hsel hc hcount hcanonical hnonempty (by omega) hfits hprimitive hpositive
        hready _ rfl hfull hrecovery
      exact ⟨out, he⟩

/-- The actual Pass 8 entry either returns a correct factorization or exhibits
a trace to a prime-iterator exception. No success assumption is needed. -/
theorem concreteFactorSquarefree_correct_or_exit {State : Type}
    (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine)
    (initialRng : State) (mode : Bool) (f : SparsePolyZZ)
    (hinitial : Nat.Prime (if mode then
      ((18446744073709551615 : UInt64) - 58).toNat else (2 : UInt64).toNat))
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hnonempty : 0 < f.size)
    (hdegree : 2 ≤ (SparsePolyZZ.toPoly f).natDegree)
    (hfits : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 31)
    (hprimitive : (SparsePolyZZ.toPoly f).IsPrimitive)
    (hpositive : (0 : Int) < (SparsePolyZZ.toPoly f).leadingCoeff)
    (hruntime : ∀ (sel : PrimeSelectionResult) (hp : Nat.Prime sel.prime.toNat),
      StrictFactorZZ.concreteSelectPrime engine provider initialRng f mode = .ok sel →
      SelectionCorrect (SparsePolyZZ.toPoly f) sel → SelectionPhysical sel →
      2 ≤ sel.factors.size →
      let candidate := provider.physical sel.prime hp
      RetryFeasible f sel ∧ ∀ target, StrictHensel.HenselLiftRuntimeReadiness candidate.dense
        StrictHensel.concreteDivmodTermination candidate.mul f sel.factors target) :
    let run := concreteFactorSquarefree engine provider initialRng mode f
      hinitial hcanonical hnonempty hdegree hfits
    (∃ output, run = .ok output ∧
      FactorZZCorrect (SparsePolyZZ.toPoly f) (output.toList.map SparsePolyZZ.toPoly)) ∨
    ∃ fault, run = .error fault ∧
      EnumerationExit (concreteTryCandidate engine provider f (get_deg f) (f[0]'hnonempty).2)
        mode fault 3 (if mode then (18446744073709551615 : UInt64) - 58 else 2) initialRng := by
  rcases concreteFactorSquarefree_outcome engine provider initialRng mode f
      hinitial hcanonical hnonempty hdegree hfits hprimitive hpositive hruntime with
    ⟨output, hrun⟩ | hexit
  · exact Or.inl ⟨output, hrun,
      Refinement.__factor_squarefree_primitive_ZZ_raw_ir_refines_FactorZZCorrect
        engine provider initialRng mode f hinitial
        (fun sel hp hs hc hphys hn => (hruntime sel hp hs hc hphys hn).2)
        hcanonical hprimitive hnonempty hdegree hfits output hrun⟩
  · exact Or.inr hexit

end Refinement.VanHoeijPass8Pipeline
