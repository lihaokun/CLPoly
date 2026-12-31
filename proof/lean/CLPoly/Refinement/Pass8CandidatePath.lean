import CLPoly.Refinement.Pass8FactorZpPath
import CLPoly.Refinement.Pass8SelectionPath

/-! Per-attempt evidence for prime selection. In particular losing candidates
run the same component loop as a candidate retained in the best slot. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements
open CLPoly.Math
open StrictSelectPrime Generated.StrictSelectPrime
open StrictFactorZp

def ComponentCalls {State : Type} (ops : CandidateRawOps State) (this : DenseUPolyZp)
    (groups : Array (SparsePolyZp × UInt64)) (i : Nat) (rng : State)
    (acc : Array SparsePolyZp) (out : Array SparsePolyZp × State) : Prop :=
  if h : i < groups.size then
    let item := groups[i]
    EDFCalls this item.1 ∧ ∃ next,
      ops.edf #[] item.1 item.2 rng = .ok next ∧
      ComponentCalls ops this groups (i+1) next.2 (appendFactorsLoop next.1 0 acc) out
  else (acc, rng) = out
termination_by groups.size - i
decreasing_by omega

theorem componentCalls {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (ops : CandidateRawOps State) (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (groups : Array (SparsePolyZp × UInt64))
    (ready : ∀ item ∈ groups.toList, StrictEDF.EDFEntryInvariant this item.1 item.2)
    (i : Nat) (rng : State) (acc : Array SparsePolyZp) (out : Array SparsePolyZp × State)
    (run : factorComponentsLoop ops groups i rng acc = .ok out) :
    ComponentCalls ops this groups i rng acc out := by
  rw [factorComponentsLoop] at run
  rw [ComponentCalls]
  by_cases h : i < groups.size
  · rw [dif_pos h] at run
    dsimp only at run
    rw [Array.set_getElem_self h] at run
    rw [dif_pos h]
    have inv := ready groups[i] (Array.getElem_mem_toList h)
    split at run
    · contradiction
    next next step =>
      exact ⟨edfStateCalls engine this ⟨#[], groups[i].1, groups[i].2, rng, inv⟩, next, step,
        componentCalls engine ops this groups ready (i+1) next.2
          (appendFactorsLoop next.1 0 acc) out run⟩
  · rw [dif_neg h] at run
    rw [dif_neg h]
    exact Except.ok.inj run
termination_by groups.size - i
decreasing_by omega

/-- An unsuccessful screening stops before makeMonic and leaves the RNG alone. -/
def ScreenedOut {State : Type} (ops : CandidateRawOps State) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (p : UInt64) : Prop :=
  ∃ v, ops.lcMod lc p = .ok v ∧
    if !ZZ.toBool v then True else
      ∃ raw, ops.polynomialMod f p = .ok raw ∧
        if raw.isEmpty || get_deg raw != deg then True else
          ∃ derivative, ops.derivative raw = .ok derivative ∧
            if derivative.isEmpty then True else
              ∃ g, ops.gcd raw derivative = .ok g ∧ get_deg g > (0 : Int64)

def CandidateParts {State : Type} (ops : CandidateRawOps State) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (p : UInt64) (rng : State) (result : CandidateResult State) : Prop :=
  match result with
  | .skip rng' => rng = rng' ∧ ScreenedOut ops f deg lc p
  | .factored monic factors rng' =>
    ∃ raw coeff groups, ops.polynomialMod f p = .ok raw ∧
      Generated.StrictDDF.Requirements.makeMonicHead raw ∧
      ops.makeMonic raw = .ok (coeff, monic) ∧ ops.ddf monic = .ok groups ∧
      factorComponentsLoop ops groups 0 rng #[] = .ok (factors, rng')

theorem candidateParts {State : Type} (ops : CandidateRawOps State) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (p : UInt64) (rng : State) (result : CandidateResult State)
    (run : tryCandidateRaw ops f deg lc p rng = .ok result) :
    CandidateParts ops f deg lc p rng result := by
  unfold tryCandidateRaw at run
  split at run
  · contradiction
  next v hv =>
    split at run
    next zero =>
      cases Except.ok.inj run
      exact ⟨rfl, v, hv, by rw [if_pos zero]; trivial⟩
    next nz =>
      split at run
      · contradiction
      next raw hr =>
        split at run
        next bad =>
          cases Except.ok.inj run
          exact ⟨rfl, v, hv, by rw [if_neg nz]; exact ⟨raw, hr, by rw [if_pos bad]; trivial⟩⟩
        next valid =>
          split at run
          · contradiction
          next deriv hd =>
            by_cases empty : deriv.isEmpty = true
            · rw [if_pos empty] at run
              cases Except.ok.inj run
              refine ⟨rfl, v, hv, ?_⟩
              rw [if_neg nz]
              refine ⟨raw, hr, ?_⟩
              rw [if_neg valid]
              exact ⟨deriv, hd, by rw [if_pos empty]; trivial⟩
            rw [if_neg empty] at run
            split at run
            · contradiction
            next g hg =>
              split at run
              next positive =>
                cases Except.ok.inj run
                refine ⟨rfl, v, hv, ?_⟩
                rw [if_neg nz]
                refine ⟨raw, hr, ?_⟩
                rw [if_neg valid]
                exact ⟨deriv, hd, by rw [if_neg empty]; exact ⟨g, hg, positive⟩⟩
              next =>
                have ne : 0 < raw.size := by
                  by_contra h
                  simp [Array.size_eq_zero_iff.mp (Nat.eq_zero_of_not_pos h)] at valid
                split at run
                · contradiction
                next pair make =>
                  dsimp only at run
                  split at run
                  · contradiction
                  next groups ddf =>
                    try dsimp only at run
                    split at run
                    · contradiction
                    next out components =>
                      cases Except.ok.inj run
                      exact ⟨raw, pair.1, groups, hr, ne, make, ddf, components⟩

def CandidateCalls {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (p : UInt64) (rng : State) (result : CandidateResult State) : Prop :=
  ∃ hp : Nat.Prime p.toNat,
    let physical := provider.physical p hp
    let ops := strictCandidateRawOps engine physical (provider.termination p hp)
    WordCalls physical.dense ∧ CandidateParts ops f deg lc p rng result ∧
    match result with
    | .skip _ => True
    | .factored monic factors rng' =>
      DDFEntryPath monic ∧ ∃ groups,
        Generated.StrictDDF.__ddf_Zp_raw_ir monic = .ok groups ∧
        ComponentCalls ops physical.dense groups 0 rng #[] (factors, rng')

theorem candidateCalls {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (p : UInt64) (rng : State) (result : CandidateResult State)
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (lead : ∀ q : UInt64, Nat.Prime q.toNat →
      (lc : ZMod q.toNat) = ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod q.toNat))
    (run : concreteTryCandidate engine provider f deg lc p rng = .ok result) :
    CandidateCalls engine provider f deg lc p rng result := by
  unfold concreteTryCandidate at run
  split at run
  case isFalse => contradiction
  next hp =>
    let physical := provider.physical p hp
    let ops := strictCandidateRawOps engine physical (provider.termination p hp)
    change tryCandidateRaw ops f deg lc p rng = .ok result at run
    have parts := candidateParts ops f deg lc p rng result run
    refine ⟨hp, wordCalls physical.dense physical.configured, parts, ?_⟩
    cases result with
    | skip => trivial
    | factored monic factors rng' =>
      letI : Fact (Nat.Prime p.toNat) := ⟨hp⟩
      have good := (tryCandidateRaw_factored_refines engine physical (provider.termination p hp)
        f deg lc rng rng' canonical bound (lead p hp) monic factors run).1.goodPrime
      obtain ⟨raw, coeff, groups, reduction, head, make, ddf, components⟩ := parts
      have modEq : polynomial_mod f p = raw := by
        change Generated.StrictPolynomialMod.polynomial_mod_raw_ir f p = .ok raw at reduction
        simpa [Generated.StrictPolynomialMod.polynomial_mod_raw_ir,
          StrictPolynomialMod.polynomialModLoop_eq_model] using reduction
      subst raw
      have ne : 0 < (polynomial_mod f p).size := head
      have canon := StrictPolynomialMod.polynomial_mod_canonical f p hp.pos canonical
      have semantic := StrictPolynomialMod.polynomial_mod_toPoly f p hp.pos
      obtain ⟨a, m, make', cm, hm, reconstruct, size, degree⟩ :=
        upolyMakeMonicIR_refines physical.dense _ canon ne
      change makeMonic (polynomial_mod f p) = .ok (coeff, monic) at make
      rw [StrictFactorZp.pass8_makeMonic_eq physical.dense _ canon ne, make'] at make
      obtain ⟨rfl, rfl⟩ := Prod.mk.inj (Except.ok.inj make)
      have sf : Squarefree (SparsePolyZp.toPoly p.toNat (polynomial_mod f p)) :=
        semantic.symm ▸ good.sqfree
      have hmne : 0 < m.size := by omega
      have rawBound : (SparsePolyZp.toPoly p.toNat (polynomial_mod f p)).natDegree < 2 ^ 62 := by
        rw [semantic]
        exact lt_of_le_of_lt Polynomial.natDegree_map_le bound
      have ready : DDFReady physical.dense m := by
        refine ⟨?_, cm, ?_, hm, ?_⟩
        · rw [getElem!_pos m 0 hmne]
          exact UInt64.toNat_inj.mp (cm.1 m[0] (Array.getElem_mem_toList hmne)).1
        · intro term mem
          exact lt_of_le_of_lt (StrictDDF.canonical_term_degree_le_natDegree _ m cm term mem)
            (degree.trans_lt rawBound)
        · exact sf.squarefree_of_dvd ⟨Polynomial.C (Zp.toZMod p.toNat a), by
            rw [mul_comm]; exact reconstruct⟩
      obtain ⟨actual, actualRun, _, valid⟩ := strictDDFCall_refines physical.dense m ready
      change Generated.StrictDDF.__ddf_Zp_raw_ir m = .ok groups at ddf
      have eq := Except.ok.inj (actualRun.symm.trans ddf)
      subst actual
      exact ⟨(ddfEntry physical.dense m cm ready.degreeBound hm ready.squarefree).1,
        groups, ddf, componentCalls engine ops physical.dense groups valid 0 rng #[] _ components⟩

/-- Every successful attempt is recorded before the best-count comparison.
Skips advance the prime iterator without consuming a factoring attempt. -/
def CandidateRounds {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (large : Bool) (s : LoopState State)
    (out : PrimeSelectionResult) : Prop :=
  if 3 ≤ s.tried then { s.best with irreducible := false } = out else
    ∃ attempt, concreteTryCandidate engine provider f deg lc s.p s.rng = .ok attempt ∧
      CandidateCalls engine provider f deg lc s.p s.rng attempt ∧
      match attempt with
      | .skip rng' =>
        ∃ p', ∃ _next : Generated.StrictPrimeEnumeration.nextPrimeRaw large s.p = .ok p',
          CandidateRounds engine provider f deg lc large { s with p := p', rng := rng' } out
      | .factored fp factors rng' =>
        if factors.size ≤ 1 then
          let kept := if factors.isEmpty then factors.push fp else factors
          { s.best with prime := s.p, factors := kept, irreducible := true } = out
        else
          ∃ p', Generated.StrictPrimeEnumeration.nextPrimeRaw large s.p = .ok p' ∧
            CandidateRounds engine provider f deg lc large {
              tried := s.tried + 1, p := p', rng := rng'
              bestCount := if factors.size < s.bestCount then factors.size else s.bestCount
              best := if factors.size < s.bestCount then
                { s.best with prime := s.p, factors := factors } else s.best } out
termination_by (3 - s.tried, Generated.StrictPrimeEnumeration.rank large s.p)
decreasing_by
  · exact Prod.Lex.right _ (Generated.StrictPrimeEnumeration.nextPrimeRaw_decreases _ _ _ _next)
  · exact Prod.Lex.left _ _ (by omega)

theorem candidateRounds {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (f : SparsePolyZZ)
    (deg : Int64) (lc : ZZ) (large : Bool) (s : LoopState State)
    (out : PrimeSelectionResult)
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (lead : ∀ q : UInt64, Nat.Prime q.toNat →
      (lc : ZMod q.toNat) = ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod q.toNat))
    (run : selectPrimeLoop (selectPrimeRawOps (concreteTryCandidate engine provider))
      (selectPrimeTermination (concreteTryCandidate engine provider)) f deg lc large 3 s = .ok out) :
    CandidateRounds engine provider f deg lc large s out := by
  rw [selectPrimeLoop.eq_1] at run
  rw [CandidateRounds]
  by_cases done : 3 ≤ s.tried
  · rw [dif_pos done] at run
    rw [if_pos done]
    exact Except.ok.inj run
  rw [dif_neg done] at run
  rw [if_neg done]
  split at run
  · contradiction
  next rng' attempt =>
    refine ⟨.skip rng', attempt, candidateCalls engine provider f deg lc s.p s.rng _
      canonical bound lead attempt, ?_⟩
    split at run
    · contradiction
    next p' hn =>
      exact ⟨p', hn, candidateRounds engine provider f deg lc large
        { s with p := p', rng := rng' } out canonical bound lead run⟩
  next fp factors rng' attempt =>
    refine ⟨.factored fp factors rng', attempt, candidateCalls engine provider f deg lc s.p s.rng _
      canonical bound lead attempt, ?_⟩
    dsimp only
    split at run
    next small => rw [if_pos small]; exact Except.ok.inj run
    next more =>
      rw [if_neg more]
      dsimp only at run
      split at run
      · contradiction
      next p' hn =>
        exact ⟨p', hn, candidateRounds engine provider f deg lc large _ out canonical bound lead run⟩
termination_by (3 - s.tried, Generated.StrictPrimeEnumeration.rank large s.p)
decreasing_by
  all_goals first
    | exact Prod.Lex.left _ _ (by omega)
    | apply Prod.Lex.right
      apply Generated.StrictPrimeEnumeration.nextPrimeRaw_decreases
      assumption

theorem selectionCandidates {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (rng : State) (large : Bool)
    (f : SparsePolyZZ) (out : PrimeSelectionResult)
    (canonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (bound : (SparsePolyZZ.toPoly f).natDegree < 2 ^ 62)
    (lead : ∀ q : UInt64, Nat.Prime q.toNat →
      ((SparsePolyZZ.front! f).2 : ZMod q.toNat) =
        ((SparsePolyZZ.toPoly f).leadingCoeff : ZMod q.toNat))
    (run : __select_prime_raw_ir (selectPrimeRawOps (concreteTryCandidate engine provider))
      (selectPrimeTermination (concreteTryCandidate engine provider)) rng large f = .ok out) :
    CandidateRounds engine provider f (get_deg f) (SparsePolyZZ.front! f).2 large
      { tried := 0, p := if large then (18446744073709551615 : UInt64) - 58 else 2,
        rng := rng, bestCount := 18446744073709551615, best := default } out := by
  have path := selectionPath (selectPrimeRawOps (concreteTryCandidate engine provider))
    (selectPrimeTermination (concreteTryCandidate engine provider)) rng large f
  unfold SelectionPath at path
  split at path
  · rw [run] at path
    contradiction
  · rw [path.2] at run
    exact candidateRounds engine provider f _ _ large _ out canonical bound lead run

end Refinement.Pass8Requirements
