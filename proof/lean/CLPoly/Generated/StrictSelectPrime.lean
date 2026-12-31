-- Auto-generated strict raw C++ control flow for `__select_prime`.
import CLPoly.Generated.StrictFactorZp
import CLPoly.CheckedInt

set_option autoImplicit false

namespace Generated.StrictSelectPrime

/-- Result of executing the concrete body for one candidate prime. -/
inductive CandidateResult (State : Type) where
  | skip (rng : State)
  | factored (fp : SparsePolyZp) (factors : Array SparsePolyZp) (rng : State)

/-- Concrete callees in one C++ candidate attempt. -/
structure CandidateRawOps (State : Type) where
  lcMod : ZZ → UInt64 → RawExec ZZ
  polynomialMod : SparsePolyZZ → UInt64 → RawExec SparsePolyZp
  derivative : SparsePolyZp → RawExec SparsePolyZp
  gcd : SparsePolyZp → SparsePolyZp → RawExec SparsePolyZp
  makeMonic : SparsePolyZp → RawExec (Zp × SparsePolyZp)
  ddf : SparsePolyZp → RawExec (Array (SparsePolyZp × UInt64))
  edf : Array SparsePolyZp → SparsePolyZp → UInt64 → State →
    RawExec (Array SparsePolyZp × State)

/-- Bind the source call to the generated make-monic entry. -/
def makeMonic (input : SparsePolyZp) : RawExec (Zp × SparsePolyZp) :=
  if live : 0 < input.size then .ok (Generated.StrictDDF.__upoly_make_monic_ir input live)
  else .error .assertionFailure

def _loop___select_prime_upoly_0_ir (__rangefor_idx_1_2 : Nat) (__rangefor_cont_1_2 : Array SparsePolyZp) (irr_factors_3 : Array SparsePolyZp) : (Int64 × Array SparsePolyZp × Array SparsePolyZp) :=
  if live : (__rangefor_idx_1_2 < (Array.size __rangefor_cont_1_2)) then
    let hi_1 : SparsePolyZp /- ref residual -/ := (__rangefor_cont_1_2[__rangefor_idx_1_2]'live)
    let irr_factors_4 : Array SparsePolyZp := (Array.push irr_factors_3 (id hi_1))
    let __rangefor_cont_1_3 : Array SparsePolyZp := (Array.set __rangefor_cont_1_2 __rangefor_idx_1_2 hi_1 live)
    let __rangefor_idx_1_3 : Nat := (__rangefor_idx_1_2 + (1 : Nat))
    _loop___select_prime_upoly_0_ir __rangefor_idx_1_3 __rangefor_cont_1_3 irr_factors_4
  else
    ((0 : Int64), __rangefor_cont_1_2, irr_factors_3)
termination_by Array.size __rangefor_cont_1_2 - __rangefor_idx_1_2

/-- The source range-for returns the buffer and the appended factors. -/
def appendFactorsLoop (source : Array SparsePolyZp) (index : Nat)
    (result : Array SparsePolyZp) : Array SparsePolyZp :=
  (_loop___select_prime_upoly_0_ir index source result).2.2

def factorComponentsLoop {State : Type} (ops : CandidateRawOps State)
    (__rangefor_cont_0_2 : Array (SparsePolyZp × UInt64)) (__rangefor_idx_0_2 : Nat)
    (rng_4 : State) (irr_factors_2 : Array SparsePolyZp) :
    RawExec (Array SparsePolyZp × State) :=
  if live : (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_2)) then
    let __decomp_1 : (SparsePolyZp × UInt64) /- ref residual -/ := (__rangefor_cont_0_2[__rangefor_idx_0_2]'live)
    let gk_1 : SparsePolyZp := __decomp_1.fst
    let dk_1 : UInt64 := __decomp_1.snd
    let edf_out_1 : Array SparsePolyZp := (#[])
    match ops.edf edf_out_1 gk_1 dk_1 rng_4 with
    | .error fault => .error fault
    | .ok __refret_1_1 =>
      let edf_out_2 : Array SparsePolyZp := __refret_1_1.fst
      let rng_5 : State := __refret_1_1.snd
      let __rangefor_cont_1_1 : Array SparsePolyZp := edf_out_2
      let __rangefor_idx_1_1 : Nat := (0 : Nat)
      let __loop_ret___select_prime_upoly_0_1 : (Int64 × Array SparsePolyZp × Array SparsePolyZp) := (_loop___select_prime_upoly_0_ir __rangefor_idx_1_1 __rangefor_cont_1_1 irr_factors_2)
      let __rangefor_cont_1_2 : Array SparsePolyZp := __loop_ret___select_prime_upoly_0_1.2.1
      let irr_factors_3 : Array SparsePolyZp := __loop_ret___select_prime_upoly_0_1.2.2
      let _edf_out_3 : Array SparsePolyZp := __rangefor_cont_1_2
      let __decomp_2 := (gk_1, dk_1)
      let __rangefor_cont_0_3 : Array (SparsePolyZp × UInt64) := (Array.set __rangefor_cont_0_2 __rangefor_idx_0_2 __decomp_2 live)
      let __rangefor_idx_0_3 : Nat := (__rangefor_idx_0_2 + (1 : Nat))
      factorComponentsLoop ops __rangefor_cont_0_3 __rangefor_idx_0_3 rng_5 irr_factors_3
  else
    .ok (irr_factors_2, rng_4)
termination_by Array.size __rangefor_cont_0_2 - __rangefor_idx_0_2
decreasing_by simp only [Array.size_set]; omega

def tryCandidateRaw {State : Type} (ops : CandidateRawOps State)
    (f : SparsePolyZZ) (deg_f_1 : Int64) (lc_f_1 : ZZ) (p_2 : UInt64)
    (rng_2 : State) : RawExec (CandidateResult State) :=
  match ops.lcMod lc_f_1 p_2 with
  | .error fault => .error fault
  | .ok lc_mod_2 =>
    if (! (ZZ.toBool lc_mod_2)) then
      .ok (.skip rng_2)
  else
    match ops.polynomialMod f p_2 with
    | .error fault => .error fault
    | .ok fp_1 =>
      if ((Array.isEmpty fp_1) || ((get_deg fp_1) != deg_f_1)) then
        .ok (.skip rng_2)
    else
      match ops.derivative fp_1 with
      | .error fault => .error fault
      | .ok fp_deriv_1 =>
        if (Array.isEmpty fp_deriv_1) then
          .ok (.skip rng_2)
      else
        match ops.gcd fp_1 fp_deriv_1 with
        | .error fault => .error fault
        | .ok g_1 =>
          if ((get_deg g_1) > (0 : Int64)) then
            .ok (.skip rng_2)
        else
          match ops.makeMonic fp_1 with
          | .error fault => .error fault
          | .ok __refret_0_1 =>
            let fp_2 : SparsePolyZp := __refret_0_1.snd
            match ops.ddf fp_2 with
            | .error fault => .error fault
            | .ok ddf_1 =>
              let irr_factors_1 : Array SparsePolyZp := (#[])
              let __rangefor_cont_0_1 : Array (SparsePolyZp × UInt64) := ddf_1
              let __rangefor_idx_0_1 : Nat := (0 : Nat)
              match factorComponentsLoop ops __rangefor_cont_0_1 __rangefor_idx_0_1 rng_2 irr_factors_1 with
              | .error fault => .error fault
              | .ok __loop_ret___select_prime_upoly_1_1 =>
                let irr_factors_2 : Array SparsePolyZp := __loop_ret___select_prime_upoly_1_1.1
                let rng_4 : State := __loop_ret___select_prime_upoly_1_1.2
                .ok (.factored fp_2 irr_factors_2 rng_4)

/-- Raw C++ boundaries used by prime enumeration.  `tryCandidate` is refined
separately through modular reduction, GCD, make-monic, strict DDF and strict
EDF; it is not permitted to return an L2 proposition or witness. -/
structure SelectPrimeRawOps (State : Type) where
  nextPrime : Bool → UInt64 → RawExec UInt64
  tryCandidate : SparsePolyZZ → Int64 → ZZ → UInt64 → State →
    RawExec (CandidateResult State)

/-- Termination certificate for the source prime iterator.  This is a
well-founded relation on successive machine primes, not a fuel counter. -/
structure PrimeEnumerationTermination {State : Type}
    (ops : SelectPrimeRawOps State) where
  rank : Bool → UInt64 → Nat
  next_decreases : ∀ useLargePrime p p',
    ops.nextPrime useLargePrime p = .ok p' →
      rank useLargePrime p' < rank useLargePrime p

/-- Concrete mutable variables carried by the generated prime-search loop.
This is public so the refinement proof can state its prime and best-candidate
invariants without replacing the generated control flow. -/
structure LoopState (State : Type) where
  tried : Nat
  p : UInt64
  rng : State
  bestCount : Nat
  best : PrimeSelectionResult

/-- Strict lowering of the C++ candidate loop.  The lexicographic measure
first decreases when a valid candidate is counted and otherwise follows the
well-founded machine-prime iterator. -/
def selectPrimeLoop {State : Type} (ops : SelectPrimeRawOps State)
    (termination : PrimeEnumerationTermination ops) (f : SparsePolyZZ)
    (degF : Int64) (lcF : ZZ) (useLargePrime : Bool) (maxTries : Nat)
    (state : LoopState State) : RawExec PrimeSelectionResult :=
  if hdone : maxTries ≤ state.tried then
    .ok { state.best with irreducible := false }
  else
    match ops.tryCandidate f degF lcF state.p state.rng with
    | .error fault => .error fault
    | .ok (.skip rng') =>
      match hnext : ops.nextPrime useLargePrime state.p with
      | .error fault => .error fault
      | .ok p' => selectPrimeLoop ops termination f degF lcF useLargePrime maxTries
          { state with p := p', rng := rng' }
    | .ok (.factored fp factors rng') =>
      if factors.size <= (1 : Nat) then
        let factors' := if factors.isEmpty then factors.push fp else factors
        .ok { state.best with prime := state.p, factors := factors', irreducible := true }
      else
        let best := if factors.size < state.bestCount then
          let best_11 := { state.best with prime := state.p }
          { best_11 with factors := (id factors) }
        else state.best
        let bestCount := if factors.size < state.bestCount then factors.size else state.bestCount
        match hnext : ops.nextPrime useLargePrime state.p with
        | .error fault => .error fault
        | .ok p' => selectPrimeLoop ops termination f degF lcF useLargePrime maxTries
            { tried := state.tried + 1
              p := p'
              rng := rng'
              bestCount := bestCount
              best := best }
termination_by (maxTries - state.tried,
  termination.rank useLargePrime state.p)
decreasing_by
  · exact Prod.Lex.right _ (termination.next_decreases _ _ _ hnext)
  · exact Prod.Lex.left _ _ (by omega)

def __select_prime_raw_ir {State : Type} (ops : SelectPrimeRawOps State)
    (termination : PrimeEnumerationTermination ops) (initialRng : State)
    (use_large_prime : Bool) (f : SparsePolyZZ) : RawExec PrimeSelectionResult :=
  if invalid : f.isEmpty || get_deg f < 2 then .error .assertionFailure
  else
    have live : 0 < f.size := by
      by_contra h
      have he := Array.eq_empty_of_size_eq_zero (Nat.eq_zero_of_not_pos h)
      simp [he] at invalid
    let lc_f_1 : ZZ := (f[0]'live).snd
    let best_1 : PrimeSelectionResult := ((default : PrimeSelectionResult))
    let best_2 : PrimeSelectionResult := { best_1 with prime := (0 : UInt64) }
    let best_3 : PrimeSelectionResult := { best_2 with irreducible := false }
    let best_count_1 : Nat := (18446744073709551615 : Nat)
    let deg_f_1 : Int64 := (get_deg f)
    let max_tries_1 : Nat := (3 : Nat)
    let rng_1 : State := initialRng
    let p_1 : UInt64 := (if use_large_prime then ((CheckedInt.constant (CheckedInt.neg32 1) (by decide)).toInt64.toUInt64 - 58) else (2 : UInt64))
    let tried_1 : Nat := (0 : Nat)
    selectPrimeLoop ops termination f deg_f_1 lc_f_1 use_large_prime max_tries_1
      { tried := tried_1, p := p_1, rng := rng_1, bestCount := best_count_1, best := best_3 }

end Generated.StrictSelectPrime
