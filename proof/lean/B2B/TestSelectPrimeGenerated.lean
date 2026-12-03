import CLPoly.Generated.StrictSelectPrime
import CLPoly.Generated.StrictPrimeEnumeration

/-! Exercise the generated entry, candidate body, and both inner loops.
Run with `lake env lean --run B2B/TestSelectPrimeGenerated.lean`. -/

open Generated.StrictSelectPrime Generated.StrictPrimeEnumeration

private def exampleInput : SparsePolyZZ := #[(⟨2⟩, 1), (⟨0⟩, 1)]

private def candidateOps (exitEarly : Bool) : CandidateRawOps Nat where
  lcMod _ p := .ok (if p == 2 then 0 else 1)
  polynomialMod _ p := .ok #[(⟨2⟩, ⟨1, p⟩)]
  derivative f := .ok #[(⟨1⟩, f[0]!.2)]
  gcd f _ := .ok #[(⟨0⟩, f[0]!.2)]
  makeMonic := makeMonic
  ddf f := .ok #[(f, 1), (f, 2)]
  edf _ f d rng :=
    let p := f[0]!.2.prime
    let before := if p == 3 then 0 else if p == 5 then 2 else 4
    if rng != before + (d.toNat - 1) then .error .assertionFailure
    else .ok ((if exitEarly && p == 7 && d == 2 then #[] else #[f]), rng + 1)

private def searchOps (exitEarly : Bool) : SelectPrimeRawOps Nat where
  nextPrime large p :=
    -- After the early return there must not be another enumeration call.
    if exitEarly && p == 7 then .error .assertionFailure else nextPrimeRaw large p
  tryCandidate := tryCandidateRaw (candidateOps exitEarly)

private def termination (exitEarly : Bool) : PrimeEnumerationTermination (searchOps exitEarly) where
  rank := rank
  next_decreases := by
    intro large p next hnext
    change (if exitEarly && p == 7 then .error .assertionFailure else nextPrimeRaw large p) =
      .ok next at hnext
    split at hnext
    · contradiction
    · exact nextPrimeRaw_decreases large p next hnext

private def checkSelection (exitEarly : Bool) (prime : UInt64) (count : Nat) : IO Unit := do
  match __select_prime_raw_ir (searchOps exitEarly) (termination exitEarly) 0 false exampleInput with
  | .error _ => throw (IO.userError "unexpected enumeration or candidate RNG state")
  | .ok selection =>
    unless selection.prime == prime && selection.factors.size == count &&
        selection.irreducible == exitEarly do
      throw (IO.userError s!"unexpected selection: {selection.prime}, {selection.factors.size}, {selection.irreducible}")

def main : IO Unit := do
  checkSelection false 3 2
  checkSelection true 7 1
  match nextPrimeRaw true 2, nextPrimeRaw false 18446744073709551615 with
  | .error .arithmeticDomain, .error .arithmeticOverflow => pure ()
  | _, _ => throw (IO.userError "prime enumeration did not propagate the boundary errors")
  IO.println "PASS: skip does not count, ties keep the first prime, early return and boundary faults"
