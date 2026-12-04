import B2B.EDFRuntime

/-! Run the actual Strict EDF entry with a scripted coefficient stream.
Run with `lake env lean --run B2B/TestEDFIdealRandom.lean` from proof/lean.
This tests sampled execution, not MT19937 or the Pass 8 random binding. -/
namespace B2B.TestEDFIdealRandom

open Generated.StrictEDF

private def stream : RandomEngine (List UInt64) where
  nextAdvance
    | [], _ => (0, [])
    | draw :: rest, upper => (draw % upper, rest)
  nextLt := by
    intro state upper hupper
    cases state with
    | nil => exact hupper
    | cons draw rest =>
      change draw % upper < upper
      simp only [UInt64.lt_iff_toNat_lt, UInt64.toNat_mod] at *
      exact Nat.mod_lt _ hupper

private def poly (terms : List (Nat × UInt64)) : SparsePolyZp :=
  terms.toArray.map fun (degree, coefficient) => (⟨degree⟩, ⟨coefficient, 5⟩)

-- X(X-1)(X-2)(X-3). Draws are in descending coefficient order.
private def input : SparsePolyZp := poly [(4, 1), (3, 4), (2, 1), (1, 4)]

private def draws : List UInt64 :=
  [0, 0, 0, 0,  -- zero: retry without a candidate
   0, 0, 0, 1,  -- one: gcd is the whole polynomial
   0, 0, 1, 3,  -- X-2: split into roots {1,3} and {0,2}
   1, 1,        -- X+1 selects root 3 in the left child, but root 0 in the right
   1, 2,        -- X+2 selects root 2 in the right child
   4]           -- sentinel: neither child may consume it

private def expected : Array SparsePolyZp :=
  #[poly [(1, 1), (0, 2)], poly [(1, 1), (0, 4)],
    poly [(1, 1), (0, 3)], poly [(1, 1)]]

unsafe def run : IO Unit := do
  -- At p = 2, passing p - 1 as an exclusive bound would erase every 1.
  match __upoly_random_raw_ir stream 1 2 [1, 4] with
  | .ok (sample, remaining) =>
    unless sample.toList.map (fun (m, c) => (m.deg, c.val, c.prime)) == [(0, 1, 2)] &&
        remaining == [4] do
      throw (IO.userError "the characteristic-two sampler lost its upper endpoint")
  | .error _ => throw (IO.userError "the characteristic-two sampler failed")
  let ops := EDFRuntime.ops stream
  let trace := EDFRuntime.buildRetryTrace ops input 1 draws
  match trace with
  | .empty _ _ _ _ _ (.failed _ _ _ _ _ _ _ _ _ (.success ..)) => pure ()
  | _ => throw (IO.userError "expected empty, failed, successful root attempts")
  -- Proofs are erased here exactly as in the regular B2B runtime. The trace
  -- builder must run the selected sampler and candidate to obtain its values.
  let run := __edf_Zp_raw_ir ops
    { splitStep := unsafeCast Unit.unit }
    { retryTrace := fun f d rng _ => EDFRuntime.buildRetryTrace ops f d rng }
    #[] input 1 draws trivial
  match run with
  | .error _ => throw (IO.userError "Strict EDF rejected the scripted execution")
  | .ok (output, remaining) =>
    let coefficients := fun (f : SparsePolyZp) =>
      f.toList.map fun (m, c) => (m.deg, c.val, c.prime)
    unless output.toList.map coefficients == expected.toList.map coefficients && remaining == [4] do
      throw (IO.userError s!"unexpected ordered factors or remaining draws: {repr (output.toList.map coefficients, remaining)}")
    IO.println "PASS: EDF empty/failed/successful retries and left-to-right RNG threading"

end B2B.TestEDFIdealRandom

unsafe def main : IO Unit := B2B.TestEDFIdealRandom.run
