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
  for degree in ([Int64.minValue, -1, 0, 1, 10] : List Int64) do
    match __upoly_random_raw_ir stream degree 0 [1, 4] with
    | .error .arithmeticDomain => pure ()
    | _ => throw (IO.userError s!"zero sampling bound accepted at degree {degree}")
  for degree in ([Int64.minValue, -1, 0] : List Int64) do
    match __upoly_random_raw_ir stream degree 5 [1, 4] with
    | .ok (#[], [1, 4]) => pure ()
    | _ => throw (IO.userError "empty sampler advanced its state")
  -- At p = 2, passing p - 1 as an exclusive bound would erase every 1.
  match __upoly_random_raw_ir stream 1 2 [1, 4] with
  | .ok (sample, remaining) =>
    unless sample.toList.map (fun (m, c) => (m.deg, c.val, c.prime)) == [(0, 1, 2)] &&
        remaining == [4] do
      throw (IO.userError "the characteristic-two sampler lost its upper endpoint")
  | .error _ => throw (IO.userError "the characteristic-two sampler failed")
  -- Only the executable test harness erases split proofs. Both cases
  -- evaluate the real generated entry and build traces on demand.
  let runEntry := fun (ops : EDFRawOps (List UInt64)) (f : SparsePolyZp)
      (rng : List UInt64) (hv : ops.EntryInvariant f 1) =>
    __edf_Zp_raw_ir ops
      { splitStep := unsafeCast Unit.unit }
      { retryTrace := fun g d state _ _ _ => EDFRuntime.buildRetryTrace ops g d state }
      #[] f 1 rng hv
  -- X at d = 1 is a leaf. A stray retry would fail immediately.
  let leafOps := { EDFRuntime.ops stream with random := fun _ _ _ => .error .arithmeticDomain }
  let x := poly [(1, 1)]
  match runEntry leafOps x [4] trivial with
  | .ok (#[g], [4]) =>
    unless g.toList.map (fun (m, c) => (m.deg, c.val, c.prime)) == [(1, 1, 5)] do
      throw (IO.userError "EDF changed its monic leaf")
    IO.println "PASS: EDF degree-one leaf bypasses retry"
  | _ => throw (IO.userError "EDF leaf changed the RNG or result length")
  let ops := EDFRuntime.ops stream
  let trace := EDFRuntime.buildRetryTrace ops input 1 draws
  match trace with
  | .empty _ _ _ _ _ (.failed _ _ _ _ _ _ _ _ _ (.success ..)) => pure ()
  | _ => throw (IO.userError "expected empty, failed, successful root attempts")
  match runEntry ops input draws trivial with
  | .error _ => throw (IO.userError "Strict EDF rejected the scripted execution")
  | .ok (output, remaining) =>
    let coefficients := fun (f : SparsePolyZp) =>
      f.toList.map fun (m, c) => (m.deg, c.val, c.prime)
    unless output.toList.map coefficients == expected.toList.map coefficients && remaining == [4] do
      throw (IO.userError s!"unexpected ordered factors or remaining draws: {repr (output.toList.map coefficients, remaining)}")
    IO.println "PASS: EDF empty/failed/successful retries and left-to-right RNG threading"

-- CI runs this case in its own process. A deterministic fault never advances
-- the RNG and cannot be retried to obtain a successful trace.
unsafe def runFault : IO Unit := do
  let broken := { EDFRuntime.ops stream with random := fun _ _ _ => .error .arithmeticDomain }
  match EDFRuntime.buildRetryTrace broken input 1 draws with
  | .empty .. => throw (IO.userError "fault became empty")
  | .failed .. => throw (IO.userError "fault became a failed draw")
  | .success .. => throw (IO.userError "fault became a successful draw")

end B2B.TestEDFIdealRandom

unsafe def main (args : List String) : IO Unit :=
  if args == ["--fault"] then B2B.TestEDFIdealRandom.runFault
  else B2B.TestEDFIdealRandom.run
