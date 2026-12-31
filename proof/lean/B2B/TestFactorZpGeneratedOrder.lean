import CLPoly.Refinement.FactorZp

/-! Regression for the generated outer and middle loops and their sort call.
Run with `lake env lean --run B2B/TestFactorZpGeneratedOrder.lean`. -/

open Generated.StrictFactorZp

private def degreeTwo : SparsePolyZp := #[(⟨2⟩, ⟨1, 5⟩)]
private def degreeOne : SparsePolyZp := #[(⟨1⟩, ⟨1, 5⟩)]

-- Identity is a permutation, but it cannot satisfy the new order contract.
example : ¬ Refinement.StrictFactorZp.FactorDegreeOrdered
    #[(degreeTwo, 3), (degreeOne, 7)] := by
  unfold Refinement.StrictFactorZp.FactorDegreeOrdered
  decide

private def ops : FactorZpRawOps Nat where
  makeMonic f := .ok (⟨1, 5⟩, f)
  squarefree _ := .ok #[(degreeTwo, 3), (degreeOne, 7)]
  ddf f := .ok #[(f, 1), (f, 2)]
  edf _ f d rng :=
    -- The second outer iteration must receive the state after both inner calls.
    if rng == (if get_deg f == 2 then 0 else 2) + d.toNat - 1 then
      .ok ((if d == 1 then #[f] else #[]), rng + 1)
    else .error .assertionFailure

def main : IO Unit := do
  let constant : SparsePolyZp := #[(⟨0⟩, ⟨3, 5⟩)]
  match __factor_Zp_raw_ir { ops with makeMonic := fun _ => .error .assertionFailure } 0 constant with
  | .ok (lc, factors) =>
    unless lc.val == 3 && factors.isEmpty do
      throw (IO.userError "FactorZp returned the wrong constant result")
  | .error _ => throw (IO.userError "FactorZp called make-monic on a constant")
  match __factor_Zp_raw_ir ops 0 degreeTwo with
  | .error _ => throw (IO.userError "FactorZp did not thread RNG through both loops")
  | .ok (_, factors) =>
    unless factors.toList.map (fun (f, multiplicity) => (get_deg f, multiplicity)) ==
        [(1, 7), (2, 3)] do
      throw (IO.userError "FactorZp did not sort the actual accumulator by degree")
    IO.println "PASS: generated FactorZp threads RNG and sorts the accumulated factors"
