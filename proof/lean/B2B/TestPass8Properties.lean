import B2B.StrictRuntime
import CLPoly.Refinement.Hensel.Step
import CLPoly.Generated.Pass8VanHoeijPipeline

/-! Deterministic differential tests against the dense word implementation. -/

example : CheckedInt.positiveDiv (-3) 2 (by decide) = -1 := by decide

example : Generated.StrictHensel.__mignotte_bound_upoly_raw_ir #[(⟨2^63⟩, 1)] =
    .error .arithmeticOverflow := by rfl

example : ¬ Refinement.StrictHensel.ProductDegreesFit
    #[(⟨2^63 - 1⟩, 1)] #[(⟨1⟩, 1)] := by
  simp [Refinement.StrictHensel.ProductDegreesFit]

private def checkTerm (ctx : DenseUPolyZp) (hmod : ctx._p ≠ 0) (degree : Nat) (value : UInt64) : IO Unit := do
  let f : SparsePolyZp := #[(⟨degree⟩, ⟨value, ctx._p⟩)]
  let actual := SparsePolyZp.derivative f
  let word := Refinement.StrictSquarefreeZp.derivativeIR ctx hmod f
  let observe := fun (a : SparsePolyZp) =>
    a.toList.map fun (m, c) => (m.deg, c.val, c.prime)
  unless observe actual == observe word do
    throw (IO.userError s!"derivative mismatch: p={ctx._p}, degree={degree}, value={value}")
  if degree % ctx._p.toNat == 0 && !actual.isEmpty then
    throw (IO.userError "zero term survived reduction")

-- Use unbounded arithmetic and explicit word truncation, independently of Rng.step.
private def referenceStep (seed : UInt64) : UInt64 :=
  let n := seed.toNat
  let a := (n ^^^ (n * 2^13)) % 2^64
  let b := a ^^^ (a / 2^7)
  ((b ^^^ (b * 2^17)) % 2^64).toUInt64

private def checkMulti (ctx : DenseUPolyZp) (hp : ctx._p ≠ 0) (seed : Nat) : IO Unit := do
  let p := ctx._p.toNat
  let mut terms : SparsePolyZp := #[]
  let mut expected : List (Nat × UInt64 × UInt64) := []
  for i in [:8] do
    let d := (7 - i) * (1 + seed % 13)
    let c := 1 + (seed + i * 29) % (p - 1)
    terms := terms.push (⟨d⟩, ⟨c.toUInt64, ctx._p⟩)
    let v := (c * d) % p
    if v != 0 then expected := (d - 1, v.toUInt64, ctx._p) :: expected
  for result in [SparsePolyZp.derivative terms,
                 Refinement.StrictSquarefreeZp.derivativeIR ctx hp terms] do
    let obs := result.toList.map fun (m, c) => (m.deg, c.val, c.prime)
    unless obs == expected.reverse do
      throw (IO.userError s!"multi-term derivative mismatch: p={p}, seed={seed}")

private def bounds {α : Type} (name : String) (run : RawExec α) (region index : Nat) : IO Unit := do
  match run with
  | .error (.outOfBounds r i) =>
      unless r == region && i == index do
        throw (IO.userError s!"{name}: wrong fault ({r}, {i})")
  | _ => throw (IO.userError s!"{name}: expected a bounds fault")

-- Vary the failing index and keep all preceding operands in range.
open Generated.StrictRecombine in
private def checkRecombineBounds (n : Nat) : IO Unit := do
  let row : Array ZZ := Array.replicate (n+1) 0
  let rows := Array.replicate (n+1) row
  let mu := zeroQQMatrix (n+2) (n+1)
  let candidate := #[n.toInt32]
  bounds "matrix left" (swapMatrixRows #[] n 0) 0 n
  bounds "matrix right" (swapMatrixRows rows 0 (n+1)) 0 (n+1)
  bounds "target M" (subtractMatrixRows #[] rows n 0 1) 0 n
  bounds "source M" (subtractMatrixRows rows rows 0 (n+1) 1) 0 (n+1)
  bounds "target U" (subtractMatrixRows rows #[] n 0 1) 2 n
  bounds "source U" (subtractMatrixRows (rows.push row) rows 0 (n+1) 1) 2 (n+1)
  bounds "target M column" (subtractRowsLoop #[] row row row 1 (n+1) n #[] #[]) 14 n
  bounds "source M column" (subtractRowsLoop row #[] row row 1 (n+1) n #[] #[]) 13 n
  bounds "target U column" (subtractRowsLoop row row #[] row 1 (n+1) n #[] #[]) 16 n
  bounds "source U column" (subtractRowsLoop row row row #[] 1 (n+1) n #[] #[]) 15 n
  bounds "dot" (dotRowsLoop row #[] n 0) 12 n
  bounds "mu row" (gramNormLoop #[] #[] (n+1) n 0) 4 (n+1)
  bounds "mu column" (gramNormLoop (zeroQQMatrix (n+2) n) #[] (n+1) n 0) 5 n
  bounds "norm" (gramNormLoop mu #[] (n+1) n 0) 6 n
  bounds "selected row" (candidateColumnsEqual #[] #[n] 0 0 0) 2 n
  bounds "left column" (candidateColumnsEqual rows #[n] (n+1) 0 0) 3 (n+1)
  bounds "right column" (candidateColumnsEqual rows #[n] 0 (n+1) 0) 3 (n+1)
  bounds "inner class" (assignCandidateClass rows #[] 0 (n+1) 0 n #[]) 17 n
  bounds "outer class" (partitionCandidateColumns rows #[] (n+1) n 0 #[]) 17 n
  bounds "result class" (collectCandidateClasses #[some n] 0 #[]) 18 n
  bounds "availability" (candidateAvailableLoop candidate #[] 0) 10 n
  bounds "mark" (markConsumedLoop candidate 0 #[]) 10 n
  bounds "constant" (selectedConstantProductLoop #[n] #[] 0 1) 11 n
  bounds "product" (trialProductLoop {} candidate #[] 5 0 #[]) 11 n
  bounds "CLD data" (fillCldDataRowLoop (Array.replicate (n+1) #[]) 0 n #[]) 1 n
  bounds "singleton" (Generated.StrictVanHoeij.singletonGroupsLoop (n+1).toInt32 n.toInt32 #[]) 7 n

open Generated in
private def checkBounds : IO Unit := do
  bounds "empty dividend" (StrictRecombine.validateCandidatesLoop ⟨{}⟩ #[#[0]] 0 #[] 5
    #[] #[] #[false] 2) 20 0
  for n in [:16] do
    checkRecombineBounds n
    let xs : Array SparsePolyZZ := Array.replicate n #[]
    let flags := Array.replicate (n+1) true
    let active := Array.replicate n (0 : Int32)
    let matrix := Array.replicate n (Array.replicate n (0 : ZZ))
    let short := matrix.push (Array.replicate n 0)
    bounds "active" (StrictRecombine.gatherActiveLoop #[n.toInt32] xs 0 #[]) 8 n
    bounds "consume" (StrictRecombine.removeConsumedLoop flags (n+1) active) 9 n
    bounds "mask" (StrictRecombine.removeConsumedLoop #[] (n+1) active) 10 n
    bounds "leading" (StrictRecombine.selectedLeadingProductLoop #[n] xs 0 1) 11 n
    bounds "swap left" (StrictRecombine.swapQQRows #[] n 0) 4 n
    bounds "swap right" (StrictRecombine.swapQQRows #[#[]] 0 (n+1)) 4 (n+1)
    bounds "combination" (StrictRecombine.removeCombinationLoop #[n] 1 xs) 9 n
    bounds "candidate" (StrictRecombine.removeCombinationLoop #[] (n+1) xs) 19 n
    bounds "partition" (StrictVanHoeij.partitionProductLoop #[n.toInt32] xs 5 0 #[] 0) 8 n
    bounds "CLD row" (StrictVanHoeij.fillCldColumnLoop (xs.push #[]) 0 n n matrix) 0 n
    bounds "CLD column" (StrictVanHoeij.fillCldColumnLoop (xs.push #[]) 0 n n short) 1 n
    if h : n+1 < 2^31 then
      bounds "Pass8 row" (Pass8VanHoeijPipeline.diagonalRun 1 (n+1) n matrix h) 0 n
      bounds "Pass8 column" (Pass8VanHoeijPipeline.diagonalRun 1 (n+1) n short h) 1 n
  bounds "normalize" (StrictHensel.__hensel_normalize_result_raw_ir #[#[]] 5) 0 0
  bounds "input" (StrictHensel.__hensel_adjust_first_factor_raw_ir #[] #[] 5) 0 0
  bounds "first factor" (StrictHensel.__hensel_adjust_first_factor_raw_ir #[(⟨0⟩, 1)] #[] 5) 1 0

unsafe def main : IO Unit := do
  checkBounds
  -- Faults carry the logical region, then the failing offset.
  match Generated.StrictRecombine.setInitialDiagonalLoop 1 4 3 #[] with
  | .error (.outOfBounds 0 3) => pure ()
  | _ => throw (IO.userError "wrong matrix row fault")
  match Generated.StrictRecombine.setInitialDiagonalLoop 1 2 1 #[#[], #[]] with
  | .error (.outOfBounds 1 1) => pure ()
  | _ => throw (IO.userError "wrong matrix column fault")
  let mut state : UInt64 := 20261216
  for p in ([2, 5, 4294967291, 18446744073709551557] : List UInt64) do
    if hp : p = 0 then throw (IO.userError "zero modulus") else
      let ctx := B2B.StrictRuntime.denseContext p hp
      for d in [0, 1, 2, 2^31-1, 2^63-1, p.toNat, 2^64-1] do
        checkTerm ctx hp d (p - 1)
      for _ in [:256] do
        let (value, next) := edfDrawBelow state p
        let expected := referenceStep state
        unless value == expected % p && next == expected do
          throw (IO.userError "invalid bounded draw or state transition")
        state := referenceStep next
        checkMulti ctx hp state.toNat
        checkTerm ctx hp (state.toNat % 2^63) (1 + value % (p - 1))
  IO.println "PASS: 1052 monomials, 1024 multi-term derivatives, 1024 draws and bounds faults in all 21 logical regions"
