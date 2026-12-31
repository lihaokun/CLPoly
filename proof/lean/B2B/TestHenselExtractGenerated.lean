import CLPoly.Generated.StrictHensel

/-! Run with `lake env lean --run B2B/TestHenselExtractGenerated.lean`. -/

open Generated.StrictHensel

private def constant (coefficient : Int) : SparsePolyZZ :=
  #[(⟨0⟩, coefficient)]

private def leaf (index : Nat) : HenselLiftTree := .node index none none

private def check (leftIndex rightIndex : Int32)
    (left right : Option HenselLiftTree) (expected : List Int) : IO Unit := do
  let nodes : Array HenselNode := #[
    { g := constant 99, h := constant 98 },
    { left := leftIndex, right := rightIndex, g := constant 10, h := constant 20 },
    { g := constant 30, h := constant 40 },
    { g := constant 50, h := constant 60 }]
  match extractFactorsAt (.node 1 left right) nodes 1 #[constant 7] with
  | .ok factors =>
      let actual := factors.toList.map fun factor => factor[0]!.2
      unless actual == expected do
        throw (IO.userError s!"Hensel extraction: expected {expected}, got {actual}")
  | .error fault =>
      throw (IO.userError s!"Hensel extraction failed: {repr fault}")

def main : IO Unit := do
  check (-1) (-1) none none [7, 10, 20]
  check 2 (-1) (some (leaf 2)) none [7, 30, 40, 20]
  check (-1) 3 none (some (leaf 3)) [7, 10, 50, 60]
  check 2 3 (some (leaf 2)) (some (leaf 3)) [7, 30, 40, 50, 60]
  -- A stale child label cannot replace the concrete lookup index.
  check 2 (-1) (some (leaf 3)) none [7, 30, 40, 20]
  -- A stale shape may not override the source's leaf decision.
  let nodes : Array HenselNode := #[{}, {}]
  match extractFactorsAt (.node 0 (some (leaf 1)) none) nodes 0 #[] with
  | .error .assertionFailure => pure ()
  | _ => throw (IO.userError "Hensel extraction accepted a mismatched tree shape")
  IO.println "PASS: Hensel extraction preserves the prefix and follows the source fields"
