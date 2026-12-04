import CLPoly.Refinement.Hensel

/-! Run with `lake env lean --run B2B/TestHenselRecursiveGenerated.lean`. -/

open Generated.StrictHensel

private def constant (coefficient : Int) : SparsePolyZZ :=
  #[(⟨0⟩, coefficient)]

private def linear (constantTerm : Int) : SparsePolyZZ :=
  #[(⟨1⟩, 1), (⟨0⟩, constantTerm)]

private def ops := Refinement.StrictHensel.strictHenselRawOps
  Refinement.StrictHensel.concreteDivmodTermination

private def nodes : Array HenselNode := #[
  { g := constant 99 },
  { left := 2, right := 3, g := linear 1, h := linear 2, s := constant 4, t := constant 1 },
  { g := constant 1, h := linear 1, s := constant 1 },
  { g := constant 1, h := linear 2, s := constant 1 }]

private def target : SparsePolyZZ := #[(⟨2⟩, 1), (⟨1⟩, 13), (⟨0⟩, 42)]

private def leaf (index : Nat) : HenselLiftTree := .node index none none

def main : IO Unit := do
  -- Swap only the witness labels; concrete indices and updated factors must
  -- still determine both recursive calls.
  for tree in [HenselLiftTree.node 1 (some (leaf 2)) (some (leaf 3)),
      HenselLiftTree.node 0 (some (leaf 3)) (some (leaf 2))] do
    match liftRecursiveAt ops tree nodes 1 target 5 with
    | .ok output =>
      let left := output[2]!.h.toList.map Prod.snd
      let right := output[3]!.h.toList.map Prod.snd
      unless output[0]!.g[0]!.2 == 99 && left == [1, 6] && right == [1, 7] do
        throw (IO.userError s!"Hensel children received wrong targets: {left}, {right}")
    | .error fault => throw (IO.userError s!"recursive Hensel lifting failed: {repr fault}")
  -- If both source children are malformed, the left fault must win.
  let badNodes := nodes.set! 1 { nodes[1]! with left := 4, right := 5 }
  match liftRecursiveAt ops (.node 1 (some (leaf 2)) (some (leaf 3))) badNodes 1 target 5 with
  | .error (.outOfBounds 0 4) => pure ()
  | _ => throw (IO.userError "recursive Hensel lifting did not visit the left child first")
  IO.println "PASS: Hensel lifting follows source indices and threads updated child targets"
