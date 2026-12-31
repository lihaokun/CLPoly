import CLPoly.Generated.StrictDivrem
import CLPoly.Refinement.DDF
import CLPoly.Refinement.Hensel.DivmodVHC

private def divide (p : UInt64) (lead : UInt64) (n d : Nat) :=
  let heap : RawHeap := ⟨#[#[7], #[lead], #[0]]⟩
  Generated.StrictDivrem.dense_upoly_zp__poly_divrem_ir
    { _p := p } default ⟨some 2, 0⟩ ⟨some 0, 0⟩ n ⟨some 1, 0⟩ d default heap

def main : IO Unit := do
  match divide 0 1 1 1, divide 5 0 1 1, divide 5 1 2 2 with
  | .error .assertionFailure, .error .assertionFailure, .error (.outOfBounds 1 1) => pure ()
  | _, _, _ => throw (IO.userError "divrem failed to preserve read and inversion order")
  match divide 0 0 1 2 with
  | .ok (heap, 0, 1) =>
    match heap.readU64 ⟨some 2, 0⟩ 0 with
    | .ok 7 => pure ()
    | _ => throw (IO.userError "short divrem copy lost")
  | _ => throw (IO.userError "short divrem must not invert")
  let bad : SparsePolyZp := #[(⟨0⟩, ⟨0, 5⟩)]
  let ctx : DenseUPolyZp := { _p := 5 }
  let one : SparsePolyZp := #[(⟨0⟩, ⟨1, 5⟩)]
  let mul := fun l r => Refinement.StrictDDF.strictMulIR ctx l r
    (Refinement.StrictDDF.freshMulProvider ctx)
  -- Dense length is degree + 1. Both the first unrepresentable length
  -- and the review's counterexample must stop before constructing a heap.
  for degree in [2 ^ 64 - 1, 2 ^ 64] do
    let big : SparsePolyZp := #[(⟨degree⟩, ⟨1, 5⟩)]
    match mul big one, mul one big, mul big big, mul #[] big, mul big #[] with
    | .error .arithmeticOverflow, .error .arithmeticOverflow,
        .error .arithmeticOverflow, .ok #[], .ok #[] => pure ()
    | _, _, _, _, _ => throw (IO.userError "incorrect multiplication length guard")
  IO.println "PASS: dense multiplication length guard and zero short circuit"
  match Refinement.StrictSquarefreeZp.upolyMakeMonicIR ctx bad,
      Refinement.StrictSquarefreeZp.pairVecDivIR ctx bad bad,
      Refinement.StrictHensel.henselDivmodVHCIR ctx bad bad,
      (Refinement.StrictHensel.strictHenselEEARawOps ctx).inverse ⟨0, 5⟩ with
  | .error .assertionFailure, .error .assertionFailure,
      .error .assertionFailure, .error .assertionFailure => pure ()
  | _, _, _, _ => throw (IO.userError "zero divisor reached an inverse call")
  IO.println "PASS: dense divrem order and sparse inverse faults"
