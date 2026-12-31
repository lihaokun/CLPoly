import CLPoly.Generated.StrictSquarefreeZp
import CLPoly.Generated.StrictDDF

open Generated

private def mono (degree : Nat) (p : UInt64) : SparsePolyZp := #[(⟨degree⟩, ⟨1, p⟩)]

private def root := StrictSquarefreeZp.__extract_pth_root_ir

def main : IO Unit := do
  match root #[], root (mono 1 0), root (mono 1 2), root (mono (2^63) 2) with
  | .error .assertionFailure, .error .arithmeticDomain, .error .assertionFailure,
      .error .arithmeticOverflow => pure ()
  | _, _, _, _ => throw (IO.userError "root domain failure was missed or reordered")
  let lateBad := (mono 6 3).push (⟨1⟩, ⟨1, 3⟩)
  match StrictSquarefreeZp.pass8RootRun lateBad, root (mono (2^63 - 2) 2) with
  | .error .assertionFailure, .ok out =>
    unless out == mono (2^62 - 1) 2 do throw (IO.userError "incorrect root near Int64 limit")
  | _, _ => throw (IO.userError "root call lost an error or rejected a valid degree")
  let step := StrictDDF._loop___ddf_Zp_0_ir
  match step 4611686018427387904 #[] #[] #[] 2, step 4611686018427387903 #[] #[] #[] 2 with
  | .error .arithmeticOverflow, .ok _ => pure ()
  | _, _ => throw (IO.userError "incorrect DDF conversion boundary")
  IO.println "PASS: DDF cutoff, pth-root assertions and recursive fault propagation"
