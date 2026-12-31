import CLPoly.Generated.StrictVanHoeijParameters
import CLPoly.Generated.StrictVanHoeijHeuristic

open Generated.StrictVanHoeij Generated.StrictVanHoeijParameters

private def monomial (n : Nat) : SparsePolyZZ := #[(⟨n⟩, 1)]

def main : IO Unit := do
  match cldWidth #[#[], monomial (2^31 - 2), monomial 1],
      cldWidth #[monomial 0, monomial (2^31 - 1)], cldWidth #[#[]],
      cldBound (monomial (2^32 + 1)), cldBound (monomial 3) with
  | .ok width, .error .arithmeticOverflow, .ok 0, .error .arithmeticOverflow, .ok 12 =>
    unless width == 2147483647 do throw (IO.userError "maximum CLD width")
  | _, _, _, _, _ => throw (IO.userError "CLD range or order")
  let bits := Generated.StrictVanHoeijHeuristic.primeBits
  unless bits 2 (by decide) == 2 && bits 18446744073709551615 (by decide) == 64 do
    throw (IO.userError "prime bit length")
  let shifted := partitionProductLoop #[0, 1] #[monomial 0, monomial 1] 5 0 (monomial 0)
  match shifted 9223372036854775807, shifted 9223372036854775806,
      partitionProductLoop #[1] #[monomial 1] 5 0 (monomial 0) 9223372036854775807 with
  | .error .arithmeticOverflow, .ok (_, degree), .error (.outOfBounds 8 1) =>
    unless degree == 9223372036854775807 do throw (IO.userError "maximum degree")
  | _, _, _ => throw (IO.userError "partition sum or access order")
  IO.println "PASS: CLD, bit length and partition degree boundaries"
