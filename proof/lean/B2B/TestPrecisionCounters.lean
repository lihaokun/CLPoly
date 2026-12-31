import CLPoly.Generated.Pass8VanHoeijPipeline
import CLPoly.Generated.Pass8HenselDivmod

/-! Enter near the signed boundary directly, without computing a huge power. -/

open Generated StrictVanHoeijHeuristic Pass8VanHoeijPipeline

private def checkPower (target : ZZ) (exponent : Int32) (expected : Option Int32) :
    IO Unit := do
  let a := fullPrecisionLoop 2 (by decide) target 1 (by decide) exponent
  let b := sourceFullLoop 2 (by decide) target 1 (by decide) exponent
  for result in [a, b] do
    match result, expected with
    | .ok value, some k =>
      unless value == k do throw (IO.userError "wrong power counter")
    | .error .arithmeticOverflow, none => pure ()
    | _, _ => throw (IO.userError "wrong overflow branch")

private def checkColumns : IO Unit := do
  for (target, width, expected) in ([
      (1, 2, some 2), (3, 5, some 5), (1073741823, 2147483647, some 2147483646),
      (1073741824, 2147483647, some 2147483647), (2147483647, 2147483647, some 2147483647),
      (-1073741824, 0, some (-2147483648)), (-1073741825, 0, none),
      (-2147483648, 2147483647, none)] : List (Int32 × Int32 × Option Int32)) do
    for run in [targetStepRun, StrictVanHoeij.nextCldTargetRun] do
      match run target width, expected with
      | .ok actual, some value =>
        unless actual == value do throw (IO.userError "incorrect column count")
      | .error .arithmeticOverflow, none => pure ()
      | _, _ => throw (IO.userError "wrong target branch")
  unless (diagonalNext 2147483646 (by decide)).val == 2147483647 do
    throw (IO.userError "wrong final diagonal step")
  match diagonalRun 3 2 0 #[#[0, 0], #[0, 0]] (by decide) with
  | .ok matrix =>
    unless matrix == #[#[3, 0], #[0, 3]] do throw (IO.userError "incorrect diagonal")
  | _ => throw (IO.userError "rejected valid matrix")
  match diagonalRun 3 2 1 #[#[0], #[0]] (by decide) with
  | .error (.outOfBounds 1 1) => pure ()
  | _ => throw (IO.userError "missing column guard")
  match diagonalRun 3 2147483647 2147483646 #[] (by decide) with
  | .error (.outOfBounds 0 2147483646) => pure ()
  | _ => throw (IO.userError "missing row guard")

private def checkBinomial : IO Unit := do
  for (n, k, expected) in ([
      (Int64.minValue, 0, 0), (Int64.minValue, Int64.minValue, 0),
      (Int64.maxValue, -1, 0), (Int64.maxValue, Int64.maxValue, 1),
      (Int64.maxValue, 1, 9223372036854775807),
      (Int64.maxValue, Int64.maxValue - 1, 9223372036854775807),
      (10, 7, 120), (20, 10, 184756)] : List (Int64 × Int64 × ZZ)) do
    for run in [Pass8HenselPipeline.__binomial_ir, StrictHensel.__binomial_raw_ir] do
      unless run n k == expected do throw (IO.userError "wrong binomial result")
  unless (CheckedInt.half64 Int64.minValue).val == -4611686018427387904 do
    throw (IO.userError "wrong minimum degree quotient")
  for run in [Pass8HenselPipeline.__mignotte_bound_upoly_ir,
      StrictHensel.__mignotte_bound_upoly_raw_ir] do
    match run #[] with
    | .error .assertionFailure => pure ()
    | _ => throw (IO.userError "accepted empty Mignotte input")

private def checkTree : IO Unit := do
  for (lo, hi, mid) in ([
      (0, 2, 1), (0, 2147483647, 1073741823),
      (2147483645, 2147483647, 2147483646)] : List (Int32 × Int32 × Int32)) do
    match Pass8HenselPipeline.treeMidpoint lo hi with
    | .ok value => unless value == mid do throw (IO.userError "incorrect tree midpoint")
    | _ => throw (IO.userError "rejected representable tree interval")
  match Pass8HenselPipeline.treeMidpoint Int32.minValue Int32.maxValue with
  | .error .arithmeticOverflow => pure ()
  | _ => throw (IO.userError "missed signed interval overflow")
  match StrictHensel.treeChildIndex 2147483647, StrictHensel.treeChildIndex 2147483648 with
  | .ok 2147483647, .error .arithmeticOverflow => pure ()
  | _, _ => throw (IO.userError "invalid child conversion")

section
open Pass8HenselDivmod

-- No merge certificate can justify reduction by zero or a cursor past the end.
example (r g : SparsePolyZZ) (d : Int64) (i j : Nat) : ¬ MergeSafe r g 0 d i j :=
  fun h => h.modulus rfl

example (r g : SparsePolyZZ) (m : ZZ) (d : Int64) (j : Nat) :
    ¬ MergeSafe r g m d (r.size + 1) j :=
  fun h => (Nat.not_succ_le_self _) h.rIndex

-- The end cursor is representable even at the old signed boundary.
example : (advance (2^63 - 1) (2^63) (by decide)).val = 2^63 := by decide
example (i : Nat) : (i : Int) ≠ -1 := by omega

example : (safeShift (2^63 - 2) 1 (by decide) (by decide)).val = Int64.maxValue := by decide

example (g : SparsePolyZZ) (m : ZZ) (d : Int64) (ri gi : Nat)
    (_h : MergeSafe #[] g m d ri gi) : ¬ ri < (#[] : SparsePolyZZ).size := by simp
end

def main : IO Unit := do
  checkTree
  checkBinomial
  checkColumns
  checkPower 0 2147483647 (some 2147483647)
  checkPower 1 2147483647 none
  checkPower 1 2147483646 (some 2147483647)
  checkPower 2 2147483646 none
  checkPower 1 (-2147483648) (some (-2147483647))
  for run in [fullPrecision, sourceFull] do
    match run 1 8 with
    | .error .assertionFailure => pure ()
    | _ => throw (IO.userError "accepted a base below two")
    for p in ([2, 3, 5, 257] : List UInt64) do
      for k in [:33] do
        let bound := (p.toNat : Int) ^ k
        for (target, expected) in [(bound - 1, k), (bound, k + 1)] do
          match run p target with
          | .ok n =>
            unless n.toInt == (expected : Int) do throw (IO.userError "wrong precision")
          | .error _ => throw (IO.userError "unexpected precision failure")
  let loop := StrictHensel._loop___hensel_lift_upoly_0_ir
  for (start, stop, expected) in ([
      (2147483647, 2147483647, 7), (2147483646, 2147483647, 35),
      (-2147483648, -2147483646, 175), (0, -1, 7)] : List (Int32 × Int32 × Int)) do
    unless (loop start 7 stop 5).2 == expected do throw (IO.userError "wrong Hensel step")
  for k in [1:33] do
    let limit := Int32.ofNat k
    match Pass8HenselPipeline.liftTarget #[] 5 limit with
    | .ok n =>
      unless n == (5 : Int) ^ k - 1 do throw (IO.userError "wrong lift target")
    | .error _ => throw (IO.userError "positive lift target failed")
  IO.println "PASS: exact Int32 counters, overflow order and power boundaries"
