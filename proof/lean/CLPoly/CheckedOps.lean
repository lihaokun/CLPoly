import CLPoly.CheckedInt

/-! Checked primitives used by the RawExec CFG emitter. -/
set_option autoImplicit false
namespace CheckedOps

class IntegerValue (α : Type) where
  value : α → Int

export IntegerValue (value)

instance : IntegerValue Int32 := ⟨Int32.toInt⟩
instance : IntegerValue Int64 := ⟨Int64.toInt⟩
instance : IntegerValue Nat := ⟨Int.ofNat⟩
instance : IntegerValue UInt64 := ⟨fun x => x.toNat⟩
instance : IntegerValue UInt32 := ⟨fun x => x.toNat⟩

def asNat {ι : Type} [IntegerValue ι] (i : ι) : RawExec Nat :=
  if 0 ≤ value i then .ok (value i).toNat else .error .arithmeticDomain

def get {α : Type} (a : Array α) (i : Nat) : RawExec α :=
  if h : i < a.size then .ok a[i] else .error (.outOfBounds 0 i)

def set {α : Type} (a : Array α) (i : Nat) (x : α) :
    RawExec {b : Array α // b.size = a.size} :=
  if h : i < a.size then .ok ⟨a.set i x h, by simp⟩ else .error (.outOfBounds 0 i)

def last {α : Type} (a : Array α) : RawExec α := get a (a.size - 1)

def nonzero {α : Type} [OfNat α 0] [BEq α] (d : α) : RawExec α :=
  if d == 0 then .error .arithmeticDomain else .ok d

private def merge {α : Type} (lt : α → α → RawExec Bool) :
    List α → List α → RawExec (List α)
  | [], ys => .ok ys
  | xs, [] => .ok xs
  | a :: xs, b :: ys => do
      if ← lt b a then
        return b :: (← merge lt (a :: xs) ys)
      else
        return a :: (← merge lt xs (b :: ys))
termination_by xs ys => xs.length + ys.length
decreasing_by all_goals simp

private def sortList {α : Type} (lt : α → α → RawExec Bool)
    (xs : List α) : RawExec (List α) := do
  if h : xs.length < 2 then return xs
  else
    let n := (xs.length + 1) / 2
    let left ← sortList lt (xs.take n)
    let right ← sortList lt (xs.drop n)
    merge lt left right
termination_by xs.length
decreasing_by all_goals (simp; omega)

def sort {α : Type} (xs : Array α) (lt : α → α → RawExec Bool) :
    RawExec (Array α) := do
  return (← sortList lt xs.toList).toArray

end CheckedOps
