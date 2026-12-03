-- Auto-generated strict raw C++ control flow for `__factor_Zp`.
import CLPoly.Generated.StrictSquarefreeZp
import CLPoly.Generated.StrictDDF
import CLPoly.Generated.StrictEDF

set_option autoImplicit false

namespace Generated.StrictFactorZp

/-- The concrete callees of the C++ `__factor_Zp` entry.  Every field is an
effectful L1 execution; no L2 polynomial algorithm occurs in this interface. -/
structure FactorZpRawOps (State : Type) where
  makeMonic : SparsePolyZp → RawExec (Zp × SparsePolyZp)
  squarefree : SparsePolyZp → RawExec (Array (SparsePolyZp × UInt64))
  ddf : SparsePolyZp → RawExec (Array (SparsePolyZp × UInt64))
  edf : Array SparsePolyZp → SparsePolyZp → UInt64 → State →
    RawExec (Array SparsePolyZp × State)
  sortByDegree : Array (SparsePolyZp × UInt64) →
    RawExec (Array (SparsePolyZp × UInt64))

def _loop___factor_Zp_0_ir (__rangefor_idx_2_2 : Nat) (__rangefor_cont_2_2 : Array SparsePolyZp) (result_4 : Array (SparsePolyZp × UInt64)) (sj_ej_1 : (SparsePolyZp × UInt64)) : (Int64 × Array SparsePolyZp × Array (SparsePolyZp × UInt64)) :=
  if (__rangefor_idx_2_2 < (Array.size __rangefor_cont_2_2)) then
    let hi_1 : SparsePolyZp /- ref residual -/ := (__rangefor_cont_2_2[(__rangefor_idx_2_2)]!)
    let result_5 : Array (SparsePolyZp × UInt64) := (Array.push result_4 (((id hi_1), sj_ej_1.snd)))
    let __rangefor_cont_2_3 : Array SparsePolyZp := (Array.set! __rangefor_cont_2_2 __rangefor_idx_2_2 hi_1)
    let __rangefor_idx_2_3 : Nat := (__rangefor_idx_2_2 + (1 : Nat))
    _loop___factor_Zp_0_ir __rangefor_idx_2_3 __rangefor_cont_2_3 result_5 sj_ej_1
  else
    ((0 : Int64), __rangefor_cont_2_2, result_4)
termination_by Array.size __rangefor_cont_2_2 - __rangefor_idx_2_2

/-- Project the accumulator. The Pass 8 loop reads only the multiplicity
from its final pair parameter. -/
def _loop___factor_Zp_0_raw_ir (factors : Array SparsePolyZp)
    (multiplicity : UInt64) (index : Nat)
    (result : Array (SparsePolyZp × UInt64)) :
    Array (SparsePolyZp × UInt64) :=
  (_loop___factor_Zp_0_ir index factors result (#[], multiplicity)).2.2

/-- Exact lowering of the DDF-component loop. -/
def _loop___factor_Zp_1_raw_ir {State : Type} (ops : FactorZpRawOps State)
    (components : Array (SparsePolyZp × UInt64)) (multiplicity : UInt64)
    (index : Nat) (rng : State)
    (result : Array (SparsePolyZp × UInt64)) :
    RawExec (Array (SparsePolyZp × UInt64) × State) :=
  if hindex : index < components.size then
    let component := components[index]
    match ops.edf #[] component.1 component.2 rng with
    | .error fault => .error fault
    | .ok (factors, rng') =>
      _loop___factor_Zp_1_raw_ir ops components multiplicity (index + 1) rng'
        (_loop___factor_Zp_0_raw_ir factors multiplicity 0 result)
  else
    .ok (result, rng)
termination_by components.size - index
decreasing_by omega

/-- Exact lowering of the SQF-component loop. -/
def _loop___factor_Zp_2_raw_ir {State : Type} (ops : FactorZpRawOps State)
    (squarefreeFactors : Array (SparsePolyZp × UInt64)) (index : Nat)
    (rng : State) (result : Array (SparsePolyZp × UInt64)) :
    RawExec (Array (SparsePolyZp × UInt64)) :=
  if hindex : index < squarefreeFactors.size then
    let factor := squarefreeFactors[index]
    match ops.ddf factor.1 with
    | .error fault => .error fault
    | .ok components =>
      match _loop___factor_Zp_1_raw_ir ops components factor.2 0 rng result with
      | .error fault => .error fault
      | .ok (result', rng') =>
        _loop___factor_Zp_2_raw_ir ops squarefreeFactors (index + 1) rng'
          result'
  else
    .ok result
termination_by squarefreeFactors.size - index
decreasing_by omega

/-- Strict generated L1 for the original C++ `__factor_Zp` entry.  The
control flow is source-shaped: constant branch, make-monic, SQF, nested
DDF/EDF loops, multiplicity attachment, then sorting. -/
def __factor_Zp_raw_ir {State : Type} (ops : FactorZpRawOps State)
    (initialRng : State) (f : SparsePolyZp) :
    RawExec (Zp × Array (SparsePolyZp × UInt64)) :=
  if f.isEmpty then
    .error .assertionFailure
  else if get_deg f ≤ 0 then
    .ok (f[0]!.2, #[])
  else
    match ops.makeMonic f with
    | .error fault => .error fault
    | .ok (leadingCoefficient, monic) =>
      match ops.squarefree monic with
      | .error fault => .error fault
      | .ok squarefreeFactors =>
        match _loop___factor_Zp_2_raw_ir ops squarefreeFactors 0 initialRng #[] with
        | .error fault => .error fault
        | .ok result =>
          match ops.sortByDegree result with
          | .error fault => .error fault
          | .ok sorted => .ok (leadingCoefficient, sorted)

end Generated.StrictFactorZp
