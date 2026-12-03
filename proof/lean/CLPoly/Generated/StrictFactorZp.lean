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

def _lambda___factor_Zp_1_ir (a : (SparsePolyZp × UInt64)) (b : (SparsePolyZp × UInt64)) : Bool :=
  ((get_deg a.fst) < (get_deg b.fst))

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

def _loop___factor_Zp_1_raw_ir {State : Type} (ops : FactorZpRawOps State)
    (__rangefor_cont_1_2 : Array (SparsePolyZp × UInt64)) (multiplicity : UInt64)
    (__rangefor_idx_1_2 : Nat) (rng_3 : State) (result_3 : Array (SparsePolyZp × UInt64)) :
    RawExec (Array (SparsePolyZp × UInt64) × State) :=
  if (__rangefor_idx_1_2 < (Array.size __rangefor_cont_1_2)) then
    let gk_dk_1 : (SparsePolyZp × UInt64) /- ref residual -/ := (__rangefor_cont_1_2[(__rangefor_idx_1_2)]!)
    let factors_k_1 : Array SparsePolyZp := (#[])
    match ops.edf factors_k_1 gk_dk_1.fst gk_dk_1.snd rng_3 with
    | .error fault => .error fault
    | .ok __refret_1_1 =>
      let factors_k_2 : Array SparsePolyZp := __refret_1_1.fst
      let rng_4 : State := __refret_1_1.snd
      let __rangefor_cont_2_1 : Array SparsePolyZp := factors_k_2
      let __rangefor_idx_2_1 : Nat := (0 : Nat)
      let __loop_ret___factor_Zp_0_1 : (Int64 × Array SparsePolyZp × Array (SparsePolyZp × UInt64)) := (_loop___factor_Zp_0_ir __rangefor_idx_2_1 __rangefor_cont_2_1 result_3 (#[], multiplicity))
      let __rangefor_cont_2_2 : Array SparsePolyZp := __loop_ret___factor_Zp_0_1.2.1
      let result_4 : Array (SparsePolyZp × UInt64) := __loop_ret___factor_Zp_0_1.2.2
      let _factors_k_3 : Array SparsePolyZp := __rangefor_cont_2_2
      let __rangefor_cont_1_3 : Array (SparsePolyZp × UInt64) := (Array.set! __rangefor_cont_1_2 __rangefor_idx_1_2 gk_dk_1)
      let __rangefor_idx_1_3 : Nat := (__rangefor_idx_1_2 + (1 : Nat))
      _loop___factor_Zp_1_raw_ir ops __rangefor_cont_1_3 multiplicity __rangefor_idx_1_3 rng_4 result_4
  else
    .ok (result_3, rng_3)
termination_by Array.size __rangefor_cont_1_2 - __rangefor_idx_1_2
decreasing_by simp only [Array.set!_eq_setIfInBounds, Array.size_setIfInBounds]; omega

def _loop___factor_Zp_2_raw_ir {State : Type} (ops : FactorZpRawOps State)
    (__rangefor_cont_0_2 : Array (SparsePolyZp × UInt64)) (__rangefor_idx_0_2 : Nat)
    (rng_2 : State) (result_2 : Array (SparsePolyZp × UInt64)) :
    RawExec (Array (SparsePolyZp × UInt64)) :=
  if (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_2)) then
    let sj_ej_1 : (SparsePolyZp × UInt64) /- ref residual -/ := (__rangefor_cont_0_2[(__rangefor_idx_0_2)]!)
    match ops.ddf sj_ej_1.fst with
    | .error fault => .error fault
    | .ok ddf_1 =>
      let __rangefor_cont_1_1 : Array (SparsePolyZp × UInt64) := ddf_1
      let __rangefor_idx_1_1 : Nat := (0 : Nat)
      match _loop___factor_Zp_1_raw_ir ops __rangefor_cont_1_1 sj_ej_1.snd __rangefor_idx_1_1 rng_2 result_2 with
      | .error fault => .error fault
      | .ok __loop_ret___factor_Zp_1_1 =>
        let result_3 : Array (SparsePolyZp × UInt64) := __loop_ret___factor_Zp_1_1.1
        let rng_3 : State := __loop_ret___factor_Zp_1_1.2
        let __rangefor_cont_0_3 : Array (SparsePolyZp × UInt64) := (Array.set! __rangefor_cont_0_2 __rangefor_idx_0_2 sj_ej_1)
        let __rangefor_idx_0_3 : Nat := (__rangefor_idx_0_2 + (1 : Nat))
        _loop___factor_Zp_2_raw_ir ops __rangefor_cont_0_3 __rangefor_idx_0_3 rng_3 result_3
  else
    .ok result_2
termination_by Array.size __rangefor_cont_0_2 - __rangefor_idx_0_2
decreasing_by simp only [Array.set!_eq_setIfInBounds, Array.size_setIfInBounds]; omega

def __factor_Zp_raw_ir {State : Type} (ops : FactorZpRawOps State)
    (initialRng : State) (f : SparsePolyZp) : RawExec (Zp × Array (SparsePolyZp × UInt64)) :=
  if f.isEmpty then .error .assertionFailure
  else
    let _p_1 : UInt64 := (SparsePolyZp.front! f).snd.prime
    if ((get_deg f) <= (0 : Int64)) then
      -- require (h_nonempty): (! (Array.isEmpty f))
      .ok ((SparsePolyZp.front! f).snd, #[])
    else
      match ops.makeMonic f with
      | .error fault => .error fault
      | .ok __refret_0_1 =>
        let f_1 : SparsePolyZp := __refret_0_1.snd
        let lc_1 : Zp := __refret_0_1.fst
        match ops.squarefree f_1 with
        | .error fault => .error fault
        | .ok sqf_1 =>
          let result_1 : Array (SparsePolyZp × UInt64) := (#[])
          let rng_1 : State := initialRng
          let __rangefor_cont_0_1 : Array (SparsePolyZp × UInt64) := sqf_1
          let __rangefor_idx_0_1 : Nat := (0 : Nat)
          match _loop___factor_Zp_2_raw_ir ops __rangefor_cont_0_1 __rangefor_idx_0_1 rng_1 result_1 with
          | .error fault => .error fault
          | .ok result_2 =>
            let result_6 : Array (SparsePolyZp × UInt64) := (result_2.toList.mergeSort (fun a b => !(_lambda___factor_Zp_1_ir b a))).toArray
            .ok (lc_1, id result_6)

end Generated.StrictFactorZp
