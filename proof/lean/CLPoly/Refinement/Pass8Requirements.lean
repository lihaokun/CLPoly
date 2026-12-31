import CLPoly.Refinement.DDF
import CLPoly.Refinement.EDF
import CLPoly.Refinement.Recombine
import CLPoly.Refinement.SquarefreeZpEntry
import CLPoly.Generated.StrictSelectPrime
import CLPoly.Generated.Pass8HenselDivmod
import CLPoly.Generated.StrictHensel
import CLPoly.Impl.StrictWordArithmetic

/-! Local preconditions at the generated operations. The hypotheses are the
entry guards, branch conditions and invariants used by the refinement proofs. -/

set_option autoImplicit false

namespace Generated.StrictDDF.Requirements

/-- Source requirement at __upoly_make_monic_ir. -/
def makeMonicHead (f : SparsePolyZp) : Prop := 0 < f.size

/-- Source requirement at __upoly_powmod_ir. -/
def powmodHead (modpoly : SparsePolyZp) : Prop := 0 < modpoly.size

/-- Source requirement at _loop___ddf_Zp_0_ir. -/
def twiceDegree (d_2 : UInt64) : Prop := ((2 : UInt64) * d_2) ≤ (9223372036854775807 : UInt64)

/-- Source requirement at __ddf_Zp_ir. -/
def outputDegree (f_star_6 : SparsePolyZp) : Prop := 0 ≤ get_deg f_star_6

/-- Source requirement at __ddf_Zp_ir. -/
def ddfHead (f : SparsePolyZp) : Prop := 0 < f.size

end Generated.StrictDDF.Requirements

namespace Generated.StrictEDF.Requirements

/-- Source requirement at candidateRun. -/
def exponentDivisor : Prop := (2 : Int) ≠ 0

end Generated.StrictEDF.Requirements

namespace Generated.StrictFactorZp.Requirements

/-- Source requirement at __factor_Zp_raw_ir. -/
def constantHead (f : SparsePolyZp) : Prop := 0 < f.size

end Generated.StrictFactorZp.Requirements

namespace Generated.StrictSelectPrime.Requirements

/-- Source requirement at __select_prime_raw_ir. -/
def selectionHead (f : SparsePolyZZ) : Prop := 0 < f.size

end Generated.StrictSelectPrime.Requirements

namespace Generated.StrictSquarefreeZp.Requirements

/-- Source requirement at _loop___extract_pth_root_0_ir. -/
def rootDegree (term_1 : UMonomial × Zp) : Prop := 0 ≤ term_1.fst.deg

/-- Source requirement at _loop___extract_pth_root_0_ir. -/
def rootQuotient (term_1 : UMonomial × Zp) (p_1 : UInt64) : Prop := (((term_1.fst.deg).toUInt64) / p_1) ≤ (9223372036854775807 : UInt64)

/-- Source requirement at _loop___extract_pth_root_0_ir. -/
def rootPrime (p_1 : UInt64) : Prop := p_1 ≠ 0

/-- Source requirement at __extract_pth_root_ir. -/
def rootHead (f : SparsePolyZp) : Prop := 0 < f.size

/-- Source requirement at pass8SQFStep. -/
def sqfHead (f : SparsePolyZp) : Prop := 0 < f.size

end Generated.StrictSquarefreeZp.Requirements

namespace Generated.StrictGCD.Requirements

/-- Source requirement at dense_upoly_zp___preinvert_limb_ir. -/
def preinverse (pn : UInt64) : Prop := (uint128_of_uint64 pn) ≠ 0

/-- Source requirement at _loop_inv_prime_0_ir. -/
def quotient (b_2 : UInt64) : Prop := b_2 ≠ 0

/-- Source requirement at _loop_inv_prime_0_ir. -/
def modulus (_p : UInt64) : Prop := (uint128_of_uint64 _p) ≠ 0

/-- Source requirement at _loop_inv_prime_0_ir. -/
def nextRemainder (b_3 : UInt64) : Prop := b_3 ≠ 0

/-- Source requirement at inv_prime_ir. -/
def firstRemainder (b_1 : UInt64) : Prop := b_1 ≠ 0

/-- Source requirement at dense_upoly_zp_nmod_mul_ir. -/
def mulCarry (q0_2 lo_1 : UInt64) : Prop := 0 ≤ (if (q0_2 < lo_1) then (1 : Int32) else (0 : Int32))

/-- Source requirement at dense_upoly_zp__lll_mod_preinv_ir. -/
def highCarry (q0_4 l_1 : UInt64) : Prop := 0 ≤ (if (q0_4 < l_1) then (1 : Int32) else (0 : Int32))

/-- Source requirement at dense_upoly_zp__lll_mod_preinv_ir. -/
def lowCarry (q0_2 m_shifted_1 : UInt64) : Prop := 0 ≤ (if (q0_2 < m_shifted_1) then (1 : Int32) else (0 : Int32))

end Generated.StrictGCD.Requirements

namespace Generated.Pass8HenselDivmod.Requirements

/-- Source requirement at mergeBody. -/
def divisorOnly (m : ZZ) : Prop := m ≠ 0

/-- Source requirement at mergeBody. -/
def divisorAhead (m : ZZ) : Prop := m ≠ 0

/-- Source requirement at outerBody. -/
def remainderHead (r_3 : SparsePolyZZ) : Prop := 0 < r_3.size

/-- Source requirement at entryBody. -/
def divisorHead (g : SparsePolyZZ) : Prop := 0 < g.size

end Generated.Pass8HenselDivmod.Requirements

namespace Refinement.Pass8Requirements

open CLPoly.Math

theorem makeMonicHead (f out : SparsePolyZp) (run : StrictDDF.strictMakeMonicIR f = .ok out) :
    Generated.StrictDDF.Requirements.makeMonicHead f := by
  unfold StrictDDF.strictMakeMonicIR at run
  split at run
  · assumption
  · contradiction

theorem ddfHead (f : SparsePolyZp) (out : Array (SparsePolyZp × UInt64))
    (run : Generated.StrictDDF.__ddf_Zp_raw_ir f = .ok out) :
    Generated.StrictDDF.Requirements.ddfHead f := by
  by_contra h
  have empty : f.size = 0 := Nat.eq_zero_of_not_pos h
  simp [Generated.StrictDDF.__ddf_Zp_raw_ir, Array.eq_empty_of_size_eq_zero empty] at run

theorem powmodHead {this : DenseUPolyZp}
    {original : Polynomial (ZMod this._p.toNat)} {d : UInt64} {f h : SparsePolyZp}
    {result : Array (SparsePolyZp × UInt64)} {prime : UInt64}
    (inv : StrictDDF.DDFLoopInvariant this original d f h result prime)
    [Fact (Nat.Prime this._p.toNat)] : Generated.StrictDDF.Requirements.powmodHead f :=
  StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero this._p.toNat f inv.p3.ne_zero

theorem twiceDegree {this : DenseUPolyZp}
    {original : Polynomial (ZMod this._p.toNat)} {d : UInt64} {f h : SparsePolyZp}
    {result : Array (SparsePolyZp × UInt64)} {prime : UInt64}
    (inv : StrictDDF.DDFLoopInvariant this original d f h result prime)
    : Generated.StrictDDF.Requirements.twiceDegree d := by
  unfold Generated.StrictDDF.Requirements.twiceDegree
  rw [UInt64.le_iff_toNat_le, UInt64.toNat_mul]
  apply Nat.le_trans (Nat.mod_le _ _)
  have bound := inv.d_bound
  change 2 * d.toNat ≤ 9223372036854775807
  omega

theorem outputDegree {this : DenseUPolyZp}
    {original : Polynomial (ZMod this._p.toNat)} {d : UInt64} {f h : SparsePolyZp}
    {result : Array (SparsePolyZp × UInt64)} {prime : UInt64}
    (inv : StrictDDF.DDFLoopInvariant this original d f h result prime)
    [Fact (Nat.Prime this._p.toNat)] (positive : 0 < get_deg f) :
    Generated.StrictDDF.Requirements.outputDegree
      (Generated.StrictDDF.__upoly_make_monic_ir f (powmodHead inv)).2 := by
  have nonempty : 0 < f.size := powmodHead inv
  have eq := StrictDDF.strictMakeMonicIR_eq_of_monic this f inv.fStar_canonical nonempty inv.p3
  rw [StrictDDF.strictMakeMonicIR, dif_pos nonempty] at eq
  rw [show (Generated.StrictDDF.__upoly_make_monic_ir f (powmodHead inv)).2 = f from Except.ok.inj eq]
  exact Int64.le_of_lt positive

theorem sqfHead (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)] (f : SparsePolyZp)
    (inv : StrictSquarefreeEntry.EntryInvariant this f) :
    Generated.StrictSquarefreeZp.Requirements.sqfHead f := inv.nonempty

theorem rootHead (f out : SparsePolyZp) (run : StrictSquarefreeZp.extractPthRootIR f = .ok out) :
    Generated.StrictSquarefreeZp.Requirements.rootHead f := by
  unfold StrictSquarefreeZp.extractPthRootIR Generated.StrictSquarefreeZp.__extract_pth_root_ir at run
  split at run
  · assumption
  · contradiction

theorem rootPrime (p : Nat) [hp : Fact (Nat.Prime p)] (f : SparsePolyZp)
    (hne : 0 < f.size) (canonical : SparsePolyZp.Canonical p f) :
    Generated.StrictSquarefreeZp.Requirements.rootPrime (SparsePolyZp.front! f).2.prime := by
  have mem : f[0] ∈ f.toList := by simp
  have prime : f[0].2.prime.toNat = p := (canonical.1 f[0] mem).1
  rw [SparsePolyZp.front!, getElem!_pos f 0 hne]
  intro hz
  exact hp.out.ne_zero (by rw [← prime, hz]; rfl)

theorem rootDegree (term : UMonomial × Zp) :
    Generated.StrictSquarefreeZp.Requirements.rootDegree term := Nat.zero_le _

theorem rootQuotient (f : SparsePolyZp) (i : Nat) (hi : i < f.size)
    (bound : ∀ term ∈ f.toList, term.1.deg < 2 ^ 63) (p : UInt64) :
    Generated.StrictSquarefreeZp.Requirements.rootQuotient f[i]! p := by
  have deg := bound f[i] (by simp)
  unfold Generated.StrictSquarefreeZp.Requirements.rootQuotient
  rw [getElem!_pos f i hi, UInt64.le_iff_toNat_le, UInt64.toNat_div]
  apply Nat.le_trans (Nat.div_le_self _ _)
  change f[i].1.deg % 2 ^ 64 ≤ 9223372036854775807
  apply Nat.le_trans (Nat.mod_le _ _)
  exact Nat.le_of_lt_succ deg

theorem exponentDivisor : Generated.StrictEDF.Requirements.exponentDivisor := by
  unfold Generated.StrictEDF.Requirements.exponentDivisor
  decide

theorem constantHead {State : Type} (ops : Generated.StrictFactorZp.FactorZpRawOps State)
    (rng : State) (f : SparsePolyZp) (out : Zp × Array (SparsePolyZp × UInt64))
    (run : Generated.StrictFactorZp.__factor_Zp_raw_ir ops rng f = .ok out) :
    Generated.StrictFactorZp.Requirements.constantHead f := by
  by_contra h
  have empty : f.size = 0 := Nat.eq_zero_of_not_pos h
  simp [Generated.StrictFactorZp.__factor_Zp_raw_ir, Array.eq_empty_of_size_eq_zero empty] at run

theorem selectionHead {State : Type} (ops : Generated.StrictSelectPrime.SelectPrimeRawOps State)
    (term : Generated.StrictSelectPrime.PrimeEnumerationTermination ops)
    (rng : State) (large : Bool) (f : SparsePolyZZ) (out : PrimeSelectionResult)
    (run : Generated.StrictSelectPrime.__select_prime_raw_ir ops term rng large f = .ok out) :
    Generated.StrictSelectPrime.Requirements.selectionHead f := by
  by_contra h
  have empty : f.size = 0 := Nat.eq_zero_of_not_pos h
  simp [Generated.StrictSelectPrime.__select_prime_raw_ir, Array.eq_empty_of_size_eq_zero empty] at run

private theorem widen_ne_zero (x : UInt64) (hx : x ≠ 0) : uint128_of_uint64 x ≠ 0 := by
  intro hz
  have he := congrArg BitVec.toNat hz
  have bound : x.toNat < 2 ^ 128 := lt_trans (UInt64.toNat_lt x) (by decide)
  rw [uint128_of_uint64, BitVec.toNat_ofNat, Nat.mod_eq_of_lt bound] at he
  exact hx (UInt64.toNat_inj.mp he)

theorem preinverse (pn : UInt64) (norm : CLPoly.Impl.StrictWordArithmetic.limbBase / 2 ≤ pn.toNat) :
    Generated.StrictGCD.Requirements.preinverse pn := by
  unfold CLPoly.Impl.StrictWordArithmetic.limbBase at norm
  apply widen_ne_zero
  intro hz
  rw [hz] at norm
  exact (by decide : ¬ 2 ^ 64 / 2 ≤ (0 : UInt64).toNat) norm

theorem firstRemainder (i : UInt64) (hi : 0 < i.toNat) :
    Generated.StrictGCD.Requirements.firstRemainder i := by
  intro h
  rw [h] at hi
  contradiction

/-- The current inverse-loop divisor is valid initially and after each taken back edge. -/
theorem quotient (b : UInt64)
    (valid : Generated.StrictGCD.Requirements.firstRemainder b ∨
             Generated.StrictGCD.Requirements.nextRemainder b) :
    Generated.StrictGCD.Requirements.quotient b := valid.elim id id

theorem nextRemainder (c : UInt64) (active : (c != 0) = true) :
    Generated.StrictGCD.Requirements.nextRemainder c := by
  simpa [Generated.StrictGCD.Requirements.nextRemainder] using active

theorem modulus (p : UInt64) (hp : p ≠ 0) :
    Generated.StrictGCD.Requirements.modulus p := widen_ne_zero p hp

theorem mulCarry (lo hi : UInt64) :
    Generated.StrictGCD.Requirements.mulCarry lo hi := by
  unfold Generated.StrictGCD.Requirements.mulCarry
  split <;> decide

theorem highCarry (lo hi : UInt64) :
    Generated.StrictGCD.Requirements.highCarry lo hi := mulCarry lo hi

theorem lowCarry (lo hi : UInt64) :
    Generated.StrictGCD.Requirements.lowCarry lo hi := mulCarry lo hi

theorem divisorHead (term : Generated.StrictHensel.DivmodTermination) (f g : SparsePolyZZ)
    (m : ZZ) (out : SparsePolyZZ × SparsePolyZZ)
    (run : Generated.StrictHensel.__upoly_divmod_mod_raw_ir term f g m = .ok out) :
    Generated.Pass8HenselDivmod.Requirements.divisorHead g := by
  by_contra h
  have empty : g.size = 0 := Nat.eq_zero_of_not_pos h
  simp [Generated.StrictHensel.__upoly_divmod_mod_raw_ir, Array.eq_empty_of_size_eq_zero empty] at run

theorem remainderHead (r : SparsePolyZZ) (dg : Int64)
    (active : (!r.isEmpty && decide (get_deg r ≥ dg)) = true) :
    Generated.Pass8HenselDivmod.Requirements.remainderHead r := by
  by_contra h
  have empty : r.size = 0 := Nat.eq_zero_of_not_pos h
  simp [Array.eq_empty_of_size_eq_zero empty] at active

theorem divisorOnly (m : ZZ) (positive : 0 < m) :
    Generated.Pass8HenselDivmod.Requirements.divisorOnly m := ne_of_gt positive

theorem divisorAhead (m : ZZ) (positive : 0 < m) :
    Generated.Pass8HenselDivmod.Requirements.divisorAhead m := ne_of_gt positive

/-- A taken range-for branch authorizes both the read and the write-back. -/
theorem rangeAccess {α : Type} [Inhabited α] (xs : Array α) (i : Nat) (x : α)
    (active : i < xs.size) :
    xs[i]! = xs[i] ∧ xs.set! i x = xs.set i x := by
  exact ⟨getElem!_pos xs i active, by
    simp [Array.set!_eq_setIfInBounds, Array.setIfInBounds_def, active]⟩

theorem edfHead (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp) (d : UInt64) (inv : StrictEDF.EDFEntryInvariant this f d) :
    f[0]!.2.prime = this._p := inv.primeMatches inv.nonempty

theorem sortHead (base : Nat) (xs : Array SparsePolyZZ)
    (quality : StrictRecombine.PhysicalFactorQuality base xs)
    (f : SparsePolyZZ) (mem : f ∈ xs.toList) : 0 < f.size := by
  have lead := (quality f mem).2.2
  by_contra h
  have empty := Array.eq_empty_of_size_eq_zero (Nat.eq_zero_of_not_pos h)
  simp [empty, SparsePolyZZ.toPoly] at lead

theorem iotaStep (rows : Array Nat) (count i : Nat) (len : rows.size = count)
    (active : i < count) : i < rows.size ∧ (rows.set! i i).size = count := by
  simp [Array.set!_eq_setIfInBounds, len, active]

theorem mergeAccess (r g : SparsePolyZZ) (ri gi : Nat)
    (active : ri < r.size ∨ gi < g.size) :
    (gi ≥ g.size → ri < r.size) ∧ (ri ≥ r.size → gi < g.size) ∧
    (¬ gi ≥ g.size → ¬ ri ≥ r.size → ri < r.size ∧ gi < g.size) := by
  omega

theorem mergeWords (r g : SparsePolyZZ) (ri gi : Nat)
    (rlen : r.size < 2 ^ 63) (glen : g.size < 2 ^ 63)
    (hr : ri ≤ r.size) (hg : gi ≤ g.size)
    (active : Int64.ofNat ri < Int64.ofNat r.size ∨ Int64.ofNat gi < Int64.ofNat g.size) :
    let i := (Int64.ofNat ri).toNatClampNeg
    let j := (Int64.ofNat gi).toNatClampNeg
    (j ≥ g.size → i < r.size) ∧ (i ≥ r.size → j < g.size) ∧
    (¬ j ≥ g.size → ¬ i ≥ r.size → i < r.size ∧ j < g.size) := by
  have riWord := lt_of_le_of_lt hr rlen
  have giWord := lt_of_le_of_lt hg glen
  simp only [Int64.toNatClampNeg_ofNat_of_lt riWord, Int64.toNatClampNeg_ofNat_of_lt giWord]
  apply mergeAccess
  simp only [Int64.lt_iff_toInt_lt, Int64.toInt_ofNat_of_lt riWord,
    Int64.toInt_ofNat_of_lt giWord, Int64.toInt_ofNat_of_lt rlen,
    Int64.toInt_ofNat_of_lt glen] at active
  omega

#guard ((-1 : Int32).toInt64.toUInt64 - 58) == (18446744073709551557 : UInt64)
#guard (9223372036854775807 : UInt64).toInt64 ≥ 0
#guard (9223372036854775808 : UInt64).toInt64 < 0

end Refinement.Pass8Requirements
