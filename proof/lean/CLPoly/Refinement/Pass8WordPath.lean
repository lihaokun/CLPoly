import CLPoly.Refinement.Pass8Requirements

/-! Machine-word obligations on the generated dense arithmetic operations. -/

set_option autoImplicit false

namespace Refinement.Pass8Requirements

open CLPoly.Impl.StrictWordArithmetic
open Generated.StrictGCD

private theorem smallerRemainder (b c : UInt64) (active : (c != 0) = true) :
    (b % c).toNat < c.toNat := by
  have ne : c ≠ 0 := nextRemainder c active
  rw [UInt64.toNat_mod]
  exact Nat.mod_lt _ (Nat.pos_of_ne_zero fun hz => ne (UInt64.toNat_inj.mp (by simpa using hz)))

/-- Follow the generated inverse loop, including the actual coefficient update.
The terminal pair records both the return tag and the resulting coefficient. -/
def InversePath (s2 s1 c b a p : UInt64) (out : Int64 × UInt64) : Prop :=
  if _active : (c != 0) = true then
    Requirements.quotient b ∧ Requirements.modulus p ∧ Requirements.nextRemainder c ∧
    let q := a / b
    let sq := uint128_lo ((uint128_of_uint64 s2 * uint128_of_uint64 q) % uint128_of_uint64 p)
    let s3 := if s1 ≥ sq then s1 - sq else p - sq + s1
    InversePath s3 s2 (b % c) c b p out
  else out = (0, s2)
termination_by c.toNat
decreasing_by exact smallerRemainder b c _active

theorem inverseLoop (s2 s1 c b a p : UInt64)
    (hp : p ≠ 0) (valid : Requirements.firstRemainder b ∨ Requirements.nextRemainder b) :
    InversePath s2 s1 c b a p (_loop_inv_prime_0_ir s2 s1 c b a p hp (quotient b valid)) := by
  rw [InversePath, _loop_inv_prime_0_ir]
  by_cases active : (c != 0) = true
  · rw [dif_pos active, dif_pos active]
    have next := nextRemainder c active
    exact ⟨quotient b valid, modulus p hp, next, inverseLoop _ _ _ _ _ _ hp (.inr next)⟩
  · rw [dif_neg active, dif_neg active]
termination_by c.toNat
decreasing_by exact smallerRemainder b c active

def InverseEntryPath (this : DenseUPolyZp) (a : UInt64) : Prop :=
  ∃ (ha : Requirements.firstRemainder a) (hp : this._p ≠ 0),
  let out := _loop_inv_prime_0_ir 1 0 (this._p % a) a this._p this._p hp ha
  InversePath 1 0 (this._p % a) a this._p this._p out ∧
  dense_upoly_zp_nmod_inv_ir this a hp ha = out.2

theorem inverseEntry (this : DenseUPolyZp) (a : UInt64)
    (prime : Nat.Prime this._p.toNat) (positive : 0 < a.toNat) (lt : a.toNat < this._p.toNat) :
    InverseEntryPath this a ∧
    let out := dense_upoly_zp_nmod_inv_ir this a (word_ne_zero prime.pos) (word_ne_zero positive)
    out.toNat < this._p.toNat ∧ (out.toNat : ZMod this._p.toNat) * (a.toNat : ZMod this._p.toNat) = 1 := by
  have hp : this._p ≠ 0 := fun h => prime.ne_zero (by rw [h]; rfl)
  have initial := firstRemainder a positive
  have path := inverseLoop 1 0 (this._p % a) a this._p this._p hp (.inl initial)
  exact ⟨⟨initial, hp, path, rfl⟩, dense_upoly_zp_nmod_inv_ir_correct this a prime positive lt⟩

/-- Configuration checks the same normalized word that is actually inverted. -/
theorem preinverseEntry (this : DenseUPolyZp) (cfg : DensePreinvConfigured this) :
    Requirements.preinverse (this._p <<< this._norm) ∧
    (∃ high, this._ninv = dense_upoly_zp___preinvert_limb_ir (this._p <<< this._norm) high) ∧
    limbBase + this._ninv.toNat = (limbBase ^ 2 - 1) / (this._p <<< this._norm).toNat := by
  have norm : limbBase / 2 ≤ (this._p <<< this._norm).toNat := by
    rw [cfg.2.1]
    exact (denseNormalizedModulus_spec this._p cfg.1).2.2
  refine ⟨preinverse _ norm, cfg.2.2, ?_⟩
  obtain ⟨high, heq⟩ := cfg.2.2
  rw [heq]
  exact preinvert_limb_spec _ norm

/-- The low half of the estimate after adding the incoming low limb. -/
def carryWord (hi lo pinv : UInt64) : UInt64 :=
  uint128_lo (uint128_of_uint64 hi * uint128_of_uint64 pinv) + lo

def MultiplyPath (this : DenseUPolyZp) (a b : UInt64) : Prop :=
  let prod := uint128_of_uint64 (a <<< this._norm) * uint128_of_uint64 b
  let hi := uint128_lo (prod >>> (64 : UInt128))
  let lo := uint128_lo prod
  Requirements.mulCarry (carryWord hi lo this._ninv) lo ∧
  ∃ hp, dense_upoly_zp_nmod_mul_ir this a b hp =
    preinvRoundIR hi lo (this._p <<< this._norm) this._ninv >>> this._norm

theorem multiplyEntry (this : DenseUPolyZp) (a b : UInt64)
    (cfg : DensePreinvConfigured this) (bound : a.toNat < this._p.toNat) :
    MultiplyPath this a b ∧
    (dense_upoly_zp_nmod_mul_ir this a b cfg.1).toNat = (a.toNat * b.toNat) % this._p.toNat :=
  ⟨⟨mulCarry _ _, cfg.1, nmod_mul_eq_preinvRoundIR_core this a b cfg.1⟩,
    nmod_mul_ir_correct_of_configured this a b cfg bound⟩

def packedHigh (hi lo : UInt64) (n : UInt32) : UInt64 :=
  if n > 0 then (hi <<< n) ||| (lo >>> ((64 : UInt32) - n)) else hi <<< n

/-- The carry names follow the source SSA names: lowCarry occurs in the
first round, highCarry in the second, using the first round's actual result. -/
def ReductionPath (this : DenseUPolyZp) (hi mid lo : UInt64) : Prop :=
  let n := this._norm
  let inv := this._ninv
  let first := preinvStepIR hi mid this._p inv n
  Requirements.lowCarry (carryWord (packedHigh hi mid n) (mid <<< n) inv) (mid <<< n) ∧
  Requirements.highCarry (carryWord (packedHigh first lo n) (lo <<< n) inv) (lo <<< n) ∧
  dense_upoly_zp__lll_mod_preinv_ir hi mid lo this._p inv n =
    preinvStepIR first lo this._p inv n

theorem reductionEntry (this : DenseUPolyZp) (hi mid lo : UInt64)
    (cfg : DensePreinvConfigured this) (bound : hi.toNat < this._p.toNat) :
    ReductionPath this hi mid lo ∧
    (dense_upoly_zp__lll_mod_preinv_ir hi mid lo this._p this._ninv this._norm).toNat =
      word3Value { hi := hi, mid := mid, lo := lo } % this._p.toNat := by
  have hn := (densePreinvConfigured_conditions this cfg).1
  exact ⟨⟨lowCarry _ _, highCarry _ _, lll_mod_preinv_ir_eq_steps _ _ _ _ _ _ hn.le⟩,
    lll_mod_preinv_ir_correct_of_configured this hi mid lo cfg bound⟩

open CLPoly.Math

/-- The leading word consumed by divrem and the post-GCD normalization
is read from the represented slice before inversion. -/
def DenseLeadPath (this : DenseUPolyZp) : Prop :=
  ∀ (heap : RawHeap) (ptr : RawPtr UInt64) (n : Nat)
    (poly : Polynomial (ZMod this._p.toNat)), 0 < n →
    CLPoly.Impl.StrictEuclidRefinement.RawDensePolyRep this heap ptr n poly →
    ∃ lead, heap.readU64 ptr (n-1) = .ok lead ∧
      0 < lead.toNat ∧ lead.toNat < this._p.toNat ∧ InverseEntryPath this lead

/-- The carry and reduction paths do not need reduced operands. The initial
inverse division needs a nonzero residue, but not its upper bound. -/
def WordCalls (this : DenseUPolyZp) : Prop :=
  Generated.StrictGCD.Requirements.preinverse (this._p <<< this._norm) ∧
  DenseLeadPath this ∧ (∀ a : UInt64, 0 < a.toNat → InverseEntryPath this a) ∧
  (∀ a b : UInt64, MultiplyPath this a b) ∧
  ∀ hi mid lo : UInt64, ReductionPath this hi mid lo

theorem wordCalls (this : DenseUPolyZp)
    (cfg : DensePreinvConfigured this) :
    WordCalls this := by
  have hn := (densePreinvConfigured_conditions this cfg).1
  have inverse : ∀ a : UInt64, 0 < a.toNat → InverseEntryPath this a := by
    intro a pos
    have first := firstRemainder a pos
    exact ⟨first, cfg.1, inverseLoop 1 0 (this._p % a) a this._p this._p cfg.1 (.inl first), rfl⟩
  refine ⟨(preinverseEntry this cfg).1, ?_, inverse, ?_, ?_⟩
  · intro heap ptr n poly pos rep
    have top := CLPoly.Impl.StrictDivremRefinement.normaliseU64_poly_last_coeff_ne_zero
      heap ptr n this._p.toNat n poly rep.1 rep.2.2.1 rep.2.1 rep.2.2.2 (Nat.ne_of_gt pos)
    obtain ⟨lead, read, coeff⟩ := CLPoly.Impl.StrictDivremRefinement.slicePolyRep_coeff
      heap ptr n this._p.toNat poly rep.2.2.1 (n-1) (by omega)
    have nz : 0 < lead.toNat := by
      apply Nat.pos_of_ne_zero
      intro zero
      apply top
      rw [coeff, zero, Nat.cast_zero]
    exact ⟨lead, read, nz, rep.2.1 _ _ (by omega) read, inverse lead nz⟩
  · intro a b
    exact ⟨mulCarry _ _, cfg.1, nmod_mul_eq_preinvRoundIR_core this a b cfg.1⟩
  · intro hi mid lo
    exact ⟨lowCarry _ _, highCarry _ _,
      lll_mod_preinv_ir_eq_steps _ _ _ _ _ _ hn.le⟩

theorem gcdEntry (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (left right : SparsePolyZp)
    (workspace : StrictDDF.RawGCDWorkspace this left right)
    (cl : SparsePolyZp.Canonical this._p.toNat left)
    (cr : SparsePolyZp.Canonical this._p.toNat right)
    (nl : SparsePolyZp.toPoly this._p.toNat left ≠ 0)
    (nr : SparsePolyZp.toPoly this._p.toNat right ≠ 0) :
    WordCalls this ∧ ∃ result,
      StrictDDF.strictGCDIR this left right workspace = .ok result ∧
      SparsePolyZp.Canonical this._p.toNat result ∧
      SparsePolyZp.toPoly this._p.toNat result = normalize
        (EuclideanDomain.gcd (SparsePolyZp.toPoly this._p.toNat left)
          (SparsePolyZp.toPoly this._p.toNat right)) :=
  ⟨wordCalls this workspace.hcfg, StrictDDF.strictGCDIR_refines this left right workspace
    cl cr nl nr⟩

end Refinement.Pass8Requirements
