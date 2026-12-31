import CLPoly.Refinement.Hensel.DivmodVHC

/-! Termination, Bézout identity and monic gcd for the extended Euclidean algorithm. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

/-- Reachability through concrete successful source EEA iterations. -/
inductive HenselEEAPrefix (ops : Generated.StrictHensel.HenselEEARawOps)
    (initial : Generated.StrictHensel.HenselEEAState) :
    Generated.StrictHensel.HenselEEAState → Prop
  | refl : HenselEEAPrefix ops initial initial
  | step (state : Generated.StrictHensel.HenselEEAState)
      (quotient remainder : SparsePolyZp)
      (hprefix : HenselEEAPrefix ops initial state)
      (hcontinue : ¬ state.r1.isEmpty = true)
      (hrun : ops.divmod state.r0 state.r1 = .ok (quotient, remainder)) :
      HenselEEAPrefix ops initial
        (Generated.StrictHensel.henselEEANextState state quotient remainder)

/-- Safety assumptions for all states reachable by actual raw EEA division
results.  Neither field supplies the final GCD or Bézout coefficients. -/
structure HenselEEAExecutionInvariant
    (ops : Generated.StrictHensel.HenselEEARawOps)
    (initial : Generated.StrictHensel.HenselEEAState) : Prop where
  divisionReady : ∀ state,
    HenselEEAPrefix ops initial state → ¬ state.r1.isEmpty = true →
    ∃ quotient remainder,
      ops.divmod state.r0 state.r1 = .ok (quotient, remainder)
  finalNonempty : ∀ state,
    HenselEEAPrefix ops initial state → state.r1.isEmpty = true →
    ∃ leading, state.r0[0]? = some leading
  inverseReady : ∀ state leading,
    HenselEEAPrefix ops initial state → state.r1.isEmpty = true →
    state.r0[0]? = some leading →
    ∃ inverse, ops.inverse leading.2 = .ok inverse
  scaleReady : ∀ state leading inverse,
    HenselEEAPrefix ops initial state → state.r1.isEmpty = true →
    state.r0[0]? = some leading →
    ops.inverse leading.2 = .ok inverse →
    ∃ gcd s t,
      ops.scaleNormalize inverse state.r0 = .ok gcd ∧
      ops.scaleNormalize inverse state.s0 = .ok s ∧
      ops.scaleNormalize inverse state.t0 = .ok t

/-- Exact semantic execution trace of the source extended-Euclidean loop. -/
inductive HenselEEACorrect
    (ops : Generated.StrictHensel.HenselEEARawOps) :
    Generated.StrictHensel.HenselEEAState →
      (SparsePolyZp × SparsePolyZp × SparsePolyZp) → Prop
  | done (state : Generated.StrictHensel.HenselEEAState)
      (leading : UMonomial × Zp) (inverse : Zp)
      (gcd s t : SparsePolyZp)
      (hdone : state.r1.isEmpty = true)
      (hleading : state.r0[0]? = some leading)
      (hinverse : ops.inverse leading.2 = .ok inverse)
      (hgcd : ops.scaleNormalize inverse state.r0 = .ok gcd)
      (hs : ops.scaleNormalize inverse state.s0 = .ok s)
      (ht : ops.scaleNormalize inverse state.t0 = .ok t) :
      HenselEEACorrect ops state (gcd, s, t)
  | step (state : Generated.StrictHensel.HenselEEAState)
      (quotient remainder : SparsePolyZp)
      (output : SparsePolyZp × SparsePolyZp × SparsePolyZp)
      (hcontinue : ¬ state.r1.isEmpty = true)
      (hrun : ops.divmod state.r0 state.r1 = .ok (quotient, remainder))
      (htail : HenselEEACorrect ops
        (Generated.StrictHensel.henselEEANextState state quotient remainder)
        output) :
      HenselEEACorrect ops state output

private theorem henselEEARefinesAux
    (ops : Generated.StrictHensel.HenselEEARawOps)
    (termination : Generated.StrictHensel.HenselEEATermination ops)
    (initial state : Generated.StrictHensel.HenselEEAState)
    (hinvariant : HenselEEAExecutionInvariant ops initial)
    (hprefix : HenselEEAPrefix ops initial state) :
    ∃ output,
      Generated.StrictHensel.__polynomial_GCD_eea_raw_ir ops termination state =
        .ok output ∧
      HenselEEACorrect ops state output := by
  rw [Generated.StrictHensel.__polynomial_GCD_eea_raw_ir]
  split
  · rename_i hdone
    rcases hinvariant.finalNonempty state hprefix hdone with
      ⟨leading, hleading⟩
    rcases hinvariant.inverseReady state leading hprefix hdone hleading with
      ⟨inverse, hinverse⟩
    rcases hinvariant.scaleReady state leading inverse hprefix hdone hleading
        hinverse with ⟨gcd, s, t, hgcd, hs, ht⟩
    rw [hleading]
    simp only
    rw [hinverse]
    simp only [hgcd, hs, ht, bind, Except.bind]
    exact ⟨(gcd, s, t), rfl,
      .done state leading inverse gcd s t hdone hleading hinverse hgcd hs ht⟩
  · rename_i hcontinue
    rcases hinvariant.divisionReady state hprefix hcontinue with
      ⟨quotient, remainder, hrun⟩
    rw [hrun]
    rcases henselEEARefinesAux ops termination initial
        (Generated.StrictHensel.henselEEANextState state quotient remainder)
        hinvariant (.step state quotient remainder hprefix hcontinue hrun) with
      ⟨output, htailRun, htailCorrect⟩
    exact ⟨output, htailRun,
      .step state quotient remainder output hcontinue hrun htailCorrect⟩
termination_by termination.measure state
decreasing_by
  apply termination.decreases
  · assumption
  · assumption

/-- Raw-to-safe semantic bridge for the strict well-founded EEA control flow.
This theorem is intentionally generic only in the executable raw divmod
boundary; tree construction will instantiate it with the strict generated
quotient/remainder implementation before publishing an entry contract. -/
theorem __polynomial_GCD_eea_raw_ir_refines
    (ops : Generated.StrictHensel.HenselEEARawOps)
    (termination : Generated.StrictHensel.HenselEEATermination ops)
    (initial : Generated.StrictHensel.HenselEEAState)
    (hinvariant : HenselEEAExecutionInvariant ops initial) :
    ∃ output,
      Generated.StrictHensel.__polynomial_GCD_eea_raw_ir ops termination
          initial = .ok output ∧
      HenselEEACorrect ops initial output :=
  henselEEARefinesAux ops termination initial initial hinvariant .refl

/-- The actual source EEA decreases by the leading degree of its current
second remainder.  Empty remainders receive measure zero. -/
def henselEEAMeasure
    (state : Generated.StrictHensel.HenselEEAState) : Nat :=
  if h : 0 < state.r1.size then state.r1[0].1.deg + 1 else 0

/-- Well-founded evidence for the concrete Hensel EEA division operation.
The decrease is derived from every successful raw VHC remainder, rather than
from a fuel counter or a separately supplied specification result. -/
def strictHenselEEATermination (this : DenseUPolyZp) :
    Generated.StrictHensel.HenselEEATermination
      (strictHenselEEARawOps this) where
  measure := henselEEAMeasure
  decreases := by
    intro state quotient remainder hcontinue hrun
    have hr1Ne : state.r1 ≠ #[] := by
      simpa [Array.isEmpty_iff] using hcontinue
    have hr1 : 0 < state.r1.size := by
      have hr1Size : state.r1.size ≠ 0 := by
        intro hzero
        apply hr1Ne
        exact Array.eq_empty_of_size_eq_zero hzero
      omega
    have hbelow := henselDivmodVHCIR_remainderBelow_of_success this state.r0
      state.r1 quotient remainder hr1 (by
        simpa [strictHenselEEARawOps] using hrun)
    by_cases hremZero : remainder.size = 0
    · simp [henselEEAMeasure,
        Generated.StrictHensel.henselEEANextState, hr1, hremZero]
    · have hrem : 0 < remainder.size := Nat.pos_of_ne_zero hremZero
      have hleadLt : remainder[0].1.deg < state.r1[0].1.deg :=
        hbelow remainder[0] (Array.getElem_mem_toList hrem)
      simp only [henselEEAMeasure,
        Generated.StrictHensel.henselEEANextState]
      rw [dif_pos hrem, dif_pos hr1]
      omega

/-- Canonicality and nonemptiness facts transported by the actual EEA
quotient/remainder calls. -/
structure StrictHenselEEAStateInvariant (p : Nat)
    (state : Generated.StrictHensel.HenselEEAState) : Prop where
  r0Canonical : CLPoly.Math.SparsePolyZp.Canonical p state.r0
  r1Canonical : CLPoly.Math.SparsePolyZp.Canonical p state.r1
  r0Nonempty : 0 < state.r0.size

theorem strictHenselEEAPrefix_stateInvariant
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (initial : Generated.StrictHensel.HenselEEAState)
    (hinitial : StrictHenselEEAStateInvariant this._p.toNat initial) :
    ∀ state, HenselEEAPrefix (strictHenselEEARawOps this) initial state →
      StrictHenselEEAStateInvariant this._p.toNat state := by
  intro state hprefix
  induction hprefix with
  | refl => exact hinitial
  | step state quotient remainder hprefix hcontinue hrun ih =>
      have hr1Ne : state.r1 ≠ #[] := by
        simpa [Array.isEmpty_iff] using hcontinue
      have hr1 : 0 < state.r1.size := by
        have hr1Size : state.r1.size ≠ 0 := by
          intro hzero
          apply hr1Ne
          exact Array.eq_empty_of_size_eq_zero hzero
        omega
      rcases henselDivmodVHCIR_refines this state.r0 state.r1 hcfg
          ih.r0Canonical ih.r1Canonical hr1 with
        ⟨output, houtputRun, houtputCorrect⟩
      have hrun' : henselDivmodVHCIR this state.r0 state.r1 =
          .ok (quotient, remainder) := by
        simpa [strictHenselEEARawOps] using hrun
      have houtput : output = (quotient, remainder) :=
        Except.ok.inj (houtputRun.symm.trans hrun')
      subst output
      exact ⟨ih.r1Canonical, houtputCorrect.remainderCanonical, hr1⟩

/-- Concrete raw-to-safe readiness for the well-founded Hensel EEA.  The
invariant is derived along actual successful VHC calls. -/
def strictHenselEEAExecutionInvariant
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (initial : Generated.StrictHensel.HenselEEAState)
    (hinitial : StrictHenselEEAStateInvariant this._p.toNat initial) :
    HenselEEAExecutionInvariant (strictHenselEEARawOps this) initial where
  divisionReady := by
    intro state hprefix hcontinue
    have hstate := strictHenselEEAPrefix_stateInvariant this hcfg initial
      hinitial state hprefix
    have hr1Ne : state.r1 ≠ #[] := by
      simpa [Array.isEmpty_iff] using hcontinue
    have hr1 : 0 < state.r1.size := by
      have hr1Size : state.r1.size ≠ 0 := by
        intro hzero
        apply hr1Ne
        exact Array.eq_empty_of_size_eq_zero hzero
      omega
    rcases henselDivmodVHCIR_refines this state.r0 state.r1 hcfg
        hstate.r0Canonical hstate.r1Canonical hr1 with
      ⟨⟨quotient, remainder⟩, hrun, _⟩
    exact ⟨quotient, remainder, by
      simpa [strictHenselEEARawOps] using hrun⟩
  finalNonempty := by
    intro state hprefix _
    have hstate := strictHenselEEAPrefix_stateInvariant this hcfg initial
      hinitial state hprefix
    exact ⟨state.r0[0]'hstate.r0Nonempty,
      Array.getElem?_eq_getElem hstate.r0Nonempty⟩
  inverseReady := by
    intro state leading hprefix _ hread
    have hstate := strictHenselEEAPrefix_stateInvariant this hcfg initial
      hinitial state hprefix
    have hlead : leading.2.val ≠ 0 := by
      rw [Array.getElem?_eq_getElem hstate.r0Nonempty] at hread
      rw [← Option.some.inj hread]
      exact hstate.r0Canonical.2.2 _ (Array.getElem_mem_toList hstate.r0Nonempty)
    let inverse : Zp :=
      { val := Generated.StrictGCD.dense_upoly_zp_nmod_inv_ir this
          leading.2.val hcfg.1 hlead,
        prime := this._p }
    exact ⟨inverse, by simp [strictHenselEEARawOps, inverse, hcfg.1, hlead]⟩
  scaleReady := by
    intro state leading inverse _ _ _ _
    simp only [strictHenselEEARawOps, strictHenselEEAScaleNormalizeIR, dif_pos hcfg.1]
    exact ⟨SparsePolyZp.normalization (state.r0.map fun term =>
        (term.1,
          { val := Generated.StrictGCD.dense_upoly_zp_nmod_mul_ir this
              term.2.val inverse.val hcfg.1,
            prime := this._p })),
      SparsePolyZp.normalization (state.s0.map fun term =>
        (term.1,
          { val := Generated.StrictGCD.dense_upoly_zp_nmod_mul_ir this
              term.2.val inverse.val hcfg.1,
            prime := this._p })),
      SparsePolyZp.normalization (state.t0.map fun term =>
        (term.1,
          { val := Generated.StrictGCD.dense_upoly_zp_nmod_mul_ir this
              term.2.val inverse.val hcfg.1,
            prime := this._p })), rfl, rfl, rfl⟩

/-- The generated EEA now runs with the concrete VHC divmod implementation
and its degree-based well-founded recursion. -/
theorem strictHenselEEAIR_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (initial : Generated.StrictHensel.HenselEEAState)
    (hinitial : StrictHenselEEAStateInvariant this._p.toNat initial) :
    ∃ output,
      Generated.StrictHensel.__polynomial_GCD_eea_raw_ir
          (strictHenselEEARawOps this) (strictHenselEEATermination this)
          initial = .ok output ∧
      HenselEEACorrect (strictHenselEEARawOps this) initial output :=
  __polynomial_GCD_eea_raw_ir_refines (strictHenselEEARawOps this)
    (strictHenselEEATermination this) initial
    (strictHenselEEAExecutionInvariant this hcfg initial hinitial)

theorem henselEEANormalization_toPoly (p : Nat) (f : SparsePolyZp) :
    CLPoly.Math.SparsePolyZp.toPoly p (SparsePolyZp.normalization f) =
      CLPoly.Math.SparsePolyZp.toPoly p f := by
  unfold SparsePolyZp.normalization CLPoly.Math.SparsePolyZp.toPoly
  rw [Array.toList_filter]
  induction f.toList with
  | nil => simp [CLPoly.Math.listSum]
  | cons term rest ih =>
      rcases term with ⟨monomial, coefficient⟩
      by_cases hzero : coefficient.val = 0
      · simpa [hzero, CLPoly.Math.listSum, CLPoly.Math.Zp.toZMod] using ih
      · simp [hzero, CLPoly.Math.listSum, ih]

theorem henselEEANormalization_wellFormed (p : Nat) (f : SparsePolyZp)
    (hf : CLPoly.Math.SparsePolyZp.WellFormed_arr p f) :
    CLPoly.Math.SparsePolyZp.WellFormed_arr p
      (SparsePolyZp.normalization f) := by
  intro term hterm
  unfold SparsePolyZp.normalization at hterm
  rw [Array.toList_filter] at hterm
  exact hf term (List.mem_of_mem_filter hterm)

theorem strictHenselEEAMulCoefficientIR_refines
    (this : DenseUPolyZp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (left right : Zp)
    (hleft : CLPoly.Math.Zp.Reduced this._p.toNat left) :
    CLPoly.Math.Zp.Reduced this._p.toNat
        (strictHenselEEAMulCoefficientIR this hcfg.1 left right) ∧
      CLPoly.Math.Zp.toZMod this._p.toNat
          (strictHenselEEAMulCoefficientIR this hcfg.1 left right) =
        CLPoly.Math.Zp.toZMod this._p.toNat left *
          CLPoly.Math.Zp.toZMod this._p.toNat right := by
  have hp : 0 < this._p.toNat := by
    exact lt_of_le_of_lt (Nat.zero_le _) hleft.2
  have hmul :=
    CLPoly.Impl.StrictWordArithmetic.nmod_mul_ir_correct_of_configured this
      left.val right.val hcfg hleft.2
  have hbound :
      (Generated.StrictGCD.dense_upoly_zp_nmod_mul_ir this left.val
          right.val hcfg.1).toNat < this._p.toNat := by
    rw [hmul]
    exact Nat.mod_lt _ hp
  refine ⟨⟨rfl, hbound⟩, ?_⟩
  unfold strictHenselEEAMulCoefficientIR CLPoly.Math.Zp.toZMod
  dsimp only
  rw [hmul, ZMod.natCast_mod]
  push_cast
  rfl

private theorem strictHenselEEAScaleList_toPoly
    (this : DenseUPolyZp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (coefficient : Zp) :
    ∀ terms : List (UMonomial × Zp),
      CLPoly.Math.SparsePolyZp.AllReduced this._p.toNat terms →
      CLPoly.Math.listSum this._p.toNat
          (terms.map fun term =>
            (term.1, strictHenselEEAMulCoefficientIR this hcfg.1 term.2 coefficient)) =
        Polynomial.C (CLPoly.Math.Zp.toZMod this._p.toNat coefficient) *
          CLPoly.Math.listSum this._p.toNat terms := by
  intro terms hterms
  induction terms with
  | nil => simp [CLPoly.Math.listSum]
  | cons term rest ih =>
      have hterm := hterms term List.mem_cons_self
      have hrest : CLPoly.Math.SparsePolyZp.AllReduced this._p.toNat rest :=
        fun item hitem => hterms item (List.mem_cons_of_mem term hitem)
      have hcoefficient :=
        strictHenselEEAMulCoefficientIR_refines this hcfg term.2 coefficient
          hterm
      rcases term with ⟨monomial, value⟩
      simp only [List.map_cons, CLPoly.Math.listSum_cons]
      rw [hcoefficient.2, ih hrest]
      rw [mul_add, Polynomial.C_mul_monomial]
      ring

/-- Exact semantic contract for one of the three terminal source scaling
loops followed by sparse normalization. -/
theorem strictHenselEEAScaleNormalizeIR_refines
    (this : DenseUPolyZp)
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (coefficient : Zp) (f : SparsePolyZp)
    (hf : CLPoly.Math.SparsePolyZp.WellFormed_arr this._p.toNat f) :
    ∃ output,
      strictHenselEEAScaleNormalizeIR this coefficient f = .ok output ∧
      CLPoly.Math.SparsePolyZp.WellFormed_arr this._p.toNat output ∧
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output =
        Polynomial.C (CLPoly.Math.Zp.toZMod this._p.toNat coefficient) *
          CLPoly.Math.SparsePolyZp.toPoly this._p.toNat f := by
  let mapped := f.map fun term =>
    (term.1, strictHenselEEAMulCoefficientIR this hcfg.1 term.2 coefficient)
  let output := SparsePolyZp.normalization mapped
  have hmapped : CLPoly.Math.SparsePolyZp.WellFormed_arr this._p.toNat
      mapped := by
    intro term hterm
    dsimp only [mapped] at hterm
    rw [Array.toList_map, List.mem_map] at hterm
    rcases hterm with ⟨source, hsource, rfl⟩
    exact (strictHenselEEAMulCoefficientIR_refines this hcfg source.2
      coefficient (hf source hsource)).1
  refine ⟨output, by simp [strictHenselEEAScaleNormalizeIR, hcfg.1, output, mapped],
    henselEEANormalization_wellFormed this._p.toNat mapped hmapped, ?_⟩
  rw [henselEEANormalization_toPoly this._p.toNat mapped]
  unfold CLPoly.Math.SparsePolyZp.toPoly
  rw [show mapped.toList = f.toList.map (fun term =>
      (term.1, strictHenselEEAMulCoefficientIR this hcfg.1 term.2 coefficient)) by
    simp [mapped]]
  exact strictHenselEEAScaleList_toPoly this hcfg coefficient f.toList hf

/-- The two source remainder registers are represented by the corresponding
Bézout coefficient registers throughout the actual EEA assignments. -/
structure StrictHenselEEAAlgebraicInvariant (p : Nat)
    (left right : SparsePolyZp)
    (state : Generated.StrictHensel.HenselEEAState) : Prop where
  s0WellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p state.s0
  s1WellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p state.s1
  t0WellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p state.t0
  t1WellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p state.t1
  r0Equation :
    CLPoly.Math.SparsePolyZp.toPoly p state.r0 =
      CLPoly.Math.SparsePolyZp.toPoly p state.s0 *
          CLPoly.Math.SparsePolyZp.toPoly p left +
        CLPoly.Math.SparsePolyZp.toPoly p state.t0 *
          CLPoly.Math.SparsePolyZp.toPoly p right
  r1Equation :
    CLPoly.Math.SparsePolyZp.toPoly p state.r1 =
      CLPoly.Math.SparsePolyZp.toPoly p state.s1 *
          CLPoly.Math.SparsePolyZp.toPoly p left +
        CLPoly.Math.SparsePolyZp.toPoly p state.t1 *
          CLPoly.Math.SparsePolyZp.toPoly p right

/-- One concrete EEA assignment block preserves the Bézout equations.  The
new remainder equation uses the quotient and remainder returned by the actual
VHC call. -/
theorem StrictHenselEEAAlgebraicInvariant.step
    (p : Nat) (left right : SparsePolyZp)
    (state : Generated.StrictHensel.HenselEEAState)
    (quotient remainder : SparsePolyZp)
    (hp : 0 < p)
    (hr1 : 0 < state.r1.size)
    (hinvariant : StrictHenselEEAAlgebraicInvariant p left right state)
    (hdivmod : HenselDivmodVHCResultCorrect p state.r0 state.r1
      hr1 (quotient, remainder)) :
    StrictHenselEEAAlgebraicInvariant p left right
      (Generated.StrictHensel.henselEEANextState state quotient remainder) := by
  let qs := SparsePolyZp.mulImpl quotient state.s1
  let qt := SparsePolyZp.mulImpl quotient state.t1
  let sRaw := SparsePolyZp.subImpl state.s0 qs
  let tRaw := SparsePolyZp.subImpl state.t0 qt
  let s2 := SparsePolyZp.normalization sRaw
  let t2 := SparsePolyZp.normalization tRaw
  have hqWellFormed := hdivmod.quotientCanonical.1
  have hqsWellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p qs := by
    exact CLPoly.Math.SparsePolyZp.WellFormed_arr.mul p hp quotient state.s1
      hqWellFormed hinvariant.s1WellFormed
  have hqtWellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p qt := by
    exact CLPoly.Math.SparsePolyZp.WellFormed_arr.mul p hp quotient state.t1
      hqWellFormed hinvariant.t1WellFormed
  have hsRawWellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p sRaw := by
    exact CLPoly.Math.SparsePolyZp.WellFormed_arr.sub p state.s0 qs
      hinvariant.s0WellFormed hqsWellFormed
  have htRawWellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p tRaw := by
    exact CLPoly.Math.SparsePolyZp.WellFormed_arr.sub p state.t0 qt
      hinvariant.t0WellFormed hqtWellFormed
  have hs2WellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p s2 :=
    henselEEANormalization_wellFormed p sRaw hsRawWellFormed
  have ht2WellFormed : CLPoly.Math.SparsePolyZp.WellFormed_arr p t2 :=
    henselEEANormalization_wellFormed p tRaw htRawWellFormed
  have hqsPoly : CLPoly.Math.SparsePolyZp.toPoly p qs =
      CLPoly.Math.SparsePolyZp.toPoly p quotient *
        CLPoly.Math.SparsePolyZp.toPoly p state.s1 := by
    exact CLPoly.Math.SparsePolyZp.toPoly_mul p hp quotient state.s1
      hqWellFormed hinvariant.s1WellFormed
  have hqtPoly : CLPoly.Math.SparsePolyZp.toPoly p qt =
      CLPoly.Math.SparsePolyZp.toPoly p quotient *
        CLPoly.Math.SparsePolyZp.toPoly p state.t1 := by
    exact CLPoly.Math.SparsePolyZp.toPoly_mul p hp quotient state.t1
      hqWellFormed hinvariant.t1WellFormed
  have hs2Poly : CLPoly.Math.SparsePolyZp.toPoly p s2 =
      CLPoly.Math.SparsePolyZp.toPoly p state.s0 -
        CLPoly.Math.SparsePolyZp.toPoly p quotient *
          CLPoly.Math.SparsePolyZp.toPoly p state.s1 := by
    rw [henselEEANormalization_toPoly p sRaw]
    change CLPoly.Math.SparsePolyZp.toPoly p (state.s0 - qs) = _
    rw [CLPoly.Math.SparsePolyZp.toPoly_sub p hp state.s0 qs
      hinvariant.s0WellFormed hqsWellFormed, hqsPoly]
  have ht2Poly : CLPoly.Math.SparsePolyZp.toPoly p t2 =
      CLPoly.Math.SparsePolyZp.toPoly p state.t0 -
        CLPoly.Math.SparsePolyZp.toPoly p quotient *
          CLPoly.Math.SparsePolyZp.toPoly p state.t1 := by
    rw [henselEEANormalization_toPoly p tRaw]
    change CLPoly.Math.SparsePolyZp.toPoly p (state.t0 - qt) = _
    rw [CLPoly.Math.SparsePolyZp.toPoly_sub p hp state.t0 qt
      hinvariant.t0WellFormed hqtWellFormed, hqtPoly]
  change StrictHenselEEAAlgebraicInvariant p left right
    { r0 := state.r1, r1 := remainder, s0 := state.s1, s1 := s2,
      t0 := state.t1, t1 := t2 }
  refine ⟨hinvariant.s1WellFormed, hs2WellFormed,
    hinvariant.t1WellFormed, ht2WellFormed, hinvariant.r1Equation, ?_⟩
  have hremEquation :
      CLPoly.Math.SparsePolyZp.toPoly p remainder =
        CLPoly.Math.SparsePolyZp.toPoly p state.r0 -
          CLPoly.Math.SparsePolyZp.toPoly p quotient *
            CLPoly.Math.SparsePolyZp.toPoly p state.r1 := by
    rw [← hdivmod.equation]
    ring
  rw [hremEquation, hinvariant.r0Equation, hinvariant.r1Equation,
    hs2Poly, ht2Poly]
  ring

/-- Every state reached by the concrete generated EEA maintains both Bézout
representations. -/
theorem strictHenselEEAPrefix_algebraicInvariant
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (left right : SparsePolyZp)
    (initial : Generated.StrictHensel.HenselEEAState)
    (hexec : StrictHenselEEAStateInvariant this._p.toNat initial)
    (halgebra : StrictHenselEEAAlgebraicInvariant this._p.toNat left right
      initial) :
    ∀ state, HenselEEAPrefix (strictHenselEEARawOps this) initial state →
      StrictHenselEEAAlgebraicInvariant this._p.toNat left right state := by
  intro state hprefix
  induction hprefix with
  | refl => exact halgebra
  | step state quotient remainder hprefix hcontinue hrun ih =>
      have hstate := strictHenselEEAPrefix_stateInvariant this hcfg initial
        hexec state hprefix
      have hr1Ne : state.r1 ≠ #[] := by
        simpa [Array.isEmpty_iff] using hcontinue
      have hr1 : 0 < state.r1.size := by
        have hr1Size : state.r1.size ≠ 0 := by
          intro hzero
          apply hr1Ne
          exact Array.eq_empty_of_size_eq_zero hzero
        omega
      rcases henselDivmodVHCIR_refines this state.r0 state.r1 hcfg
          hstate.r0Canonical hstate.r1Canonical hr1 with
        ⟨output, houtputRun, houtputCorrect⟩
      have hrun' : henselDivmodVHCIR this state.r0 state.r1 =
          .ok (quotient, remainder) := by
        simpa [strictHenselEEARawOps] using hrun
      have houtput : output = (quotient, remainder) :=
        Except.ok.inj (houtputRun.symm.trans hrun')
      subst output
      exact StrictHenselEEAAlgebraicInvariant.step this._p.toNat left right
        state quotient remainder (Fact.out : Nat.Prime this._p.toNat).pos
          hr1 ih houtputCorrect

/-- The three arrays returned by the concrete generated EEA satisfy the
Bézout equation.  The proof follows the actual successful raw trace; at the
terminal state it uses the three generated coefficient-scaling executions. -/
theorem strictHenselEEACorrect_bezout
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (left right : SparsePolyZp)
    (state : Generated.StrictHensel.HenselEEAState)
    (output : SparsePolyZp × SparsePolyZp × SparsePolyZp)
    (hstate : StrictHenselEEAStateInvariant this._p.toNat state)
    (halgebra : StrictHenselEEAAlgebraicInvariant this._p.toNat left right
      state)
    (hcorrect : HenselEEACorrect (strictHenselEEARawOps this) state output) :
    CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1 =
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.2.1 *
          CLPoly.Math.SparsePolyZp.toPoly this._p.toNat left +
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.2.2 *
          CLPoly.Math.SparsePolyZp.toPoly this._p.toNat right := by
  induction hcorrect with
  | done state leading inverse gcd s t hdone hleading hinverse hgcd hs ht =>
      rcases strictHenselEEAScaleNormalizeIR_refines this hcfg inverse
          state.r0 hstate.r0Canonical.1 with
        ⟨gcd', hgcdRun, _, hgcdPoly⟩
      rcases strictHenselEEAScaleNormalizeIR_refines this hcfg inverse
          state.s0 halgebra.s0WellFormed with
        ⟨s', hsRun, _, hsPoly⟩
      rcases strictHenselEEAScaleNormalizeIR_refines this hcfg inverse
          state.t0 halgebra.t0WellFormed with
        ⟨t', htRun, _, htPoly⟩
      have hgcdEq : gcd' = gcd := Except.ok.inj (hgcdRun.symm.trans (by
        simpa [strictHenselEEARawOps] using hgcd))
      have hsEq : s' = s := Except.ok.inj (hsRun.symm.trans (by
        simpa [strictHenselEEARawOps] using hs))
      have htEq : t' = t := Except.ok.inj (htRun.symm.trans (by
        simpa [strictHenselEEARawOps] using ht))
      subst gcd'
      subst s'
      subst t'
      rw [hgcdPoly, hsPoly, htPoly, halgebra.r0Equation]
      ring
  | step state quotient remainder output hcontinue hrun htail ih =>
      have hr1Ne : state.r1 ≠ #[] := by
        simpa [Array.isEmpty_iff] using hcontinue
      have hr1 : 0 < state.r1.size := by
        have hr1Size : state.r1.size ≠ 0 := by
          intro hzero
          apply hr1Ne
          exact Array.eq_empty_of_size_eq_zero hzero
        omega
      rcases henselDivmodVHCIR_refines this state.r0 state.r1 hcfg
          hstate.r0Canonical hstate.r1Canonical hr1 with
        ⟨actual, hactualRun, hactualCorrect⟩
      have hrun' : henselDivmodVHCIR this state.r0 state.r1 =
          .ok (quotient, remainder) := by
        simpa [strictHenselEEARawOps] using hrun
      have hactual : actual = (quotient, remainder) :=
        Except.ok.inj (hactualRun.symm.trans hrun')
      subst actual
      have hnextState : StrictHenselEEAStateInvariant this._p.toNat
          (Generated.StrictHensel.henselEEANextState state quotient
            remainder) :=
        ⟨hstate.r1Canonical, hactualCorrect.remainderCanonical, hr1⟩
      have hnextAlgebra := StrictHenselEEAAlgebraicInvariant.step
        this._p.toNat left right state quotient remainder
          (Fact.out : Nat.Prime this._p.toNat).pos hr1
        halgebra hactualCorrect
      exact ih hnextState hnextAlgebra

theorem henselEEAToPoly_leadingCoeff_eq_head
    (p : Nat) [Fact (Nat.Prime p)] (f : SparsePolyZp)
    (hcanonical : CLPoly.Math.SparsePolyZp.Canonical p f)
    (hnonempty : 0 < f.size) :
    (CLPoly.Math.SparsePolyZp.toPoly p f).leadingCoeff =
      CLPoly.Math.Zp.toZMod p f[0].2 := by
  have hdegree :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
      p f hcanonical hnonempty
  have hnatDegree : (CLPoly.Math.SparsePolyZp.toPoly p f).natDegree =
      f[0].1.deg := Polynomial.natDegree_eq_of_degree_eq_some hdegree
  have hlistNonempty : f.toList ≠ [] := by
    intro hempty
    have hlength := congrArg List.length hempty
    have hsizeZero : f.size = 0 := by simpa using hlength
    exact (Nat.ne_of_gt hnonempty) hsizeZero
  obtain ⟨head, rest, hlist⟩ := List.exists_cons_of_ne_nil hlistNonempty
  have hheadEq : head = f[0] := by
    have hget := Array.getElem_toList hnonempty
    simpa [hlist] using hget
  have hchain : List.IsChain
      (fun a b : UMonomial × Zp => a.1.deg > b.1.deg)
      (head :: rest) := by
    simpa [hlist] using hcanonical.2.1
  rw [Polynomial.leadingCoeff, hnatDegree]
  unfold CLPoly.Math.SparsePolyZp.toPoly
  rw [hlist, ← hheadEq]
  exact CLPoly.Math.listSum_coeff_at_head p head rest hchain

/-- The first component returned by the generated EEA is monic.  Its terminal
leading coefficient is normalized by the actual generated inverse and
multiplication calls. -/
theorem strictHenselEEACorrect_monic
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (state : Generated.StrictHensel.HenselEEAState)
    (output : SparsePolyZp × SparsePolyZp × SparsePolyZp)
    (hstate : StrictHenselEEAStateInvariant this._p.toNat state)
    (hcorrect : HenselEEACorrect (strictHenselEEARawOps this) state output) :
    (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1).Monic := by
  induction hcorrect with
  | done state leading inverse gcd s t hdone hleading hinverse hgcd hs ht =>
      let head := state.r0[0]'hstate.r0Nonempty
      have hheadOpt : state.r0[0]? = some head := by
        simpa [head] using Array.getElem?_eq_getElem hstate.r0Nonempty
      have hleadingEq : leading = head :=
        Option.some.inj (hleading.symm.trans hheadOpt)
      subst leading
      have hheadMem : head ∈ state.r0.toList := by
        simpa [head] using Array.getElem_mem_toList state.r0 0
          hstate.r0Nonempty
      have hheadReduced := hstate.r0Canonical.1 head hheadMem
      have hheadNonzero := hstate.r0Canonical.2.2 head hheadMem
      rcases strictHenselEEARawOps_inverse_refines this head.2
          hheadReduced hheadNonzero with
        ⟨inverse', hinverseRun, _, hinverseField⟩
      have hinverseEq : inverse' = inverse := Except.ok.inj
        (hinverseRun.symm.trans hinverse)
      subst inverse'
      rcases strictHenselEEAScaleNormalizeIR_refines this hcfg inverse
          state.r0 hstate.r0Canonical.1 with
        ⟨gcd', hgcdRun, _, hgcdPoly⟩
      have hgcdEq : gcd' = gcd := Except.ok.inj (hgcdRun.symm.trans (by
        simpa [strictHenselEEARawOps] using hgcd))
      subst gcd'
      rw [hgcdPoly]
      apply Polynomial.monic_C_mul_of_mul_leadingCoeff_eq_one
      rw [henselEEAToPoly_leadingCoeff_eq_head this._p.toNat state.r0
        hstate.r0Canonical hstate.r0Nonempty]
      exact hinverseField
  | step state quotient remainder output hcontinue hrun htail ih =>
      have hr1Ne : state.r1 ≠ #[] := by
        simpa [Array.isEmpty_iff] using hcontinue
      have hr1 : 0 < state.r1.size := by
        have hr1Size : state.r1.size ≠ 0 := by
          intro hzero
          apply hr1Ne
          exact Array.eq_empty_of_size_eq_zero hzero
        omega
      rcases henselDivmodVHCIR_refines this state.r0 state.r1 hcfg
          hstate.r0Canonical hstate.r1Canonical hr1 with
        ⟨actual, hactualRun, hactualCorrect⟩
      have hrun' : henselDivmodVHCIR this state.r0 state.r1 =
          .ok (quotient, remainder) := by
        simpa [strictHenselEEARawOps] using hrun
      have hactual : actual = (quotient, remainder) :=
        Except.ok.inj (hactualRun.symm.trans hrun')
      subst actual
      exact ih ⟨hstate.r1Canonical, hactualCorrect.remainderCanonical, hr1⟩

/-- The concrete first EEA result divides both remainder registers of the
state from which its raw trace started.  The step case reconstructs the old
dividend from the actual generated quotient/remainder equation. -/
theorem strictHenselEEACorrect_dvd
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (state : Generated.StrictHensel.HenselEEAState)
    (output : SparsePolyZp × SparsePolyZp × SparsePolyZp)
    (hstate : StrictHenselEEAStateInvariant this._p.toNat state)
    (hcorrect : HenselEEACorrect (strictHenselEEARawOps this) state output) :
    CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1 ∣
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat state.r0 ∧
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1 ∣
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat state.r1 := by
  induction hcorrect with
  | done state leading inverse gcd s t hdone hleading hinverse hgcd hs ht =>
      let head := state.r0[0]'hstate.r0Nonempty
      have hheadOpt : state.r0[0]? = some head := by
        simpa [head] using Array.getElem?_eq_getElem hstate.r0Nonempty
      have hleadingEq : leading = head :=
        Option.some.inj (hleading.symm.trans hheadOpt)
      subst leading
      have hheadMem : head ∈ state.r0.toList := by
        simpa [head] using Array.getElem_mem_toList state.r0 0
          hstate.r0Nonempty
      have hheadReduced := hstate.r0Canonical.1 head hheadMem
      have hheadNonzero := hstate.r0Canonical.2.2 head hheadMem
      rcases strictHenselEEARawOps_inverse_refines this head.2
          hheadReduced hheadNonzero with
        ⟨inverse', hinverseRun, _, hinverseField⟩
      have hinverseEq : inverse' = inverse := Except.ok.inj
        (hinverseRun.symm.trans hinverse)
      subst inverse'
      rcases strictHenselEEAScaleNormalizeIR_refines this hcfg inverse
          state.r0 hstate.r0Canonical.1 with
        ⟨gcd', hgcdRun, _, hgcdPoly⟩
      have hgcdEq : gcd' = gcd := Except.ok.inj (hgcdRun.symm.trans (by
        simpa [strictHenselEEARawOps] using hgcd))
      subst gcd'
      constructor
      · refine ⟨Polynomial.C (CLPoly.Math.Zp.toZMod this._p.toNat head.2),
          ?_⟩
        rw [hgcdPoly]
        calc
          CLPoly.Math.SparsePolyZp.toPoly this._p.toNat state.r0 =
              1 * CLPoly.Math.SparsePolyZp.toPoly this._p.toNat state.r0 := by
                ring
          _ = Polynomial.C
                (CLPoly.Math.Zp.toZMod this._p.toNat inverse *
                  CLPoly.Math.Zp.toZMod this._p.toNat head.2) *
                CLPoly.Math.SparsePolyZp.toPoly this._p.toNat state.r0 := by
              rw [hinverseField, Polynomial.C_1]
          _ = (Polynomial.C (CLPoly.Math.Zp.toZMod this._p.toNat inverse) *
                CLPoly.Math.SparsePolyZp.toPoly this._p.toNat state.r0) *
              Polynomial.C
                (CLPoly.Math.Zp.toZMod this._p.toNat head.2) := by
              rw [Polynomial.C_mul]
              ring
      · have hr1Empty : state.r1 = #[] := by
          simpa [Array.isEmpty_iff] using hdone
        rw [hr1Empty, CLPoly.Math.SparsePolyZp.toPoly_empty]
        exact dvd_zero _
  | step state quotient remainder output hcontinue hrun htail ih =>
      have hr1Ne : state.r1 ≠ #[] := by
        simpa [Array.isEmpty_iff] using hcontinue
      have hr1 : 0 < state.r1.size := by
        have hr1Size : state.r1.size ≠ 0 := by
          intro hzero
          apply hr1Ne
          exact Array.eq_empty_of_size_eq_zero hzero
        omega
      rcases henselDivmodVHCIR_refines this state.r0 state.r1 hcfg
          hstate.r0Canonical hstate.r1Canonical hr1 with
        ⟨actual, hactualRun, hactualCorrect⟩
      have hrun' : henselDivmodVHCIR this state.r0 state.r1 =
          .ok (quotient, remainder) := by
        simpa [strictHenselEEARawOps] using hrun
      have hactual : actual = (quotient, remainder) :=
        Except.ok.inj (hactualRun.symm.trans hrun')
      subst actual
      have htailDvd := ih
        ⟨hstate.r1Canonical, hactualCorrect.remainderCanonical, hr1⟩
      rcases htailDvd.1 with ⟨rightWitness, hrightWitness⟩
      rcases htailDvd.2 with ⟨remainderWitness, hremainderWitness⟩
      change CLPoly.Math.SparsePolyZp.toPoly this._p.toNat state.r1 =
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1 *
          rightWitness at hrightWitness
      change CLPoly.Math.SparsePolyZp.toPoly this._p.toNat remainder =
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output.1 *
          remainderWitness at hremainderWitness
      constructor
      · refine ⟨CLPoly.Math.SparsePolyZp.toPoly this._p.toNat quotient *
            rightWitness + remainderWitness, ?_⟩
        rw [← hactualCorrect.equation, hrightWitness, hremainderWitness]
        ring
      · exact ⟨rightWitness, hrightWitness⟩

theorem henselEEAOne_refines (p : UInt64) [Fact (Nat.Prime p.toNat)] :
    CLPoly.Math.SparsePolyZp.Canonical p.toNat
        (#[(UMonomial.mk 0, Zp.ofUInt64 1 p)] : SparsePolyZp) ∧
      CLPoly.Math.SparsePolyZp.toPoly p.toNat
        (#[(UMonomial.mk 0, Zp.ofUInt64 1 p)] : SparsePolyZp) = 1 := by
  have hp : 1 < p.toNat := (Fact.out : Nat.Prime p.toNat).one_lt
  have hpWord : p ≠ 0 := by
    intro hzero
    subst p
    norm_num at hp
  have hmodNat : 1 % p.toNat = 1 := Nat.mod_eq_of_lt hp
  have hpWordLt : (1 : UInt64) < p := by exact_mod_cast hp
  have hmodWord : (1 : UInt64) % p = 1 := by
    exact UInt64.mod_eq_of_lt hpWordLt
  simp [CLPoly.Math.SparsePolyZp.Canonical,
    CLPoly.Math.SparsePolyZp.WellFormed_arr,
    CLPoly.Math.SparsePolyZp.AllReduced,
    CLPoly.Math.SparsePolyZp.toPoly, CLPoly.Math.listSum,
    CLPoly.Math.Zp.Reduced, Zp.ofUInt64, CLPoly.Math.Zp.toZMod,
    hp, hmodNat, hmodWord]

/-- The six source initial assignments establish both execution safety and
the two base Bézout identities. -/
theorem strictHenselEEAInitialState_invariants
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (left right : SparsePolyZp)
    (hleftCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat left)
    (hrightCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat right)
    (hleftNonempty : 0 < left.size) :
    StrictHenselEEAStateInvariant this._p.toNat
        (Generated.StrictHensel.henselEEAInitialState this._p left right) ∧
      StrictHenselEEAAlgebraicInvariant this._p.toNat left right
        (Generated.StrictHensel.henselEEAInitialState this._p left right) := by
  have hone := henselEEAOne_refines this._p
  constructor
  · exact ⟨hleftCanonical, hrightCanonical, hleftNonempty⟩
  · dsimp [Generated.StrictHensel.henselEEAInitialState]
    refine ⟨hone.1.1, ?_, ?_, hone.1.1, ?_, ?_⟩
    · intro term hterm
      dsimp [Generated.StrictHensel.henselEEAInitialState] at hterm
      simp at hterm
    · intro term hterm
      dsimp [Generated.StrictHensel.henselEEAInitialState] at hterm
      simp at hterm
    · simp only [Generated.StrictHensel.HenselEEAState.r0,
        Generated.StrictHensel.HenselEEAState.s0,
        Generated.StrictHensel.HenselEEAState.t0,
        CLPoly.Math.SparsePolyZp.toPoly_empty, zero_mul, add_zero]
      rw [hone.2]
      simp
    · simp only [Generated.StrictHensel.HenselEEAState.r1,
        Generated.StrictHensel.HenselEEAState.s1,
        Generated.StrictHensel.HenselEEAState.t1,
        CLPoly.Math.SparsePolyZp.toPoly_empty, zero_mul, zero_add]
      rw [hone.2]
      simp

theorem polynomial_eq_gcd_of_monic_bezout_dvd
    {p : Nat} [Fact (Nat.Prime p)]
    (left right gcd s t : Polynomial (ZMod p))
    (hleftNonzero : left ≠ 0)
    (hbezout : gcd = s * left + t * right)
    (hmonic : gcd.Monic)
    (hdvdLeft : gcd ∣ left) (hdvdRight : gcd ∣ right) :
    gcd = GCDMonoid.gcd left right := by
  let standard := GCDMonoid.gcd left right
  have hgcdDvd : gcd ∣ standard := by
    exact GCDMonoid.dvd_gcd hdvdLeft hdvdRight
  have hstandardDvd : standard ∣ gcd := by
    rcases GCDMonoid.gcd_dvd_left left right with ⟨leftWitness, hleft⟩
    rcases GCDMonoid.gcd_dvd_right left right with ⟨rightWitness, hright⟩
    change left = standard * leftWitness at hleft
    change right = standard * rightWitness at hright
    refine ⟨s * leftWitness + t * rightWitness, ?_⟩
    calc
      gcd = s * left + t * right := hbezout
      _ = s * (standard * leftWitness) +
          t * (standard * rightWitness) :=
        congrArg₂ (fun a b => s * a + t * b) hleft hright
      _ = standard * (s * leftWitness + t * rightWitness) := by ring
  have hstandardNonzero : standard ≠ 0 := by
    intro hzero
    have hdvd := GCDMonoid.gcd_dvd_left left right
    change standard ∣ left at hdvd
    rw [hzero, zero_dvd_iff] at hdvd
    exact hleftNonzero hdvd
  have hstandardMonic : standard.Monic := by
    change (GCDMonoid.gcd left right).Monic
    rw [← normalize_gcd left right]
    exact Polynomial.monic_normalize hstandardNonzero
  change gcd = standard
  exact Polynomial.eq_of_monic_of_associated hmonic hstandardMonic
    (associated_of_dvd_dvd hgcdDvd hstandardDvd)

/-- Entry-level semantic contract for the generated, well-founded EEA.  The
returned concrete arrays are produced by the raw program and satisfy its
Bézout identity over `ZMod p`. -/
theorem strictHenselEEAEntryIR_refines_gcd
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (left right : SparsePolyZp)
    (hleftCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat left)
    (hrightCanonical : CLPoly.Math.SparsePolyZp.Canonical this._p.toNat right)
    (hleftNonempty : 0 < left.size) :
    ∃ gcd s t,
      Generated.StrictHensel.__polynomial_GCD_eea_raw_ir
          (strictHenselEEARawOps this) (strictHenselEEATermination this)
          (Generated.StrictHensel.henselEEAInitialState this._p left right) =
        .ok (gcd, s, t) ∧
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat gcd =
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat s *
            CLPoly.Math.SparsePolyZp.toPoly this._p.toNat left +
          CLPoly.Math.SparsePolyZp.toPoly this._p.toNat t *
            CLPoly.Math.SparsePolyZp.toPoly this._p.toNat right ∧
      (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat gcd).Monic ∧
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat gcd ∣
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat left ∧
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat gcd ∣
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat right ∧
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat gcd =
        GCDMonoid.gcd
          (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat left)
          (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat right) := by
  let initial :=
    Generated.StrictHensel.henselEEAInitialState this._p left right
  have hinitial := strictHenselEEAInitialState_invariants this left right
    hleftCanonical hrightCanonical hleftNonempty
  rcases strictHenselEEAIR_refines this hcfg initial hinitial.1 with
    ⟨⟨gcd, s, t⟩, hrun, hcorrect⟩
  have hdvd := strictHenselEEACorrect_dvd this hcfg initial (gcd, s, t)
    hinitial.1 hcorrect
  have hbezout := strictHenselEEACorrect_bezout this hcfg left right initial
      (gcd, s, t) hinitial.1 hinitial.2 hcorrect
  have hmonic := strictHenselEEACorrect_monic this hcfg initial (gcd, s, t)
      hinitial.1 hcorrect
  have hdvdLeft : CLPoly.Math.SparsePolyZp.toPoly this._p.toNat gcd ∣
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat left := by
    simpa [initial, Generated.StrictHensel.henselEEAInitialState] using hdvd.1
  have hdvdRight : CLPoly.Math.SparsePolyZp.toPoly this._p.toNat gcd ∣
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat right := by
    simpa [initial, Generated.StrictHensel.henselEEAInitialState] using hdvd.2
  have hleftNonzero :
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat left ≠ 0 := by
    intro hzero
    have hdegree :=
      Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
        this._p.toNat left hleftCanonical hleftNonempty
    rw [hzero, Polynomial.degree_zero] at hdegree
    simp at hdegree
  refine ⟨gcd, s, t, hrun, hbezout, hmonic, hdvdLeft, hdvdRight, ?_⟩
  exact polynomial_eq_gcd_of_monic_bezout_dvd
    (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat left)
    (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat right)
    (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat gcd)
    (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat s)
    (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat t)
    hleftNonzero hbezout hmonic hdvdLeft hdvdRight

end Refinement.StrictHensel
