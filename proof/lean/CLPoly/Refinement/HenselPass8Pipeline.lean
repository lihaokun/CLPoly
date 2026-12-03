import CLPoly.Refinement.HenselPass8Helpers
import CLPoly.Refinement.Hensel
import CLPoly.Refinement.Pass8SparseDivision

set_option autoImplicit false

namespace Refinement.HenselPass8Pipeline

open Generated.StrictHensel
open Generated.Pass8HenselPipeline (eeaBody eeaFinish)
open CLPoly.Math
open HenselPass8Helpers

/-- The source midpoint fits in signed 32-bit arithmetic throughout and
agrees with the midpoint used by the Strict interval measure. -/
theorem treeMidpoint_toInt (start stop : Int32)
    (hnonneg : 0 ≤ start.toInt) (horder : start.toInt ≤ stop.toInt) :
    (Generated.Pass8HenselPipeline.treeMidpoint start stop).toInt =
      (start.toInt + stop.toInt) / 2 := by
  unfold Generated.Pass8HenselPipeline.treeMidpoint
  have hmax := stop.toInt_lt
  have hsub : (stop - start).toInt = stop.toInt - start.toInt := by
    rw [Int32.toInt_sub]
    apply Int.bmod_eq_of_le <;> omega
  have hhalf : ((stop - start) / (2 : Int32)).toInt =
      (stop.toInt - start.toInt) / 2 := by
    rw [Int32.toInt_div_of_ne_right _ _ (by decide), hsub]
    change (stop.toInt - start.toInt).tdiv 2 = _
    rw [Int.tdiv_eq_ediv_of_nonneg (by omega)]
  rw [Int32.toInt_add, hhalf]
  have hbound :
      start.toInt + (stop.toInt - start.toInt) / 2 < 2147483648 := by omega
  rw [Int.bmod_eq_of_le (by omega) (by exact hbound)]
  omega

theorem factorCountFits_eq (count : Nat) :
    Generated.Pass8HenselPipeline.factorCountFits count =
      __hensel_factor_count_fits_ir count := by
  simp only [Generated.Pass8HenselPipeline.factorCountFits,
    __hensel_factor_count_fits_ir]
  change decide (count ≤ 2147483647) = decide (count < 2147483648)
  exact decide_eq_decide.mpr (by omega)

/-- The configured dense multiplication used by the tree returns the very
same canonical sparse array as the source multiplication binding. -/
theorem treeMul_eq_source
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (provider : StrictDDF.RawMulWorkspaceProvider this)
    (left right : SparsePolyZp)
    (hleft : SparsePolyZp.Canonical this._p.toNat left)
    (hright : SparsePolyZp.Canonical this._p.toNat right) :
    (StrictHensel.strictHenselTreeBuildRawOps this provider).mul left right =
      .ok (left * right) := by
  have hp := (Fact.out : Nat.Prime this._p.toNat).pos
  obtain ⟨product, hrun, hcanonical, hproduct⟩ :=
    StrictDDF.strictMulIR_refines_mul this hcfg left right provider hleft hright
  have heq := SparsePolyZp.toPoly_inj_canonical _ _ _ hcanonical
    (SparsePolyZp.Canonical.mul _ hp _ _ hleft hright)
    (hproduct.trans (SparsePolyZp.toPoly_mul _ hp _ _ hleft.1 hright.1).symm)
  simpa only [StrictHensel.strictHenselTreeBuildRawOps, heq] using hrun

theorem treeConvert_eq_source (f : SparsePolyZp) (old : SparsePolyZZ) :
    henselTreeZpToZZIR f = poly_convert f old := rfl

/-- The well-founded tree builder unfolds to the lowered Pass 8 block with
its actual child calls. The interval measure contributes no returned data. -/
theorem strictTree_unfolds_source
    (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp)
    (nodes : Array HenselNode) (start stop parent : Nat) :
    __hensel_tree_build_recursive_raw_ir ops factors nodes start stop parent =
      Generated.Pass8HenselPipeline.treeBody ops factors
        (__hensel_tree_build_recursive_raw_ir ops factors) nodes start stop parent := by
  rw [__hensel_tree_build_recursive_raw_ir]
  simp only [Generated.Pass8HenselPipeline.treeBody, leftProductRange_eq, rightProductRange_eq]

/-- The independently terminated Pass 8 tree returns the same node array;
this includes both source product loops, not just the recursive calls. -/
theorem treeRun_eq (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp)
    (nodes : Array HenselNode) (start stop parent : Nat) :
    Generated.Pass8HenselPipeline.treeRun ops factors nodes start stop parent =
      __hensel_tree_build_recursive_raw_ir ops factors nodes start stop parent := by
  rw [Generated.Pass8HenselPipeline.treeRun, __hensel_tree_build_recursive_raw_ir]
  simp only [leftProductRange_eq, rightProductRange_eq]
  split
  next h =>
    have hl (next : Array HenselNode) (child : Nat) :=
      treeRun_eq ops factors next start ((start + stop) / 2) child
    have hr (next : Array HenselNode) (child : Nat) :=
      treeRun_eq ops factors next ((start + stop) / 2) stop child
    simp only [hl, hr]
  next => rfl
termination_by stop - start
decreasing_by
  · have := henselTreeMidpoint_lt_stop start stop ‹2 ≤ stop - start›
    omega
  · have := henselTreeMidpoint_gt_start start stop ‹2 ≤ stop - start›
    omega

/-- The guarded root call uses the same initial interval and node array. -/
theorem strictTreeRoot_eq_source
    (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp) (p : UInt64) :
    __hensel_tree_build_raw_ir ops factors p =
      Generated.Pass8HenselPipeline.treeRoot factors
        (Generated.Pass8HenselPipeline.treeRun ops factors) := by
  unfold __hensel_tree_build_raw_ir Generated.Pass8HenselPipeline.treeRoot
  rw [factorCountFits_eq, treeRun_eq]

abbrev EEAOutput := SparsePolyZp × SparsePolyZp × SparsePolyZp

theorem eeaInverse_eq_source
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (c : Zp) (hc : Zp.Reduced this._p.toNat c) (hnonzero : c.val ≠ 0) :
    (StrictHensel.strictHenselEEARawOps this).inverse c = .ok c.inv := by
  obtain ⟨inverse, hrun, hinverse, hprod⟩ :=
    StrictHensel.strictHenselEEARawOps_inverse_refines this c hc hnonzero
  have hprime : c.prime = this._p := UInt64.toNat_inj.mp hc.1
  obtain ⟨hsourceReduced, hsourceProd⟩ :=
    Pass8SparseDivision.inv_val_toZMod_mul this._p c hprime hc.2 hnonzero
  have hnonzeroField : Zp.toZMod this._p.toNat c ≠ 0 := by
    intro hz
    simp [hz] at hprod
  have heq := Zp.toZMod_inj_of_reduced _ inverse c.inv hinverse hsourceReduced
    (mul_right_cancel₀ hnonzeroField (hprod.trans hsourceProd.symm))
  rw [hrun, heq]

/-- The prime read from the source head is the configured prime on the
canonical entry domain; the source integer-one conversion then agrees
with the Strict word-one conversion. -/
theorem eeaInitial_eq (p : UInt64) (hp : 2 ≤ p.toNat)
    (left right : SparsePolyZp) (leading : UMonomial × Zp)
    (hhead : left[0]? = some leading) (hprime : leading.2.prime = p)
    (hright : right.isEmpty = false) :
    Generated.Pass8HenselPipeline.eeaInitial left right =
      .ok (henselEEAInitialState p left right) := by
  have hpInt : (1 : Int) < (p.toNat : Int) := by omega
  have honeWord : (1 : UInt64) % p = 1 := by
    apply UInt64.toNat_inj.mp
    rw [UInt64.toNat_mod]
    change 1 % p.toNat = 1
    exact Nat.mod_eq_of_lt (by omega)
  simp [Generated.Pass8HenselPipeline.eeaInitial, hhead, hprime, hright,
    henselEEAInitialState, Zp.ofInt, Zp.ofUInt64, honeWord,
    Int.emod_eq_of_lt (by decide : 0 ≤ (1 : Int)) hpInt]
  rfl

theorem eeaInitial_eq_of_canonical (p : UInt64) (hp : 2 ≤ p.toNat)
    (left right : SparsePolyZp)
    (hcanonical : CLPoly.Math.SparsePolyZp.Canonical p.toNat left)
    (hleft : 0 < left.size) (hright : 0 < right.size) :
    Generated.Pass8HenselPipeline.eeaInitial left right =
      .ok (henselEEAInitialState p left right) := by
  have hhead : left[0]? = some left[0] := getElem?_pos left 0 hleft
  have hmem : left[0] ∈ left.toList := Array.getElem_mem_toList hleft
  have hprime : left[0].2.prime = p :=
    UInt64.toNat_inj.mp (hcanonical.1 _ hmem).1
  have hrightEmpty : right.isEmpty = false := by
    rw [Array.isEmpty_eq_false_iff]
    intro hempty
    simp [hempty] at hright
  exact eeaInitial_eq p hp left right _ hhead hprime hrightEmpty

private theorem eeaBody_eq (ops : HenselEEARawOps)
    (again : HenselEEAState → RawExec EEAOutput) (state : HenselEEAState) :
    eeaBody ops again (eeaFinish ops) state =
      if state.r1.isEmpty then eeaFinish ops state.r0 state.s0 state.t0
      else (ops.divmod state.r0 state.r1 >>= fun qr =>
        again (henselEEANextState state qr.1 qr.2)) := by
  cases hdone : state.r1.isEmpty <;>
    simp only [eeaBody, hdone, Bool.not_false,
      Bool.not_true, Bool.false_eq_true, ↓reduceIte]
  all_goals try rfl

/-- The generated Pass 8 body is a defining equation of Strict EEA. -/
theorem strictEEA_unfolds_source (ops : HenselEEARawOps)
    (termination : HenselEEATermination ops) (state : HenselEEAState) :
    __polynomial_GCD_eea_raw_ir ops termination state =
      eeaBody ops
        (__polynomial_GCD_eea_raw_ir ops termination) (eeaFinish ops) state := by
  rw [eeaBody_eq, __polynomial_GCD_eea_raw_ir]
  split
  next =>
    unfold eeaFinish
    cases state.r0[0]? with
    | none => rfl
    | some leading =>
      dsimp only
      cases ops.inverse leading.2 <;> rfl
  next => cases ops.divmod state.r0 state.r1 <;> rfl

/-- A finite run of the source loop using the selected raw primitives. -/
inductive EEAFiniteRun (ops : HenselEEARawOps) : HenselEEAState → EEAOutput → Prop
  | done (state output)
      (hempty : state.r1.isEmpty = true)
      (hrun : eeaFinish ops state.r0 state.s0 state.t0 = .ok output) :
      EEAFiniteRun ops state output
  | step (state quotient remainder output)
      (hmore : state.r1.isEmpty = false)
      (hrun : ops.divmod state.r0 state.r1 = .ok (quotient, remainder))
      (next : EEAFiniteRun ops (henselEEANextState state quotient remainder) output) :
      EEAFiniteRun ops state output

/-- No trace or new algorithm is selected by Strict: its successful output
is exactly the finite Pass 8 execution with the same primitive bindings. -/
theorem strictEEA_iff_finiteRun (ops : HenselEEARawOps)
    (termination : HenselEEATermination ops) (state : HenselEEAState)
    (output : EEAOutput) :
    __polynomial_GCD_eea_raw_ir ops termination state = .ok output ↔
      EEAFiniteRun ops state output := by
  constructor
  · intro hrun
    rw [strictEEA_unfolds_source, eeaBody_eq] at hrun
    cases hdone : state.r1.isEmpty with
    | true =>
      exact .done state output hdone (by simpa [hdone] using hrun)
    | false =>
      cases hdiv : ops.divmod state.r0 state.r1 with
      | error fault => simp [hdone, hdiv, bind, Except.bind] at hrun
      | ok qr =>
        rcases qr with ⟨q, r⟩
        apply EEAFiniteRun.step state q r output hdone hdiv
        exact (strictEEA_iff_finiteRun ops termination _ output).mp
          (by simpa [hdone, hdiv, bind, Except.bind] using hrun)
  · intro hrun
    induction hrun with
    | done state output hempty hrun =>
      rw [strictEEA_unfolds_source, eeaBody_eq]
      simpa [hempty] using hrun
    | step state q r output hmore hrun _ ih =>
      rw [strictEEA_unfolds_source, eeaBody_eq]
      simpa [hmore, hrun, bind, Except.bind] using ih
termination_by termination.measure state
decreasing_by
  exact termination.decreases _ _ _ (by simp_all) ‹_›

/-- The Strict precision loop satisfies the original signed-precision loop
equation. The conversion is exact: the current modulus is at least two
and both exits observe the same node array and final modulus. -/
theorem strictPrecision_unfolds_source
    (ops : HenselStepRawOps) (tree : HenselLiftTree)
    (f : SparsePolyZZ) (target m : Nat) (hm : 2 ≤ m)
    (nodes : Array HenselNode) :
    __hensel_lift_loop_raw_ir ops tree f target m hm nodes =
      Generated.Pass8HenselPipeline.precisionBody
        (fun nodes f m => __hensel_lift_recursive_raw_ir ops tree nodes f m)
        (fun m nodes =>
          if h : 2 ≤ m.toNat then
            __hensel_lift_loop_raw_ir ops tree f target m.toNat h nodes
          else .error .assertionFailure)
        (fun m nodes => .ok (nodes, m.toNat)) m nodes f target := by
  unfold Generated.Pass8HenselPipeline.precisionBody
  rw [__hensel_lift_loop_raw_ir]
  have hsquare : 2 ≤ m * m := by
    have := Nat.mul_le_mul_left m hm
    omega
  split
  next h =>
    have hInt : (m : Int) ≤ (target : Int) := by exact_mod_cast h
    rw [if_pos hInt]
    cases hlift : __hensel_lift_recursive_raw_ir ops tree nodes f (m : Int) <;>
      simp only [hlift, bind, Except.bind, ← Int.natCast_mul,
        Int.toNat_natCast, hsquare, ↓reduceDIte]
  next h =>
    have hInt : ¬(m : Int) ≤ (target : Int) := by exact_mod_cast h
    simp [hInt]

/-- The source-derived lifting entry invokes Strict phases on the results
actually returned by their predecessors. -/
theorem strictLift_eq_source
    (stepOps : HenselStepRawOps) (treeOps : HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64)
    (aTarget : Int32) (hp : 2 ≤ p.toNat)
    (hf : ∃ leading, f[0]? = some leading)
    (hexponent : aTarget = 0 ∨ aTarget > 0) :
    __hensel_lift_upoly_raw_ir stepOps treeOps f factors p aTarget hp =
      Generated.Pass8HenselPipeline.liftBody stepOps treeOps f factors p aTarget hp := by
  have hnonempty : f.isEmpty = false := by
    rw [Array.isEmpty_eq_false_iff]
    rintro rfl
    simp at hf
  have htarget :
      Generated.Pass8HenselPipeline.liftTarget f p aTarget =
        __hensel_lift_target_raw_ir f p aTarget := by
    rcases hexponent with hzero | hpositive
    · subst aTarget
      obtain ⟨leading, hleading⟩ := hf
      simp [Generated.Pass8HenselPipeline.liftTarget, __hensel_lift_target_raw_ir,
        hleading, bound_eq f leading hleading, bind, Except.bind]
    · have hne : aTarget ≠ 0 := by
        rintro rfl
        exact (by decide : ¬ (0 : Int32) > 0) hpositive
      simp [Generated.Pass8HenselPipeline.liftTarget, __hensel_lift_target_raw_ir,
        __hensel_explicit_target_raw_ir, hne, hpositive]
  simp only [__hensel_lift_upoly_raw_ir, Generated.Pass8HenselPipeline.liftBody,
    factorCountFits_eq, htarget, hnonempty, Bool.false_eq_true, ↓reduceIte,
    ← strictTreeRoot_eq_source treeOps _ p, pure, Except.pure, bind, Except.bind]

end Refinement.HenselPass8Pipeline
