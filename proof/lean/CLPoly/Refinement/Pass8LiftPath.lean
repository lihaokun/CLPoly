import CLPoly.Refinement.Pass8HenselPath

/-! Recover the actual successful binds, including both modular divisions in
each visited node. No success assumption is made about an unvisited branch. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements
open Generated.StrictHensel

theorem bindSuccess {α β : Type} {a : RawExec α} {k : α → RawExec β} {b : β}
    (run : (a >>= k) = .ok b) : ∃ x, a = .ok x ∧ k x = .ok b := by
  cases a with
  | error => contradiction
  | ok x => exact ⟨x, rfl, run⟩

def DivisionCalls (ops : HenselStepRawOps) (a b : SparsePolyZZ) (m : ZZ) : Prop :=
  (∃ qr, __upoly_divmod_mod_raw_ir ops.divmodTermination a b m = .ok qr) ∧
  ∀ q r, HenselCalls q r a b m

def StepCalls (ops : HenselStepRawOps) (node : HenselNode) (f : SparsePolyZZ)
    (m : ZZ) (output : HenselNode) : Prop :=
  ∃ mid gh diff se sg th delta diff' sep,
    __hensel_step_factor_phase_raw_ir ops node f m = .ok mid ∧
    ops.mul node.g node.h = .ok gh ∧ ops.sub f gh = .ok diff ∧
    ops.mul node.s (divideThenReduceCoeffs diff m) = .ok se ∧
    DivisionCalls ops se node.h m ∧
    __hensel_step_bezout_phase_raw_ir ops mid m = .ok output ∧
    ops.mul mid.s mid.g = .ok sg ∧ ops.mul mid.t mid.h = .ok th ∧
    ops.sub #[(UMonomial.mk 0, 1)] sg = .ok delta ∧ ops.sub delta th = .ok diff' ∧
    ops.mul mid.s (divideThenReduceCoeffs diff' m) = .ok sep ∧
    DivisionCalls ops sep mid.h m

theorem stepCalls (ops : HenselStepRawOps) (node : HenselNode) (f : SparsePolyZZ)
    (m : ZZ) (output : HenselNode)
    (run : __hensel_step_raw_ir ops node f m = .ok output) :
    StepCalls ops node f m output := by
  unfold __hensel_step_raw_ir at run
  obtain ⟨mid, factor, bezout⟩ := bindSuccess run
  have ph := factor
  have bh := bezout
  unfold __hensel_step_factor_phase_raw_ir at ph
  unfold __hensel_step_bezout_phase_raw_ir at bh
  obtain ⟨gh, hgh, ph⟩ := bindSuccess ph
  obtain ⟨diff, hd, ph⟩ := bindSuccess ph
  obtain ⟨se, hse, ph⟩ := bindSuccess ph
  obtain ⟨qr, div, _⟩ := bindSuccess ph
  obtain ⟨sg, hsg, bh⟩ := bindSuccess bh
  obtain ⟨th, hth, bh⟩ := bindSuccess bh
  obtain ⟨delta, hdelta, bh⟩ := bindSuccess bh
  obtain ⟨diff', hd', bh⟩ := bindSuccess bh
  obtain ⟨sep, hsep, bh⟩ := bindSuccess bh
  obtain ⟨qr', div', _⟩ := bindSuccess bh
  exact ⟨mid, gh, diff, se, sg, th, delta, diff', sep, factor, hgh, hd, hse,
    ⟨⟨qr, div⟩, fun q r => henselCalls _ q r _ _ _ _ div⟩,
    bezout, hsg, hth, hdelta, hd', hsep,
    ⟨⟨qr', div'⟩, fun q r => henselCalls _ q r _ _ _ _ div'⟩⟩

def TreeCalls (ops : HenselStepRawOps) (tree : HenselLiftTree)
    (nodes : Array HenselNode) (index : Nat) (target : SparsePolyZZ) (m : ZZ)
    (out : Array HenselNode) : Prop :=
  match tree with
  | .node _ left right =>
    ∃ node lifted afterLeft parent,
      nodes[index]? = some node ∧
      __hensel_step_raw_ir ops node target m = .ok lifted ∧
      StepCalls ops node target m lifted ∧
      let stored := nodes.set! index lifted
      (match left with
       | none => (lifted.left != (-1 : Int32)) = false ∧ stored = afterLeft
       | some child => (lifted.left != (-1 : Int32)) = true ∧
           TreeCalls ops child stored lifted.left.toInt64.toUInt64.toNat lifted.g m afterLeft) ∧
      afterLeft[index]? = some parent ∧
      (match right with
       | none => (parent.right != (-1 : Int32)) = false ∧ afterLeft = out
       | some child => (parent.right != (-1 : Int32)) = true ∧
           TreeCalls ops child afterLeft parent.right.toInt64.toUInt64.toNat parent.h m out)
termination_by tree.nodeCount
decreasing_by
  all_goals first
    | exact HenselLiftTree.left_nodeCount_lt _ _ _
    | exact HenselLiftTree.right_nodeCount_lt _ _ _

theorem treeCalls (ops : HenselStepRawOps) (tree : HenselLiftTree)
    (nodes : Array HenselNode) (index : Nat) (target : SparsePolyZZ) (m : ZZ)
    (out : Array HenselNode)
    (run : liftRecursiveAt ops tree nodes index target m = .ok out) :
    TreeCalls ops tree nodes index target m out := by
  cases ht : tree with
  | node i left right =>
    rw [ht, liftRecursiveAt.eq_def] at run
    rw [TreeCalls.eq_def]
    cases hnode : nodes[index]? with
    | none => simp [hnode] at run
    | some node =>
      simp only [hnode] at run
      obtain ⟨lifted, step, rest⟩ := bindSuccess run
      have hi := (Array.getElem?_eq_some_iff.mp hnode).choose
      have stored : (nodes.set! index lifted)[index]? = some lifted := by
        rw [Array.set!_eq_setIfInBounds, Array.getElem?_setIfInBounds_self_of_lt hi]
      simp only [stored] at rest
      obtain ⟨afterLeft, lrun, rrun⟩ := bindSuccess rest
      cases hparent : afterLeft[index]? with
      | none => simp [hparent] at rrun
      | some parent =>
        simp only [hparent] at rrun
        refine ⟨node, lifted, afterLeft, parent, ?_, step, stepCalls _ _ _ _ _ step,
          ?_, ?_, ?_⟩
        · rfl
        · cases hl : left <;> rw [hl] at lrun <;> split at lrun <;> try contradiction
          · exact ⟨by simp_all only [Bool.not_eq_true]; assumption, Except.ok.inj lrun⟩
          · exact ⟨by assumption, treeCalls _ _ _ _ _ _ _ lrun⟩
        · exact hparent
        · cases hr : right <;> rw [hr] at rrun <;> split at rrun <;> try contradiction
          · exact ⟨by simp_all only [Bool.not_eq_true]; assumption, Except.ok.inj rrun⟩
          · exact ⟨by assumption, treeCalls _ _ _ _ _ _ _ rrun⟩
termination_by tree.nodeCount
decreasing_by
  all_goals try subst_vars
  all_goals first
    | exact HenselLiftTree.left_nodeCount_lt _ _ _
    | exact HenselLiftTree.right_nodeCount_lt _ _ _

def LiftRounds (ops : HenselStepRawOps) (tree : HenselLiftTree) (f : SparsePolyZZ)
    (limit m : Nat) (hm : 2 ≤ m) (nodes : Array HenselNode)
    (out : Array HenselNode × Nat) : Prop :=
  if m ≤ limit then
    ∃ next, __hensel_lift_recursive_raw_ir ops tree nodes f (m : Int) = .ok next ∧
      TreeCalls ops tree nodes tree.rootIndex f (m : Int) next ∧
      LiftRounds ops tree f limit (m*m) (by have := Nat.mul_le_mul_left m hm; omega) next out
  else (nodes, m) = out
termination_by limit + 1 - m
decreasing_by have := Nat.mul_le_mul_left m hm; omega

theorem liftRounds (ops : HenselStepRawOps) (tree : HenselLiftTree) (f : SparsePolyZZ)
    (limit m : Nat) (hm : 2 ≤ m) (nodes : Array HenselNode)
    (out : Array HenselNode × Nat)
    (run : __hensel_lift_loop_raw_ir ops tree f limit m hm nodes = .ok out) :
    LiftRounds ops tree f limit m hm nodes out := by
  rw [__hensel_lift_loop_raw_ir] at run
  rw [LiftRounds]
  by_cases active : m ≤ limit
  · rw [dif_pos active] at run
    rw [if_pos active]
    obtain ⟨next, step, rest⟩ := bindSuccess run
    exact ⟨next, step, treeCalls ops tree nodes tree.rootIndex f _ next step,
      liftRounds _ _ _ _ _ _ _ _ rest⟩
  · rw [dif_neg active] at run
    rw [if_neg active]
    exact Except.ok.inj run
termination_by limit + 1 - m
decreasing_by have := Nat.mul_le_mul_left m hm; omega

def LiftCalls (ops : HenselStepRawOps) (build : HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64) (precision : Int32)
    (hp : 2 ≤ p.toNat) (out : Array SparsePolyZZ × ZZ) : Prop :=
  let tree := henselTreeBuildTopologyRawIR 0 factors.size 0
  ∃ target adjusted nodes lifted extracted,
    __hensel_lift_target_raw_ir f p precision = .ok target ∧ 0 ≤ target ∧
    __hensel_adjust_first_factor_raw_ir f factors p = .ok adjusted ∧
    __hensel_tree_build_raw_ir build adjusted p = .ok nodes ∧
    __hensel_lift_loop_raw_ir ops tree f target.toNat p.toNat hp nodes = .ok lifted ∧
    LiftRounds ops tree f target.toNat p.toNat hp nodes lifted ∧
    extractFactorsAt tree lifted.1 0 #[] = .ok extracted ∧
    __hensel_normalize_result_raw_ir extracted lifted.2 = .ok out.1 ∧
    (lifted.2 : ZZ) = out.2

theorem liftCalls (ops : HenselStepRawOps) (build : HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64) (precision : Int32)
    (hp : 2 ≤ p.toNat) (out : Array SparsePolyZZ × ZZ)
    (run : __hensel_lift_upoly_raw_ir ops build f factors p precision hp = .ok out) :
    LiftCalls ops build f factors p precision hp out := by
  unfold __hensel_lift_upoly_raw_ir at run
  simp only at run
  split at run <;> try contradiction
  obtain ⟨_, _, run⟩ := bindSuccess run
  split at run <;> try contradiction
  obtain ⟨_, _, run⟩ := bindSuccess run
  obtain ⟨target, ht, run⟩ := bindSuccess run
  split at run
  next pos =>
    obtain ⟨adjusted, ha, run⟩ := bindSuccess run
    obtain ⟨nodes, hn, run⟩ := bindSuccess run
    obtain ⟨lifted, hl, run⟩ := bindSuccess run
    obtain ⟨extracted, he, run⟩ := bindSuccess run
    obtain ⟨normalized, ho, run⟩ := bindSuccess run
    cases Except.ok.inj run
    exact ⟨target, adjusted, nodes, lifted, extracted, ht, pos, ha, hn, hl,
      liftRounds _ _ _ _ _ _ _ _ hl, he, ho, rfl⟩
  · contradiction

end Refinement.Pass8Requirements
