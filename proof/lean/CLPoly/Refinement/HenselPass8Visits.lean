import CLPoly.Refinement.Hensel.Entry
import CLPoly.Refinement.HenselPass8Calls

set_option autoImplicit false

namespace Refinement.StrictHensel.Pass8Divmod
open _root_.Generated.StrictHensel

/-- A step reached by the actual recursive calls. The right edge uses the
parent read back after the left subtree has finished. -/
inductive Visit (t : DivmodTermination) (m : Nat) :
    HenselLiftTree → Array HenselNode → SparsePolyZZ → HenselNode → SparsePolyZZ → Prop
  | root {i l r} {nodes : Array HenselNode} {f node} (lookup : nodes[i]? = some node) :
      Visit t m (.node i l r) nodes f node f
  | left {i l r} {nodes : Array HenselNode} {f node updated focus target}
      (lookup : nodes[i]? = some node)
      (run : __hensel_step_raw_ir (strictHenselRawOps t) node f m = .ok updated)
      (child : Visit t m l (nodes.set! i updated) updated.g focus target) :
      Visit t m (.node i (some l) r) nodes f focus target
  | right {i l r} {nodes : Array HenselNode} {f node updated} {after : Array HenselNode} {parent focus target}
      (lookup : nodes[i]? = some node)
      (run : __hensel_step_raw_ir (strictHenselRawOps t) node f m = .ok updated)
      (leftRun : (match l with
        | none => (.ok (nodes.set! i updated) : RawExec (Array HenselNode))
        | some tree => __hensel_lift_recursive_raw_ir (strictHenselRawOps t) tree
            (nodes.set! i updated) updated.g m) = .ok after)
      (read : after[i]? = some parent)
      (child : Visit t m r after parent.h focus target) :
      Visit t m (.node i l (some r)) nodes f focus target

theorem Visit.invariant {t m tree nodes f node target}
    (v : Visit t m tree nodes f node target)
    (inv : HenselLiftRecursiveRefinementInvariant t tree nodes f m) :
    HenselStepRefinementInvariant t node target m := by
  induction v with
  | root lookup =>
    obtain ⟨_, h, _, _, step, _⟩ := inv
    cases Option.some.inj (h.symm.trans lookup)
    exact step
  | left lookup run _ ih =>
    obtain ⟨_, h, _, _, _, children⟩ := inv
    cases Option.some.inj (h.symm.trans lookup)
    exact ih (children _ run).1
  | @right i l r nodes f node updated after parent focus target lookup run leftRun read _ ih =>
    obtain ⟨_, h, _, _, _, children⟩ := inv
    cases Option.some.inj (h.symm.trans lookup)
    obtain ⟨_, hp, _, right⟩ := (children _ run).2 after (by cases l <;> exact leftRun)
    cases Option.some.inj (hp.symm.trans read)
    exact ih right

theorem entryCalls {this t mulProvider f factors exponent}
    (ready : HenselLiftRuntimeReadiness this t mulProvider f factors exponent)
    {target adjusted initial}
    (htarget : HenselLiftTargetCorrect f this._p exponent target)
    (hadjusted : HenselAdjustFirstFactorCorrect f factors this._p adjusted)
    (treeRun : __hensel_tree_build_raw_ir (strictHenselTreeBuildRawOps this mulProvider)
      adjusted this._p = .ok initial)
    {m nodes focus input}
    (history : HenselLiftLoopPrefix t (henselTreeBuildTopology 0 factors.size 0)
      f target.toNat this._p.toNat initial m nodes)
    (active : m ≤ target.toNat)
    (visit : Visit t m (henselTreeBuildTopology 0 factors.size 0) nodes f focus input) :
    ∃ out, StepCalls t focus input m out ∧ HenselStepCorrect input m focus out :=
  stepCalls _ _ _ _ (visit.invariant
    ((ready.liftReady _ _ _ htarget hadjusted treeRun).iterationReady _ _ history active))

end Refinement.StrictHensel.Pass8Divmod
