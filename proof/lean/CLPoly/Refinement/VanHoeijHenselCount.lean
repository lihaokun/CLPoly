import CLPoly.Refinement.Hensel

set_option autoImplicit false

namespace Refinement.StrictHensel
open _root_.Generated.StrictHensel

theorem henselTreeInternalNodeCount_add_one
    (start stop : Nat) (hpositive : start < stop) :
    henselTreeInternalNodeCount start stop + 1 = stop - start := by
  rw [henselTreeInternalNodeCount]
  split
  next hlength =>
    have hmidLt := henselTreeMidpoint_lt_stop start stop hlength
    have hstartLt := henselTreeMidpoint_gt_start start stop hlength
    have hleft := henselTreeInternalNodeCount_add_one
      start ((start + stop) / 2) hstartLt
    have hright := henselTreeInternalNodeCount_add_one
      ((start + stop) / 2) stop hmidLt
    dsimp only
    omega
  next hshort => omega
termination_by stop - start

/-- On success each witness edge is taken exactly once, although its
destination index is read from the node array. -/
theorem extract_factors_success_size (tree : HenselLiftTree) (index : Nat)
    (nodes : Array HenselNode) (input output : Array SparsePolyZZ)
    (hrun : extractFactorsAt tree nodes index input = .ok output) :
    output.size = input.size + tree.nodeCount + 1 := by
  induction hmeasure : tree.nodeCount using Nat.strong_induction_on
      generalizing tree index input output with
  | h measure ih =>
    cases tree with
    | node root left right =>
        have hleaf : CheckedInt.constant (CheckedInt.neg32 1) (by decide) = (-1 : Int32) := by decide
        rw [extractFactorsAt.eq_def] at hrun
        simp only [hleaf] at hrun
        cases hnode : nodes[index]? with
        | none => simp [hnode] at hrun
        | some node =>
          cases left with
          | none =>
            cases hleft : node.left == (-1 : Int32) with
            | false => simp [hnode, hleft, bind, Except.bind] at hrun
            | true =>
              cases right with
              | none =>
                cases hright : node.right == (-1 : Int32) <;>
                  simp [hnode, hleft, hright, bind, Except.bind] at hrun
                subst output
                change 1 = measure at hmeasure
                simp [← hmeasure]
              | some child =>
                cases hright : node.right == (-1 : Int32) with
                | true => simp [hnode, hleft, hright, bind, Except.bind] at hrun
                | false =>
                  simp [hnode, hleft, hright, bind, Except.bind] at hrun
                  have hchild := HenselLiftTree.right_nodeCount_lt root none child
                  rw [hmeasure] at hchild
                  have hsize := ih child.nodeCount hchild child
                    node.right.toInt64.toUInt64.toNat (input.push node.g) output hrun rfl
                  simp only [Array.size_push] at hsize
                  change 1 + 0 + child.nodeCount = measure at hmeasure
                  omega
          | some child =>
            cases hleft : node.left == (-1 : Int32) with
            | true => simp [hnode, hleft, bind, Except.bind] at hrun
            | false =>
              cases hl : extractFactorsAt child nodes node.left.toInt64.toUInt64.toNat input with
              | error fault => simp [hnode, hleft, hl, bind, Except.bind] at hrun
              | ok middle =>
                have hchild := HenselLiftTree.left_nodeCount_lt root child right
                rw [hmeasure] at hchild
                have hleftSize := ih child.nodeCount hchild child
                  node.left.toInt64.toUInt64.toNat input middle hl rfl
                cases right with
                | none =>
                  cases hright : node.right == (-1 : Int32) <;>
                    simp [hnode, hleft, hright, hl, bind, Except.bind] at hrun
                  subst output
                  rw [Array.size_push]
                  change 1 + child.nodeCount + 0 = measure at hmeasure
                  omega
                | some rightChild =>
                  cases hright : node.right == (-1 : Int32) with
                  | true => simp [hnode, hleft, hright, hl, bind, Except.bind] at hrun
                  | false =>
                    simp [hnode, hleft, hright, hl, bind, Except.bind] at hrun
                    have hrightChild := HenselLiftTree.right_nodeCount_lt root
                      (some child) rightChild
                    rw [hmeasure] at hrightChild
                    have hrightSize := ih rightChild.nodeCount hrightChild rightChild
                      node.right.toInt64.toUInt64.toNat middle output hrun rfl
                    change 1 + child.nodeCount + rightChild.nodeCount = measure at hmeasure
                    omega

theorem normalize_result_success_size (input output : Array SparsePolyZZ) (modulus : ZZ)
    (hrun : __hensel_normalize_result_raw_ir input modulus = .ok output) :
    output.size = input.size := by
  unfold __hensel_normalize_result_raw_ir at hrun
  split at hrun
  next hn => cases Except.ok.inj hrun; rfl
  next first hf =>
    split at hrun
    next hn => contradiction
    next leading hl =>
      split at hrun
      next hnotOne =>
        dsimp only at hrun
        split at hrun
        next hinvert =>
          cases hm : __upoly_mod_coeff_raw_ir (scaleCoeffs first (ZZ.invert 0 leading.2 modulus).2) modulus with
          | error fault => simp only [hm, bind, Except.bind] at hrun; contradiction
          | ok normalized =>
            simp only [hm, bind, Except.bind] at hrun
            have he := Except.ok.inj hrun
            rw [← he]
            simp
        next hinvert => contradiction
      next hone => cases Except.ok.inj hrun; rfl

theorem hensel_entry_success_count (step : HenselStepRawOps) (treeOps : HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64) (target : Int32)
    (hp : 2 ≤ p.toNat) (output : Array SparsePolyZZ × ZZ)
    (hrun : __hensel_lift_upoly_raw_ir step treeOps f factors p target hp = .ok output) :
    output.1.size = factors.size ∧ output.1.size < 2 ^ 31 := by
  have hcount := __hensel_lift_upoly_raw_ir_factorCount_of_success step treeOps f factors p target hp output hrun
  have hfits := __hensel_lift_upoly_raw_ir_factorCountFits_of_success step treeOps f factors p target hp output hrun
  have hguard : __hensel_factor_count_fits_ir factors.size = true := by
    simpa only [__hensel_factor_count_fits_ir, decide_eq_true_eq] using hfits
  have hnodes : (henselTreeBuildTopologyRawIR 0 factors.size 0).nodeCount + 1 = factors.size := by
    rw [henselTreeBuildTopologyRawIR_eq,
      henselTreeBuildTopology_nodeCount 0 factors.size 0 (by omega)]
    simpa only [Nat.sub_zero] using henselTreeInternalNodeCount_add_one 0 factors.size (by omega)
  unfold __hensel_lift_upoly_raw_ir at hrun
  simp only [hcount, hguard, ↓reduceIte, pure, Except.pure, bind, Except.bind] at hrun
  split at hrun
  next fault he => contradiction
  next targetZZ ht =>
    split at hrun
    next htarget =>
      split at hrun
      next fault he => contradiction
      next adjusted ha =>
        split at hrun
        next fault he => contradiction
        next nodes hn =>
          split at hrun
          next fault he => contradiction
          next lifted hl =>
            split at hrun
            next fault he => contradiction
            next extracted he =>
              split at hrun
              next fault he => contradiction
              next normalized hnorm =>
                have heq := Except.ok.inj hrun
                rw [← heq]
                have hex := extract_factors_success_size
                  (henselTreeBuildTopologyRawIR 0 factors.size 0) 0 lifted.1 #[] extracted he
                have hns := normalize_result_success_size extracted normalized lifted.2 hnorm
                simp only [Array.size_empty] at hex
                dsimp only
                constructor <;> omega
    next htarget => contradiction

end Refinement.StrictHensel
