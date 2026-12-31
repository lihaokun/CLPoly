import CLPoly.Refinement.Hensel.Step

/-! Recursive tree lifting, the precision loop and factor extraction. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

private theorem henselIndex_of_toInt_eq (index : Int32) (n : Nat)
    (hindex : index.toInt = (n : Int)) :
    index.toInt64.toUInt64.toNat = n := by
  have hnonneg : 0 ≤ index.toInt64 := Int64.le_iff_toInt_le.mpr (by simp [hindex])
  rw [Int64.toNat_toUInt64_of_le hnonneg, Int32.toNatClampNeg_toInt64,
    ← Int32.toNat_toInt, hindex, Int.toNat_natCast]

/-- Safety invariant for the exact recursive C++ tree traversal.  Its
recursive premises are universally quantified over the outputs of the
concrete raw calls, so it cannot select or manufacture an execution result.
It records only array bounds, source branch agreement, and the safety facts
needed by the two modular divisions inside each `__hensel_step`. -/
noncomputable def HenselLiftRecursiveExecutionInvariant
    (termination : Generated.StrictHensel.DivmodTermination) :
    (tree : Generated.StrictHensel.HenselLiftTree) →
      Array HenselNode → SparsePolyZZ → ZZ → Prop :=
  Generated.StrictHensel.HenselLiftTree.rec
    (motive_1 := fun _ => Array HenselNode → SparsePolyZZ → ZZ → Prop)
    (motive_2 := fun _ => Array HenselNode → SparsePolyZZ → ZZ → Prop)
    (fun index left right leftInvariant rightInvariant nodes target m =>
      ∃ node,
        nodes[index]? = some node ∧
        liftChildMatches node.left left ∧
        liftChildMatches node.right right ∧
        HenselStepExecutionInvariant termination node target m ∧
        ∀ lifted,
          Generated.StrictHensel.__hensel_step_raw_ir
              (strictHenselRawOps termination) node target m = .ok lifted →
          let stored := nodes.set! index lifted
          leftInvariant stored lifted.g m ∧
          ∀ nodesAfterLeft,
            (match left with
              | none => (.ok stored : RawExec (Array HenselNode))
              | some child =>
                  Generated.StrictHensel.__hensel_lift_recursive_raw_ir
                    (strictHenselRawOps termination) child stored lifted.g m) =
                .ok nodesAfterLeft →
            ∃ parent,
              nodesAfterLeft[index]? = some parent ∧
              liftChildMatches parent.right right ∧
              rightInvariant nodesAfterLeft parent.h m)
    (fun _ _ _ => True)
    (fun _ childInvariant => childInvariant)

private theorem henselLiftRecursive_branch_of_match
    (ops : Generated.StrictHensel.HenselStepRawOps)
    (nodes : Array HenselNode) (target : SparsePolyZZ) (m : ZZ)
    (field : Int32) (witness : Option Generated.StrictHensel.HenselLiftTree) :
    liftChildMatches field witness →
    (if field != -1 then
      match witness with
      | none => (.error .assertionFailure : RawExec (Array HenselNode))
      | some child => Generated.StrictHensel.liftRecursiveAt ops child nodes
          field.toInt64.toUInt64.toNat target m
    else
      match witness with
      | none => .ok nodes
      | some _ => .error .assertionFailure) =
    (match witness with
    | none => .ok nodes
    | some child => Generated.StrictHensel.__hensel_lift_recursive_raw_ir ops child
        nodes target m) := by
  intro hmatch
  cases witness with
  | none =>
      change field = -1 at hmatch
      simp [hmatch]
  | some child =>
      change field.toInt = (child.rootIndex : Int) at hmatch
      have hsentinel : field ≠ -1 := by
        intro heq
        rw [heq] at hmatch
        have h := Int.natCast_nonneg child.rootIndex
        change (-1 : Int) = (child.rootIndex : Int) at hmatch
        omega
      have hindex := henselIndex_of_toInt_eq field child.rootIndex hmatch
      simp [hsentinel, hindex, Generated.StrictHensel.__hensel_lift_recursive_raw_ir]

/-- The result of the generated node step feeds the left call; its returned
array supplies the re-read parent for the right call. -/
theorem henselLiftRecursive_run_of_parts
    (ops : Generated.StrictHensel.HenselStepRawOps)
    (index : Nat)
    (left right : Option Generated.StrictHensel.HenselLiftTree)
    (nodes nodesAfterLeft output : Array HenselNode)
    (target : SparsePolyZZ) (m : ZZ) (node lifted parent : HenselNode)
    (hnode : nodes[index]? = some node)
    (hstep : Generated.StrictHensel.__hensel_step_raw_ir
      ops node target m = .ok lifted)
    (hleftMatches : liftChildMatches lifted.left left)
    (hleft :
      (match left with
        | none => (.ok (nodes.set! index lifted) : RawExec (Array HenselNode))
        | some child =>
            Generated.StrictHensel.__hensel_lift_recursive_raw_ir
              ops child (nodes.set! index lifted)
                lifted.g m) = .ok nodesAfterLeft)
    (hparent : nodesAfterLeft[index]? = some parent)
    (hrightMatches : liftChildMatches parent.right right)
    (hright :
      (match right with
        | none => (.ok nodesAfterLeft : RawExec (Array HenselNode))
        | some child =>
            Generated.StrictHensel.__hensel_lift_recursive_raw_ir
              ops child nodesAfterLeft parent.h
                m) = .ok output) :
    Generated.StrictHensel.__hensel_lift_recursive_raw_ir
      ops (.node index left right) nodes target m =
        .ok output := by
  have hindex := (Array.getElem?_eq_some_iff.mp hnode).choose
  have hstored : (nodes.set! index lifted)[index]? = some lifted := by
    rw [Array.set!_eq_setIfInBounds, Array.getElem?_setIfInBounds_self_of_lt hindex]
  rw [Generated.StrictHensel.__hensel_lift_recursive_raw_ir]
  change Generated.StrictHensel.liftRecursiveAt ops (.node index left right)
    nodes index target m = .ok output
  rw [Generated.StrictHensel.liftRecursiveAt.eq_def]
  have hleaf : CheckedInt.constant (CheckedInt.neg32 1) (by decide) = (-1 : Int32) := by decide
  simp only [hnode, hstep, bind, Except.bind, hstored, hleaf]
  have hleftRun := (henselLiftRecursive_branch_of_match ops (nodes.set! index lifted)
    lifted.g m lifted.left left hleftMatches).trans hleft
  have hrightRun := (henselLiftRecursive_branch_of_match ops nodesAfterLeft
    parent.h m parent.right right hrightMatches).trans hright
  cases left <;> cases right <;>
    simp only at hleftRun hrightRun ⊢ <;>
    rw [hleftRun] <;>
    simpa only [hparent] using hrightRun

/-- Genuine raw-to-safe bridge for `__hensel_lift_recursive`.  Termination is
structural on the finite source tree certificate; there is no fuel parameter.
Every recursive call is the exact generated call appearing in the C++ order. -/
private theorem henselLiftRecursiveTerminatesAux
    (termination : Generated.StrictHensel.DivmodTermination)
    (m : ZZ) (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (target : SparsePolyZZ) :
    HenselLiftRecursiveExecutionInvariant termination tree nodes target m →
    ∃ output,
      Generated.StrictHensel.__hensel_lift_recursive_raw_ir
          (strictHenselRawOps termination) tree nodes target m = .ok output := by
  intro hinvariant
  cases tree with
  | node index left right =>
      simp only [HenselLiftRecursiveExecutionInvariant] at hinvariant
      rcases hinvariant with
        ⟨node, hnode, hleftMatch, hrightMatch, hstepSafe, hchildren⟩
      rcases __hensel_step_raw_ir_terminates termination node target m
          hstepSafe with ⟨lifted, hstep⟩
      have hchildReady := hchildren lifted hstep
      let stored := nodes.set! index lifted
      have hleftRun : ∃ nodesAfterLeft,
          (match left with
            | none => (.ok stored : RawExec (Array HenselNode))
            | some child =>
                Generated.StrictHensel.__hensel_lift_recursive_raw_ir
                  (strictHenselRawOps termination) child stored lifted.g m) =
              .ok nodesAfterLeft := by
        cases left with
        | none => exact ⟨stored, rfl⟩
        | some child =>
            exact henselLiftRecursiveTerminatesAux termination m child stored
              lifted.g hchildReady.1
      rcases hleftRun with ⟨nodesAfterLeft, hleftRun⟩
      have hparentReady : ∃ parent,
          nodesAfterLeft[index]? = some parent ∧
          liftChildMatches parent.right right ∧
          match right with
          | none => True
          | some child =>
              HenselLiftRecursiveExecutionInvariant termination child
                nodesAfterLeft parent.h m := by
        cases left <;> cases right <;>
          simpa [HenselLiftRecursiveExecutionInvariant] using
            hchildReady.2 nodesAfterLeft hleftRun
      rcases hparentReady with
        ⟨parent, hparent, hrightStillMatches, hrightReady⟩
      have hrightRun : ∃ output,
          (match right with
            | none => (.ok nodesAfterLeft : RawExec (Array HenselNode))
            | some child =>
                Generated.StrictHensel.__hensel_lift_recursive_raw_ir
                  (strictHenselRawOps termination) child nodesAfterLeft
                    parent.h m) = .ok output := by
        cases right with
        | none => exact ⟨nodesAfterLeft, rfl⟩
        | some child =>
            exact henselLiftRecursiveTerminatesAux termination m child
              nodesAfterLeft parent.h hrightReady
      rcases hrightRun with ⟨output, hrightRun⟩
      refine ⟨output, ?_⟩
      exact henselLiftRecursive_run_of_parts (strictHenselRawOps termination) index left right
        nodes nodesAfterLeft output target m node lifted parent hnode hstep
        (by rwa [(__hensel_step_raw_ir_preserves_topology _ _ _ _ _ hstep).1])
        hleftRun hparent hrightStillMatches hrightRun
termination_by Generated.StrictHensel.HenselLiftTree.nodeCount tree
decreasing_by
  all_goals subst tree
  all_goals simp_all [Generated.StrictHensel.HenselLiftTree.nodeCount]
  all_goals omega

theorem __hensel_lift_recursive_raw_ir_terminates
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (target : SparsePolyZZ) (m : ZZ)
    (hinvariant : HenselLiftRecursiveExecutionInvariant termination tree
      nodes target m) :
    ∃ output,
      Generated.StrictHensel.__hensel_lift_recursive_raw_ir
          (strictHenselRawOps termination) tree nodes target m = .ok output :=
  henselLiftRecursiveTerminatesAux termination m tree nodes target hinvariant

/-- Semantic trace of one complete recursive Hensel tree traversal.  Every
constructor is anchored to a concrete generated raw-step equation and carries
its L2 `HenselStepCorrect` proof.  Recursive premises describe the exact left
and right raw calls, so this relation cannot validate a substituted tree. -/
inductive HenselLiftRecursiveCorrect
    (termination : Generated.StrictHensel.DivmodTermination) (m : Nat) :
    (tree : Generated.StrictHensel.HenselLiftTree) →
      Array HenselNode → SparsePolyZZ → Array HenselNode → Prop
  | leaf
      (index : Nat) (nodes stored : Array HenselNode)
      (target : SparsePolyZZ) (inputNode lifted parent : HenselNode)
      (hnode : nodes[index]? = some inputNode)
      (hstep : Generated.StrictHensel.__hensel_step_raw_ir
        (strictHenselRawOps termination) inputNode target (m : Int) =
          .ok lifted)
      (hstepCorrect : HenselStepCorrect target m inputNode lifted)
      (hstored : stored = nodes.set! index lifted)
      (hparent : stored[index]? = some parent) :
      HenselLiftRecursiveCorrect termination m (.node index none none)
        nodes target stored
  | left
      (index : Nat) (left : Generated.StrictHensel.HenselLiftTree)
      (nodes stored nodesAfterLeft : Array HenselNode)
      (target : SparsePolyZZ) (inputNode lifted parent : HenselNode)
      (hnode : nodes[index]? = some inputNode)
      (hstep : Generated.StrictHensel.__hensel_step_raw_ir
        (strictHenselRawOps termination) inputNode target (m : Int) =
          .ok lifted)
      (hstepCorrect : HenselStepCorrect target m inputNode lifted)
      (hstored : stored = nodes.set! index lifted)
      (hleftRun :
        Generated.StrictHensel.__hensel_lift_recursive_raw_ir
          (strictHenselRawOps termination) left stored lifted.g (m : Int) =
            .ok nodesAfterLeft)
      (hleftCorrect : HenselLiftRecursiveCorrect termination m left stored
        lifted.g nodesAfterLeft)
      (hparent : nodesAfterLeft[index]? = some parent) :
      HenselLiftRecursiveCorrect termination m (.node index (some left) none)
        nodes target nodesAfterLeft
  | right
      (index : Nat) (right : Generated.StrictHensel.HenselLiftTree)
      (nodes stored output : Array HenselNode)
      (target : SparsePolyZZ) (inputNode lifted parent : HenselNode)
      (hnode : nodes[index]? = some inputNode)
      (hstep : Generated.StrictHensel.__hensel_step_raw_ir
        (strictHenselRawOps termination) inputNode target (m : Int) =
          .ok lifted)
      (hstepCorrect : HenselStepCorrect target m inputNode lifted)
      (hstored : stored = nodes.set! index lifted)
      (hparent : stored[index]? = some parent)
      (hrightRun :
        Generated.StrictHensel.__hensel_lift_recursive_raw_ir
          (strictHenselRawOps termination) right stored parent.h (m : Int) =
            .ok output)
      (hrightCorrect : HenselLiftRecursiveCorrect termination m right stored
        parent.h output) :
      HenselLiftRecursiveCorrect termination m (.node index none (some right))
        nodes target output
  | branch
      (index : Nat)
      (left right : Generated.StrictHensel.HenselLiftTree)
      (nodes stored nodesAfterLeft output : Array HenselNode)
      (target : SparsePolyZZ) (inputNode lifted parent : HenselNode)
      (hnode : nodes[index]? = some inputNode)
      (hstep : Generated.StrictHensel.__hensel_step_raw_ir
        (strictHenselRawOps termination) inputNode target (m : Int) =
          .ok lifted)
      (hstepCorrect : HenselStepCorrect target m inputNode lifted)
      (hstored : stored = nodes.set! index lifted)
      (hleftRun :
        Generated.StrictHensel.__hensel_lift_recursive_raw_ir
          (strictHenselRawOps termination) left stored lifted.g (m : Int) =
            .ok nodesAfterLeft)
      (hleftCorrect : HenselLiftRecursiveCorrect termination m left stored
        lifted.g nodesAfterLeft)
      (hparent : nodesAfterLeft[index]? = some parent)
      (hrightRun :
        Generated.StrictHensel.__hensel_lift_recursive_raw_ir
          (strictHenselRawOps termination) right nodesAfterLeft parent.h
            (m : Int) = .ok output)
      (hrightCorrect : HenselLiftRecursiveCorrect termination m right
        nodesAfterLeft parent.h output) :
      HenselLiftRecursiveCorrect termination m
        (.node index (some left) (some right)) nodes target output

private theorem array_getElem?_setBang_ne {α : Type*}
    (items : Array α) (source target : Nat) (value : α)
    (hsource : source < items.size) (hne : target ≠ source) :
    (items.set! source value)[target]? = items[target]? := by
  exact Array.getElem?_setIfInBounds_ne hne.symm

/-- A successful generated recursive Hensel traversal leaves every array
cell whose index is absent from its concrete finite topology unchanged. -/
theorem HenselLiftRecursiveCorrect.preserves_not_mem
    {termination : Generated.StrictHensel.DivmodTermination} {m : Nat}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes output : Array HenselNode} {target : SparsePolyZZ}
    (hcorrect : HenselLiftRecursiveCorrect termination m tree nodes target
      output) :
    ∀ index, index ∉ henselLiftTreeIndices tree →
      output[index]? = nodes[index]? := by
  induction hcorrect with
  | leaf root nodes stored target inputNode lifted parent hnode hstep
      hstepCorrect hstored hparent =>
      subst stored
      intro index houtside
      have hroot : root < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hne : index ≠ root := by
        simpa [henselLiftTreeIndices] using houtside
      exact array_getElem?_setBang_ne nodes root index lifted hroot hne
  | left root left nodes stored nodesAfterLeft target inputNode lifted parent
      hnode hstep hstepCorrect hstored hleftRun hleftCorrect hparent ih =>
      subst stored
      intro index houtside
      have hroot : root < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hne : index ≠ root := by
        intro heq
        subst index
        exact houtside (by simp [henselLiftTreeIndices])
      have houtsideLeft : index ∉ henselLiftTreeIndices left := by
        have hparts : index ≠ root ∧
            index ∉ henselLiftTreeIndices left := by
          simpa [henselLiftTreeIndices] using houtside
        exact hparts.2
      calc
        nodesAfterLeft[index]? = (nodes.set! root lifted)[index]? :=
          ih index houtsideLeft
        _ = nodes[index]? :=
          array_getElem?_setBang_ne nodes root index lifted hroot hne
  | right root right nodes stored output target inputNode lifted parent hnode
      hstep hstepCorrect hstored hparent hrightRun hrightCorrect ih =>
      subst stored
      intro index houtside
      have hroot : root < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hne : index ≠ root := by
        intro heq
        subst index
        exact houtside (by simp [henselLiftTreeIndices])
      have houtsideRight : index ∉ henselLiftTreeIndices right := by
        have hparts : index ≠ root ∧
            index ∉ henselLiftTreeIndices right := by
          simpa [henselLiftTreeIndices] using houtside
        exact hparts.2
      calc
        output[index]? = (nodes.set! root lifted)[index]? :=
          ih index houtsideRight
        _ = nodes[index]? :=
          array_getElem?_setBang_ne nodes root index lifted hroot hne
  | branch root left right nodes stored nodesAfterLeft output target inputNode
      lifted parent hnode hstep hstepCorrect hstored hleftRun hleftCorrect
      hparent hrightRun hrightCorrect leftIH rightIH =>
      subst stored
      intro index houtside
      have hroot : root < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hne : index ≠ root := by
        intro heq
        subst index
        exact houtside (by simp [henselLiftTreeIndices])
      have houtsideLeft : index ∉ henselLiftTreeIndices left := by
        have hparts : index ≠ root ∧
            index ∉ henselLiftTreeIndices left ∧
              index ∉ henselLiftTreeIndices right := by
          simpa [henselLiftTreeIndices] using houtside
        exact hparts.2.1
      have houtsideRight : index ∉ henselLiftTreeIndices right := by
        have hparts : index ≠ root ∧
            index ∉ henselLiftTreeIndices left ∧
              index ∉ henselLiftTreeIndices right := by
          simpa [henselLiftTreeIndices] using houtside
        exact hparts.2.2
      calc
        output[index]? = nodesAfterLeft[index]? :=
          rightIH index houtsideRight
        _ = (nodes.set! root lifted)[index]? :=
          leftIH index houtsideLeft
        _ = nodes[index]? :=
          array_getElem?_setBang_ne nodes root index lifted hroot hne

theorem HenselLiftRecursiveCorrect.topologyEq
    {termination : Generated.StrictHensel.DivmodTermination} {m : Nat}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes output : Array HenselNode} {target : SparsePolyZZ}
    (hcorrect : HenselLiftRecursiveCorrect termination m tree nodes target
      output) :
    HenselArrayTopologyEq nodes output := by
  induction hcorrect with
  | leaf index nodes stored target inputNode lifted parent hnode hstep
      hstepCorrect hstored hparent =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index]! = inputNode := by
        have heq : nodes[index] = inputNode := by
          exact Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans
            hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      have htopology := __hensel_step_raw_ir_preserves_topology
        (strictHenselRawOps termination) inputNode lifted target (m : Int)
        hstep
      apply henselArrayTopologyEq_set nodes index lifted hindex
      rw [hinput]
      exact (show HenselNodeTopologyEq lifted inputNode from htopology).symm
  | left index left nodes stored nodesAfterLeft target inputNode lifted parent
      hnode hstep hstepCorrect hstored hleftRun hleftCorrect hparent ih =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index]! = inputNode := by
        have heq : nodes[index] = inputNode := by
          exact Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans
            hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      have htopology := __hensel_step_raw_ir_preserves_topology
        (strictHenselRawOps termination) inputNode lifted target (m : Int)
        hstep
      exact (henselArrayTopologyEq_set nodes index lifted hindex (by
        rw [hinput]
        exact (show HenselNodeTopologyEq lifted inputNode from htopology).symm)).trans ih
  | right index right nodes stored output target inputNode lifted parent hnode
      hstep hstepCorrect hstored hparent hrightRun hrightCorrect ih =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index]! = inputNode := by
        have heq : nodes[index] = inputNode := by
          exact Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans
            hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      have htopology := __hensel_step_raw_ir_preserves_topology
        (strictHenselRawOps termination) inputNode lifted target (m : Int)
        hstep
      exact (henselArrayTopologyEq_set nodes index lifted hindex (by
        rw [hinput]
        exact (show HenselNodeTopologyEq lifted inputNode from htopology).symm)).trans ih
  | branch index left right nodes stored nodesAfterLeft output target inputNode
      lifted parent hnode hstep hstepCorrect hstored hleftRun hleftCorrect
      hparent hrightRun hrightCorrect leftIH rightIH =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index]! = inputNode := by
        have heq : nodes[index] = inputNode := by
          exact Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans
            hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      have htopology := __hensel_step_raw_ir_preserves_topology
        (strictHenselRawOps termination) inputNode lifted target (m : Int)
        hstep
      exact ((henselArrayTopologyEq_set nodes index lifted hindex (by
        rw [hinput]
        exact (show HenselNodeTopologyEq lifted inputNode from htopology).symm)).trans
          leftIH).trans rightIH

/-- Every algebraic node field produced by the concrete recursive tree walk
reduces modulo the input modulus to the field stored before that walk. -/
theorem HenselLiftRecursiveCorrect.arrayReduces
    {termination : Generated.StrictHensel.DivmodTermination} {m : Nat}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes output : Array HenselNode} {target : SparsePolyZZ}
    (hcorrect : HenselLiftRecursiveCorrect termination m tree nodes target
      output) :
    HenselArrayReduces m nodes output := by
  induction hcorrect with
  | leaf index nodes stored target inputNode lifted parent hnode hstep
      hstepCorrect hstored hparent =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index]! = inputNode := by
        have heq : nodes[index] = inputNode :=
          Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      apply henselArrayReduces_set m nodes index lifted hindex
      rw [hinput]
      exact ⟨hstepCorrect.2.1, hstepCorrect.2.2.1,
        hstepCorrect.2.2.2.1, hstepCorrect.2.2.2.2.1⟩
  | left index left nodes stored nodesAfterLeft target inputNode lifted parent
      hnode hstep hstepCorrect hstored hleftRun hleftCorrect hparent ih =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index]! = inputNode := by
        have heq : nodes[index] = inputNode :=
          Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      exact (henselArrayReduces_set m nodes index lifted hindex (by
        rw [hinput]
        exact ⟨hstepCorrect.2.1, hstepCorrect.2.2.1,
          hstepCorrect.2.2.2.1, hstepCorrect.2.2.2.2.1⟩)).trans ih
  | right index right nodes stored output target inputNode lifted parent hnode
      hstep hstepCorrect hstored hparent hrightRun hrightCorrect ih =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index]! = inputNode := by
        have heq : nodes[index] = inputNode :=
          Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      exact (henselArrayReduces_set m nodes index lifted hindex (by
        rw [hinput]
        exact ⟨hstepCorrect.2.1, hstepCorrect.2.2.1,
          hstepCorrect.2.2.2.1, hstepCorrect.2.2.2.2.1⟩)).trans ih
  | branch index left right nodes stored nodesAfterLeft output target inputNode
      lifted parent hnode hstep hstepCorrect hstored hleftRun hleftCorrect
      hparent hrightRun hrightCorrect leftIH rightIH =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index]! = inputNode := by
        have heq : nodes[index] = inputNode :=
          Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      exact (((henselArrayReduces_set m nodes index lifted hindex (by
        rw [hinput]
        exact ⟨hstepCorrect.2.1, hstepCorrect.2.2.1,
          hstepCorrect.2.2.2.1, hstepCorrect.2.2.2.2.1⟩)).trans leftIH).trans
            rightIH)

/-- The actual well-founded tree traversal preserves canonical sparse factor
representations at every array slot.  Each selected slot is replaced by the
canonical `g`/`h` returned by its concrete Hensel step; recursive calls then
apply the same frame argument to the updated array. -/
theorem HenselLiftRecursiveCorrect.arrayCanonical
    {termination : Generated.StrictHensel.DivmodTermination} {m : Nat}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes output : Array HenselNode} {target : SparsePolyZZ}
    (hcorrect : HenselLiftRecursiveCorrect termination m tree nodes target
      output)
    (hnodes : HenselArrayCanonical nodes) :
    HenselArrayCanonical output := by
  induction hcorrect with
  | leaf index nodes stored target inputNode lifted parent hnode hstep
      hstepCorrect hstored hparent =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      exact henselArrayCanonical_set nodes index lifted hindex hnodes
        ⟨hstepCorrect.2.2.2.2.2.1, hstepCorrect.2.2.2.2.2.2.1⟩
  | left index left nodes stored nodesAfterLeft target inputNode lifted parent
      hnode hstep hstepCorrect hstored hleftRun hleftCorrect hparent ih =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      exact ih (henselArrayCanonical_set nodes index lifted hindex hnodes
        ⟨hstepCorrect.2.2.2.2.2.1, hstepCorrect.2.2.2.2.2.2.1⟩)
  | right index right nodes stored output target inputNode lifted parent hnode
      hstep hstepCorrect hstored hparent hrightRun hrightCorrect ih =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      exact ih (henselArrayCanonical_set nodes index lifted hindex hnodes
        ⟨hstepCorrect.2.2.2.2.2.1, hstepCorrect.2.2.2.2.2.2.1⟩)
  | branch index left right nodes stored nodesAfterLeft output target inputNode
      lifted parent hnode hstep hstepCorrect hstored hleftRun hleftCorrect
      hparent hrightRun hrightCorrect leftIH rightIH =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      exact rightIH (leftIH (henselArrayCanonical_set nodes index lifted
        hindex hnodes
          ⟨hstepCorrect.2.2.2.2.2.1,
            hstepCorrect.2.2.2.2.2.2.1⟩))

/-- One complete execution of the generated recursive tree preserves a
physical coefficient-one head in every node's right factor.  Each updated
slot uses the concrete single-step head theorem; all other slots are framed
by the exact array write. -/
theorem HenselLiftRecursiveCorrect.arrayHOneHead
    {termination : Generated.StrictHensel.DivmodTermination} {m : Nat}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes output : Array HenselNode} {target : SparsePolyZZ}
    (hcorrect : HenselLiftRecursiveCorrect termination m tree nodes target
      output) (hm : 1 < m) (hnodes : HenselArrayHOneHead nodes) :
    HenselArrayHOneHead output := by
  induction hcorrect with
  | leaf index nodes stored target inputNode lifted parent hnode hstep
      hstepCorrect hstored hparent =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index] = inputNode :=
        Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
      rcases hnodes index hindex with ⟨head, tail, hhead⟩
      have hlifted : HasPhysicalOneHead lifted.h := by
        rcases hstepCorrect.2.2.2.2.2.2.2.1 head tail (by
          simpa [hinput] using hhead) hm with ⟨suffix, hsuffix⟩
        exact ⟨head, suffix, hsuffix⟩
      exact henselArrayHOneHead_set nodes index lifted hindex hnodes hlifted
  | left index left nodes stored nodesAfterLeft target inputNode lifted parent
      hnode hstep hstepCorrect hstored hleftRun hleftCorrect hparent ih =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index] = inputNode :=
        Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
      rcases hnodes index hindex with ⟨head, tail, hhead⟩
      have hlifted : HasPhysicalOneHead lifted.h := by
        rcases hstepCorrect.2.2.2.2.2.2.2.1 head tail (by
          simpa [hinput] using hhead) hm with ⟨suffix, hsuffix⟩
        exact ⟨head, suffix, hsuffix⟩
      exact ih
        (henselArrayHOneHead_set nodes index lifted hindex hnodes hlifted)
  | right index right nodes stored output target inputNode lifted parent hnode
      hstep hstepCorrect hstored hparent hrightRun hrightCorrect ih =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index] = inputNode :=
        Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
      rcases hnodes index hindex with ⟨head, tail, hhead⟩
      have hlifted : HasPhysicalOneHead lifted.h := by
        rcases hstepCorrect.2.2.2.2.2.2.2.1 head tail (by
          simpa [hinput] using hhead) hm with ⟨suffix, hsuffix⟩
        exact ⟨head, suffix, hsuffix⟩
      exact ih
        (henselArrayHOneHead_set nodes index lifted hindex hnodes hlifted)
  | branch index left right nodes stored nodesAfterLeft output target inputNode
      lifted parent hnode hstep hstepCorrect hstored hleftRun hleftCorrect
      hparent hrightRun hrightCorrect leftIH rightIH =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hinput : nodes[index] = inputNode :=
        Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
      rcases hnodes index hindex with ⟨head, tail, hhead⟩
      have hlifted : HasPhysicalOneHead lifted.h := by
        rcases hstepCorrect.2.2.2.2.2.2.2.1 head tail (by
          simpa [hinput] using hhead) hm with ⟨suffix, hsuffix⟩
        exact ⟨head, suffix, hsuffix⟩
      exact rightIH (leftIH
        (henselArrayHOneHead_set nodes index lifted hindex hnodes hlifted))

/-- Full refinement invariant for a recursive tree traversal.  Like the
single-step invariant, all descendant premises are universal over uniquely
determined raw outputs.  The invariant supplies representation/safety facts,
but never an output polynomial or a replacement L2 computation. -/
noncomputable def HenselLiftRecursiveRefinementInvariant
    (termination : Generated.StrictHensel.DivmodTermination) :
    (tree : Generated.StrictHensel.HenselLiftTree) →
      Array HenselNode → SparsePolyZZ → Nat → Prop :=
  Generated.StrictHensel.HenselLiftTree.rec
    (motive_1 := fun _ => Array HenselNode → SparsePolyZZ → Nat → Prop)
    (motive_2 := fun _ => Array HenselNode → SparsePolyZZ → Nat → Prop)
    (fun index left right leftInvariant rightInvariant nodes target m =>
      ∃ node,
        nodes[index]? = some node ∧
        liftChildMatches node.left left ∧
        liftChildMatches node.right right ∧
        HenselStepRefinementInvariant termination node target m ∧
        ∀ lifted,
          Generated.StrictHensel.__hensel_step_raw_ir
              (strictHenselRawOps termination) node target (m : Int) =
                .ok lifted →
          let stored := nodes.set! index lifted
          leftInvariant stored lifted.g m ∧
          ∀ nodesAfterLeft,
            (match left with
              | none => (.ok stored : RawExec (Array HenselNode))
              | some child =>
                  Generated.StrictHensel.__hensel_lift_recursive_raw_ir
                    (strictHenselRawOps termination) child stored lifted.g
                      (m : Int)) = .ok nodesAfterLeft →
            ∃ parent,
              nodesAfterLeft[index]? = some parent ∧
              liftChildMatches parent.right right ∧
              rightInvariant nodesAfterLeft parent.h m)
    (fun _ _ _ => True)
    (fun _ childInvariant => childInvariant)

set_option maxHeartbeats 0 in
/-- Strict L1→L2 refinement of the original C++
`__hensel_lift_recursive`.  The returned array is exactly the result of the
generated tree program, and the semantic trace proves that every concrete
node update is a quadratic Hensel refinement. -/
private theorem henselLiftRecursiveRefinesAux
    (termination : Generated.StrictHensel.DivmodTermination)
    (m : Nat) (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (target : SparsePolyZZ) :
    HenselLiftRecursiveRefinementInvariant termination tree nodes target m →
    ∃ output,
      Generated.StrictHensel.__hensel_lift_recursive_raw_ir
          (strictHenselRawOps termination) tree nodes target (m : Int) =
            .ok output ∧
      HenselLiftRecursiveCorrect termination m tree nodes target output := by
  intro hinvariant
  cases tree with
  | node index left right =>
      simp only [HenselLiftRecursiveRefinementInvariant] at hinvariant
      rcases hinvariant with
        ⟨node, hnode, hleftMatch, hrightMatch, hstepInvariant, hchildren⟩
      rcases __hensel_step_raw_ir_refines termination node target m
          hstepInvariant with ⟨lifted, hstep, hstepCorrect⟩
      have hchildReady := hchildren lifted hstep
      let stored := nodes.set! index lifted
      have hleftResult : ∃ nodesAfterLeft,
          (match left with
            | none => (.ok stored : RawExec (Array HenselNode))
            | some child =>
                Generated.StrictHensel.__hensel_lift_recursive_raw_ir
                  (strictHenselRawOps termination) child stored lifted.g
                    (m : Int)) = .ok nodesAfterLeft ∧
          match left with
          | none => nodesAfterLeft = stored
          | some child =>
              HenselLiftRecursiveCorrect termination m child stored lifted.g
                nodesAfterLeft := by
        cases left with
        | none => exact ⟨stored, rfl, rfl⟩
        | some child =>
            rcases henselLiftRecursiveRefinesAux termination m child stored
                lifted.g hchildReady.1 with
              ⟨nodesAfterLeft, hrun, hcorrect⟩
            exact ⟨nodesAfterLeft, hrun, hcorrect⟩
      rcases hleftResult with
        ⟨nodesAfterLeft, hleftRun, hleftCorrect⟩
      have hparentReady : ∃ parent,
          nodesAfterLeft[index]? = some parent ∧
          liftChildMatches parent.right right ∧
          match right with
          | none => True
          | some child =>
              HenselLiftRecursiveRefinementInvariant termination child
                nodesAfterLeft parent.h m := by
        cases left <;> cases right <;>
          simpa [HenselLiftRecursiveRefinementInvariant] using
            hchildReady.2 nodesAfterLeft hleftRun
      rcases hparentReady with
        ⟨parent, hparent, hrightStillMatches, hrightReady⟩
      have hrightResult : ∃ output,
          (match right with
            | none => (.ok nodesAfterLeft : RawExec (Array HenselNode))
            | some child =>
                Generated.StrictHensel.__hensel_lift_recursive_raw_ir
                  (strictHenselRawOps termination) child nodesAfterLeft
                    parent.h (m : Int)) = .ok output ∧
          match right with
          | none => output = nodesAfterLeft
          | some child =>
              HenselLiftRecursiveCorrect termination m child nodesAfterLeft
                parent.h output := by
        cases right with
        | none => exact ⟨nodesAfterLeft, rfl, rfl⟩
        | some child =>
            rcases henselLiftRecursiveRefinesAux termination m child
                nodesAfterLeft parent.h hrightReady with
              ⟨output, hrun, hcorrect⟩
            exact ⟨output, hrun, hcorrect⟩
      rcases hrightResult with ⟨output, hrightRun, hrightCorrect⟩
      have hfullRun :
          Generated.StrictHensel.__hensel_lift_recursive_raw_ir
            (strictHenselRawOps termination) (.node index left right) nodes
              target (m : Int) = .ok output := by
        exact henselLiftRecursive_run_of_parts (strictHenselRawOps termination) index left right
          nodes nodesAfterLeft output target (m : Int) node lifted parent hnode
          hstep (by rwa [(__hensel_step_raw_ir_preserves_topology _ _ _ _ _ hstep).1])
          hleftRun hparent hrightStillMatches hrightRun
      refine ⟨output, hfullRun, ?_⟩
      cases left with
      | none =>
          simp only at hleftCorrect
          subst nodesAfterLeft
          cases right with
          | none =>
              simp only at hrightCorrect
              subst output
              exact .leaf index nodes stored target node lifted parent hnode
                hstep hstepCorrect rfl hparent
          | some right =>
              exact .right index right nodes stored output target node lifted
                parent hnode hstep hstepCorrect rfl hparent hrightRun
                hrightCorrect
      | some left =>
          cases right with
          | none =>
              simp only at hrightCorrect
              subst output
              exact .left index left nodes stored nodesAfterLeft target node
                lifted parent hnode hstep hstepCorrect rfl hleftRun
                hleftCorrect hparent
          | some right =>
              exact .branch index left right nodes stored nodesAfterLeft output
                target node lifted parent hnode hstep hstepCorrect rfl
                hleftRun hleftCorrect hparent hrightRun hrightCorrect
termination_by Generated.StrictHensel.HenselLiftTree.nodeCount tree
decreasing_by
  all_goals subst tree
  all_goals simp_all [Generated.StrictHensel.HenselLiftTree.nodeCount]
  all_goals omega

theorem __hensel_lift_recursive_raw_ir_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (target : SparsePolyZZ) (m : Nat)
    (hinvariant : HenselLiftRecursiveRefinementInvariant termination tree
      nodes target m) :
    ∃ output,
      Generated.StrictHensel.__hensel_lift_recursive_raw_ir
          (strictHenselRawOps termination) tree nodes target (m : Int) =
            .ok output ∧
      HenselLiftRecursiveCorrect termination m tree nodes target output :=
  henselLiftRecursiveRefinesAux termination m tree nodes target hinvariant

/-- Refinement of recursive lifting from the original signed source index. -/
theorem henselLiftRecursiveAt_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (idx : Int32) (target : SparsePolyZZ) (m : Nat)
    (hroot : idx.toInt = (tree.rootIndex : Int))
    (hinvariant : HenselLiftRecursiveRefinementInvariant termination tree nodes target m) :
    ∃ output,
      Generated.StrictHensel.liftRecursiveAt (strictHenselRawOps termination)
          tree nodes idx.toInt64.toUInt64.toNat target (m : Int) = .ok output ∧
      HenselLiftRecursiveCorrect termination m tree nodes target output := by
  rw [henselIndex_of_toInt_eq idx tree.rootIndex hroot]
  exact __hensel_lift_recursive_raw_ir_refines termination tree nodes target m hinvariant

/-- A concrete prefix of the source quadratic-precision loop.  Every edge is
anchored to an exact generated tree-traversal equation; the relation contains
no predicted output or L2 computation. -/
inductive HenselLiftLoopPrefix
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree) (f : SparsePolyZZ)
    (target : Nat) (initialM : Nat) (initialNodes : Array HenselNode) :
    Nat → Array HenselNode → Prop
  | refl : HenselLiftLoopPrefix termination tree f target initialM initialNodes
      initialM initialNodes
  | step
      (m : Nat) (nodes nextNodes : Array HenselNode)
      (hprefix : HenselLiftLoopPrefix termination tree f target initialM
        initialNodes m nodes)
      (hcontinue : m ≤ target)
      (hrun : Generated.StrictHensel.__hensel_lift_recursive_raw_ir
        (strictHenselRawOps termination) tree nodes f (m : Int) =
          .ok nextNodes) :
      HenselLiftLoopPrefix termination tree f target initialM initialNodes
        (m * m) nextNodes

/-- Safety assumptions for all states actually reachable through the exact
raw loop.  Universality over `HenselLiftLoopPrefix` prevents the invariant
from choosing a convenient sequence of node arrays. -/
structure HenselLiftLoopExecutionInvariant
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree) (f : SparsePolyZZ)
    (target initialM : Nat) (initialNodes : Array HenselNode) : Prop where
  initialM_ge_two : 2 ≤ initialM
  iterationReady : ∀ m nodes,
    HenselLiftLoopPrefix termination tree f target initialM initialNodes
      m nodes →
    m ≤ target →
    HenselLiftRecursiveExecutionInvariant termination tree nodes f (m : Int)

private theorem henselLiftLoopTerminatesAux
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree) (f : SparsePolyZZ)
    (target initialM : Nat) (initialNodes : Array HenselNode)
    (hinvariant : HenselLiftLoopExecutionInvariant termination tree f target
      initialM initialNodes)
    (m : Nat) (hm : 2 ≤ m) (nodes : Array HenselNode)
    (hprefix : HenselLiftLoopPrefix termination tree f target initialM
      initialNodes m nodes) :
    ∃ output,
      Generated.StrictHensel.__hensel_lift_loop_raw_ir
        (strictHenselRawOps termination) tree f target m hm nodes =
          .ok output := by
  rw [Generated.StrictHensel.__hensel_lift_loop_raw_ir]
  split
  · rename_i hcontinue
    rcases __hensel_lift_recursive_raw_ir_terminates termination tree nodes f
        (m : Int) (hinvariant.iterationReady m nodes hprefix hcontinue) with
      ⟨nextNodes, hrun⟩
    simp only [hrun, bind, Except.bind]
    have hnextM : 2 ≤ m * m := by
      have hmul := Nat.mul_le_mul_left m hm
      omega
    exact henselLiftLoopTerminatesAux termination tree f target initialM
      initialNodes hinvariant (m * m) hnextM nextNodes
      (.step m nodes nextNodes hprefix hcontinue hrun)
  · exact ⟨(nodes, m), rfl⟩
termination_by target + 1 - m
decreasing_by
  have hmul := Nat.mul_le_mul_left m hm
  have hgrow : m < m * m := by omega
  omega

theorem __hensel_lift_loop_raw_ir_terminates
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree) (f : SparsePolyZZ)
    (target initialM : Nat) (initialNodes : Array HenselNode)
    (hinvariant : HenselLiftLoopExecutionInvariant termination tree f target
      initialM initialNodes) :
    ∃ output,
      Generated.StrictHensel.__hensel_lift_loop_raw_ir
        (strictHenselRawOps termination) tree f target initialM
          hinvariant.initialM_ge_two initialNodes = .ok output :=
  henselLiftLoopTerminatesAux termination tree f target initialM initialNodes
    hinvariant initialM hinvariant.initialM_ge_two initialNodes .refl

/-- Semantic trace for the exact outer precision loop. -/
inductive HenselLiftLoopCorrect
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree) (f : SparsePolyZZ)
    (target : Nat) :
    Nat → Array HenselNode → Array HenselNode → Nat → Prop
  | done
      (m : Nat) (nodes : Array HenselNode) (hstop : ¬ m ≤ target) :
      HenselLiftLoopCorrect termination tree f target m nodes nodes m
  | step
      (m : Nat) (nodes nextNodes outputNodes : Array HenselNode)
      (outputM : Nat) (hcontinue : m ≤ target)
      (hrun : Generated.StrictHensel.__hensel_lift_recursive_raw_ir
        (strictHenselRawOps termination) tree nodes f (m : Int) =
          .ok nextNodes)
      (hiteration : HenselLiftRecursiveCorrect termination m tree nodes f
        nextNodes)
      (htail : HenselLiftLoopCorrect termination tree f target (m * m)
        nextNodes outputNodes outputM) :
      HenselLiftLoopCorrect termination tree f target m nodes outputNodes
        outputM

theorem HenselLiftLoopCorrect.topologyEq
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM) :
    HenselArrayTopologyEq initialNodes outputNodes := by
  induction hcorrect with
  | done => exact .refl _
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      exact hiteration.topologyEq.trans ih

/-- All quadratic rounds preserve every node modulo any divisor of the
initial modulus.  Instantiating `base = initialM = p` is the exact bridge from
the extracted lifted leaves back to the source finite-field factors. -/
theorem HenselLiftLoopCorrect.arrayReduces_of_dvd
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM base : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM)
    (hdiv : base ∣ initialM) :
    HenselArrayReduces base initialNodes outputNodes := by
  induction hcorrect generalizing base with
  | done m nodes hstop => exact HenselArrayReduces.refl base nodes
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      have hhead := hiteration.arrayReduces.of_dvd hdiv
      have hnextDiv : base ∣ m * m := dvd_mul_of_dvd_left hdiv m
      exact hhead.trans (ih hnextDiv)

/-- Every concrete quadratic lifting round preserves canonical factor fields
through the actual recursive tree execution recorded at that round. -/
theorem HenselLiftLoopCorrect.arrayCanonical
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM)
    (hinitial : HenselArrayCanonical initialNodes) :
    HenselArrayCanonical outputNodes := by
  induction hcorrect with
  | done => exact hinitial
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      exact ih (hiteration.arrayCanonical hinitial)

/-- Every actual quadratic round preserves physical monicity of all stored
right factors.  The lower bound on the initial modulus is propagated through
the source update `m := m * m`. -/
theorem HenselLiftLoopCorrect.arrayHOneHead
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM)
    (hm : 2 ≤ initialM) (hinitial : HenselArrayHOneHead initialNodes) :
    HenselArrayHOneHead outputNodes := by
  induction hcorrect with
  | done => exact hinitial
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      have hmOne : 1 < m := by omega
      have hnext : 2 ≤ m * m := by nlinarith
      exact ih hnext (hiteration.arrayHOneHead hmOne hinitial)

/-- The concrete quadratic loop only replaces its modulus by its square, so
the initial modulus divides the modulus returned by every actual execution. -/
theorem HenselLiftLoopCorrect.initialM_dvd_outputM
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM) :
    initialM ∣ outputM := by
  induction hcorrect with
  | done => exact dvd_refl _
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      exact dvd_trans ⟨m, by simp⟩ ih

/-- The source loop changes its modulus only by `m := m * m`; consequently
the modulus returned by every concrete execution is a positive power of the
entry modulus.  The exponent records the actually traversed loop trace and is
not a fuel parameter. -/
theorem HenselLiftLoopCorrect.outputM_eq_initialM_pow
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM) :
    ∃ exponent : Nat, 0 < exponent ∧ outputM = initialM ^ exponent := by
  induction hcorrect with
  | done m nodes hstop => exact ⟨1, by omega, by simp⟩
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      rcases ih with ⟨exponent, hexponent, houtput⟩
      refine ⟨2 * exponent, Nat.mul_pos (by omega) hexponent, ?_⟩
      rw [houtput, pow_mul]
      simp [pow_two]

/-- The modulus returned by the concrete quadratic Hensel loop is strictly
larger than the source target.  This is the precision fact consumed by
recombination; it follows from the actual stopping test rather than from an
independently supplied bound. -/
theorem HenselLiftLoopCorrect.outputM_gt_target
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM) :
    target < outputM := by
  induction hcorrect with
  | done m nodes hstop => omega
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      exact ih

structure HenselLiftLoopRefinementInvariant
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree) (f : SparsePolyZZ)
    (target initialM : Nat) (initialNodes : Array HenselNode) : Prop where
  initialM_ge_two : 2 ≤ initialM
  iterationReady : ∀ m nodes,
    HenselLiftLoopPrefix termination tree f target initialM initialNodes
      m nodes →
    m ≤ target →
    HenselLiftRecursiveRefinementInvariant termination tree nodes f m

private theorem henselLiftLoopRefinesAux
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree) (f : SparsePolyZZ)
    (target initialM : Nat) (initialNodes : Array HenselNode)
    (hinvariant : HenselLiftLoopRefinementInvariant termination tree f target
      initialM initialNodes)
    (m : Nat) (hm : 2 ≤ m) (nodes : Array HenselNode)
    (hprefix : HenselLiftLoopPrefix termination tree f target initialM
      initialNodes m nodes) :
    ∃ outputNodes outputM,
      Generated.StrictHensel.__hensel_lift_loop_raw_ir
        (strictHenselRawOps termination) tree f target m hm nodes =
          .ok (outputNodes, outputM) ∧
      HenselLiftLoopCorrect termination tree f target m nodes outputNodes
        outputM := by
  rw [Generated.StrictHensel.__hensel_lift_loop_raw_ir]
  split
  · rename_i hcontinue
    rcases __hensel_lift_recursive_raw_ir_refines termination tree nodes f m
        (hinvariant.iterationReady m nodes hprefix hcontinue) with
      ⟨nextNodes, hrun, hiteration⟩
    simp only [hrun, bind, Except.bind]
    have hnextM : 2 ≤ m * m := by
      have hmul := Nat.mul_le_mul_left m hm
      omega
    rcases henselLiftLoopRefinesAux termination tree f target initialM
        initialNodes hinvariant (m * m) hnextM nextNodes
        (.step m nodes nextNodes hprefix hcontinue hrun) with
      ⟨outputNodes, outputM, htailRun, htailCorrect⟩
    exact ⟨outputNodes, outputM, htailRun,
      .step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
        htailCorrect⟩
  · rename_i hstop
    exact ⟨nodes, m, rfl, .done m nodes hstop⟩
termination_by target + 1 - m
decreasing_by
  have hmul := Nat.mul_le_mul_left m hm
  have hgrow : m < m * m := by omega
  omega

theorem __hensel_lift_loop_raw_ir_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree) (f : SparsePolyZZ)
    (target initialM : Nat) (initialNodes : Array HenselNode)
    (hinvariant : HenselLiftLoopRefinementInvariant termination tree f target
      initialM initialNodes) :
    ∃ outputNodes outputM,
      Generated.StrictHensel.__hensel_lift_loop_raw_ir
        (strictHenselRawOps termination) tree f target initialM
          hinvariant.initialM_ge_two initialNodes =
            .ok (outputNodes, outputM) ∧
      HenselLiftLoopCorrect termination tree f target initialM initialNodes
        outputNodes outputM :=
  henselLiftLoopRefinesAux termination tree f target initialM initialNodes
    hinvariant initialM hinvariant.initialM_ge_two initialNodes .refl

/-- Bounds and branch-shape invariant for the exact factor-extraction walk. -/
noncomputable def HenselExtractInvariant :
    Generated.StrictHensel.HenselLiftTree → Array HenselNode → Prop :=
  Generated.StrictHensel.HenselLiftTree.rec
    (motive_1 := fun _ => Array HenselNode → Prop)
    (motive_2 := fun _ => Array HenselNode → Prop)
    (fun index left right leftInvariant rightInvariant nodes =>
      ∃ node,
        nodes[index]? = some node ∧
        liftChildMatches node.left left ∧
        liftChildMatches node.right right ∧
        leftInvariant nodes ∧ rightInvariant nodes)
    (fun _ => True)
    (fun _ childInvariant => childInvariant)

/-- Extraction safety depends only on concrete node lookup results.  This
allows a certificate produced while constructing one subtree to be transported
across later array growth and disjoint node updates. -/
theorem HenselExtractInvariant.of_getElem?_eq
    (tree : Generated.StrictHensel.HenselLiftTree)
    (before after : Array HenselNode)
    (hlookup : ∀ index : Nat, after[index]? = before[index]?)
    (hinvariant : HenselExtractInvariant tree before) :
    HenselExtractInvariant tree after := by
  have harray : after = before := by
    apply Array.toList_inj.mp
    apply List.ext_getElem?
    intro index
    simpa only [Array.getElem?_toList] using hlookup index
  simpa [harray] using hinvariant

/-- An explicit, constructor-shaped extraction certificate.  Unlike the
recursor-normal form above, this relation supports ordinary induction and is
therefore convenient for proving preservation across array-prefix growth. -/
inductive HenselExtractCertificate (lower : Nat) :
    Generated.StrictHensel.HenselLiftTree → Array HenselNode → Prop
  | node
      (index : Nat)
      (left right : Option Generated.StrictHensel.HenselLiftTree)
      (nodes : Array HenselNode) (value : HenselNode)
      (hlower : lower ≤ index)
      (hnode : nodes[index]? = some value)
      (hleft : liftChildMatches value.left left)
      (hright : liftChildMatches value.right right)
      (hleftCertificate : ∀ child, left = some child →
        HenselExtractCertificate lower child nodes)
      (hrightCertificate : ∀ child, right = some child →
        HenselExtractCertificate lower child nodes) :
      HenselExtractCertificate lower (.node index left right) nodes

theorem HenselExtractCertificate.toInvariant
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode}
    {lower : Nat} (hcertificate : HenselExtractCertificate lower tree nodes) :
    HenselExtractInvariant tree nodes := by
  induction hcertificate with
  | node index left right nodes value hlower hnode hleft hright
      hleftCertificate hrightCertificate leftIH rightIH =>
      simp only [HenselExtractInvariant]
      refine ⟨value, hnode, hleft, hright, ?_, ?_⟩
      · cases left with
        | none => trivial
        | some child => exact leftIH child rfl
      · cases right with
        | none => trivial
        | some child => exact rightIH child rfl

theorem HenselExtractInvariant.of_topologyEq
    {tree : Generated.StrictHensel.HenselLiftTree}
    {before after : Array HenselNode}
    (htopology : HenselArrayTopologyEq before after)
    (hinvariant : HenselExtractInvariant tree before) :
    HenselExtractInvariant tree after := by
  exact Generated.StrictHensel.HenselLiftTree.rec
    (motive_1 := fun tree => ∀ before after,
      HenselArrayTopologyEq before after → HenselExtractInvariant tree before →
        HenselExtractInvariant tree after)
    (motive_2 := fun child => ∀ before after,
      HenselArrayTopologyEq before after →
      (child.elim True fun tree => HenselExtractInvariant tree before) →
      (child.elim True fun tree => HenselExtractInvariant tree after))
    (fun index left right leftIH rightIH before after htopology hinvariant => by
      simp only [HenselExtractInvariant] at hinvariant ⊢
      rcases hinvariant with
        ⟨value, hvalue, hleft, hright, hleftInv, hrightInv⟩
      have hbefore : index < before.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hvalue
        contradiction
      have hafter : index < after.size := by simpa [← htopology.1]
      have hbeforeValue : before[index] = value :=
        Option.some.inj ((Array.getElem?_eq_getElem hbefore).symm.trans hvalue)
      have hnodeTopology := htopology.2 index hbefore hafter
      refine ⟨after[index], Array.getElem?_eq_getElem hafter, ?_, ?_, ?_, ?_⟩
      · simpa [hbeforeValue, ← hnodeTopology.1] using hleft
      · simpa [hbeforeValue, ← hnodeTopology.2.1] using hright
      · cases left with
        | none => trivial
        | some child => exact leftIH before after htopology hleftInv
      · cases right with
        | none => trivial
        | some child => exact rightIH before after htopology hrightInv)
    (fun _ _ _ _ => trivial)
    (fun child childIH before after htopology hinvariant =>
      childIH before after htopology hinvariant)
    tree before after htopology hinvariant

/-- A constructor-shaped extraction certificate survives every array update
that preserves the structural fields at each concrete index. -/
theorem HenselExtractCertificate.of_topologyEq
    {lower : Nat} {tree : Generated.StrictHensel.HenselLiftTree}
    {before after : Array HenselNode}
    (htopology : HenselArrayTopologyEq before after)
    (hcertificate : HenselExtractCertificate lower tree before) :
    HenselExtractCertificate lower tree after := by
  induction hcertificate with
  | node index left right nodes value hlower hnode hleft hright
      hleftCertificate hrightCertificate leftIH rightIH =>
      have hbefore : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hafter : index < after.size := by simpa [← htopology.1]
      have hbeforeValue : nodes[index] = value :=
        Option.some.inj ((Array.getElem?_eq_getElem hbefore).symm.trans hnode)
      have hnodeTopology := htopology.2 index hbefore hafter
      refine .node index left right after after[index] hlower
        (Array.getElem?_eq_getElem hafter) ?_ ?_ ?_ ?_
      · have hfield : after[index].left = value.left := by
          simpa [hbeforeValue] using hnodeTopology.1.symm
        simpa [hfield] using hleft
      · have hfield : after[index].right = value.right := by
          simpa [hbeforeValue] using hnodeTopology.2.1.symm
        simpa [hfield] using hright
      · intro child hchild
        exact leftIH child hchild htopology
      · intro child hchild
        exact rightIH child hchild htopology

theorem HenselExtractCertificate.of_prefix
    {tree : Generated.StrictHensel.HenselLiftTree}
    {before after : Array HenselNode}
    (hprefix : HenselTreePrefix before after)
    {lower : Nat} (hcertificate : HenselExtractCertificate lower tree before) :
    HenselExtractCertificate lower tree after := by
  induction hcertificate with
  | node index left right nodes value hlower hnode hleft hright
      hleftCertificate hrightCertificate leftIH rightIH =>
      have hindex : index < nodes.size := by
        by_contra hnot
        have : nodes[index]? = none :=
          Array.getElem?_eq_none (by omega)
        rw [this] at hnode
        contradiction
      exact .node index left right after value hlower
        ((hprefix.2 index hindex).trans hnode) hleft hright
        (fun child hchild => leftIH child hchild hprefix)
        (fun child hchild => rightIH child hchild hprefix)

theorem HenselExtractCertificate.of_preservesFrom
    {lower : Nat} {tree : Generated.StrictHensel.HenselLiftTree}
    {before after : Array HenselNode}
    (hpreserves : HenselTreePreservesFrom lower before after)
    (hcertificate : HenselExtractCertificate lower tree before) :
    HenselExtractCertificate lower tree after := by
  induction hcertificate with
  | node index left right nodes value hlower hnode hleft hright
      hleftCertificate hrightCertificate leftIH rightIH =>
      have hindex : index < nodes.size := by
        by_contra hnot
        have : nodes[index]? = none := Array.getElem?_eq_none (by omega)
        rw [this] at hnode
        contradiction
      exact .node index left right after value hlower
        ((hpreserves.2 index hlower hindex).trans hnode) hleft hright
        (fun child hchild => leftIH child hchild hpreserves)
        (fun child hchild => rightIH child hchild hpreserves)

theorem HenselExtractCertificate.lower_mono
    {lower lower' : Nat} {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode} (hlower : lower' ≤ lower)
    (hcertificate : HenselExtractCertificate lower tree nodes) :
    HenselExtractCertificate lower' tree nodes := by
  induction hcertificate with
  | node index left right nodes value hindexLower hnode hleft hright
      hleftCertificate hrightCertificate leftIH rightIH =>
      exact .node index left right nodes value (by omega) hnode hleft hright
        (fun child hchild => leftIH child hchild)
        (fun child hchild => rightIH child hchild)

private theorem henselExtract_branch_of_match
    (nodes : Array HenselNode) (input : Array SparsePolyZZ) (factor : SparsePolyZZ)
    (field : Int32) (witness : Option Generated.StrictHensel.HenselLiftTree) :
    liftChildMatches field witness →
    (if field == -1 then
      match witness with
      | none => (.ok (input.push factor) : RawExec (Array SparsePolyZZ))
      | some _ => .error .assertionFailure
    else
      match witness with
      | none => .error .assertionFailure
      | some child => Generated.StrictHensel.extractFactorsAt child nodes
          field.toInt64.toUInt64.toNat input) =
    (match witness with
    | none => .ok (input.push factor)
    | some child => Generated.StrictHensel.__hensel_extract_factors_raw_ir child nodes
        input) := by
  intro hmatch
  cases witness with
  | none =>
      simp [liftChildMatches] at hmatch
      simp [hmatch]
  | some child =>
      change field.toInt = (child.rootIndex : Int) at hmatch
      have hsentinel : field ≠ -1 := by
        intro heq
        rw [heq] at hmatch
        have h := Int.natCast_nonneg child.rootIndex
        change (-1 : Int) = (child.rootIndex : Int) at hmatch
        omega
      have hindex := henselIndex_of_toInt_eq field child.rootIndex hmatch
      simp [hsentinel, hindex, Generated.StrictHensel.__hensel_extract_factors_raw_ir]

theorem henselExtract_run_of_parts
    (index : Nat)
    (left right : Option Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode)
    (factors factorsAfterLeft output : Array SparsePolyZZ)
    (node : HenselNode) (hnode : nodes[index]? = some node)
    (hleftMatch : liftChildMatches node.left left)
    (hrightMatch : liftChildMatches node.right right)
    (hleft :
      (match left with
        | none => (.ok (factors.push node.g) : RawExec (Array SparsePolyZZ))
        | some child =>
            Generated.StrictHensel.__hensel_extract_factors_raw_ir child nodes
              factors) = .ok factorsAfterLeft)
    (hright :
      (match right with
        | none =>
            (.ok (factorsAfterLeft.push node.h) :
              RawExec (Array SparsePolyZZ))
        | some child =>
            Generated.StrictHensel.__hensel_extract_factors_raw_ir child nodes
              factorsAfterLeft) = .ok output) :
    Generated.StrictHensel.__hensel_extract_factors_raw_ir
      (.node index left right) nodes factors = .ok output := by
  rw [Generated.StrictHensel.__hensel_extract_factors_raw_ir]
  change Generated.StrictHensel.extractFactorsAt (.node index left right)
    nodes index factors = .ok output
  rw [Generated.StrictHensel.extractFactorsAt.eq_def]
  simp only [hnode]
  change ((if node.left == -1 then
        match (generalizing := false) left with
        | none => (.ok (factors.push node.g) : RawExec _)
        | some _ => .error .assertionFailure
      else
        match (generalizing := false) left with
        | none => .error .assertionFailure
        | some child => Generated.StrictHensel.extractFactorsAt child nodes
            node.left.toInt64.toUInt64.toNat factors) >>= fun afterLeft =>
        if node.right == -1 then
          match (generalizing := false) right with
          | none => .ok (afterLeft.push node.h)
          | some _ => .error .assertionFailure
        else
          match (generalizing := false) right with
          | none => .error .assertionFailure
          | some child => Generated.StrictHensel.extractFactorsAt child nodes
              node.right.toInt64.toUInt64.toNat afterLeft) = .ok output
  rw [henselExtract_branch_of_match nodes factors node.g node.left left hleftMatch, hleft]
  simp only [bind, Except.bind]
  rw [henselExtract_branch_of_match nodes factorsAfterLeft node.h node.right right
    hrightMatch, hright]

private theorem henselExtractTerminatesAux
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (factors : Array SparsePolyZZ) :
    HenselExtractInvariant tree nodes →
    ∃ output,
      Generated.StrictHensel.__hensel_extract_factors_raw_ir tree nodes
        factors = .ok output := by
  intro hinvariant
  cases tree with
  | node index left right =>
      simp only [HenselExtractInvariant] at hinvariant
      rcases hinvariant with
        ⟨node, hnode, hleftMatch, hrightMatch, hleftReady, hrightReady⟩
      have hleftRun : ∃ factorsAfterLeft,
          (match left with
            | none =>
                (.ok (factors.push node.g) : RawExec (Array SparsePolyZZ))
            | some child =>
                Generated.StrictHensel.__hensel_extract_factors_raw_ir child
                  nodes factors) = .ok factorsAfterLeft := by
        cases left with
        | none => exact ⟨factors.push node.g, rfl⟩
        | some child =>
            exact henselExtractTerminatesAux child nodes factors hleftReady
      rcases hleftRun with ⟨factorsAfterLeft, hleftRun⟩
      have hrightRun : ∃ output,
          (match right with
            | none =>
                (.ok (factorsAfterLeft.push node.h) :
                  RawExec (Array SparsePolyZZ))
            | some child =>
                Generated.StrictHensel.__hensel_extract_factors_raw_ir child
                  nodes factorsAfterLeft) = .ok output := by
        cases right with
        | none => exact ⟨factorsAfterLeft.push node.h, rfl⟩
        | some child =>
            exact henselExtractTerminatesAux child nodes factorsAfterLeft
              hrightReady
      rcases hrightRun with ⟨output, hrightRun⟩
      exact ⟨output, henselExtract_run_of_parts index left right nodes factors
        factorsAfterLeft output node hnode hleftMatch hrightMatch hleftRun hrightRun⟩
termination_by Generated.StrictHensel.HenselLiftTree.nodeCount tree
decreasing_by
  all_goals subst tree
  all_goals simp_all [Generated.StrictHensel.HenselLiftTree.nodeCount]
  all_goals omega

theorem __hensel_extract_factors_raw_ir_terminates
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (factors : Array SparsePolyZZ)
    (hinvariant : HenselExtractInvariant tree nodes) :
    ∃ output,
      Generated.StrictHensel.__hensel_extract_factors_raw_ir tree nodes
        factors = .ok output :=
  henselExtractTerminatesAux tree nodes factors hinvariant

/-- Exact semantic trace of leaf extraction.  Constructors distinguish all
four source branch combinations and retain the concrete generated child runs. -/
inductive HenselExtractCorrect :
    Generated.StrictHensel.HenselLiftTree → Array HenselNode →
      Array SparsePolyZZ → Array SparsePolyZZ → Prop
  | leaf
      (index : Nat) (nodes : Array HenselNode)
      (input output : Array SparsePolyZZ) (node : HenselNode)
      (hnode : nodes[index]? = some node)
      (houtput : output = (input.push node.g).push node.h) :
      HenselExtractCorrect (.node index none none) nodes input output
  | left
      (index : Nat) (left : Generated.StrictHensel.HenselLiftTree)
      (nodes : Array HenselNode) (input afterLeft output : Array SparsePolyZZ)
      (node : HenselNode) (hnode : nodes[index]? = some node)
      (hleftRun : Generated.StrictHensel.__hensel_extract_factors_raw_ir left
        nodes input = .ok afterLeft)
      (hleftCorrect : HenselExtractCorrect left nodes input afterLeft)
      (houtput : output = afterLeft.push node.h) :
      HenselExtractCorrect (.node index (some left) none) nodes input output
  | right
      (index : Nat) (right : Generated.StrictHensel.HenselLiftTree)
      (nodes : Array HenselNode) (input afterLeft output : Array SparsePolyZZ)
      (node : HenselNode) (hnode : nodes[index]? = some node)
      (hafterLeft : afterLeft = input.push node.g)
      (hrightRun : Generated.StrictHensel.__hensel_extract_factors_raw_ir right
        nodes afterLeft = .ok output)
      (hrightCorrect : HenselExtractCorrect right nodes afterLeft output) :
      HenselExtractCorrect (.node index none (some right)) nodes input output
  | branch
      (index : Nat) (left right : Generated.StrictHensel.HenselLiftTree)
      (nodes : Array HenselNode) (input afterLeft output : Array SparsePolyZZ)
      (node : HenselNode) (hnode : nodes[index]? = some node)
      (hleftRun : Generated.StrictHensel.__hensel_extract_factors_raw_ir left
        nodes input = .ok afterLeft)
      (hleftCorrect : HenselExtractCorrect left nodes input afterLeft)
      (hrightRun : Generated.StrictHensel.__hensel_extract_factors_raw_ir right
        nodes afterLeft = .ok output)
      (hrightCorrect : HenselExtractCorrect right nodes afterLeft output) :
      HenselExtractCorrect (.node index (some left) (some right)) nodes input
        output

/-- Appending preserves the distinguished-first-factor convention.  The new
factor only needs a physical one-head when the existing prefix is nonempty,
because an append to the empty prefix occupies the exempt index zero. -/
theorem HenselFactorArrayOneHeadFrom.push
    {factors : Array SparsePolyZZ} {factor : SparsePolyZZ}
    (hfactors : HenselFactorArrayOneHeadFrom 1 factors)
    (hfactor : 0 < factors.size → HasPhysicalOneHead factor) :
    HenselFactorArrayOneHeadFrom 1 (factors.push factor) := by
  intro index hlower hindex
  by_cases hold : index < factors.size
  · simpa [Array.getElem_push, hold] using hfactors index hlower hold
  · have heq : index = factors.size := by
      simp at hindex
      omega
    subst index
    simpa using hfactor (by omega)

/-- Prefix state at the source entry of an interval extraction.  At interval
zero the prefix may still be empty; every positive interval starts after at
least one already-emitted factor. -/
def HenselExtractPrefixReady (start : Nat)
    (factors : Array SparsePolyZZ) : Prop :=
  HenselFactorArrayOneHeadFrom 1 factors ∧
  (start = 0 → factors.size = 0) ∧
  (0 < start → 0 < factors.size)

/-- A source-order tail proof implies the positional array convention used by
the normalization block. -/
theorem HenselFactorArrayOneHeadFrom.of_tail_forall
    {factors : Array SparsePolyZZ}
    (hforall : factors.toList.tail.Forall HasPhysicalOneHead) :
    HenselFactorArrayOneHeadFrom 1 factors := by
  intro index hlower hindex
  have htailIndex : index - 1 < factors.toList.tail.length := by
    simp
    omega
  have hhead : HasPhysicalOneHead factors.toList.tail[index - 1] :=
    (List.forall_iff_forall_mem.mp hforall) _
      (List.getElem_mem htailIndex)
  simpa only [List.getElem_tail, Nat.sub_add_cancel hlower,
    Array.getElem_toList] using hhead

theorem HenselFactorArrayCanonical.push
    {factors : Array SparsePolyZZ} {factor : SparsePolyZZ}
    (hfactors : HenselFactorArrayCanonical factors)
    (hfactor : StrictPolynomialMod.SparsePolyZZCanonical factor) :
    HenselFactorArrayCanonical (factors.push factor) := by
  intro candidate hcandidate
  simp only [Array.toList_push, List.mem_append, List.mem_singleton] at hcandidate
  rcases hcandidate with hcandidate | rfl
  · exact hfactors candidate hcandidate
  · exact hfactor

/-- The exact extraction traversal appends only `g`/`h` fields read from the
canonical lifted node array, so it preserves canonicality of the input prefix
and establishes it for every newly extracted factor. -/
theorem HenselExtractCorrect.outputCanonical
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode} {input output : Array SparsePolyZZ}
    (hcorrect : HenselExtractCorrect tree nodes input output)
    (hnodes : HenselArrayCanonical nodes)
    (hinput : HenselFactorArrayCanonical input) :
    HenselFactorArrayCanonical output := by
  induction hcorrect with
  | leaf index nodes input output node hnode houtput =>
      subst output
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlookup : nodes[index] = node :=
        Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
      have hnodeCanonical : HenselNodeCanonical node := by
        simpa [hlookup] using hnodes index hindex
      exact (hinput.push hnodeCanonical.1).push hnodeCanonical.2
  | left index left nodes input afterLeft output node hnode hleftRun
      hleftCorrect houtput ih =>
      subst output
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlookup : nodes[index] = node :=
        Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
      have hnodeCanonical : HenselNodeCanonical node := by
        simpa [hlookup] using hnodes index hindex
      exact (ih hnodes hinput).push hnodeCanonical.2
  | right index right nodes input afterLeft output node hnode hafterLeft
      hrightRun hrightCorrect ih =>
      subst afterLeft
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlookup : nodes[index] = node :=
        Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
      have hnodeCanonical : HenselNodeCanonical node := by
        simpa [hlookup] using hnodes index hindex
      exact ih hnodes (hinput.push hnodeCanonical.1)
  | branch index left right nodes input afterLeft output node hnode hleftRun
      hleftCorrect hrightRun hrightCorrect leftIH rightIH =>
      exact rightIH hnodes (leftIH hnodes hinput)

/-- Every successful execution of the generated extraction traversal appends
at least one concrete factor. -/
theorem HenselExtractCorrect.size_lt
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode} {input output : Array SparsePolyZZ}
    (hcorrect : HenselExtractCorrect tree nodes input output) :
    input.size < output.size := by
  induction hcorrect with
  | leaf index nodes input output node hnode houtput =>
      subst output
      simp
  | left index left nodes input afterLeft output node hnode hleftRun
      hleftCorrect houtput ih =>
      subst output
      simp
      omega
  | right index right nodes input afterLeft output node hnode hafterLeft
      hrightRun hrightCorrect ih =>
      subst afterLeft
      simp at ih ⊢
      omega
  | branch index left right nodes input afterLeft output node hnode hleftRun
      hleftCorrect hrightRun hrightCorrect leftIH rightIH =>
      omega

/-- Pure denotation of the exact leaf order used by the generated extraction
walk.  It reads the same node `g`/`h` fields selected by the source branches;
it does not construct or normalize any factor. -/
def henselExtractedFactors :
    Generated.StrictHensel.HenselLiftTree → Array HenselNode →
      List SparsePolyZZ
  | .node index left right, nodes =>
      (match left with
        | none => [nodes[index]!.g]
        | some child => henselExtractedFactors child nodes) ++
      (match right with
        | none => [nodes[index]!.h]
        | some child => henselExtractedFactors child nodes)
termination_by tree _ => tree.nodeCount
decreasing_by
  · exact Generated.StrictHensel.HenselLiftTree.left_nodeCount_lt
      index child right
  · exact Generated.StrictHensel.HenselLiftTree.right_nodeCount_lt
      index left child

/-- Every concrete extraction topology denotes at least one factor. -/
theorem henselExtractedFactors_ne_nil
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) :
    henselExtractedFactors tree nodes ≠ [] := by
  cases htree : tree with
  | node index left right =>
      rw [henselExtractedFactors.eq_def]
      cases right with
      | none => simp
      | some child =>
          exact List.append_ne_nil_of_right_ne_nil _
            (henselExtractedFactors_ne_nil child nodes)
termination_by tree.nodeCount
decreasing_by
  subst tree
  exact Generated.StrictHensel.HenselLiftTree.right_nodeCount_lt
    index left child

/-- The pure extraction denotation depends only on the concrete array cells
visited by its topology.  This is the exact transport lemma used when the
source-order right traversal preserves all indices of the completed left
subtree. -/
theorem henselExtractedFactors_eq_of_lookups
    (tree : Generated.StrictHensel.HenselLiftTree)
    (before after : Array HenselNode)
    (hlookup : ∀ index ∈ henselLiftTreeIndices tree,
      after[index]? = before[index]?) :
    henselExtractedFactors tree after =
      henselExtractedFactors tree before := by
  cases htree : tree with
  | node index left right =>
      rw [htree] at hlookup
      have hroot : after[index]? = before[index]? :=
        hlookup index (by
          cases left <;> cases right <;>
            simp [henselLiftTreeIndices])
      have hrootBang : after[index]! = before[index]! := by
        rw [getElem!_def, getElem!_def, hroot]
      rw [henselExtractedFactors.eq_def, henselExtractedFactors.eq_def]
      cases left with
      | none =>
          cases right with
          | none => simp [hrootBang]
          | some child =>
              have hright := henselExtractedFactors_eq_of_lookups child
                before after (by
                  intro childIndex hchildIndex
                  exact hlookup childIndex (by
                    rw [henselLiftTreeIndices.eq_def]
                    simp [hchildIndex]))
              simp [hrootBang, hright]
      | some child =>
          cases right with
          | none =>
              have hleft := henselExtractedFactors_eq_of_lookups child
                before after (by
                  intro childIndex hchildIndex
                  exact hlookup childIndex (by
                    rw [henselLiftTreeIndices.eq_def]
                    simp [hchildIndex]))
              simp [hrootBang, hleft]
          | some rightChild =>
              have hleft := henselExtractedFactors_eq_of_lookups child
                before after (by
                  intro childIndex hchildIndex
                  exact hlookup childIndex (by
                    rw [henselLiftTreeIndices.eq_def]
                    simp [hchildIndex]))
              have hright := henselExtractedFactors_eq_of_lookups rightChild
                before after (by
                  intro childIndex hchildIndex
                  exact hlookup childIndex (by
                    rw [henselLiftTreeIndices.eq_def]
                    simp [hchildIndex]))
              simp [hleft, hright]
termination_by tree.nodeCount
decreasing_by
  all_goals subst tree
  all_goals simp_all [Generated.StrictHensel.HenselLiftTree.nodeCount]
  all_goals omega

/-- The product of the leaves left by one actual recursive Hensel traversal is
the traversal target modulo the exact squared source modulus.  The `Nodup`
premise is discharged for the generated canonical tree by
`henselTreeBuildTopology_indices_nodup_bounded`; it is used here to justify
the real mutable-array frames between the source-order child calls. -/
theorem HenselLiftRecursiveCorrect.extractedFactors_product
    {termination : Generated.StrictHensel.DivmodTermination} {m : Nat}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes output : Array HenselNode} {target : SparsePolyZZ}
    (hcorrect : HenselLiftRecursiveCorrect termination m tree nodes target
      output)
    (hnodup : (henselLiftTreeIndices tree).Nodup) :
    ((henselExtractedFactors tree output).map
      (toPolyMod (m ^ 2))).prod = toPolyMod (m ^ 2) target := by
  induction hcorrect with
  | leaf index nodes stored target inputNode lifted parent hnode hstep
      hstepCorrect hstored hparent =>
      subst stored
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlifted : (nodes.set! index lifted)[index]? = some lifted := by
        simp [Array.set!, hindex]
      have hparentEq : parent = lifted :=
        Option.some.inj (hparent.symm.trans hlifted)
      subst parent
      have hbang : (nodes.set! index lifted)[index]! = lifted := by
        simp [Array.set!, hindex]
      have hbang' : (nodes.setIfInBounds index lifted)[index]! = lifted := by
        simpa only [Array.set!_eq_setIfInBounds] using hbang
      simpa [henselExtractedFactors, hbang'] using hstepCorrect.1.1
  | left index left nodes stored nodesAfterLeft target inputNode lifted parent
      hnode hstep hstepCorrect hstored hleftRun hleftCorrect hparent ih =>
      subst stored
      have hparts : index ∉ henselLiftTreeIndices left ∧
          (henselLiftTreeIndices left).Nodup := by
        simpa [henselLiftTreeIndices] using hnodup
      have hrootPreserved := hleftCorrect.preserves_not_mem index hparts.1
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlifted : (nodes.set! index lifted)[index]? = some lifted := by
        simp [Array.set!, hindex]
      have hparentEq : parent = lifted :=
        Option.some.inj (hparent.symm.trans (hrootPreserved.trans hlifted))
      subst parent
      have hbang : nodesAfterLeft[index]! = lifted := by
        rw [getElem!_def, hparent]
      have hleftProduct := ih hparts.2
      simpa [henselExtractedFactors, hbang, hleftProduct] using
        hstepCorrect.1.1
  | right index right nodes stored output target inputNode lifted parent hnode
      hstep hstepCorrect hstored hparent hrightRun hrightCorrect ih =>
      subst stored
      have hparts : index ∉ henselLiftTreeIndices right ∧
          (henselLiftTreeIndices right).Nodup := by
        simpa [henselLiftTreeIndices] using hnodup
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlifted : (nodes.set! index lifted)[index]? = some lifted := by
        simp [Array.set!, hindex]
      have hparentEq : parent = lifted :=
        Option.some.inj (hparent.symm.trans hlifted)
      subst parent
      have hrootPreserved := hrightCorrect.preserves_not_mem index hparts.1
      have hbang : output[index]! = lifted := by
        rw [getElem!_def, hrootPreserved, hlifted]
      have hrightProduct := ih hparts.2
      simpa [henselExtractedFactors, hbang, hrightProduct] using
        hstepCorrect.1.1
  | branch index left right nodes stored nodesAfterLeft output target inputNode
      lifted parent hnode hstep hstepCorrect hstored hleftRun hleftCorrect
      hparent hrightRun hrightCorrect leftIH rightIH =>
      subst stored
      have hparts : index ∉ henselLiftTreeIndices left ∧
          index ∉ henselLiftTreeIndices right ∧
          (henselLiftTreeIndices left).Nodup ∧
          (henselLiftTreeIndices right).Nodup ∧
          List.Disjoint (henselLiftTreeIndices left)
            (henselLiftTreeIndices right) := by
        have hparts :
            (index ∉ henselLiftTreeIndices left ∧
              index ∉ henselLiftTreeIndices right) ∧
            (henselLiftTreeIndices left).Nodup ∧
            (henselLiftTreeIndices right).Nodup ∧
            ∀ a ∈ henselLiftTreeIndices left,
              ∀ b ∈ henselLiftTreeIndices right, ¬a = b := by
          simpa [henselLiftTreeIndices, List.nodup_append] using hnodup
        exact ⟨hparts.1.1, hparts.1.2, hparts.2.1, hparts.2.2.1,
          by simpa [List.disjoint_iff_ne] using hparts.2.2.2⟩
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlifted : (nodes.set! index lifted)[index]? = some lifted := by
        simp [Array.set!, hindex]
      have hrootAfterLeft := hleftCorrect.preserves_not_mem index hparts.1
      have hparentEq : parent = lifted :=
        Option.some.inj (hparent.symm.trans (hrootAfterLeft.trans hlifted))
      subst parent
      have hleftFinal : henselExtractedFactors left output =
          henselExtractedFactors left nodesAfterLeft := by
        apply henselExtractedFactors_eq_of_lookups
        intro childIndex hchild
        exact hrightCorrect.preserves_not_mem childIndex (by
          intro hright
          exact hparts.2.2.2.2 hchild hright)
      have hleftProduct := leftIH hparts.2.2.1
      have hrightProduct := rightIH hparts.2.2.2.1
      simpa [henselExtractedFactors, hleftFinal, hleftProduct,
        hrightProduct] using hstepCorrect.1.1

/-- The actual quadratic-precision loop carries the concrete leaf-product
invariant from its initial modulus to the exact modulus returned by the
generated well-founded loop.  Each recursive edge is justified by the
corresponding generated tree traversal at the current modulus. -/
theorem HenselLiftLoopCorrect.extractedFactors_product
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM)
    (hnodup : (henselLiftTreeIndices tree).Nodup)
    (hinitial : ((henselExtractedFactors tree initialNodes).map
      (toPolyMod initialM)).prod = toPolyMod initialM f) :
    ((henselExtractedFactors tree outputNodes).map
      (toPolyMod outputM)).prod = toPolyMod outputM f := by
  induction hcorrect with
  | done => exact hinitial
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      apply ih
      rw [← Nat.pow_two]
      exact hiteration.extractedFactors_product hnodup

/-- The semantic extraction trace returns the input prefix followed by exactly
the node fields named by `henselExtractedFactors`, in source left-to-right
order. -/
theorem HenselExtractCorrect.toList_eq
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode} {input output : Array SparsePolyZZ}
    (hcorrect : HenselExtractCorrect tree nodes input output) :
    output.toList = input.toList ++ henselExtractedFactors tree nodes := by
  induction hcorrect with
  | leaf index nodes input output node hnode houtput =>
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlookup : nodes[index]! = node := by
        have heq : nodes[index] = node :=
          Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      subst output
      simp [henselExtractedFactors, hlookup, List.append_assoc]
  | left index left nodes input afterLeft output node hnode hleftRun
      hleftCorrect houtput ih =>
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlookup : nodes[index]! = node := by
        have heq : nodes[index] = node :=
          Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      subst output
      simp [henselExtractedFactors, hlookup, ih, List.append_assoc]
  | right index right nodes input afterLeft output node hnode hafterLeft
      hrightRun hrightCorrect ih =>
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hlookup : nodes[index]! = node := by
        have heq : nodes[index] = node :=
          Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
      subst afterLeft
      simpa [henselExtractedFactors, hlookup, List.append_assoc] using ih
  | branch index left right nodes input afterLeft output node hnode hleftRun
      hleftCorrect hrightRun hrightCorrect leftIH rightIH =>
      rw [rightIH, leftIH]
      simp [henselExtractedFactors, List.append_assoc]

/-- Reading the same extraction topology from two node arrays related by
`HenselArrayReduces` produces pointwise congruent factor lists. -/
theorem HenselExtractCertificate.extractedFactors_forall₂
    {lower p : Nat} {tree : Generated.StrictHensel.HenselLiftTree}
    {before after : Array HenselNode}
    (hcertificate : HenselExtractCertificate lower tree before)
    (hreduce : HenselArrayReduces p before after) :
    List.Forall₂ (fun old new => toPolyMod p new = toPolyMod p old)
      (henselExtractedFactors tree before)
      (henselExtractedFactors tree after) := by
  induction hcertificate with
  | node index left right nodes value hlower hnode hleft hright
      hleftCertificate hrightCertificate leftIH rightIH =>
      have hindex : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hafterIndex : index < after.size := by
        rw [← hreduce.1]
        exact hindex
      have hnodeReduce := hreduce.2 index hindex hafterIndex
      have hnodeReduceBang :
          HenselNodeReduces p nodes[index]! after[index]! := by
        simpa [getElem!_def, Array.getElem?_eq_getElem hindex,
          Array.getElem?_eq_getElem hafterIndex] using hnodeReduce
      rw [henselExtractedFactors.eq_def, henselExtractedFactors.eq_def]
      apply List.rel_append
      · cases left with
        | none =>
            exact .cons hnodeReduceBang.1 .nil
        | some child =>
            exact leftIH child rfl hreduce
      · cases right with
        | none =>
            exact .cons hnodeReduceBang.2.1 .nil
        | some child =>
            exact rightIH child rfl hreduce

private theorem henselExtractRefinesAux
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (factors : Array SparsePolyZZ) :
    HenselExtractInvariant tree nodes →
    ∃ output,
      Generated.StrictHensel.__hensel_extract_factors_raw_ir tree nodes
          factors = .ok output ∧
      HenselExtractCorrect tree nodes factors output := by
  intro hinvariant
  cases tree with
  | node index left right =>
      simp only [HenselExtractInvariant] at hinvariant
      rcases hinvariant with
        ⟨node, hnode, hleftMatch, hrightMatch, hleftReady, hrightReady⟩
      have hleftResult : ∃ afterLeft,
          (match left with
            | none =>
                (.ok (factors.push node.g) : RawExec (Array SparsePolyZZ))
            | some child =>
                Generated.StrictHensel.__hensel_extract_factors_raw_ir child
                  nodes factors) = .ok afterLeft ∧
          match left with
          | none => afterLeft = factors.push node.g
          | some child => HenselExtractCorrect child nodes factors afterLeft := by
        cases left with
        | none => exact ⟨factors.push node.g, rfl, rfl⟩
        | some child =>
            rcases henselExtractRefinesAux child nodes factors hleftReady with
              ⟨afterLeft, hrun, hcorrect⟩
            exact ⟨afterLeft, hrun, hcorrect⟩
      rcases hleftResult with ⟨afterLeft, hleftRun, hleftCorrect⟩
      have hrightResult : ∃ output,
          (match right with
            | none =>
                (.ok (afterLeft.push node.h) : RawExec (Array SparsePolyZZ))
            | some child =>
                Generated.StrictHensel.__hensel_extract_factors_raw_ir child
                  nodes afterLeft) = .ok output ∧
          match right with
          | none => output = afterLeft.push node.h
          | some child => HenselExtractCorrect child nodes afterLeft output := by
        cases right with
        | none => exact ⟨afterLeft.push node.h, rfl, rfl⟩
        | some child =>
            rcases henselExtractRefinesAux child nodes afterLeft hrightReady with
              ⟨output, hrun, hcorrect⟩
            exact ⟨output, hrun, hcorrect⟩
      rcases hrightResult with ⟨output, hrightRun, hrightCorrect⟩
      have hfullRun := henselExtract_run_of_parts index left right nodes factors
        afterLeft output node hnode hleftMatch hrightMatch hleftRun hrightRun
      refine ⟨output, hfullRun, ?_⟩
      cases left with
      | none =>
          simp only at hleftCorrect
          subst afterLeft
          cases right with
          | none =>
              simp only at hrightCorrect
              exact .leaf index nodes factors output node hnode
                hrightCorrect
          | some right =>
              exact .right index right nodes factors (factors.push node.g)
                output node hnode rfl hrightRun hrightCorrect
      | some left =>
          cases right with
          | none =>
              simp only at hrightCorrect
              exact .left index left nodes factors afterLeft output node hnode
                hleftRun hleftCorrect hrightCorrect
          | some right =>
              exact .branch index left right nodes factors afterLeft output node
                hnode hleftRun hleftCorrect hrightRun hrightCorrect
termination_by Generated.StrictHensel.HenselLiftTree.nodeCount tree
decreasing_by
  all_goals subst tree
  all_goals simp_all [Generated.StrictHensel.HenselLiftTree.nodeCount]
  all_goals omega

theorem __hensel_extract_factors_raw_ir_refines
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (factors : Array SparsePolyZZ)
    (hinvariant : HenselExtractInvariant tree nodes) :
    ∃ output,
      Generated.StrictHensel.__hensel_extract_factors_raw_ir tree nodes
          factors = .ok output ∧
      HenselExtractCorrect tree nodes factors output :=
  henselExtractRefinesAux tree nodes factors hinvariant

/-- The source's signed entry index determines the initial lookup, just as
the concrete child indices determine every subsequent lookup. -/
theorem henselExtractFactorsAt_refines
    (tree : Generated.StrictHensel.HenselLiftTree)
    (nodes : Array HenselNode) (idx : Int32) (factors : Array SparsePolyZZ)
    (hroot : idx.toInt = (tree.rootIndex : Int))
    (hinvariant : HenselExtractInvariant tree nodes) :
    ∃ output,
      Generated.StrictHensel.extractFactorsAt tree nodes idx.toInt64.toUInt64.toNat
        factors = .ok output ∧
      HenselExtractCorrect tree nodes factors output := by
  rw [henselIndex_of_toInt_eq idx tree.rootIndex hroot]
  exact __hensel_extract_factors_raw_ir_refines tree nodes factors hinvariant

/-- Genuine composition of the actual well-founded lift-loop result with the
actual generated extraction traversal.  The builder certificate is transported
through the concrete loop trace using structural-field preservation; no tree
or extracted factor array is supplied by a specification oracle. -/
theorem henselLiftLoopThenExtractRawIR_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (tree : Generated.StrictHensel.HenselLiftTree) (f : SparsePolyZZ)
    (target initialM : Nat) (initialNodes liftedNodes : Array HenselNode)
    (outputM : Nat) (factors : Array SparsePolyZZ)
    (hloop : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes liftedNodes outputM)
    (hcertificate : HenselExtractCertificate 0 tree initialNodes) :
    ∃ output,
      Generated.StrictHensel.__hensel_extract_factors_raw_ir tree liftedNodes
          factors = .ok output ∧
      HenselExtractCorrect tree liftedNodes factors output := by
  have hliftedCertificate :=
    hcertificate.of_topologyEq hloop.topologyEq
  exact __hensel_extract_factors_raw_ir_refines tree liftedNodes factors
    hliftedCertificate.toInvariant

/-- Representation-only interval certificate used by the lifting traversal.
It mirrors the concrete builder topology but retains only literal sparse-array
head facts.  The first interval may have a non-monic `g`; every interval whose
actual start is positive has a physical coefficient-one `g` head. -/
inductive HenselTreePhysicalHeads :
    Nat → Nat → Generated.StrictHensel.HenselLiftTree →
      Array HenselNode → Prop
  | cert
      (start stop index : Nat)
      (left right : Option Generated.StrictHensel.HenselLiftTree)
      (nodes : Array HenselNode) (value : HenselNode)
      (hnode : nodes[index]? = some value)
      (hGOneHead : 0 < start → HasPhysicalOneHead value.g)
      (hHOneHead : HasPhysicalOneHead value.h)
      (hleft : ∀ child, left = some child →
        HenselTreePhysicalHeads start ((start + stop) / 2) child nodes)
      (hright : ∀ child, right = some child →
        HenselTreePhysicalHeads ((start + stop) / 2) stop child nodes) :
      HenselTreePhysicalHeads start stop (.node index left right) nodes

/-- Physical-head evidence is transported by exact lookups on the concrete
finite topology.  This is the frame rule used between the source-ordered left
and right recursive calls; it does not permit algebraically equivalent
replacement values. -/
theorem HenselTreePhysicalHeads.of_lookups
    {start stop : Nat} {tree : Generated.StrictHensel.HenselLiftTree}
    {before after : Array HenselNode}
    (hcertificate : HenselTreePhysicalHeads start stop tree before)
    (hlookup : ∀ index ∈ henselLiftTreeIndices tree,
      after[index]? = before[index]?) :
    HenselTreePhysicalHeads start stop tree after := by
  induction hcertificate with
  | cert start stop root left right nodes value hnode hGOneHead hHOneHead
      hleft hright leftIH rightIH =>
      have hroot : after[root]? = some value := by
        rw [hlookup root (by
          cases left <;> cases right <;> simp [henselLiftTreeIndices])]
        exact hnode
      refine .cert start stop root left right after value hroot hGOneHead
        hHOneHead ?_ ?_
      · intro child hchild
        exact leftIH child hchild (by
          intro index hindex
          apply hlookup index
          subst left
          cases right <;> simp [henselLiftTreeIndices, hindex])
      · intro child hchild
        exact rightIH child hchild (by
          intro index hindex
          apply hlookup index
          subst right
          cases left <;> simp [henselLiftTreeIndices, hindex])

/-- Writing the current root leaves a disjoint child certificate literally
unchanged.  This follows the generated `Array.set!` update, including its
in-bounds proof; no semantic array abstraction is used. -/
theorem HenselTreePhysicalHeads.of_setBang_not_mem
    {start stop root : Nat}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode} {value : HenselNode}
    (hcertificate : HenselTreePhysicalHeads start stop tree nodes)
    (hroot : root < nodes.size)
    (hnotmem : root ∉ henselLiftTreeIndices tree) :
    HenselTreePhysicalHeads start stop tree (nodes.set! root value) := by
  apply hcertificate.of_lookups
  intro index hindex
  exact array_getElem?_setBang_ne nodes root index value hroot (by
    intro heq
    subst index
    exact hnotmem hindex)

/-- A successful concrete recursive traversal transports a physical-head
certificate for a disjoint subtree by its exact mutable-array frame theorem. -/
theorem HenselTreePhysicalHeads.of_recursive_disjoint
    {start stop : Nat}
    {tree other : Generated.StrictHensel.HenselLiftTree}
    {before after : Array HenselNode}
    {termination : Generated.StrictHensel.DivmodTermination} {m : Nat}
    {target : SparsePolyZZ}
    (hcertificate : HenselTreePhysicalHeads start stop tree before)
    (hcorrect : HenselLiftRecursiveCorrect termination m other before target
      after)
    (hdisjoint : List.Disjoint (henselLiftTreeIndices tree)
      (henselLiftTreeIndices other)) :
    HenselTreePhysicalHeads start stop tree after := by
  apply hcertificate.of_lookups
  intro index hindex
  exact hcorrect.preserves_not_mem index (fun hother =>
    (List.disjoint_left.mp hdisjoint) hindex hother)

end Refinement.StrictHensel
