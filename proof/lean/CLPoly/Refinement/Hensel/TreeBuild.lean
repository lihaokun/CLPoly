import CLPoly.Refinement.Hensel.Tree
import CLPoly.Refinement.Hensel.Lift

/-! Preservation of the tree certificates during lifting and correctness of the recursive builder. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

/-- Forgetting the algebraic fields of the actual builder certificate leaves
the exact interval-indexed physical-head certificate needed by lifting. -/
theorem HenselTreeSemanticBuildCertificate.toPhysicalHeads
    {p lower start stop : Nat} [Fact (Nat.Prime p)]
    {factors : Array SparsePolyZp}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode}
    (hcertificate : HenselTreeSemanticBuildCertificate p factors lower
      start stop tree nodes) :
    HenselTreePhysicalHeads start stop tree nodes := by
  induction hcertificate with
  | node start stop index left right nodes value hlower hnode hinvariant
      hGOneHead hHOneHead hleftCertificate hrightCertificate leftIH rightIH =>
      exact .cert start stop index left right nodes value hnode hGOneHead
        hHOneHead (fun child hchild => leftIH child hchild)
        (fun child hchild => rightIH child hchild)

/-- Base case of interval-head preservation for the real recursive traversal.
The generated leaf executes one concrete Hensel step and stores that exact
result at its concrete array index. -/
theorem HenselLiftRecursiveCorrect.physicalHeads_leaf
    {termination : Generated.StrictHensel.DivmodTermination}
    {m start stop index : Nat} {nodes output : Array HenselNode}
    {target : SparsePolyZZ}
    (hcorrect : HenselLiftRecursiveCorrect termination m
      (.node index none none) nodes target output)
    (hheads : HenselTreePhysicalHeads start stop
      (.node index none none) nodes)
    (hm : 1 < m)
    (htargetCanonical : 0 < start →
      StrictPolynomialMod.SparsePolyZZCanonical target)
    (htargetHead : 0 < start → HasPhysicalOneHead target) :
    HenselTreePhysicalHeads start stop (.node index none none) output := by
  cases hcorrect with
  | leaf _ _ stored _ inputNode lifted parent hnode hstep hstepCorrect
      hstored hparent =>
      cases hheads with
      | cert _ _ _ _ _ _ value hvalue hGOneHead hHOneHead hleft hright =>
          have hinputEq : inputNode = value :=
            Option.some.inj (hnode.symm.trans hvalue)
          have hinputH : HasPhysicalOneHead inputNode.h := by
            simpa [hinputEq] using hHOneHead
          have hliftedHeads := hstepCorrect.intervalPhysicalHeads hm
            htargetCanonical htargetHead hinputH
          subst output
          have hindex : index < nodes.size := by
            by_contra hnot
            rw [Array.getElem?_eq_none (by omega)] at hnode
            contradiction
          have hliftedLookup :
              (nodes.set! index lifted)[index]? = some lifted := by
            simp [Array.set!, hindex]
          have hparentEq : parent = lifted :=
            Option.some.inj (hparent.symm.trans hliftedLookup)
          subst parent
          exact .cert start stop index none none _ lifted hparent
            hliftedHeads.1 hliftedHeads.2
            (fun child hchild => by cases hchild)
            (fun child hchild => by cases hchild)

/-- One complete execution of the generated well-founded Hensel tree walk
preserves the exact interval-indexed physical-head certificate.  `Nodup` is
the concrete generated-topology fact that justifies all mutable-array frames
between the root, left subtree, and right subtree. -/
theorem HenselLiftRecursiveCorrect.physicalHeads
    {termination : Generated.StrictHensel.DivmodTermination}
    {m : Nat} {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes output : Array HenselNode} {target : SparsePolyZZ}
    (hcorrect : HenselLiftRecursiveCorrect termination m tree nodes target
      output) :
    ∀ {start stop : Nat},
      HenselTreePhysicalHeads start stop tree nodes →
      (henselLiftTreeIndices tree).Nodup →
      1 < m →
      (0 < start → StrictPolynomialMod.SparsePolyZZCanonical target) →
      (0 < start → HasPhysicalOneHead target) →
      HenselTreePhysicalHeads start stop tree output := by
  induction hcorrect with
  | leaf index nodes stored target inputNode lifted parent hnode hstep
      hstepCorrect hstored hparent =>
      intro start stop hheads hnodup hm htargetCanonical htargetHead
      exact physicalHeads_leaf
        (.leaf index nodes stored target inputNode lifted parent hnode hstep
          hstepCorrect hstored hparent)
        hheads hm htargetCanonical htargetHead
  | left index left nodes stored nodesAfterLeft target inputNode lifted parent
      hnode hstep hstepCorrect hstored hleftRun hleftCorrect hparent ih =>
      intro start stop hheads hnodup hm htargetCanonical htargetHead
      cases hheads with
      | cert _ _ _ _ _ _ value hvalue hGOneHead hHOneHead hleftHeads
          hrightHeads =>
          have hparts : index ∉ henselLiftTreeIndices left ∧
              (henselLiftTreeIndices left).Nodup := by
            simpa [henselLiftTreeIndices] using hnodup
          have hindex : index < nodes.size := by
            by_contra hnot
            rw [Array.getElem?_eq_none (by omega)] at hnode
            contradiction
          have hinputEq : inputNode = value :=
            Option.some.inj (hnode.symm.trans hvalue)
          have hinputH : HasPhysicalOneHead inputNode.h := by
            simpa [hinputEq] using hHOneHead
          have hliftedHeads := hstepCorrect.intervalPhysicalHeads hm
            htargetCanonical htargetHead hinputH
          subst stored
          have hchildStored :=
            (hleftHeads left rfl).of_setBang_not_mem (value := lifted)
              hindex hparts.1
          have hchildFinal := ih hchildStored hparts.2 hm
            (fun _ => hstepCorrect.2.2.2.2.2.1) hliftedHeads.1
          have hliftedLookup :
              (nodes.set! index lifted)[index]? = some lifted := by
            simp [Array.set!, hindex]
          have hrootPreserved :=
            hleftCorrect.preserves_not_mem index hparts.1
          have hparentEq : parent = lifted := Option.some.inj
            (hparent.symm.trans (hrootPreserved.trans hliftedLookup))
          subst parent
          exact .cert start stop index (some left) none nodesAfterLeft lifted
            hparent hliftedHeads.1 hliftedHeads.2
            (fun child hchild => by
              injection hchild with heq
              subst child
              exact hchildFinal)
            (fun child hchild => by cases hchild)
  | right index right nodes stored output target inputNode lifted parent hnode
      hstep hstepCorrect hstored hparent hrightRun hrightCorrect ih =>
      intro start stop hheads hnodup hm htargetCanonical htargetHead
      cases hheads with
      | cert _ _ _ _ _ _ value hvalue hGOneHead hHOneHead hleftHeads
          hrightHeads =>
          have hparts : index ∉ henselLiftTreeIndices right ∧
              (henselLiftTreeIndices right).Nodup := by
            simpa [henselLiftTreeIndices] using hnodup
          have hindex : index < nodes.size := by
            by_contra hnot
            rw [Array.getElem?_eq_none (by omega)] at hnode
            contradiction
          have hinputEq : inputNode = value :=
            Option.some.inj (hnode.symm.trans hvalue)
          have hinputH : HasPhysicalOneHead inputNode.h := by
            simpa [hinputEq] using hHOneHead
          have hliftedHeads := hstepCorrect.intervalPhysicalHeads hm
            htargetCanonical htargetHead hinputH
          subst stored
          have hliftedLookup :
              (nodes.set! index lifted)[index]? = some lifted := by
            simp [Array.set!, hindex]
          have hparentEq : parent = lifted :=
            Option.some.inj (hparent.symm.trans hliftedLookup)
          subst parent
          have hchildStored :=
            (hrightHeads right rfl).of_setBang_not_mem (value := lifted)
              hindex hparts.1
          have hchildFinal := ih hchildStored hparts.2 hm
            (fun _ => hstepCorrect.2.2.2.2.2.2.1)
            (fun _ => hliftedHeads.2)
          have hrootPreserved :=
            hrightCorrect.preserves_not_mem index hparts.1
          have hroot : output[index]? = some lifted :=
            hrootPreserved.trans hliftedLookup
          exact .cert start stop index none (some right) output lifted hroot
            hliftedHeads.1 hliftedHeads.2
            (fun child hchild => by cases hchild)
            (fun child hchild => by
              injection hchild with heq
              subst child
              exact hchildFinal)
  | branch index left right nodes stored nodesAfterLeft output target inputNode
      lifted parent hnode hstep hstepCorrect hstored hleftRun hleftCorrect
      hparent hrightRun hrightCorrect leftIH rightIH =>
      intro start stop hheads hnodup hm htargetCanonical htargetHead
      cases hheads with
      | cert _ _ _ _ _ _ value hvalue hGOneHead hHOneHead hleftHeads
          hrightHeads =>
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
          have hinputEq : inputNode = value :=
            Option.some.inj (hnode.symm.trans hvalue)
          have hinputH : HasPhysicalOneHead inputNode.h := by
            simpa [hinputEq] using hHOneHead
          have hliftedHeads := hstepCorrect.intervalPhysicalHeads hm
            htargetCanonical htargetHead hinputH
          subst stored
          have hleftStored :=
            (hleftHeads left rfl).of_setBang_not_mem (value := lifted)
              hindex hparts.1
          have hleftFinal := leftIH hleftStored hparts.2.2.1 hm
            (fun _ => hstepCorrect.2.2.2.2.2.1) hliftedHeads.1
          have hrightStored :=
            (hrightHeads right rfl).of_setBang_not_mem (value := lifted)
              hindex hparts.2.1
          have hrightAfterLeft := hrightStored.of_recursive_disjoint
            hleftCorrect hparts.2.2.2.2.symm
          have hliftedLookup :
              (nodes.set! index lifted)[index]? = some lifted := by
            simp [Array.set!, hindex]
          have hrootAfterLeft :=
            hleftCorrect.preserves_not_mem index hparts.1
          have hparentEq : parent = lifted := Option.some.inj
            (hparent.symm.trans (hrootAfterLeft.trans hliftedLookup))
          subst parent
          have hrightFinal := rightIH hrightAfterLeft hparts.2.2.2.1 hm
            (fun _ => hstepCorrect.2.2.2.2.2.2.1)
            (fun _ => hliftedHeads.2)
          have hleftOutput := hleftFinal.of_recursive_disjoint
            hrightCorrect hparts.2.2.2.2
          have hrootAfterRight :=
            hrightCorrect.preserves_not_mem index hparts.2.1
          have hroot : output[index]? = some lifted :=
            hrootAfterRight.trans hparent
          exact .cert start stop index (some left) (some right) output lifted
            hroot hliftedHeads.1 hliftedHeads.2
            (fun child hchild => by
              injection hchild with heq
              subst child
              exact hleftOutput)
            (fun child hchild => by
              injection hchild with heq
              subst child
              exact hrightFinal)

/-- The actual outer quadratic-precision loop iterates the interval-head
certificate through every concrete recursive traversal.  Its source update
`m := m * m` preserves the strict modulus lower bound needed by the next
round. -/
theorem HenselLiftLoopCorrect.physicalHeads
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM start stop : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM)
    (hheads : HenselTreePhysicalHeads start stop tree initialNodes)
    (hnodup : (henselLiftTreeIndices tree).Nodup)
    (hm : 2 ≤ initialM)
    (hfCanonical : 0 < start →
      StrictPolynomialMod.SparsePolyZZCanonical f)
    (hfHead : 0 < start → HasPhysicalOneHead f) :
    HenselTreePhysicalHeads start stop tree outputNodes := by
  induction hcorrect with
  | done => exact hheads
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      have hnextHeads := hiteration.physicalHeads hheads hnodup (by omega)
        hfCanonical hfHead
      have hnextM : 2 ≤ m * m := by nlinarith
      exact ih hnextHeads hnextM

theorem HenselLiftLoopCorrect.outputM_ge_two
    {termination : Generated.StrictHensel.DivmodTermination}
    {tree : Generated.StrictHensel.HenselLiftTree} {f : SparsePolyZZ}
    {target initialM outputM : Nat}
    {initialNodes outputNodes : Array HenselNode}
    (hcorrect : HenselLiftLoopCorrect termination tree f target initialM
      initialNodes outputNodes outputM)
    (hm : 2 ≤ initialM) : 2 ≤ outputM := by
  induction hcorrect with
  | done => exact hm
  | step m nodes nextNodes outputNodes outputM hcontinue hrun hiteration
      htail ih =>
      exact ih (by nlinarith)

/-- Every factor denoted by a positive-start interval has a literal
coefficient-one head.  This folds the exact source extraction order over the
physical node certificate. -/
theorem HenselTreePhysicalHeads.extractedFactors_forall_of_pos
    {start stop : Nat} {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode}
    (hcertificate : HenselTreePhysicalHeads start stop tree nodes)
    (hstart : 0 < start) (hinterval : start ≤ stop) :
    (henselExtractedFactors tree nodes).Forall HasPhysicalOneHead := by
  induction hcertificate with
  | cert start stop root left right nodes value hnode hGOneHead hHOneHead
      hleft hright leftIH rightIH =>
      have hrootBound : root < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      have hrootEq : nodes[root]! = value := by
        have heq : nodes[root] = value :=
          Option.some.inj
            ((Array.getElem?_eq_getElem hrootBound).symm.trans hnode)
        simpa [getElem!_def, Array.getElem?_eq_getElem hrootBound] using heq
      have hstartMid : start ≤ (start + stop) / 2 := by omega
      have hmidStop : (start + stop) / 2 ≤ stop := by omega
      rw [henselExtractedFactors.eq_def]
      cases left with
      | none =>
          cases right with
          | none =>
              simp [hrootEq, hGOneHead hstart, hHOneHead]
          | some rightTree =>
              have hrightAll := rightIH rightTree rfl (by omega) hmidStop
              simp [hrootEq, hGOneHead hstart, hrightAll]
      | some leftTree =>
          have hleftAll := leftIH leftTree rfl hstart hstartMid
          cases right with
          | none => simp [hrootEq, hleftAll, hHOneHead]
          | some rightTree =>
              have hrightAll := rightIH rightTree rfl (by omega) hmidStop
              simp [hleftAll, hrightAll]

/-- For the exact generated root topology, only the first source-order leaf
may lack a physical coefficient-one head.  Recursion follows the concrete
left spine; every right half starts positively and is discharged by
`extractedFactors_forall_of_pos`. -/
theorem HenselTreePhysicalHeads.extractedFactors_tail_forall
    {stop root : Nat} {nodes : Array HenselNode}
    (hcertificate : HenselTreePhysicalHeads 0 stop
      (henselTreeBuildTopology 0 stop root) nodes)
    (hlength : 2 ≤ stop) :
    (henselExtractedFactors (henselTreeBuildTopology 0 stop root) nodes).tail.Forall
      HasPhysicalOneHead := by
  let mid := stop / 2
  have hmidPos : 0 < mid := by
    dsimp [mid]
    simpa using
      (Generated.StrictHensel.henselTreeMidpoint_gt_start 0 stop (by omega))
  have hmidStop : mid ≤ stop := by omega
  by_cases hleft : 2 ≤ mid
  · by_cases hright : 2 ≤ stop - mid
    · dsimp [mid] at hleft hright hcertificate ⊢
      rw [henselTreeBuildTopology] at hcertificate ⊢
      have hleft' : 2 ≤ (0 + stop) / 2 - 0 := by simpa using hleft
      have hright' : 2 ≤ stop - (0 + stop) / 2 := by simpa using hright
      rw [if_pos hleft', if_pos hright'] at hcertificate ⊢
      cases hcertificate with
      | cert _ _ _ _ _ _ value hnode hGOneHead hHOneHead hleftHeads
          hrightHeads =>
          rw [henselExtractedFactors.eq_def]
          have hleftTail := extractedFactors_tail_forall
            (hleftHeads _ rfl) (by simpa using hleft)
          have hrightAll := (hrightHeads _ rfl).extractedFactors_forall_of_pos
            (by simpa [mid] using hmidPos) (by simpa [mid] using hmidStop)
          rw [List.tail_append_of_ne_nil
            (henselExtractedFactors_ne_nil _ nodes)]
          exact List.forall_append.mpr ⟨hleftTail, hrightAll⟩
    · dsimp [mid] at hleft hright hcertificate ⊢
      rw [henselTreeBuildTopology] at hcertificate ⊢
      have hleft' : 2 ≤ (0 + stop) / 2 - 0 := by simpa using hleft
      have hright' : ¬2 ≤ stop - (0 + stop) / 2 := by simpa using hright
      rw [if_pos hleft', if_neg hright'] at hcertificate ⊢
      cases hcertificate with
      | cert _ _ _ _ _ _ value hnode hGOneHead hHOneHead hleftHeads
          hrightHeads =>
          have hrootBound : root < nodes.size := by
            by_contra hnot
            rw [Array.getElem?_eq_none (by omega)] at hnode
            contradiction
          have hrootEq : nodes[root]! = value := by
            have heq : nodes[root] = value := Option.some.inj
              ((Array.getElem?_eq_getElem hrootBound).symm.trans hnode)
            simpa [getElem!_def, Array.getElem?_eq_getElem hrootBound] using heq
          rw [henselExtractedFactors.eq_def]
          have hleftTail := extractedFactors_tail_forall
            (hleftHeads _ rfl) (by simpa using hleft)
          rw [List.tail_append_of_ne_nil
            (henselExtractedFactors_ne_nil _ nodes)]
          exact List.forall_append.mpr
            ⟨hleftTail, by simp [hrootEq, hHOneHead]⟩
  · by_cases hright : 2 ≤ stop - mid
    · dsimp [mid] at hleft hright hcertificate ⊢
      rw [henselTreeBuildTopology] at hcertificate ⊢
      have hleft' : ¬2 ≤ (0 + stop) / 2 - 0 := by simpa using hleft
      have hright' : 2 ≤ stop - (0 + stop) / 2 := by simpa using hright
      rw [if_neg hleft', if_pos hright'] at hcertificate ⊢
      cases hcertificate with
      | cert _ _ _ _ _ _ value hnode hGOneHead hHOneHead hleftHeads
          hrightHeads =>
          rw [henselExtractedFactors.eq_def]
          have hrightAll := (hrightHeads _ rfl).extractedFactors_forall_of_pos
            (by simpa [mid] using hmidPos) (by simpa [mid] using hmidStop)
          simpa using hrightAll
    · dsimp [mid] at hleft hright hcertificate ⊢
      rw [henselTreeBuildTopology] at hcertificate ⊢
      have hleft' : ¬2 ≤ (0 + stop) / 2 - 0 := by simpa using hleft
      have hright' : ¬2 ≤ stop - (0 + stop) / 2 := by simpa using hright
      rw [if_neg hleft', if_neg hright'] at hcertificate ⊢
      cases hcertificate with
      | cert _ _ _ _ _ _ value hnode hGOneHead hHOneHead hleftHeads
          hrightHeads =>
          have hrootBound : root < nodes.size := by
            by_contra hnot
            rw [Array.getElem?_eq_none (by omega)] at hnode
            contradiction
          have hrootEq : nodes[root]! = value := by
            have heq : nodes[root] = value := Option.some.inj
              ((Array.getElem?_eq_getElem hrootBound).symm.trans hnode)
            simpa [getElem!_def, Array.getElem?_eq_getElem hrootBound] using heq
          simp [henselExtractedFactors, hrootEq, hHOneHead]
termination_by stop
decreasing_by all_goals omega

/-- The actual generated extraction run from the empty output prefix produces
an array whose every cell after the distinguished first factor has a literal
coefficient-one head. -/
theorem HenselExtractCorrect.outputOneHeadFrom_empty
    {stop root : Nat} {nodes : Array HenselNode}
    {output : Array SparsePolyZZ}
    (hcorrect : HenselExtractCorrect
      (henselTreeBuildTopology 0 stop root) nodes #[] output)
    (hheads : HenselTreePhysicalHeads 0 stop
      (henselTreeBuildTopology 0 stop root) nodes)
    (hlength : 2 ≤ stop) :
    HenselFactorArrayOneHeadFrom 1 output := by
  apply HenselFactorArrayOneHeadFrom.of_tail_forall
  have hlist : output.toList =
      henselExtractedFactors (henselTreeBuildTopology 0 stop root) nodes := by
    simpa using hcorrect.toList_eq
  rw [hlist]
  exact hheads.extractedFactors_tail_forall hlength

theorem HenselTreeSemanticBuildCertificate.lower_mono
    {p lower lower' start stop : Nat} [Fact (Nat.Prime p)]
    {factors : Array SparsePolyZp}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode} (hlower : lower' ≤ lower)
    (hcertificate : HenselTreeSemanticBuildCertificate p factors lower
      start stop tree nodes) :
    HenselTreeSemanticBuildCertificate p factors lower' start stop tree
      nodes := by
  induction hcertificate with
  | node start stop index left right nodes value hindex hnode hinvariant hGOneHead hOneHead
      hleftCertificate hrightCertificate leftIH rightIH =>
      exact .node start stop index left right nodes value (by omega) hnode
        hinvariant hGOneHead hOneHead (fun child hchild => leftIH child hchild)
        (fun child hchild => rightIH child hchild)

/-- Every index enumerated by the exact source-derived topology has a
concrete array lookup whose stored right factor has physical coefficient-one
head. -/
theorem HenselTreeSemanticBuildCertificate.oneHead_of_mem
    {p lower start stop : Nat} [Fact (Nat.Prime p)]
    {factors : Array SparsePolyZp}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {nodes : Array HenselNode}
    (hcertificate : HenselTreeSemanticBuildCertificate p factors lower
      start stop tree nodes) (index : Nat)
    (hmem : index ∈ henselLiftTreeIndices tree) :
    ∃ value, nodes[index]? = some value ∧ HasPhysicalOneHead value.h := by
  induction hcertificate with
  | node start stop root left right nodes value hlower hnode hinvariant
      hGOneHead hOneHead hleftCertificate hrightCertificate leftIH rightIH =>
      cases left with
      | none =>
          cases right with
          | none =>
              simp only [henselLiftTreeIndices, List.mem_singleton] at hmem
              subst index
              exact ⟨value, hnode, hOneHead⟩
          | some rightTree =>
              simp only [henselLiftTreeIndices, List.mem_cons] at hmem
              rcases hmem with hroot | hright
              · subst index
                exact ⟨value, hnode, hOneHead⟩
              · exact rightIH rightTree rfl hright
      | some leftTree =>
          cases right with
          | none =>
              simp only [henselLiftTreeIndices, List.mem_cons] at hmem
              rcases hmem with hroot | hleft
              · subst index
                exact ⟨value, hnode, hOneHead⟩
              · exact leftIH leftTree rfl hleft
          | some rightTree =>
              simp only [henselLiftTreeIndices, List.mem_cons,
                List.mem_append] at hmem
              rcases hmem with hleftSide | hright
              · rcases hleftSide with hroot | hleft
                · subst index
                  exact ⟨value, hnode, hOneHead⟩
                · exact leftIH leftTree rfl hleft
              · exact rightIH rightTree rfl hright

theorem henselFactorRangeProduct_singleton
    (p : Nat) (factors : Array SparsePolyZp) (start stop : Nat)
    (hlength : stop - start = 1) :
    henselFactorRangeProduct p factors stop start =
      CLPoly.Math.SparsePolyZp.toPoly p factors[start]! := by
  have hstop : stop = start + 1 := by omega
  subst stop
  rw [henselFactorRangeProduct, if_pos (by omega),
    henselFactorRangeProduct, if_neg (by omega)]
  simp

/-- Every leaf read from the concrete canonical builder array comes from the
corresponding adjusted finite-field input factor, in exact source order. -/
theorem HenselTreeSemanticBuildCertificate.extractedFactors_forall₂
    {p lower start stop root : Nat} [Fact (Nat.Prime p)]
    {factors : Array SparsePolyZp} {nodes : Array HenselNode}
    (hcertificate : HenselTreeSemanticBuildCertificate p factors lower
      start stop (henselTreeBuildTopology start stop root) nodes)
    (hlength : 2 ≤ stop - start) :
    List.Forall₂
      (fun input lifted => toPolyMod p lifted =
        CLPoly.Math.SparsePolyZp.toPoly p input)
      (henselFactorRangeList factors stop start)
      (henselExtractedFactors
        (henselTreeBuildTopology start stop root) nodes) := by
  let mid := (start + stop) / 2
  have hstartMid : start < mid := by
    dsimp [mid]
    exact Generated.StrictHensel.henselTreeMidpoint_gt_start start stop hlength
  have hmidStop : mid < stop := by
    dsimp [mid]
    exact Generated.StrictHensel.henselTreeMidpoint_lt_stop start stop hlength
  have hsplit := henselFactorRangeList_split factors start mid stop
    (by omega) (by omega)
  by_cases hleft : 2 ≤ mid - start
  · by_cases hright : 2 ≤ stop - mid
    · rw [henselTreeBuildTopology] at hcertificate ⊢
      rw [if_pos hleft, if_pos hright] at hcertificate ⊢
      cases hcertificate with
      | node _ _ _ _ _ _ value _ hnode hinvariant _ _ hleftCert hrightCert =>
          rw [henselExtractedFactors.eq_def]
          rw [hsplit]
          apply List.rel_append
          · exact extractedFactors_forall₂ (hleftCert _ rfl) hleft
          · exact extractedFactors_forall₂ (hrightCert _ rfl) hright
    · have hrightLength : stop - mid = 1 := by omega
      rw [henselTreeBuildTopology] at hcertificate ⊢
      rw [if_pos hleft, if_neg hright] at hcertificate ⊢
      cases hcertificate with
      | node _ _ _ _ _ _ value _ hnode hinvariant _ _ hleftCert hrightCert =>
          have hindex : root < nodes.size := by
            by_contra hnot
            rw [Array.getElem?_eq_none (by omega)] at hnode
            contradiction
          have hlookup : nodes[root]! = value := by
            have heq : nodes[root] = value :=
              Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
            simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
          rw [henselExtractedFactors.eq_def]
          rw [hsplit, henselFactorRangeList_singleton factors mid stop
            hrightLength]
          apply List.rel_append
          · exact extractedFactors_forall₂ (hleftCert _ rfl) hleft
          · exact .cons (by
              rw [hlookup]
              exact hinvariant.2.1.trans
                (henselFactorRangeProduct_singleton p factors mid stop
                  hrightLength)) .nil
  · have hleftLength : mid - start = 1 := by omega
    by_cases hright : 2 ≤ stop - mid
    · rw [henselTreeBuildTopology] at hcertificate ⊢
      rw [if_neg hleft, if_pos hright] at hcertificate ⊢
      cases hcertificate with
      | node _ _ _ _ _ _ value _ hnode hinvariant _ _ hleftCert hrightCert =>
          have hindex : root < nodes.size := by
            by_contra hnot
            rw [Array.getElem?_eq_none (by omega)] at hnode
            contradiction
          have hlookup : nodes[root]! = value := by
            have heq : nodes[root] = value :=
              Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
            simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
          rw [henselExtractedFactors.eq_def]
          rw [hsplit, henselFactorRangeList_singleton factors start mid
            hleftLength]
          apply List.rel_append
          · exact .cons (by
              rw [hlookup]
              exact hinvariant.1.trans
                (henselFactorRangeProduct_singleton p factors start mid
                  hleftLength)) .nil
          · exact extractedFactors_forall₂ (hrightCert _ rfl) hright
    · have hrightLength : stop - mid = 1 := by omega
      rw [henselTreeBuildTopology] at hcertificate ⊢
      rw [if_neg hleft, if_neg hright] at hcertificate ⊢
      cases hcertificate with
      | node _ _ _ _ _ _ value _ hnode hinvariant _ _ hleftCert hrightCert =>
          have hindex : root < nodes.size := by
            by_contra hnot
            rw [Array.getElem?_eq_none (by omega)] at hnode
            contradiction
          have hlookup : nodes[root]! = value := by
            have heq : nodes[root] = value :=
              Option.some.inj ((Array.getElem?_eq_getElem hindex).symm.trans hnode)
            simpa [getElem!_def, Array.getElem?_eq_getElem hindex] using heq
          rw [henselExtractedFactors.eq_def]
          rw [hsplit,
            henselFactorRangeList_singleton factors start mid hleftLength,
            henselFactorRangeList_singleton factors mid stop hrightLength]
          exact .cons (by
              rw [hlookup]
              exact hinvariant.1.trans
                (henselFactorRangeProduct_singleton p factors start mid
                  hleftLength))
            (.cons (by
              rw [hlookup]
              exact hinvariant.2.1.trans
                (henselFactorRangeProduct_singleton p factors mid stop
                  hrightLength)) .nil)
termination_by stop - start
decreasing_by all_goals omega

/-- Pointwise leaf origins preserve the ordered product.  This merely folds
the exact `Forall₂` correspondence; it does not factor or reconstruct a
polynomial. -/
private theorem henselLeafOrigins_product
    {p : Nat} {inputs : List SparsePolyZp} {lifted : List SparsePolyZZ}
    (horigins : List.Forall₂
      (fun input output => toPolyMod p output =
        CLPoly.Math.SparsePolyZp.toPoly p input) inputs lifted) :
    (lifted.map (toPolyMod p)).prod =
      (inputs.map (CLPoly.Math.SparsePolyZp.toPoly p)).prod := by
  induction horigins with
  | nil => simp
  | cons hhead htail ih => simp [hhead, ih]

/-- The leaves stored by the actual generated builder multiply to the product
of the exact source factor interval, in source order. -/
theorem HenselTreeSemanticBuildCertificate.extractedFactors_product
    {p lower start stop root : Nat} [Fact (Nat.Prime p)]
    {factors : Array SparsePolyZp} {nodes : Array HenselNode}
    (hcertificate : HenselTreeSemanticBuildCertificate p factors lower
      start stop (henselTreeBuildTopology start stop root) nodes)
    (hlength : 2 ≤ stop - start) :
    ((henselExtractedFactors (henselTreeBuildTopology start stop root)
      nodes).map (toPolyMod p)).prod =
      ((henselFactorRangeList factors stop start).map
        (CLPoly.Math.SparsePolyZp.toPoly p)).prod := by
  exact henselLeafOrigins_product
    (hcertificate.extractedFactors_forall₂ hlength)

/-- Combining the concrete builder certificate with the concrete
well-founded quadratic loop transports a supplied source-factor product
equation to the exact modulus and node array returned by that loop.  The
source equation is deliberately explicit: it is discharged by the preceding
finite-field factorization refinement, not postulated by Hensel lifting. -/
theorem HenselTreeSemanticBuildCertificate.liftLoop_extractedFactors_product
    {termination : Generated.StrictHensel.DivmodTermination}
    {p lower start stop root target outputM : Nat} [Fact (Nat.Prime p)]
    {factors : Array SparsePolyZp} {f : SparsePolyZZ}
    {nodes outputNodes : Array HenselNode}
    (hcertificate : HenselTreeSemanticBuildCertificate p factors lower
      start stop (henselTreeBuildTopology start stop root) nodes)
    (hloop : HenselLiftLoopCorrect termination
      (henselTreeBuildTopology start stop root) f target p nodes outputNodes
      outputM)
    (hlength : 2 ≤ stop - start)
    (hsource : ((henselFactorRangeList factors stop start).map
      (CLPoly.Math.SparsePolyZp.toPoly p)).prod = toPolyMod p f) :
    ((henselExtractedFactors (henselTreeBuildTopology start stop root)
      outputNodes).map (toPolyMod outputM)).prod =
        toPolyMod outputM f := by
  apply hloop.extractedFactors_product
  · exact (henselTreeBuildTopology_indices_nodup_bounded start stop root
      hlength).1
  · exact (hcertificate.extractedFactors_product hlength).trans hsource

/-- Reading a certified builder topology before and after the actual Hensel
lift produces pointwise congruent leaf lists modulo every divisor tracked by
`HenselArrayReduces`. -/
theorem HenselTreeSemanticBuildCertificate.extractedFactors_forall₂_of_reduces
    {p lower start stop : Nat} [Fact (Nat.Prime p)]
    {factors : Array SparsePolyZp}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {before after : Array HenselNode}
    (hcertificate : HenselTreeSemanticBuildCertificate p factors lower
      start stop tree before)
    (hreduce : HenselArrayReduces p before after) :
    List.Forall₂ (fun old new => toPolyMod p new = toPolyMod p old)
      (henselExtractedFactors tree before)
      (henselExtractedFactors tree after) := by
  induction hcertificate with
  | node start stop index left right nodes value hlower hnode hinvariant hGOneHead hOneHead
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
        | none => exact .cons hnodeReduceBang.1 .nil
        | some child => exact leftIH child rfl hreduce
      · cases right with
        | none => exact .cons hnodeReduceBang.2.1 .nil
        | some child => exact rightIH child rfl hreduce

theorem HenselTreeSemanticBuildCertificate.of_preservesFrom
    {p lower start stop : Nat} [Fact (Nat.Prime p)]
    {factors : Array SparsePolyZp}
    {tree : Generated.StrictHensel.HenselLiftTree}
    {before after : Array HenselNode}
    (hpreserves : HenselTreePreservesFrom lower before after)
    (hcertificate : HenselTreeSemanticBuildCertificate p factors lower
      start stop tree before) :
    HenselTreeSemanticBuildCertificate p factors lower start stop tree
      after := by
  induction hcertificate with
  | node start stop index left right nodes value hindex hnode hinvariant hGOneHead hOneHead
      hleftCertificate hrightCertificate leftIH rightIH =>
      have hbound : index < nodes.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hnode
        contradiction
      exact .node start stop index left right after value hindex
        ((hpreserves.2 index hindex hbound).trans hnode) hinvariant hGOneHead hOneHead
        (fun child hchild => leftIH child hchild hpreserves)
        (fun child hchild => rightIH child hchild hpreserves)

theorem HenselTreeRawBuildCertificate.lower_mono
    {lower lower' start stop parent : Nat} {nodes : Array HenselNode}
    (hlower : lower' ≤ lower)
    (hcertificate : HenselTreeRawBuildCertificate lower start stop parent nodes) :
    HenselTreeRawBuildCertificate lower' start stop parent nodes := by
  induction hcertificate with
  | node start stop parent nodes value hparent hnode htopology hleft hright
      leftIH rightIH =>
      exact .node start stop parent nodes value (by omega) hnode htopology
        (fun h => leftIH h) (fun h => rightIH h)

theorem HenselTreeRawBuildCertificate.of_preservesFrom
    {lower start stop parent : Nat} {before after : Array HenselNode}
    (hpreserves : HenselTreePreservesFrom lower before after)
    (hcertificate :
      HenselTreeRawBuildCertificate lower start stop parent before) :
    HenselTreeRawBuildCertificate lower start stop parent after := by
  induction hcertificate with
  | node start stop parent nodes value hlower hnode htopology hleft hright
      leftIH rightIH =>
      have hparent : parent < nodes.size := by
        by_contra hnot
        have : nodes[parent]? = none := Array.getElem?_eq_none (by omega)
        rw [this] at hnode
        contradiction
      exact .node start stop parent after value hlower
        ((hpreserves.2 parent hlower hparent).trans hnode) htopology
        (fun h => leftIH h hpreserves) (fun h => rightIH h hpreserves)

set_option maxHeartbeats 0 in
/-- Interpreting every raw pointer is valid once the whole preorder allocation
fits in signed `Int32`; the result is exactly the certificate consumed by the
generated extraction traversal. -/
theorem HenselTreeRawBuildCertificate.toExtractCertificate
    {lower start stop parent : Nat} {nodes : Array HenselNode}
    (hlength : 2 ≤ stop - start)
    (hbound : parent + henselTreeInternalNodeCount start stop < 2 ^ 31)
    (hcertificate :
      HenselTreeRawBuildCertificate lower start stop parent nodes) :
    HenselExtractCertificate lower
      (henselTreeBuildTopology start stop parent) nodes := by
  cases hcertificate with
  | node _ _ _ _ value hlower hnode htopology hleft hright =>
      have hchildren := htopology.liftChildMatches hlength hbound
      let mid := (start + stop) / 2
      by_cases hleftBranch : 2 ≤ mid - start
      · have hleftCount := henselTreeInternalNodeCount_eq start mid hleftBranch
        by_cases hrightBranch : 2 ≤ stop - mid
        · have hrightCount := henselTreeInternalNodeCount_eq mid stop hrightBranch
          dsimp [mid] at hleftBranch hrightBranch
          rw [henselTreeBuildTopology] at hchildren ⊢
          dsimp only at hchildren ⊢
          rw [if_pos hleftBranch, if_pos hrightBranch] at hchildren ⊢
          refine .node parent _ _ nodes value hlower hnode hchildren.1
            hchildren.2 ?_ ?_
          · intro child hchild
            injection hchild with hchildEq
            subst child
            exact (hleft hleftBranch).toExtractCertificate hleftBranch (by
              have htotal := henselTreeInternalNodeCount_eq start stop hlength
              dsimp [mid] at htotal hbound ⊢
              omega)
          · intro child hchild
            injection hchild with hchildEq
            subst child
            exact (hright hrightBranch).toExtractCertificate hrightBranch (by
              have htotal := henselTreeInternalNodeCount_eq start stop hlength
              dsimp [mid] at htotal hbound ⊢
              omega)
        · dsimp [mid] at hleftBranch hrightBranch
          rw [henselTreeBuildTopology] at hchildren ⊢
          dsimp only at hchildren ⊢
          rw [if_pos hleftBranch, if_neg hrightBranch] at hchildren ⊢
          refine .node parent _ _ nodes value hlower hnode hchildren.1
            hchildren.2 ?_ ?_
          · intro child hchild
            injection hchild with hchildEq
            subst child
            exact (hleft hleftBranch).toExtractCertificate hleftBranch (by
              have htotal := henselTreeInternalNodeCount_eq start stop hlength
              dsimp [mid] at htotal hbound ⊢
              omega)
          · intro child hchild
            contradiction
      · by_cases hrightBranch : 2 ≤ stop - mid
        · dsimp [mid] at hleftBranch hrightBranch
          rw [henselTreeBuildTopology] at hchildren ⊢
          dsimp only at hchildren ⊢
          rw [if_neg hleftBranch, if_pos hrightBranch] at hchildren ⊢
          refine .node parent _ _ nodes value hlower hnode hchildren.1
            hchildren.2 ?_ ?_
          · intro child hchild
            contradiction
          · intro child hchild
            injection hchild with hchildEq
            subst child
            exact (hright hrightBranch).toExtractCertificate hrightBranch (by
              have htotal := henselTreeInternalNodeCount_eq start stop hlength
              have hleftZero : henselTreeInternalNodeCount start mid = 0 := by
                rw [henselTreeInternalNodeCount, dif_neg hleftBranch]
              dsimp [mid] at htotal hleftZero hbound ⊢
              omega)
        · dsimp [mid] at hleftBranch hrightBranch
          rw [henselTreeBuildTopology] at hchildren ⊢
          dsimp only at hchildren ⊢
          rw [if_neg hleftBranch, if_neg hrightBranch] at hchildren ⊢
          refine .node parent _ _ nodes value hlower hnode hchildren.1
            hchildren.2 ?_ ?_
          · intro child hchild
            contradiction
          · intro child hchild
            contradiction

theorem henselTreeSetNodeRawIR_frame_current
    (nodes : Array HenselNode) (index : Nat)
    (update : HenselNode → HenselNode) (hindex : index < nodes.size) :
    ∃ output,
      Generated.StrictHensel.henselTreeSetNodeRawIR nodes index update =
        .ok output ∧
      HenselTreeArrayFrame nodes output index := by
  rcases henselTreeSetNodeRawIR_frame nodes index update hindex with
    ⟨output, hrun, hsize, houtput, hselected, hother⟩
  refine ⟨output, hrun, ⟨by omega, ?_⟩⟩
  intro other hne hbefore hafter
  exact hother other hbefore hne hafter

theorem henselTreeSetNodeRawIR_preserves_algebra
    (nodes : Array HenselNode) (index : Nat)
    (update : HenselNode → HenselNode) (hindex : index < nodes.size)
    (hupdate : HenselTreeNodeAlgebraEq (update nodes[index]) nodes[index]) :
    ∃ output,
      Generated.StrictHensel.henselTreeSetNodeRawIR nodes index update =
        .ok output ∧
      output.size = nodes.size ∧
      HenselTreeArrayFrame nodes output index ∧
      ∃ houtput : index < output.size,
      HenselTreeNodeAlgebraEq (getElem output index houtput) nodes[index] ∧
      getElem output index houtput = update nodes[index] := by
  rcases henselTreeSetNodeRawIR_frame nodes index update hindex with
    ⟨output, hrun, hsize, houtputIndex, hselected, hother⟩
  refine ⟨output, hrun, hsize, ⟨by omega, ?_⟩, houtputIndex, ?_, ?_⟩
  · intro other hne hbefore hafter
    exact hother other hbefore hne hafter
  · simpa only [hselected] using hupdate
  · exact hselected

theorem henselTreeStoreNodeRawIR_frame_current
    (nodes : Array HenselNode) (index : Nat)
    (g h s t : SparsePolyZp) (start stop : Nat)
    (hindex : index < nodes.size) :
    ∃ output,
      Generated.StrictHensel.henselTreeStoreNodeRawIR nodes index g h s t
          start stop = .ok output ∧
      HenselTreeArrayFrame nodes output index := by
  rcases henselTreeStoreNodeRawIR_frame nodes index g h s t start stop
      hindex with ⟨output, hrun, hsize, hother⟩
  refine ⟨output, hrun, ⟨by omega, ?_⟩⟩
  intro other hne hbefore hafter
  exact hother other hbefore hne hafter

theorem henselTreeArrayFrame_push (nodes : Array HenselNode)
    (current : Nat) :
    HenselTreeArrayFrame nodes (nodes.push Generated.StrictHensel.henselTreeZeroNode) current := by
  refine ⟨by simp, ?_⟩
  intro index hne hbefore hafter
  simp only [Array.getElem_push, hbefore, ↓reduceDIte]

set_option maxHeartbeats 400000 in
/-- Execution-only safety for the concrete well-founded tree builder.  All
products and EEA calls are the actual strict operations, and recursive calls
can only append nodes. -/
theorem strictHenselTreeBuildRecursiveRawIR_succeeds
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hprodFits : TreeProductFits this._p.toNat factors)
    (hfactorsMonicAfterZero : ∀ index (hindex : index < factors.size),
      0 < index → (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
        (getElem factors index hindex)).Monic) :
    ∀ nodes start stop parent,
      2 ≤ stop - start → stop ≤ factors.size → parent < nodes.size →
      nodes.size = parent + 1 → HenselArrayCanonical nodes →
      stop < 2 ^ 31 → nodes.size + (stop - start) ≤ 2 ^ 31 →
      ∃ output,
        Generated.StrictHensel.__hensel_tree_build_recursive_raw_ir
            (strictHenselTreeBuildRawOps this mulProvider) factors nodes start
            stop parent = .ok output ∧
        HenselTreeArrayFrame nodes output parent ∧
        ∃ hparentOutput : parent < output.size,
        output.size = nodes.size +
          henselTreeInternalNodeCount start ((start + stop) / 2) +
          henselTreeInternalNodeCount ((start + stop) / 2) stop ∧
        HenselTreeNodeRawTopologyMatches start stop parent
          (getElem output parent hparentOutput) ∧
        HenselTreeNodeGCDInvariant this._p.toNat factors start stop
          (getElem output parent hparentOutput) ∧
        HenselTreeRawBuildCertificate parent start stop parent output ∧
        HenselTreeSemanticBuildCertificate this._p.toNat factors parent
          start stop (henselTreeBuildTopology start stop parent) output ∧
        HenselArrayCanonical output := by
  intro nodes start stop parent hlength hstop hparent hparentLast hnodesCanonical
    hfit hbudget
  rw [Generated.StrictHensel.__hensel_tree_build_recursive_raw_ir, dif_pos hlength, dif_pos hfit]
  have hleaf : CheckedInt.constant (CheckedInt.neg32 1) (by decide) = (-1 : Int32) := by decide
  simp only [Generated.StrictHensel.treeMiddle, hleaf]
  let mid := (start + stop) / 2
  have hstartMid : start < mid :=
    Generated.StrictHensel.henselTreeMidpoint_gt_start start stop hlength
  have hmidStop : mid < stop :=
    Generated.StrictHensel.henselTreeMidpoint_lt_stop start stop hlength
  rcases strictHenselTreeProductRangeRawIR_refines this hcfg mulProvider
      factors hfactors hfactorsNonempty hprodFits start mid hstartMid (by omega) with
    ⟨g, hgRun, hgCanonical, hgNonempty, hgPoly⟩
  rcases strictHenselTreeProductRangeRawIR_refines this hcfg mulProvider
      factors hfactors hfactorsNonempty hprodFits mid stop hmidStop hstop with
    ⟨h, hhRun, hhCanonical, hhNonempty, hhPoly⟩
  have hhMonic :
      (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat h).Monic := by
    rw [hhPoly]
    exact henselFactorRangeProduct_monic this._p.toNat factors mid stop hstop
      (by
        intro index hindex hmidIndex hindexStop
        exact hfactorsMonicAfterZero index hindex (by omega))
  have hgMonic : 0 < start →
      (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat g).Monic := by
    intro hstart
    rw [hgPoly]
    exact henselFactorRangeProduct_monic this._p.toNat factors start mid
      (by omega) (by
        intro index hindex hstartIndex hindexMid
        exact hfactorsMonicAfterZero index hindex (by omega))
  rw [hgRun, hhRun]
  rcases strictHenselEEAEntryIR_refines_gcd this hcfg g h
      hgCanonical hhCanonical hgNonempty with
    ⟨gcd, s, t, heeaRun, hbezout, hmonic, hdvdG, hdvdH, hgcd⟩
  simp only [strictHenselTreeBuildRawOps, heeaRun, bind, Except.bind]
  rcases henselTreeStoreNodeRawIR_refines_gcd this._p.toNat factors nodes
      parent start stop g h gcd s t hparent (by simpa [mid] using hgPoly)
      (by simpa [mid] using hhPoly) hbezout hmonic hgcd with
    ⟨stored, hstoredRun, hparentStored, hstoredSize, hstoredInvariant⟩
  rcases henselTreeStoreNodeRawIR_frame_current nodes parent g h s t start stop
      hparent with ⟨stored', hstoredRun', hstoredFrame⟩
  rw [hstoredRun] at hstoredRun'
  injection hstoredRun' with hstoredEq
  subst stored'
  rcases henselTreeStoreNodeRawIR_canonical_oneHead this._p.toNat nodes parent
      g h s t start stop hparent hgCanonical hhCanonical hgNonempty hgMonic
      hhNonempty hhMonic with
    ⟨stored', hstoredCanonicalRun, hstoredCanonicalSize,
      hparentStored', hstoredCanonical, hstoredGOneHead, hstoredOneHead⟩
  rw [hstoredRun] at hstoredCanonicalRun
  injection hstoredCanonicalRun with hstoredCanonicalEq
  subst stored'
  have hstoredArrayCanonical : HenselArrayCanonical stored :=
    hstoredFrame.canonical_of_size_eq hstoredCanonicalSize
      hnodesCanonical hparentStored' hstoredCanonical
  simp only [hstoredRun, bind, Except.bind]
  by_cases hleft : 2 ≤ (start + stop) / 2 - start
  · rw [dif_pos hleft]
    have hcast := (Generated.StrictHensel.treeChildIndex_exact stored.size (by omega)).1
    simp only [hcast, bind, Except.bind]
    let child := stored.size
    let pushed := stored.push Generated.StrictHensel.henselTreeZeroNode
    have hframePushed : HenselTreeArrayFrame nodes pushed parent :=
      hstoredFrame.trans (henselTreeArrayFrame_push stored parent)
    have hparentPushed : parent < pushed.size := by
      simp [pushed]
      omega
    rcases henselTreeSetNodeRawIR_preserves_algebra pushed parent
        (fun node => { node with left := child.toUInt32.toInt32 })
        hparentPushed (by simp [HenselTreeNodeAlgebraEq]) with
      ⟨leftReady, hleftReadyRun, hleftReadySizeFromRun, hleftReadyFrame,
        hleftReadyParent,
        hleftReadyAlgebra, hleftReadySelected⟩
    have hframeLeftReady : HenselTreeArrayFrame nodes leftReady parent :=
      hframePushed.trans hleftReadyFrame
    have hleftReadySize : leftReady.size = pushed.size :=
      hleftReadySizeFromRun
    have hpushedParent : pushed[parent] = stored[parent] := by
      simp only [pushed, Array.getElem_push, hparentStored, ↓reduceDIte]
    have hleftReadyStored :
        HenselTreeNodeAlgebraEq leftReady[parent] stored[parent] :=
      hleftReadyAlgebra.trans (by simpa [hpushedParent] using
        (HenselTreeNodeAlgebraEq.refl stored[parent]))
    have hpushedCanonical : HenselArrayCanonical pushed :=
      hstoredArrayCanonical.push_source_node
    have hleftReadyCanonical : HenselArrayCanonical leftReady :=
      hleftReadyFrame.canonical_of_size_eq hleftReadySize hpushedCanonical
        hleftReadyParent (hstoredCanonical.of_algebraEq hleftReadyStored)
    dsimp [pushed, child] at hleftReadyRun
    rw [hleftReadyRun]
    have hchildLeftReady : child < leftReady.size := by
      simp [child, pushed] at hleftReadySize ⊢
      omega
    rcases strictHenselTreeBuildRecursiveRawIR_succeeds this hcfg
        mulProvider factors hfactors hfactorsNonempty hprodFits hfactorsMonicAfterZero
        leftReady start mid child
        hleft (by omega) hchildLeftReady (by
          simp [child, pushed] at hleftReadySize ⊢
          omega) hleftReadyCanonical (by omega) (by
            simp [pushed] at hleftReadySize
            omega) with
      ⟨afterLeft, hafterLeftRun, hafterLeftFrame, hparentAfterLeft,
        hafterLeftSizeExact, hafterLeftTopology, hafterLeftInvariant,
        hafterLeftCertificate, hafterLeftSemantic, hafterLeftCanonical⟩
    have hframeAfterLeft : HenselTreeArrayFrame nodes afterLeft parent :=
      hframeLeftReady.trans_fresh hafterLeftFrame (by
        dsimp [child]
        omega)
    have hleftCountEq := henselTreeInternalNodeCount_eq start mid hleft
    have hparentNeChild : parent ≠ child := by
      dsimp [child]
      omega
    have hafterLeftParent : afterLeft[parent] = leftReady[parent] :=
      hafterLeftFrame.2 parent hparentNeChild (by omega) (by omega)
    have hafterLeftStored :
        HenselTreeNodeAlgebraEq afterLeft[parent] stored[parent] :=
      (by simpa [hafterLeftParent] using hleftReadyStored)
    simp only [bind, Except.bind]
    have hafterLeftRunExpanded :
      Generated.StrictHensel.__hensel_tree_build_recursive_raw_ir
          { mul := fun left right => StrictDDF.strictMulIR this left right mulProvider
            eea := fun left right =>
              Generated.StrictHensel.__polynomial_GCD_eea_raw_ir
                (strictHenselEEARawOps this)
                (strictHenselEEATermination this)
                (Generated.StrictHensel.henselEEAInitialState this._p left right) }
          factors leftReady start ((start + stop) / 2) stored.size =
            .ok afterLeft := by
      simpa [strictHenselTreeBuildRawOps, mid, child] using hafterLeftRun
    rw [hafterLeftRunExpanded]
    simp only [bind, Except.bind]
    by_cases hright : 2 ≤ stop - (start + stop) / 2
    · rw [dif_pos hright]
      have hleftSize : afterLeft.size + (stop - mid) < 2 ^ 31 := by
        have hcount := henselTreeInternalNodeCount_lt_length start mid hstartMid
        simp [pushed] at hleftReadySize
        dsimp [mid] at hcount hleftCountEq hafterLeftSizeExact ⊢
        omega
      have hcastRight := (Generated.StrictHensel.treeChildIndex_exact afterLeft.size (by omega)).1
      simp only [hcastRight]
      let rightChild := afterLeft.size
      let rightPushed := afterLeft.push Generated.StrictHensel.henselTreeZeroNode
      have hframeRightPushed : HenselTreeArrayFrame nodes rightPushed parent :=
        hframeAfterLeft.trans (henselTreeArrayFrame_push afterLeft parent)
      have hparentRightPushed : parent < rightPushed.size := by
        simp [rightPushed]
        omega
      rcases henselTreeSetNodeRawIR_preserves_algebra rightPushed parent
          (fun node => { node with right := rightChild.toUInt32.toInt32 })
          hparentRightPushed (by simp [HenselTreeNodeAlgebraEq]) with
        ⟨rightReady, hrightReadyRun, hrightReadySizeFromRun,
          hrightReadyFrame, hrightReadyParent,
          hrightReadyAlgebra, hrightReadySelected⟩
      have hframeRightReady : HenselTreeArrayFrame nodes rightReady parent :=
        hframeRightPushed.trans hrightReadyFrame
      have hrightReadySize : rightReady.size = rightPushed.size :=
        hrightReadySizeFromRun
      have hrightPushedParent : rightPushed[parent] = afterLeft[parent] := by
        dsimp only [rightPushed]
        exact @Array.getElem_push_lt HenselNode afterLeft default parent
          (by omega)
      have hrightReadyStored :
          HenselTreeNodeAlgebraEq rightReady[parent] stored[parent] :=
        hrightReadyAlgebra.trans
          ((HenselTreeNodeAlgebraEq.of_eq hrightPushedParent).trans
            hafterLeftStored)
      have hrightPushedCanonical : HenselArrayCanonical rightPushed :=
        hafterLeftCanonical.push_source_node
      have hrightReadyCanonical : HenselArrayCanonical rightReady :=
        hrightReadyFrame.canonical_of_size_eq hrightReadySize
          hrightPushedCanonical hrightReadyParent
          (hstoredCanonical.of_algebraEq hrightReadyStored)
      dsimp [rightPushed, rightChild] at hrightReadyRun
      rw [hrightReadyRun]
      have hrightChildReady : rightChild < rightReady.size := by
        simp [rightChild, rightPushed] at hrightReadySize ⊢
        omega
      rcases strictHenselTreeBuildRecursiveRawIR_succeeds this hcfg
          mulProvider factors hfactors hfactorsNonempty hprodFits hfactorsMonicAfterZero
          rightReady mid stop
          rightChild hright hstop hrightChildReady (by
            simp [rightChild, rightPushed] at hrightReadySize ⊢
            omega) hrightReadyCanonical hfit (by
              simp [rightPushed] at hrightReadySize
              omega) with
        ⟨output, houtputRun, houtputFrame, hparentOutputBound,
          houtputSizeExact, houtputTopology, houtputInvariant,
          houtputCertificate, houtputSemantic, houtputCanonical⟩
      have hrightCountEq := henselTreeInternalNodeCount_eq mid stop hright
      have hparentNeRightChild : parent ≠ rightChild := by
        dsimp [rightChild]
        omega
      have houtputParent : output[parent] = rightReady[parent] :=
        houtputFrame.2 parent hparentNeRightChild (by omega) (by omega)
      exact ⟨output, houtputRun,
        hframeRightReady.trans_fresh houtputFrame (by
          dsimp [rightChild]
          omega),
        by omega,
        by
          dsimp [mid] at hleftCountEq hrightCountEq hafterLeftSizeExact houtputSizeExact ⊢
          simp [rightPushed] at hrightReadySize
          simp [pushed] at hleftReadySize
          omega,
        by
          have hchildEq : child = parent + 1 := by
            dsimp [child]
            omega
          have hrightChildEq :
              rightChild = parent + 1 +
                henselTreeInternalNodeCount start ((start + stop) / 2) := by
            dsimp [rightChild, mid] at hleftCountEq hafterLeftSizeExact ⊢
            simp [pushed] at hleftReadySize
            omega
          simp [HenselTreeNodeRawTopologyMatches, hleft, hright,
            houtputParent, hrightReadySelected, hrightPushedParent,
            hafterLeftParent, hleftReadySelected, hchildEq, hrightChildEq],
        hstoredInvariant.of_algebraEq (by
          simpa [houtputParent] using hrightReadyStored),
        by
          have hafterLeftOutputFrame :
              HenselTreeArrayFrame afterLeft output parent :=
            ((henselTreeArrayFrame_push afterLeft parent).trans
              hrightReadyFrame).trans_fresh houtputFrame (by
                dsimp [rightChild]
                omega)
          have hleftFinal := hafterLeftCertificate.of_preservesFrom
            (hafterLeftOutputFrame.preservesFrom (by
              dsimp [child]
              omega))
          have hchildEq : child = parent + 1 := by
            dsimp [child]
            omega
          have hrightChildEq : rightChild = parent + 1 +
              henselTreeInternalNodeCount start ((start + stop) / 2) := by
            dsimp [rightChild, mid] at hleftCountEq hafterLeftSizeExact ⊢
            simp [pushed] at hleftReadySize
            omega
          have hleftFinal' := hleftFinal.lower_mono (by omega : parent ≤ child)
          have hrightFinal := houtputCertificate.lower_mono
            (by omega : parent ≤ rightChild)
          exact .node start stop parent output output[parent] (by omega)
            (@Array.getElem?_eq_getElem _ output parent (by omega))
            (by
              simp [HenselTreeNodeRawTopologyMatches, hleft, hright,
                houtputParent, hrightReadySelected, hrightPushedParent,
                hafterLeftParent, hleftReadySelected, hchildEq,
                hrightChildEq])
            (fun _ => by simpa [hchildEq] using hleftFinal')
            (fun _ => by simpa [hrightChildEq] using hrightFinal),
        by
          have hafterLeftOutputFrame :
              HenselTreeArrayFrame afterLeft output parent :=
            ((henselTreeArrayFrame_push afterLeft parent).trans
              hrightReadyFrame).trans_fresh houtputFrame (by
                dsimp [rightChild]
                omega)
          have hleftFinal := hafterLeftSemantic.of_preservesFrom
            (hafterLeftOutputFrame.preservesFrom (by
              dsimp [child]
              omega))
          have hchildEq : child = parent + 1 := by
            dsimp [child]
            omega
          have hrightChildEq : rightChild = parent + 1 +
              henselTreeInternalNodeCount start ((start + stop) / 2) := by
            dsimp [rightChild, mid] at hleftCountEq hafterLeftSizeExact ⊢
            simp [pushed] at hleftReadySize
            omega
          have hleftFinal' := hleftFinal.lower_mono
            (by omega : parent ≤ child)
          have hrightFinal := houtputSemantic.lower_mono
            (by omega : parent ≤ rightChild)
          rw [henselTreeBuildTopology]
          rw [if_pos hleft, if_pos hright]
          exact .node start stop parent _ _ output output[parent] (by omega)
            (@Array.getElem?_eq_getElem _ output parent (by omega))
            (hstoredInvariant.of_algebraEq (by
              simpa [houtputParent] using hrightReadyStored))
            (fun hstart => (hstoredGOneHead hstart).g_of_algebraEq (by
              simpa [houtputParent] using hrightReadyStored))
            (hstoredOneHead.of_algebraEq (by
              simpa [houtputParent] using hrightReadyStored))
            (fun childTree hchildTree => by
              injection hchildTree with htree
              subst childTree
              simpa [hchildEq] using hleftFinal')
            (fun childTree hchildTree => by
              injection hchildTree with htree
              subst childTree
              simpa [hrightChildEq] using hrightFinal),
        houtputCanonical⟩
    · rw [dif_neg hright]
      have hparentAfterLeft : parent < afterLeft.size := by omega
      rcases henselTreeSetNodeRawIR_preserves_algebra afterLeft parent
          (fun node => { node with right := -1 }) hparentAfterLeft
          (by simp [HenselTreeNodeAlgebraEq]) with
        ⟨output, houtputRun, houtputSizeFromRun, houtputFrame,
          houtputParentBound,
          houtputAlgebra, houtputSelected⟩
      have houtputCanonical : HenselArrayCanonical output :=
        houtputFrame.canonical_of_size_eq houtputSizeFromRun
          hafterLeftCanonical houtputParentBound
          (hstoredCanonical.of_algebraEq
            (houtputAlgebra.trans hafterLeftStored))
      exact ⟨output, houtputRun, hframeAfterLeft.trans houtputFrame,
        by omega,
        by
          dsimp [mid] at hleftCountEq hafterLeftSizeExact ⊢
          have hrightCount :
              henselTreeInternalNodeCount ((start + stop) / 2) stop = 0 := by
            rw [henselTreeInternalNodeCount, dif_neg hright]
          simp [pushed] at hleftReadySize
          omega,
        by
          simp [HenselTreeNodeRawTopologyMatches, hleft, hright,
            houtputSelected, hafterLeftParent, hleftReadySelected]
          congr
          dsimp [child, mid] at *
          omega,
        hstoredInvariant.of_algebraEq
          (houtputAlgebra.trans hafterLeftStored),
        by
          have hleftFinal := hafterLeftCertificate.of_preservesFrom
            (houtputFrame.preservesFrom (by
              dsimp [child]
              omega))
          have hchildEq : child = parent + 1 := by
            dsimp [child]
            omega
          have hleftFinal' := hleftFinal.lower_mono (by omega : parent ≤ child)
          exact .node start stop parent output output[parent] (by omega)
            (Array.getElem?_eq_getElem houtputParentBound)
            (by
              simpa using (show HenselTreeNodeRawTopologyMatches start stop parent
                output[parent] from by
                  simp [HenselTreeNodeRawTopologyMatches, hleft, hright,
                    houtputSelected, hafterLeftParent, hleftReadySelected]
                  congr
                  dsimp [child, mid] at *
                  omega))
            (fun _ => by simpa [hchildEq] using hleftFinal')
            (fun h => False.elim (hright h)),
        by
          have hleftFinal := hafterLeftSemantic.of_preservesFrom
            (houtputFrame.preservesFrom (by
              dsimp [child]
              omega))
          have hchildEq : child = parent + 1 := by
            dsimp [child]
            omega
          have hleftFinal' := hleftFinal.lower_mono
            (by omega : parent ≤ child)
          rw [henselTreeBuildTopology]
          rw [if_pos hleft, if_neg hright]
          exact .node start stop parent _ _ output output[parent] (by omega)
            (Array.getElem?_eq_getElem houtputParentBound)
            (hstoredInvariant.of_algebraEq
              (houtputAlgebra.trans hafterLeftStored))
            (fun hstart => (hstoredGOneHead hstart).g_of_algebraEq
              (houtputAlgebra.trans hafterLeftStored))
            (hstoredOneHead.of_algebraEq
              (houtputAlgebra.trans hafterLeftStored))
            (fun childTree hchildTree => by
              injection hchildTree with htree
              subst childTree
              simpa [hchildEq] using hleftFinal')
            (fun childTree hchildTree => by contradiction),
        houtputCanonical⟩
  · rw [dif_neg hleft]
    have hparentStored : parent < stored.size := by omega
    rcases henselTreeSetNodeRawIR_preserves_algebra stored parent
        (fun node => { node with left := -1 }) hparentStored
        (by simp [HenselTreeNodeAlgebraEq]) with
      ⟨afterLeft, hafterLeftRun, hafterLeftSizeFromRun, hafterLeftFrame,
        hparentAfterLeft,
        hafterLeftAlgebra, hafterLeftSelected⟩
    have hframeAfterLeft : HenselTreeArrayFrame nodes afterLeft parent :=
      hstoredFrame.trans hafterLeftFrame
    have hafterLeftStored :
        HenselTreeNodeAlgebraEq afterLeft[parent] stored[parent] :=
      hafterLeftAlgebra
    have hafterLeftSize : afterLeft.size = stored.size :=
      hafterLeftSizeFromRun
    have hafterLeftCanonical : HenselArrayCanonical afterLeft :=
      hafterLeftFrame.canonical_of_size_eq hafterLeftSize
        hstoredArrayCanonical hparentAfterLeft
        (hstoredCanonical.of_algebraEq hafterLeftStored)
    rw [hafterLeftRun]
    simp only [bind, Except.bind]
    by_cases hright : 2 ≤ stop - (start + stop) / 2
    · rw [dif_pos hright]
      have hcastRight := (Generated.StrictHensel.treeChildIndex_exact afterLeft.size (by omega)).1
      simp only [hcastRight]
      let child := afterLeft.size
      let pushed := afterLeft.push Generated.StrictHensel.henselTreeZeroNode
      have hframePushed : HenselTreeArrayFrame nodes pushed parent :=
        hframeAfterLeft.trans (henselTreeArrayFrame_push afterLeft parent)
      have hparentPushed : parent < pushed.size := by
        simp [pushed]
        omega
      rcases henselTreeSetNodeRawIR_preserves_algebra pushed parent
          (fun node => { node with right := child.toUInt32.toInt32 })
        hparentPushed (by simp [HenselTreeNodeAlgebraEq]) with
        ⟨rightReady, hrightReadyRun, hrightReadySizeFromRun,
          hrightReadyFrame,
          hrightReadyParent, hrightReadyAlgebra, hrightReadySelected⟩
      have hframeRightReady : HenselTreeArrayFrame nodes rightReady parent :=
        hframePushed.trans hrightReadyFrame
      have hrightReadySizeEq : rightReady.size = pushed.size :=
        hrightReadySizeFromRun
      have hpushedParent : pushed[parent] = afterLeft[parent] := by
        dsimp only [pushed]
        exact @Array.getElem_push_lt HenselNode afterLeft default parent
          hparentAfterLeft
      have hrightReadyStored :
          HenselTreeNodeAlgebraEq rightReady[parent] stored[parent] :=
        hrightReadyAlgebra.trans
          ((HenselTreeNodeAlgebraEq.of_eq hpushedParent).trans
            hafterLeftStored)
      have hpushedCanonical : HenselArrayCanonical pushed :=
        hafterLeftCanonical.push_source_node
      have hrightReadyCanonical : HenselArrayCanonical rightReady :=
        hrightReadyFrame.canonical_of_size_eq hrightReadySizeEq
          hpushedCanonical hrightReadyParent
          (hstoredCanonical.of_algebraEq hrightReadyStored)
      dsimp [pushed, child] at hrightReadyRun
      rw [hrightReadyRun]
      have hchildReady : child < rightReady.size := by
        simp [child, pushed] at hrightReadySizeEq ⊢
        omega
      rcases strictHenselTreeBuildRecursiveRawIR_succeeds this hcfg
          mulProvider factors hfactors hfactorsNonempty hprodFits hfactorsMonicAfterZero
          rightReady mid stop
          child hright hstop hchildReady (by
            simp [child, pushed] at hrightReadySizeEq ⊢
            omega) hrightReadyCanonical hfit (by
              simp [pushed] at hrightReadySizeEq
              omega) with
        ⟨output, houtputRun, houtputFrame, hparentOutputBound,
          houtputSizeExact, houtputTopology, houtputInvariant,
          houtputCertificate, houtputSemantic, houtputCanonical⟩
      have hrightCountEq := henselTreeInternalNodeCount_eq mid stop hright
      have hparentNeChild : parent ≠ child := by
        dsimp [child]
        omega
      have houtputParent : output[parent] = rightReady[parent] :=
        houtputFrame.2 parent hparentNeChild (by omega) (by omega)
      exact ⟨output, houtputRun,
        hframeRightReady.trans_fresh houtputFrame (by
          dsimp [child]
          omega),
        by omega,
        by
          dsimp [mid] at hrightCountEq houtputSizeExact ⊢
          have hleftCount :
              henselTreeInternalNodeCount start ((start + stop) / 2) = 0 := by
            rw [henselTreeInternalNodeCount, dif_neg hleft]
          simp [pushed] at hrightReadySizeEq
          omega,
        by
          have hchildEq :
              child = parent + 1 +
                henselTreeInternalNodeCount start ((start + stop) / 2) := by
            dsimp [child, mid]
            have hleftCount :
                henselTreeInternalNodeCount start ((start + stop) / 2) = 0 := by
              rw [henselTreeInternalNodeCount, dif_neg hleft]
            omega
          simp [HenselTreeNodeRawTopologyMatches, hleft, hright,
            houtputParent, hrightReadySelected, hpushedParent,
            hafterLeftSelected, hchildEq],
        hstoredInvariant.of_algebraEq (by
          simpa [houtputParent] using hrightReadyStored),
        by
          have hrightFinal := houtputCertificate.lower_mono (by
            dsimp [child]
            omega : parent ≤ child)
          have hchildEq : child = parent + 1 +
              henselTreeInternalNodeCount start ((start + stop) / 2) := by
            dsimp [child, mid]
            have hleftCount : henselTreeInternalNodeCount start
                ((start + stop) / 2) = 0 := by
              rw [henselTreeInternalNodeCount, dif_neg hleft]
            omega
          exact .node start stop parent output output[parent] (by omega)
            (@Array.getElem?_eq_getElem _ output parent (by omega))
            (by
              simpa using (show HenselTreeNodeRawTopologyMatches start stop parent
                output[parent] from by
                  simp [HenselTreeNodeRawTopologyMatches, hleft, hright,
                    houtputParent, hrightReadySelected, hpushedParent,
                    hafterLeftSelected, hchildEq]))
            (fun h => False.elim (hleft h))
            (fun _ => by simpa [hchildEq] using hrightFinal),
        by
          have hrightFinal := houtputSemantic.lower_mono (by
            dsimp [child]
            omega : parent ≤ child)
          have hchildEq : child = parent + 1 +
              henselTreeInternalNodeCount start ((start + stop) / 2) := by
            dsimp [child, mid]
            have hleftCount : henselTreeInternalNodeCount start
                ((start + stop) / 2) = 0 := by
              rw [henselTreeInternalNodeCount, dif_neg hleft]
            omega
          rw [henselTreeBuildTopology]
          rw [if_neg hleft, if_pos hright]
          exact .node start stop parent _ _ output output[parent] (by omega)
            (@Array.getElem?_eq_getElem _ output parent (by omega))
            (hstoredInvariant.of_algebraEq (by
              simpa [houtputParent] using hrightReadyStored))
            (fun hstart => (hstoredGOneHead hstart).g_of_algebraEq (by
              simpa [houtputParent] using hrightReadyStored))
            (hstoredOneHead.of_algebraEq (by
              simpa [houtputParent] using hrightReadyStored))
            (fun childTree hchildTree => by contradiction)
            (fun childTree hchildTree => by
              injection hchildTree with htree
              subst childTree
              simpa [hchildEq] using hrightFinal),
        houtputCanonical⟩
    · rw [dif_neg hright]
      have hparentAfterLeft : parent < afterLeft.size := by omega
      rcases henselTreeSetNodeRawIR_preserves_algebra afterLeft parent
          (fun node => { node with right := -1 }) hparentAfterLeft
          (by simp [HenselTreeNodeAlgebraEq]) with
        ⟨output, houtputRun, houtputSizeFromRun, houtputFrame,
          houtputParentBound,
          houtputAlgebra, houtputSelected⟩
      have houtputCanonical : HenselArrayCanonical output :=
        houtputFrame.canonical_of_size_eq houtputSizeFromRun
          hafterLeftCanonical houtputParentBound
          (hstoredCanonical.of_algebraEq
            (houtputAlgebra.trans hafterLeftStored))
      exact ⟨output, houtputRun, hframeAfterLeft.trans houtputFrame,
        by omega,
        by
          dsimp [mid] at *
          have hleftCount :
              henselTreeInternalNodeCount start ((start + stop) / 2) = 0 := by
            rw [henselTreeInternalNodeCount, dif_neg hleft]
          have hrightCount :
              henselTreeInternalNodeCount ((start + stop) / 2) stop = 0 := by
            rw [henselTreeInternalNodeCount, dif_neg hright]
          omega,
        by
          simp [HenselTreeNodeRawTopologyMatches, hleft, hright,
            houtputSelected, hafterLeftSelected],
        hstoredInvariant.of_algebraEq
          (houtputAlgebra.trans hafterLeftStored),
        by
          exact .node start stop parent output output[parent] (by omega)
            (Array.getElem?_eq_getElem houtputParentBound)
            (by
              simpa using (show HenselTreeNodeRawTopologyMatches start stop parent
                output[parent] from by
                  simp [HenselTreeNodeRawTopologyMatches, hleft, hright,
                    houtputSelected, hafterLeftSelected]))
            (fun h => False.elim (hleft h))
            (fun h => False.elim (hright h)),
        by
          rw [henselTreeBuildTopology]
          rw [if_neg hleft, if_neg hright]
          exact .node start stop parent _ _ output output[parent] (by omega)
            (Array.getElem?_eq_getElem houtputParentBound)
            (hstoredInvariant.of_algebraEq
              (houtputAlgebra.trans hafterLeftStored))
            (fun hstart => (hstoredGOneHead hstart).g_of_algebraEq
              (houtputAlgebra.trans hafterLeftStored))
            (hstoredOneHead.of_algebraEq
              (houtputAlgebra.trans hafterLeftStored))
            (fun childTree hchildTree => by contradiction)
            (fun childTree hchildTree => by contradiction),
        houtputCanonical⟩
termination_by nodes start stop parent _ _ _ => stop - start
decreasing_by all_goals omega

/-- Raw-to-safe bridge for the complete generated Hensel-tree constructor.
The root allocation and the call over the full factor interval are exactly
the generated L1 entry; no mathematical tree is supplied as an oracle. -/
theorem strictHenselTreeBuildRawIR_succeeds
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hprodFits : TreeProductFits this._p.toNat factors)
    (hfactorsMonicAfterZero : ∀ index (hindex : index < factors.size),
      0 < index → (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
        (getElem factors index hindex)).Monic)
    (htwo : 2 ≤ factors.size) (hfactorFits : factors.size < 2 ^ 31) :
    ∃ output,
      Generated.StrictHensel.__hensel_tree_build_raw_ir
          (strictHenselTreeBuildRawOps this mulProvider) factors this._p =
        .ok output ∧
      1 ≤ output.size := by
  norm_num at hfactorFits
  rcases strictHenselTreeBuildRecursiveRawIR_succeeds this hcfg
      mulProvider factors hfactors hfactorsNonempty hprodFits hfactorsMonicAfterZero
      #[Generated.StrictHensel.henselTreeZeroNode] 0 factors.size
      0 (by simpa using htwo) (by simp) (by simp) (by simp)
      HenselArrayCanonical.singleton_source_node hfactorFits (by
        change 1 + (factors.size - 0) ≤ 2 ^ 31
        omega) with
    ⟨output, hrun, hframe, hrootBound, hsizeExact, hrootTopology,
      hrootInvariant, hrawCertificate, hsemanticCertificate, hcanonical⟩
  refine ⟨output, ?_, by simpa using hframe.1⟩
  simpa [Generated.StrictHensel.__hensel_tree_build_raw_ir,
    Generated.StrictHensel.__hensel_factor_count_fits_ir, htwo,
    hfactorFits] using hrun

/-- Semantic raw-to-safe entry theorem for the generated tree constructor.
In addition to executing the real root allocation and recursion, it exposes
the exact interval-product gcd certificate stored at the concrete root. -/
theorem strictHenselTreeBuildRawIR_refines_gcd
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hprodFits : TreeProductFits this._p.toNat factors)
    (hfactorsMonicAfterZero : ∀ index (hindex : index < factors.size),
      0 < index → (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
        (getElem factors index hindex)).Monic)
    (htwo : 2 ≤ factors.size) (hfactorFits : factors.size < 2 ^ 31) :
    ∃ output,
      Generated.StrictHensel.__hensel_tree_build_raw_ir
          (strictHenselTreeBuildRawOps this mulProvider) factors this._p =
        .ok output ∧
      ∃ hroot : 0 < output.size,
      HenselTreeNodeGCDInvariant this._p.toNat factors 0 factors.size
        (getElem output 0 hroot) := by
  norm_num at hfactorFits
  rcases strictHenselTreeBuildRecursiveRawIR_succeeds this hcfg
      mulProvider factors hfactors hfactorsNonempty hprodFits hfactorsMonicAfterZero
      #[Generated.StrictHensel.henselTreeZeroNode] 0 factors.size
      0 (by simpa using htwo) (by simp) (by simp) (by simp)
      HenselArrayCanonical.singleton_source_node hfactorFits (by
        change 1 + (factors.size - 0) ≤ 2 ^ 31
        omega) with
    ⟨output, hrun, hframe, hrootBound, hsizeExact, htopology, hinvariant,
      hrawCertificate, hsemanticCertificate, hcanonical⟩
  have hroot : 0 < output.size := by simpa using hframe.1
  exact ⟨output, by
    simpa [Generated.StrictHensel.__hensel_tree_build_raw_ir,
      Generated.StrictHensel.__hensel_factor_count_fits_ir, htwo,
      hfactorFits] using hrun,
    hroot, hinvariant⟩

/-- The actual number of allocated nodes is exactly the node count of the
canonical source-derived finite topology.  This rules out both skipped and
extra recursive allocations. -/
theorem strictHenselTreeBuildRawIR_refines_topology_size
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hprodFits : TreeProductFits this._p.toNat factors)
    (hfactorsMonicAfterZero : ∀ index (hindex : index < factors.size),
      0 < index → (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
        (getElem factors index hindex)).Monic)
    (htwo : 2 ≤ factors.size) (hfactorFits : factors.size < 2 ^ 31) :
    let tree := henselTreeBuildTopology 0 factors.size 0
    ∃ output,
      Generated.StrictHensel.__hensel_tree_build_raw_ir
          (strictHenselTreeBuildRawOps this mulProvider) factors this._p =
        .ok output ∧
      ∃ hroot : 0 < output.size,
      output.size = tree.nodeCount ∧
      tree.rootIndex = 0 ∧
      HenselTreeNodeGCDInvariant this._p.toNat factors 0 factors.size
        (getElem output 0 hroot) := by
  dsimp only
  norm_num at hfactorFits
  rcases strictHenselTreeBuildRecursiveRawIR_succeeds this hcfg
      mulProvider factors hfactors hfactorsNonempty hprodFits hfactorsMonicAfterZero
      #[Generated.StrictHensel.henselTreeZeroNode] 0 factors.size
      0 (by simpa using htwo) (by simp) (by simp) (by simp)
      HenselArrayCanonical.singleton_source_node hfactorFits (by
        change 1 + (factors.size - 0) ≤ 2 ^ 31
        omega) with
    ⟨output, hrun, hframe, hrootBound, hsizeExact, hrawTopology, hinvariant,
      hrawCertificate, hsemanticCertificate, hcanonical⟩
  have hcount := henselTreeInternalNodeCount_eq 0 factors.size
    (by simpa using htwo)
  have htopologyCount := henselTreeBuildTopology_nodeCount 0 factors.size 0
    (by simpa using htwo)
  have hroot : 0 < output.size := by simpa using hframe.1
  refine ⟨output, ?_, hroot, ?_, by simp, hinvariant⟩
  · simpa [Generated.StrictHensel.__hensel_tree_build_raw_ir,
      Generated.StrictHensel.__hensel_factor_count_fits_ir, htwo,
      hfactorFits] using hrun
  · rw [htopologyCount, hcount]
    simpa using hsizeExact

/-- With coprime root interval products, the concrete root already satisfies
the unit Bézout invariant required by the first Hensel lifting iteration. -/
theorem strictHenselTreeBuildRawIR_refines_initial_root
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hprodFits : TreeProductFits this._p.toNat factors)
    (hfactorsMonicAfterZero : ∀ index (hindex : index < factors.size),
      0 < index → (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
        (getElem factors index hindex)).Monic)
    (htwo : 2 ≤ factors.size) (hfactorFits : factors.size < 2 ^ 31)
    (hcoprime : IsCoprime
      (henselFactorRangeProduct this._p.toNat factors
        (factors.size / 2) 0)
      (henselFactorRangeProduct this._p.toNat factors factors.size
        (factors.size / 2))) :
    ∃ output,
      Generated.StrictHensel.__hensel_tree_build_raw_ir
          (strictHenselTreeBuildRawOps this mulProvider) factors this._p =
        .ok output ∧
      ∃ hroot : 0 < output.size,
      HenselTreeNodeInitialInvariant this._p.toNat factors 0 factors.size
        (getElem output 0 hroot) := by
  rcases strictHenselTreeBuildRawIR_refines_gcd this hcfg mulProvider
      factors hfactors hfactorsNonempty hprodFits hfactorsMonicAfterZero htwo
      hfactorFits with
    ⟨output, hrun, hroot, hinvariant⟩
  exact ⟨output, hrun, hroot,
    hinvariant.toInitial (by simpa using hcoprime)⟩

/-- The root's unit Bézout certificate follows solely from pairwise
coprimality of the concrete input factors; no per-node coprimality oracle is
required. -/
theorem strictHenselTreeBuildRawIR_refines_initial_root_of_pairwise
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hprodFits : TreeProductFits this._p.toNat factors)
    (hfactorsMonicAfterZero : ∀ index (hindex : index < factors.size),
      0 < index → (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
        (getElem factors index hindex)).Monic)
    (hpairwise : ∀ i j (hi : i < factors.size) (hj : j < factors.size),
      i < j → IsCoprime
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat (getElem factors i hi))
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat (getElem factors j hj)))
    (htwo : 2 ≤ factors.size) (hfactorFits : factors.size < 2 ^ 31) :
    ∃ output,
      Generated.StrictHensel.__hensel_tree_build_raw_ir
          (strictHenselTreeBuildRawOps this mulProvider) factors this._p =
        .ok output ∧
      ∃ hroot : 0 < output.size,
      HenselTreeNodeInitialInvariant this._p.toNat factors 0 factors.size
        (getElem output 0 hroot) := by
  apply strictHenselTreeBuildRawIR_refines_initial_root this hcfg
    mulProvider factors hfactors hfactorsNonempty hprodFits hfactorsMonicAfterZero htwo
      hfactorFits
  exact henselFactorRangeProducts_isCoprime this._p.toNat factors hpairwise
    0 (factors.size / 2) factors.size (by omega) (by omega) (by simp)

/-- Root-level topology and semantic bridge for the exact generated builder.
The signed-index bound is precisely the source `h_fits_int32` requirement. -/
theorem strictHenselTreeBuildRawIR_refines_topology_root
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hprodFits : TreeProductFits this._p.toNat factors)
    (hfactorsMonicAfterZero : ∀ index (hindex : index < factors.size),
      0 < index → (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat
        (getElem factors index hindex)).Monic)
    (hpairwise : ∀ i j (hi : i < factors.size) (hj : j < factors.size),
      i < j → IsCoprime
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat (getElem factors i hi))
        (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat (getElem factors j hj)))
    (htwo : 2 ≤ factors.size) (hfactorFits : factors.size < 2 ^ 31)
    (hfitsInt32 : henselTreeInternalNodeCount 0 factors.size < 2 ^ 31) :
    let tree := henselTreeBuildTopology 0 factors.size 0
    ∃ output,
      Generated.StrictHensel.__hensel_tree_build_raw_ir
          (strictHenselTreeBuildRawOps this mulProvider) factors this._p =
        .ok output ∧
      ∃ hroot : 0 < output.size,
      output.size = tree.nodeCount ∧
      tree.rootIndex = 0 ∧
      liftChildMatches (getElem output 0 hroot).left
          (match tree with | .node _ left _ => left) ∧
      liftChildMatches (getElem output 0 hroot).right
          (match tree with | .node _ _ right => right) ∧
      HenselExtractInvariant tree output ∧
      HenselTreeSemanticBuildCertificate this._p.toNat factors 0
        0 factors.size tree output ∧
      HenselTreeNodeInitialInvariant this._p.toNat factors 0 factors.size
        (getElem output 0 hroot) ∧
      HenselArrayCanonical output ∧
      HenselArrayHOneHead output := by
  dsimp only
  norm_num at hfactorFits
  rcases strictHenselTreeBuildRecursiveRawIR_succeeds this hcfg
      mulProvider factors hfactors hfactorsNonempty hprodFits hfactorsMonicAfterZero
      #[Generated.StrictHensel.henselTreeZeroNode] 0 factors.size
      0 (by simpa using htwo) (by simp) (by simp) (by simp)
      HenselArrayCanonical.singleton_source_node hfactorFits (by
        change 1 + (factors.size - 0) ≤ 2 ^ 31
        omega) with
    ⟨output, hrun, hframe, hrootBound, hsizeExact, hrawTopology,
      hgcdInvariant, hrawCertificate, hsemanticCertificate,
      hbuilderCanonical⟩
  have hcount := henselTreeInternalNodeCount_eq 0 factors.size
    (by simpa using htwo)
  have htopologyCount := henselTreeBuildTopology_nodeCount 0 factors.size 0
    (by simpa using htwo)
  have hchildren := hrawTopology.liftChildMatches
    (by simpa using htwo) (by simpa using hfitsInt32)
  have hextract : HenselExtractInvariant
      (henselTreeBuildTopology 0 factors.size 0) output :=
    (hrawCertificate.toExtractCertificate (by simpa using htwo) (by
      simpa using hfitsInt32)).toInvariant
  have hcoprime := henselFactorRangeProducts_isCoprime this._p.toNat factors
    hpairwise 0 (factors.size / 2) factors.size (by omega) (by omega) (by simp)
  have hroot : 0 < output.size := by simpa using hframe.1
  have houtputSizeCount : output.size =
      henselTreeInternalNodeCount 0 factors.size := by
    have hsizeTopology : output.size =
        (henselTreeBuildTopology 0 factors.size 0).nodeCount := by
      rw [htopologyCount, hcount]
      simpa using hsizeExact
    exact hsizeTopology.trans htopologyCount
  have hbuilderOneHead : HenselArrayHOneHead output := by
    intro index hindex
    have hmem := henselTreeBuildTopology_indices_complete 0 factors.size 0
      (by simpa using htwo) index (by omega) (by
        simpa [houtputSizeCount] using hindex)
    rcases hsemanticCertificate.oneHead_of_mem index hmem with
      ⟨value, hlookup, hOneHead⟩
    rw [Array.getElem?_eq_getElem hindex] at hlookup
    injection hlookup with heq
    simpa [heq] using hOneHead
  refine ⟨output, ?_, hroot, ?_, by simp, ?_, ?_, hextract,
    hsemanticCertificate, ?_, hbuilderCanonical, hbuilderOneHead⟩
  · simpa [Generated.StrictHensel.__hensel_tree_build_raw_ir,
      Generated.StrictHensel.__hensel_factor_count_fits_ir, htwo,
      hfactorFits] using hrun
  · rw [htopologyCount, hcount]
    simpa using hsizeExact
  · exact hchildren.1
  · exact hchildren.2
  · exact hgcdInvariant.toInitial (by simpa using hcoprime)

end Refinement.StrictHensel
