import CLPoly.Refinement.Hensel.Basic
import CLPoly.Refinement.Hensel.EEA
import CLPoly.Refinement.DDF

/-! Products of factor ranges, tree topology, node stores and build certificates. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

def strictHenselTreeBuildRawOps (this : DenseUPolyZp)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this) :
    Generated.StrictHensel.HenselTreeBuildRawOps where
  mul := fun left right => StrictDDF.strictMulIR this left right mulProvider
  eea := fun left right =>
    Generated.StrictHensel.__polynomial_GCD_eea_raw_ir
      (strictHenselEEARawOps this) (strictHenselEEATermination this)
      (Generated.StrictHensel.henselEEAInitialState this._p left right)

/-- The source `poly_convert` representation change preserves the polynomial
over the input prime.  This is the bridge from the concrete integer-valued
tree fields back to the ZMod semantics used by the EEA proof. -/
theorem henselTreeZpToZZIR_toPolyMod (p : Nat) (f : SparsePolyZp) :
    toPolyMod p (Generated.StrictHensel.henselTreeZpToZZIR f) =
      CLPoly.Math.SparsePolyZp.toPoly p f := by
  unfold toPolyMod Generated.StrictHensel.henselTreeZpToZZIR
    SparsePolyZZ.toPoly CLPoly.Math.SparsePolyZp.toPoly
  rw [Array.toList_map]
  induction f.toList with
  | nil => simp [CLPoly.Math.listSum]
  | cons term rest ih =>
      rcases term with ⟨monomial, coefficient⟩
      rw [List.map_map]
      simp only [List.map_cons, List.sum_cons, map_add,
        Polynomial.map_monomial, CLPoly.Math.listSum_cons]
      have ih' : Polynomial.map (Int.castRingHom (ZMod p))
          (rest.map fun term =>
            Polynomial.monomial term.1.deg (term.2.val.toNat : Int)).sum =
          CLPoly.Math.listSum p rest := by
        simpa only [List.map_map, Function.comp_apply] using ih
      have htail := congrArg
        (fun tail => Polynomial.monomial monomial.deg
          (CLPoly.Math.Zp.toZMod p coefficient) + tail) ih'
      simpa [List.map_map, Function.comp_def, CLPoly.Math.Zp.toZMod] using htail

/-- The generated coefficient representation conversion used by the C++ tree
builder preserves strict degree order and nonzero coefficients. -/
theorem henselTreeZpToZZIR_canonical (p : Nat) (f : SparsePolyZp)
    (hf : CLPoly.Math.SparsePolyZp.Canonical p f) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.henselTreeZpToZZIR f) := by
  unfold StrictPolynomialMod.SparsePolyZZCanonical
  constructor
  · rw [Generated.StrictHensel.henselTreeZpToZZIR, Array.toList_map,
      List.isChain_map]
    simpa using hf.2.1
  · intro output houtput
    rw [Generated.StrictHensel.henselTreeZpToZZIR, Array.toList_map,
      List.mem_map] at houtput
    rcases houtput with ⟨source, hsource, rfl⟩
    have hnonzero := hf.2.2 source hsource
    simp only [Prod.snd]
    apply Int.ofNat_ne_zero.mpr
    intro hzero
    exact hnonzero (UInt64.toNat_inj.mp (by simp [hzero]))

/-- A canonical nonempty finite-field polynomial whose decoded polynomial is
monic converts to an integer sparse array with a literal coefficient-one
head.  This is a representation theorem about the generated `poly_convert`,
not merely a modular polynomial equality. -/
theorem henselTreeZpToZZIR_hasPhysicalOneHead_of_monic
    (p : Nat) [Fact (Nat.Prime p)] (f : SparsePolyZp)
    (hf : CLPoly.Math.SparsePolyZp.Canonical p f)
    (hnonempty : 0 < f.size)
    (hmonic : (CLPoly.Math.SparsePolyZp.toPoly p f).Monic) :
    HasPhysicalOneHead
      (Generated.StrictHensel.henselTreeZpToZZIR f) := by
  have hleading := henselEEAToPoly_leadingCoeff_eq_head p f hf hnonempty
  rw [hmonic.leadingCoeff] at hleading
  have hheadMem : f[0] ∈ f.toList := Array.getElem_mem_toList hnonempty
  have hheadReduced := hf.1 f[0] hheadMem
  have hvalNat : f[0].2.val.toNat = 1 := by
    have hval := congrArg ZMod.val hleading
    unfold CLPoly.Math.Zp.toZMod at hval
    rw [ZMod.val_natCast, Nat.mod_eq_of_lt hheadReduced.2] at hval
    have hp : 1 < p := (Fact.out : Nat.Prime p).one_lt
    simpa [ZMod.val_one, Nat.mod_eq_of_lt hp] using hval.symm
  have hlist : f.toList = f[0] :: f.toList.drop 1 := by
    simpa using (List.getElem_cons_drop (as := f.toList) (i := 0)
      (by simpa using hnonempty)).symm
  refine ⟨f[0].1,
    (f.toList.drop 1).map fun term =>
      (term.1, (term.2.val.toNat : Int)), ?_⟩
  rw [Generated.StrictHensel.henselTreeZpToZZIR, Array.toList_map, hlist,
    List.map_cons]
  simp [hvalNat]

/-- Mathematical denotation of the same half-open source interval consumed
by a tree-product loop.  This is used only in the proof layer. -/
noncomputable def henselFactorRangeProduct (p : Nat)
    (factors : Array SparsePolyZp) (stop : Nat) : Nat →
      Polynomial (ZMod p)
  | index =>
      if index < stop then
        CLPoly.Math.SparsePolyZp.toPoly p factors[index]! *
          henselFactorRangeProduct p factors stop (index + 1)
      else 1
termination_by index => stop - index
decreasing_by simp_wf; omega

/-- A half-open product of the actual factor array is monic when every
factor read by that interval is monic. -/
theorem henselFactorRangeProduct_monic
    (p : Nat) (factors : Array SparsePolyZp) (start stop : Nat)
    (hstop : stop ≤ factors.size)
    (hmonic : ∀ index (hindex : index < factors.size),
      start ≤ index → index < stop →
      (CLPoly.Math.SparsePolyZp.toPoly p
        (getElem factors index hindex)).Monic) :
    (henselFactorRangeProduct p factors stop start).Monic := by
  rw [henselFactorRangeProduct]
  by_cases hmore : start < stop
  · rw [if_pos hmore]
    have hstart : start < factors.size := lt_of_lt_of_le hmore hstop
    rw [getElem!_pos factors start hstart]
    exact (hmonic start hstart (by omega) hmore).mul
      (henselFactorRangeProduct_monic p factors (start + 1) stop hstop
        (by
          intro index hindex hstartIndex hindexStop
          exact hmonic index hindex (by omega) hindexStop))
  · rw [if_neg hmore]
    exact Polynomial.monic_one
termination_by stop - start
decreasing_by simp_wf; omega

/-- Ordered list denoted by the same half-open factor interval as
`henselFactorRangeProduct`.  This retains the source array order and is used
to state the pointwise leaf-origin theorem; it does not predict any lifted
factor values. -/
def henselFactorRangeList (factors : Array SparsePolyZp) (stop : Nat) :
    Nat → List SparsePolyZp
  | index =>
      if index < stop then
        factors[index]! :: henselFactorRangeList factors stop (index + 1)
      else []
termination_by index => stop - index
decreasing_by simp_wf; omega

@[simp] theorem henselFactorRangeList_self
    (factors : Array SparsePolyZp) (stop : Nat) :
    henselFactorRangeList factors stop stop = [] := by
  rw [henselFactorRangeList]
  simp

/-- The source interval ending at the array size is its concrete list suffix. -/
theorem henselFactorRangeList_suffix (factors : Array SparsePolyZp)
    (index : Nat) :
    henselFactorRangeList factors factors.size index =
      factors.toList.drop index := by
  rw [henselFactorRangeList]
  by_cases hindex : index < factors.size
  · rw [if_pos hindex]
    have hdrop := List.drop_eq_getElem_cons
      (l := factors.toList) (i := index) (by simpa using hindex)
    rw [henselFactorRangeList_suffix factors (index + 1)]
    simpa [getElem!_pos factors index hindex] using hdrop.symm
  · rw [if_neg hindex]
    exact (List.drop_eq_nil_iff.mpr
      (by simpa using Nat.le_of_not_gt hindex)).symm
termination_by factors.size - index
decreasing_by simp_wf; omega

/-- Reading the full source-array interval from zero yields exactly the
array's concrete list, not merely a list with the same product. -/
theorem henselFactorRangeList_full (factors : Array SparsePolyZp) :
    henselFactorRangeList factors factors.size 0 = factors.toList := by
  simpa using henselFactorRangeList_suffix factors 0

theorem henselFactorRangeList_split
    (factors : Array SparsePolyZp) (start mid stop : Nat)
    (hstartMid : start ≤ mid) (hmidStop : mid ≤ stop) :
    henselFactorRangeList factors stop start =
      henselFactorRangeList factors mid start ++
        henselFactorRangeList factors stop mid := by
  rw [henselFactorRangeList]
  by_cases hstartStop : start < stop
  · rw [if_pos hstartStop]
    by_cases hstartMidStrict : start < mid
    · have hmidRange : henselFactorRangeList factors mid start =
          factors[start]! :: henselFactorRangeList factors mid (start + 1) := by
        rw [henselFactorRangeList, if_pos hstartMidStrict]
      rw [hmidRange, List.cons_append]
      congr 1
      exact henselFactorRangeList_split factors (start + 1) mid stop
        (by omega) hmidStop
    · have hstartEqMid : start = mid := by omega
      subst mid
      have hstopRange : henselFactorRangeList factors stop start =
          factors[start]! :: henselFactorRangeList factors stop (start + 1) := by
        rw [henselFactorRangeList, if_pos hstartStop]
      rw [henselFactorRangeList_self, List.nil_append]
      exact hstopRange.symm
  · have hstartEqStop : start = stop := by omega
    subst stop
    have hmidEq : mid = start := by omega
    subst mid
    simp
termination_by stop - start
decreasing_by simp_wf; omega

theorem henselFactorRangeList_singleton
    (factors : Array SparsePolyZp) (start stop : Nat)
    (hlength : stop - start = 1) :
    henselFactorRangeList factors stop start = [factors[start]!] := by
  have hstop : stop = start + 1 := by omega
  subst stop
  rw [henselFactorRangeList, if_pos (by omega)]
  simp

/-- One factor is coprime to a product over a later half-open interval when
it is coprime to every concrete factor in that interval. -/
private theorem henselFactor_coprime_rangeProduct
    (p : Nat) (factors : Array SparsePolyZp)
    (hpairwise : ∀ i j (hi : i < factors.size) (hj : j < factors.size),
      i < j →
      IsCoprime (CLPoly.Math.SparsePolyZp.toPoly p (getElem factors i hi))
        (CLPoly.Math.SparsePolyZp.toPoly p (getElem factors j hj)))
    (source start stop : Nat) (hsource : source < start)
    (hstop : stop ≤ factors.size) :
    IsCoprime (CLPoly.Math.SparsePolyZp.toPoly p factors[source]!)
      (henselFactorRangeProduct p factors stop start) := by
  rw [henselFactorRangeProduct]
  by_cases hmore : start < stop
  · rw [if_pos hmore]
    have hstartSize : start < factors.size := lt_of_lt_of_le hmore hstop
    rw [getElem!_pos factors start hstartSize]
    have hsourceSize : source < factors.size := by omega
    have htail := henselFactor_coprime_rangeProduct p factors hpairwise source
      (start + 1) stop (by omega) hstop
    rw [getElem!_pos factors source hsourceSize] at htail
    rw [getElem!_pos factors source hsourceSize]
    exact (hpairwise source start hsourceSize hstartSize hsource).mul_right htail
  · rw [if_neg hmore]
    exact isCoprime_one_right
termination_by stop - start
decreasing_by simp_wf; omega

/-- Pairwise coprimality of the concrete input array implies coprimality of
the products on every two adjacent half-open intervals. -/
theorem henselFactorRangeProducts_isCoprime
    (p : Nat) (factors : Array SparsePolyZp)
    (hpairwise : ∀ i j (hi : i < factors.size) (hj : j < factors.size),
      i < j →
      IsCoprime (CLPoly.Math.SparsePolyZp.toPoly p (getElem factors i hi))
        (CLPoly.Math.SparsePolyZp.toPoly p (getElem factors j hj)))
    (start mid stop : Nat) (hstartMid : start ≤ mid)
    (hmidStop : mid ≤ stop) (hstop : stop ≤ factors.size) :
    IsCoprime (henselFactorRangeProduct p factors mid start)
      (henselFactorRangeProduct p factors stop mid) := by
  rw [henselFactorRangeProduct]
  by_cases hmore : start < mid
  · rw [if_pos hmore]
    have hstartSize : start < factors.size := by omega
    rw [getElem!_pos factors start hstartSize]
    have hhead := henselFactor_coprime_rangeProduct p factors hpairwise start mid
      stop hmore hstop
    rw [getElem!_pos factors start hstartSize] at hhead
    exact hhead.mul_left
        (henselFactorRangeProducts_isCoprime p factors hpairwise
          (start + 1) mid stop (by omega) hmidStop hstop)
  · rw [if_neg hmore]
    exact isCoprime_one_left
termination_by mid - start
decreasing_by simp_wf; omega

/-- Number of internal nodes created by the source builder on a half-open
factor interval.  Singleton intervals are represented directly by their
parent's `g` or `h`, so only intervals of length at least two allocate nodes. -/
def henselTreeInternalNodeCount : Nat → Nat → Nat
  | start, stop =>
      if hlength : 2 ≤ stop - start then
        let mid := (start + stop) / 2
        1 + henselTreeInternalNodeCount start mid +
          henselTreeInternalNodeCount mid stop
      else 0
termination_by start stop => stop - start
decreasing_by
  · have := Generated.StrictHensel.henselTreeMidpoint_lt_stop start stop hlength
    omega
  · have := Generated.StrictHensel.henselTreeMidpoint_gt_start start stop hlength
    omega

/-- The source builder allocates one node for each non-singleton factor
interval, hence strictly fewer nodes than factors in every nonempty range. -/
theorem henselTreeInternalNodeCount_lt_length
    (start stop : Nat) (hpositive : start < stop) :
    henselTreeInternalNodeCount start stop < stop - start := by
  rw [henselTreeInternalNodeCount]
  split
  next hlength =>
    let mid := (start + stop) / 2
    have hmidLt : mid < stop := by
      exact Generated.StrictHensel.henselTreeMidpoint_lt_stop
        start stop hlength
    have hstartLtMid : start < mid := by
      exact Generated.StrictHensel.henselTreeMidpoint_gt_start
        start stop hlength
    have hleft := henselTreeInternalNodeCount_lt_length
      start mid hstartLtMid
    have hright := henselTreeInternalNodeCount_lt_length
      mid stop hmidLt
    have hleftLe :
        henselTreeInternalNodeCount start mid + 1 ≤ mid - start :=
      Nat.succ_le_iff.mpr hleft
    have hrightLe :
        henselTreeInternalNodeCount mid stop + 1 ≤ stop - mid :=
      Nat.succ_le_iff.mpr hright
    have hsplit : mid - start + (stop - mid) = stop - start := by
      omega
    apply Nat.lt_of_succ_le
    calc
      (1 + henselTreeInternalNodeCount start mid +
          henselTreeInternalNodeCount mid stop) + 1 =
          (henselTreeInternalNodeCount start mid + 1) +
            (henselTreeInternalNodeCount mid stop + 1) := by omega
      _ ≤ (mid - start) + (stop - mid) :=
        Nat.add_le_add hleftLe hrightLe
      _ = stop - start := hsplit
  next hshort =>
    simp
    omega
termination_by stop - start

/-- Canonical finite topology induced solely by the source interval split and
preorder append order.  It contains no polynomial values or expected output. -/
def henselTreeBuildTopology : Nat → Nat → Nat →
    Generated.StrictHensel.HenselLiftTree
  | start, stop, root =>
      let mid := (start + stop) / 2
      let leftCount := henselTreeInternalNodeCount start mid
      let left := if 2 ≤ mid - start then
        some (henselTreeBuildTopology start mid (root + 1))
      else none
      let right := if 2 ≤ stop - mid then
        some (henselTreeBuildTopology mid stop (root + 1 + leftCount))
      else none
      .node root left right
termination_by start stop root => stop - start
decreasing_by
  · have hlength : 2 ≤ stop - start := by omega
    have := Generated.StrictHensel.henselTreeMidpoint_lt_stop start stop hlength
    omega
  · have hlength : 2 ≤ stop - start := by omega
    have := Generated.StrictHensel.henselTreeMidpoint_gt_start start stop hlength
    omega

theorem henselTreeInternalNodeCountRawIR_eq
    (start stop : Nat) :
    Generated.StrictHensel.henselTreeInternalNodeCountRawIR start stop =
      henselTreeInternalNodeCount start stop := by
  rw [Generated.StrictHensel.henselTreeInternalNodeCountRawIR,
    henselTreeInternalNodeCount]
  split
  · dsimp only
    rw [henselTreeInternalNodeCountRawIR_eq start ((start + stop) / 2),
      henselTreeInternalNodeCountRawIR_eq ((start + stop) / 2) stop]
  · rfl
termination_by stop - start
decreasing_by all_goals omega

theorem henselTreeBuildTopologyRawIR_eq
    (start stop root : Nat) :
    Generated.StrictHensel.henselTreeBuildTopologyRawIR start stop root =
      henselTreeBuildTopology start stop root := by
  rw [Generated.StrictHensel.henselTreeBuildTopologyRawIR,
    henselTreeBuildTopology]
  rw [henselTreeInternalNodeCountRawIR_eq]
  congr 1
  · split <;> rename_i hbranch
    · congr 1
      exact henselTreeBuildTopologyRawIR_eq start ((start + stop) / 2)
        (root + 1)
    · rfl
  · split <;> rename_i hbranch
    · congr 1
      exact henselTreeBuildTopologyRawIR_eq ((start + stop) / 2) stop
        (root + 1 + henselTreeInternalNodeCount start ((start + stop) / 2))
    · rfl
termination_by stop - start
decreasing_by all_goals omega

@[simp] theorem henselTreeBuildTopology_rootIndex
    (start stop root : Nat) :
    (henselTreeBuildTopology start stop root).rootIndex = root := by
  rw [henselTreeBuildTopology]
  rfl

theorem henselTreeInternalNodeCount_eq
    (start stop : Nat) (hlength : 2 ≤ stop - start) :
    henselTreeInternalNodeCount start stop =
      1 + henselTreeInternalNodeCount start ((start + stop) / 2) +
        henselTreeInternalNodeCount ((start + stop) / 2) stop := by
  rw [henselTreeInternalNodeCount, dif_pos hlength]

theorem henselTreeBuildTopology_nodeCount
    (start stop root : Nat) (hlength : 2 ≤ stop - start) :
    (henselTreeBuildTopology start stop root).nodeCount =
      henselTreeInternalNodeCount start stop := by
  rw [henselTreeInternalNodeCount_eq start stop hlength]
  let mid := (start + stop) / 2
  have hstartMid :=
    Generated.StrictHensel.henselTreeMidpoint_gt_start start stop hlength
  have hmidStop :=
    Generated.StrictHensel.henselTreeMidpoint_lt_stop start stop hlength
  by_cases hleft : 2 ≤ mid - start
  · have hleftCount := henselTreeBuildTopology_nodeCount start mid
      (root + 1) hleft
    by_cases hright : 2 ≤ stop - mid
    · have hrightCount := henselTreeBuildTopology_nodeCount mid stop
        (root + 1 + henselTreeInternalNodeCount start mid) hright
      dsimp [mid] at hleftCount hrightCount
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright ⊢
      unfold Generated.StrictHensel.HenselLiftTree.nodeCount at hleftCount hrightCount ⊢
      simp [hleft, hright, hleftCount, hrightCount]
    · have hrightCount : henselTreeInternalNodeCount mid stop = 0 := by
        rw [henselTreeInternalNodeCount, dif_neg hright]
      dsimp [mid] at hleftCount hrightCount
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright ⊢
      unfold Generated.StrictHensel.HenselLiftTree.nodeCount at hleftCount ⊢
      simp [hleft, hright, hleftCount, hrightCount]
  · have hleftCount : henselTreeInternalNodeCount start mid = 0 := by
      rw [henselTreeInternalNodeCount, dif_neg hleft]
    by_cases hright : 2 ≤ stop - mid
    · have hrightTopologyCount := henselTreeBuildTopology_nodeCount mid stop
        (root + 1 + henselTreeInternalNodeCount start mid) hright
      dsimp [mid] at hleftCount hrightTopologyCount
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright ⊢
      unfold Generated.StrictHensel.HenselLiftTree.nodeCount at hrightTopologyCount ⊢
      rw [hleftCount] at hrightTopologyCount
      simpa [hleft, hright, hleftCount] using hrightTopologyCount
    · have hrightCount : henselTreeInternalNodeCount mid stop = 0 := by
        rw [henselTreeInternalNodeCount, dif_neg hright]
      dsimp [mid] at hleftCount hrightCount
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright ⊢
      unfold Generated.StrictHensel.HenselLiftTree.nodeCount
      simp [hleft, hright, hleftCount, hrightCount]
termination_by stop - start
decreasing_by
  · omega
  · omega
  · omega

/-- The canonical preorder topology uses each mutable-array index exactly
once, and its indices occupy the half-open block beginning at `root`.  This
is the concrete separation fact needed to compose left and right generated
Hensel traversals. -/
theorem henselTreeBuildTopology_indices_nodup_bounded
    (start stop root : Nat) (hlength : 2 ≤ stop - start) :
    let indices := henselLiftTreeIndices
      (henselTreeBuildTopology start stop root)
    indices.Nodup ∧ ∀ index ∈ indices,
      root ≤ index ∧
        index < root + henselTreeInternalNodeCount start stop := by
  let mid := (start + stop) / 2
  have hcount := henselTreeInternalNodeCount_eq start stop hlength
  have hstartMid :=
    Generated.StrictHensel.henselTreeMidpoint_gt_start start stop hlength
  have hmidStop :=
    Generated.StrictHensel.henselTreeMidpoint_lt_stop start stop hlength
  by_cases hleft : 2 ≤ mid - start
  · have hleftIH := henselTreeBuildTopology_indices_nodup_bounded start mid
      (root + 1) hleft
    by_cases hright : 2 ≤ stop - mid
    · have hrightIH := henselTreeBuildTopology_indices_nodup_bounded mid stop
        (root + 1 + henselTreeInternalNodeCount start mid) hright
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright hleftIH hrightIH hcount ⊢
      simp only [hleft, hright, ↓reduceIte, henselLiftTreeIndices]
      constructor
      · apply List.nodup_cons.mpr
        constructor
        · intro hrootMem
          rcases List.mem_append.mp hrootMem with hrootLeft | hrootRight
          · have := hleftIH.2 root hrootLeft
            omega
          · have := hrightIH.2 root hrootRight
            omega
        · exact hleftIH.1.append hrightIH.1 (by
            intro index hindexLeft hindexRight
            have hleftBound := hleftIH.2 index hindexLeft
            have hrightBound := hrightIH.2 index hindexRight
            omega)
      · intro index hindex
        rcases List.mem_cons.mp hindex with rfl | htail
        · omega
        · rcases List.mem_append.mp htail with hindexLeft | hindexRight
          · have := hleftIH.2 index hindexLeft
            omega
          · have := hrightIH.2 index hindexRight
            omega
    · have hrightCount : henselTreeInternalNodeCount mid stop = 0 := by
        rw [henselTreeInternalNodeCount, dif_neg hright]
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright hleftIH hrightCount hcount ⊢
      simp only [hleft, hright, ↓reduceIte, henselLiftTreeIndices]
      constructor
      · rw [List.nodup_cons]
        exact ⟨fun hrootMem => by
          have := hleftIH.2 root hrootMem
          omega, hleftIH.1⟩
      · intro index hindex
        rcases List.mem_cons.mp hindex with rfl | htail
        · omega
        · have := hleftIH.2 index htail
          omega
  · have hleftCount : henselTreeInternalNodeCount start mid = 0 := by
      rw [henselTreeInternalNodeCount, dif_neg hleft]
    by_cases hright : 2 ≤ stop - mid
    · have hrightIH := henselTreeBuildTopology_indices_nodup_bounded mid stop
        (root + 1 + henselTreeInternalNodeCount start mid) hright
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright hrightIH hleftCount hcount ⊢
      simp only [hleft, hright, ↓reduceIte, henselLiftTreeIndices]
      constructor
      · rw [List.nodup_cons]
        exact ⟨fun hrootMem => by
          have := hrightIH.2 root hrootMem
          omega, hrightIH.1⟩
      · intro index hindex
        rcases List.mem_cons.mp hindex with rfl | htail
        · omega
        · have := hrightIH.2 index htail
          omega
    · have hrightCount : henselTreeInternalNodeCount mid stop = 0 := by
        rw [henselTreeInternalNodeCount, dif_neg hright]
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright hleftCount hrightCount hcount ⊢
      simp only [hleft, hright, ↓reduceIte, henselLiftTreeIndices]
      constructor
      · simp
      · intro index hindex
        have hindexEq : index = root := by simpa using hindex
        rw [hindexEq]
        omega
termination_by stop - start
decreasing_by all_goals omega

/-- Conversely, every index in the exact contiguous allocation block appears
in the source-derived preorder topology. -/
theorem henselTreeBuildTopology_indices_complete
    (start stop root : Nat) (hlength : 2 ≤ stop - start) :
    ∀ index, root ≤ index →
      index < root + henselTreeInternalNodeCount start stop →
      index ∈ henselLiftTreeIndices
        (henselTreeBuildTopology start stop root) := by
  let mid := (start + stop) / 2
  have hcount := henselTreeInternalNodeCount_eq start stop hlength
  have hstartMid :=
    Generated.StrictHensel.henselTreeMidpoint_gt_start start stop hlength
  have hmidStop :=
    Generated.StrictHensel.henselTreeMidpoint_lt_stop start stop hlength
  by_cases hleft : 2 ≤ mid - start
  · have hleftIH := henselTreeBuildTopology_indices_complete start mid
      (root + 1) hleft
    by_cases hright : 2 ≤ stop - mid
    · have hrightIH := henselTreeBuildTopology_indices_complete mid stop
        (root + 1 + henselTreeInternalNodeCount start mid) hright
      intro index hlower hupper
      rw [hcount] at hupper
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright hleftIH hrightIH hcount hupper ⊢
      simp only [hleft, hright, ↓reduceIte, henselLiftTreeIndices,
        List.mem_cons, List.mem_append]
      by_cases hroot : index = root
      · exact Or.inl (Or.inl hroot)
      ·
        by_cases hleftIndex :
            index < root + 1 + henselTreeInternalNodeCount start mid
        · exact Or.inl (Or.inr (hleftIH index (by omega) hleftIndex))
        · have hrightUpper : index <
              root + 1 + henselTreeInternalNodeCount start mid +
                henselTreeInternalNodeCount mid stop := by
              simpa [Nat.add_assoc] using hupper
          exact Or.inr (hrightIH index (Nat.le_of_not_gt hleftIndex)
            hrightUpper)
    · have hrightCount : henselTreeInternalNodeCount mid stop = 0 := by
        rw [henselTreeInternalNodeCount, dif_neg hright]
      intro index hlower hupper
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright hleftIH hrightCount hcount hupper ⊢
      simp only [hleft, hright, ↓reduceIte, henselLiftTreeIndices,
        List.mem_cons]
      by_cases hroot : index = root
      · exact Or.inl hroot
      · exact Or.inr (hleftIH index (by omega) (by omega))
  · have hleftCount : henselTreeInternalNodeCount start mid = 0 := by
      rw [henselTreeInternalNodeCount, dif_neg hleft]
    by_cases hright : 2 ≤ stop - mid
    · have hrightIH := henselTreeBuildTopology_indices_complete mid stop
        (root + 1 + henselTreeInternalNodeCount start mid) hright
      intro index hlower hupper
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright hrightIH hleftCount hcount hupper ⊢
      simp only [hleft, hright, ↓reduceIte, henselLiftTreeIndices,
        List.mem_cons]
      by_cases hroot : index = root
      · exact Or.inl hroot
      · exact Or.inr (hrightIH index (by omega) (by omega))
    · have hrightCount : henselTreeInternalNodeCount mid stop = 0 := by
        rw [henselTreeInternalNodeCount, dif_neg hright]
      intro index hlower hupper
      rw [henselTreeBuildTopology]
      dsimp [mid] at hleft hright hleftCount hrightCount hcount hupper ⊢
      simp only [hleft, hright, ↓reduceIte, henselLiftTreeIndices,
        List.mem_singleton]
      omega
termination_by stop - start
decreasing_by all_goals omega

theorem nat_toUInt32_toInt32_toInt_eq (n : Nat) (hbound : n < 2 ^ 31) :
    n.toUInt32.toInt32.toInt = (n : Int) := by
  change (Int32.ofNat n).toInt = (n : Int)
  exact Int32.toInt_ofNat_of_lt hbound

/-- Exact raw pointer values installed at one node by the source preorder
builder, before interpreting their signed integer representation. -/
def HenselTreeNodeRawTopologyMatches (start stop parent : Nat)
    (node : HenselNode) : Prop :=
  let mid := (start + stop) / 2
  node.left =
      (if 2 ≤ mid - start then (parent + 1).toUInt32.toInt32 else -1) ∧
  node.right =
      (if 2 ≤ stop - mid then
        (parent + 1 + henselTreeInternalNodeCount start mid).toUInt32.toInt32
      else -1)

theorem HenselTreeNodeRawTopologyMatches.liftChildMatches
    {start stop parent : Nat} {node : HenselNode}
    (hlength : 2 ≤ stop - start)
    (hraw : HenselTreeNodeRawTopologyMatches start stop parent node)
    (hbound : parent + henselTreeInternalNodeCount start stop < 2 ^ 31) :
    let tree := henselTreeBuildTopology start stop parent
    liftChildMatches node.left (match tree with | .node _ left _ => left) ∧
    liftChildMatches node.right (match tree with | .node _ _ right => right) := by
  let mid := (start + stop) / 2
  have hcount := henselTreeInternalNodeCount_eq start stop hlength
  simp only [HenselTreeNodeRawTopologyMatches] at hraw
  rw [henselTreeBuildTopology]
  dsimp only
  by_cases hleft : 2 ≤ mid - start
  · have hleftPositive : 0 < henselTreeInternalNodeCount start mid := by
      rw [henselTreeInternalNodeCount_eq start mid hleft]
      omega
    by_cases hright : 2 ≤ stop - mid
    · have hrightPositive : 0 < henselTreeInternalNodeCount mid stop := by
        rw [henselTreeInternalNodeCount_eq mid stop hright]
        omega
      dsimp [mid] at hleft hright hraw ⊢
      rw [if_pos hleft, if_pos hright] at hraw ⊢
      constructor
      · rw [hraw.1]
        change (parent + 1).toUInt32.toInt32.toInt = _
        rw [henselTreeBuildTopology_rootIndex,
          nat_toUInt32_toInt32_toInt_eq]
        omega
      · rw [hraw.2]
        change (parent + 1 + henselTreeInternalNodeCount start
          ((start + stop) / 2)).toUInt32.toInt32.toInt = _
        rw [henselTreeBuildTopology_rootIndex,
          nat_toUInt32_toInt32_toInt_eq]
        dsimp [mid] at hcount hbound ⊢
        omega
    · dsimp [mid] at hleft hright hraw ⊢
      rw [if_pos hleft, if_neg hright] at hraw ⊢
      constructor
      · rw [hraw.1]
        change (parent + 1).toUInt32.toInt32.toInt = _
        rw [henselTreeBuildTopology_rootIndex,
          nat_toUInt32_toInt32_toInt_eq]
        dsimp [mid] at hcount hbound ⊢
        omega
      · exact hraw.2
  · by_cases hright : 2 ≤ stop - mid
    · have hrightPositive : 0 < henselTreeInternalNodeCount mid stop := by
        rw [henselTreeInternalNodeCount_eq mid stop hright]
        omega
      dsimp [mid] at hleft hright hraw ⊢
      rw [if_neg hleft, if_pos hright] at hraw ⊢
      constructor
      · exact hraw.1
      · rw [hraw.2]
        change (parent + 1 + henselTreeInternalNodeCount start
          ((start + stop) / 2)).toUInt32.toInt32.toInt = _
        rw [henselTreeBuildTopology_rootIndex,
          nat_toUInt32_toInt32_toInt_eq]
        dsimp [mid] at hcount hbound ⊢
        omega
    · dsimp [mid] at hleft hright hraw ⊢
      rw [if_neg hleft, if_neg hright] at hraw ⊢
      exact hraw

/-- Mathematical content stored at one freshly constructed tree node before
pairwise coprimality specializes its gcd to one. -/
noncomputable def HenselTreeNodeGCDInvariant (p : Nat) [Fact (Nat.Prime p)]
    (factors : Array SparsePolyZp) (start stop : Nat)
    (node : HenselNode) : Prop :=
  let mid := (start + stop) / 2
  let left := henselFactorRangeProduct p factors mid start
  let right := henselFactorRangeProduct p factors stop mid
  toPolyMod p node.g = left ∧
  toPolyMod p node.h = right ∧
  toPolyMod p node.s * left + toPolyMod p node.t * right =
      GCDMonoid.gcd left right ∧
  (GCDMonoid.gcd left right).Monic

/-- Initial Hensel invariant at a tree node.  Unlike the gcd form above this
is the exact certificate consumed by the later lifting pass. -/
noncomputable def HenselTreeNodeInitialInvariant (p : Nat)
    (factors : Array SparsePolyZp) (start stop : Nat)
    (node : HenselNode) : Prop :=
  let mid := (start + stop) / 2
  let left := henselFactorRangeProduct p factors mid start
  let right := henselFactorRangeProduct p factors stop mid
  toPolyMod p node.g = left ∧
  toPolyMod p node.h = right ∧
  toPolyMod p node.s * left + toPolyMod p node.t * right = 1

theorem sparsePolyZpToPoly_ne_zero_of_canonical_nonempty
    (p : Nat) [Fact (Nat.Prime p)] (f : SparsePolyZp)
    (hcanonical : CLPoly.Math.SparsePolyZp.Canonical p f)
    (hnonempty : 0 < f.size) :
    CLPoly.Math.SparsePolyZp.toPoly p f ≠ 0 := by
  intro hzero
  have hdegree :=
    Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
      p f hcanonical hnonempty
  rw [hzero, Polynomial.degree_zero] at hdegree
  simp at hdegree

/-- The constructor stores the leading degree plus one in a machine word.
Every prefix encountered by the product loops divides the full product. -/
def TreeProductFits (p : Nat) (factors : Array SparsePolyZp) : Prop :=
  (factors.toList.map (CLPoly.Math.SparsePolyZp.toPoly p)).prod.natDegree + 1 < 2 ^ 63

private theorem range_eq_list (p : Nat) (factors : Array SparsePolyZp) (stop start : Nat) :
    henselFactorRangeProduct p factors stop start =
      ((henselFactorRangeList factors stop start).map (CLPoly.Math.SparsePolyZp.toPoly p)).prod := by
  rw [henselFactorRangeProduct, henselFactorRangeList]
  split
  next h => simp only [if_pos h, List.map_cons, List.prod_cons,
    range_eq_list p factors stop (start + 1)]
  next h => simp [h]
termination_by stop - start
decreasing_by omega

theorem range_dvd_product (p : Nat) (factors : Array SparsePolyZp)
    (start stop : Nat) (h : start ≤ stop) (hs : stop ≤ factors.size) :
    henselFactorRangeProduct p factors stop start ∣
      (factors.toList.map (CLPoly.Math.SparsePolyZp.toPoly p)).prod := by
  rw [range_eq_list, ← henselFactorRangeList_full factors,
    henselFactorRangeList_split factors 0 start _ (Nat.zero_le _) (h.trans hs),
    henselFactorRangeList_split factors start stop _ h hs,
    List.map_append, List.map_append, List.prod_append, List.prod_append]
  exact dvd_mul_of_dvd_right (dvd_mul_right _ _) _

private theorem lengthFits_of_dvd (p : Nat) [Fact (Nat.Prime p)]
    (a : SparsePolyZp) (ha : CLPoly.Math.SparsePolyZp.Canonical p a)
    (hne : 0 < a.size) (g : Polynomial (ZMod p)) (hg : g ≠ 0)
    (hfit : g.natDegree + 1 < 2 ^ 63)
    (hd : CLPoly.Math.SparsePolyZp.toPoly p a ∣ g) :
    StrictDDF.LengthFits a := by
  have h := StrictDDF.canonical_term_degree_le_natDegree p a ha a[0]
    (Array.getElem_mem_toList hne)
  have hl := h.trans (Polynomial.natDegree_le_of_dvd hd hg)
  unfold StrictDDF.LengthFits CLPoly.Impl.StrictPolynomialGCDRefinement.sparseDenseLength
  rw [dif_pos hne]
  exact lt_of_le_of_lt (Nat.add_le_add_right hl 1) hfit

private theorem strictHenselTreeProductLoopRawIR_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hfit : TreeProductFits this._p.toNat factors)
    (hfull : (factors.toList.map (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat)).prod ≠ 0)
    (stop : Nat) (hstop : stop ≤ factors.size) :
    ∀ index product,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat product →
      0 < product.size →
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat product *
        henselFactorRangeProduct this._p.toNat factors stop index ∣
        (factors.toList.map (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat)).prod →
      ∃ output,
        Generated.StrictHensel.henselTreeProductLoopRawIR
            (strictHenselTreeBuildRawOps this mulProvider) factors stop index
            product = .ok output ∧
        CLPoly.Math.SparsePolyZp.Canonical this._p.toNat output ∧
        0 < output.size ∧
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output =
          CLPoly.Math.SparsePolyZp.toPoly this._p.toNat product *
            henselFactorRangeProduct this._p.toNat factors stop index := by
  intro index product hproduct hproductNonempty hdvd
  rw [Generated.StrictHensel.henselTreeProductLoopRawIR]
  rw [henselFactorRangeProduct]
  by_cases hmore : index < stop
  · rw [dif_pos hmore]
    have hindex : index < factors.size := lt_of_lt_of_le hmore hstop
    rw [getElem!_pos factors index hindex]
    have hget : factors[index]? = some factors[index] :=
      Array.getElem?_eq_getElem hindex
    rw [hget]
    have hfactorMem : factors[index] ∈ factors.toList :=
      Array.getElem_mem_toList hindex
    rw [henselFactorRangeProduct, if_pos hmore, getElem!_pos factors index hindex] at hdvd
    have hl := lengthFits_of_dvd this._p.toNat product hproduct hproductNonempty _
      hfull hfit ((dvd_mul_right _ _).trans hdvd)
    have hr := lengthFits_of_dvd this._p.toNat factors[index] (hfactors _ hfactorMem)
      (hfactorsNonempty _ hfactorMem) _ hfull hfit
      ((dvd_mul_of_dvd_right (dvd_mul_right _ _) _).trans hdvd)
    have hproductPolyNonzero :=
      sparsePolyZpToPoly_ne_zero_of_canonical_nonempty this._p.toNat product
        hproduct hproductNonempty
    have hfactorPolyNonzero :=
      sparsePolyZpToPoly_ne_zero_of_canonical_nonempty this._p.toNat
        factors[index] (hfactors factors[index] hfactorMem)
        (hfactorsNonempty factors[index] hfactorMem)
    -- The next prefix still divides the nonzero full product. A bound on
    -- each operand alone would not bound their sum of degrees.
    have hnextDvd : CLPoly.Math.SparsePolyZp.toPoly this._p.toNat product *
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat factors[index] ∣
        (factors.toList.map (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat)).prod := by
      rw [← mul_assoc] at hdvd
      exact (dvd_mul_right _ _).trans hdvd
    have hdeg := Polynomial.natDegree_le_of_dvd hnextDvd hfull
    rw [Polynomial.natDegree_mul hproductPolyNonzero hfactorPolyNonzero] at hdeg
    have hprod : CLPoly.Impl.StrictPolynomialGCDRefinement.sparseDenseLength product +
        CLPoly.Impl.StrictPolynomialGCDRefinement.sparseDenseLength factors[index] - 1 <
          2 ^ 63 := by
      have hn := hfactorsNonempty _ hfactorMem
      have ha := StrictDDF.canonical_term_degree_le_natDegree _ product hproduct
        product[0] (Array.getElem_mem_toList hproductNonempty)
      have hb := StrictDDF.canonical_term_degree_le_natDegree _ factors[index]
        (hfactors _ hfactorMem) factors[index][0] (Array.getElem_mem_toList hn)
      unfold CLPoly.Impl.StrictPolynomialGCDRefinement.sparseDenseLength
      rw [dif_pos hproductNonempty, dif_pos hn]
      unfold TreeProductFits at hfit
      omega
    rcases StrictDDF.strictMulIR_refines_mul this hcfg product factors[index]
        mulProvider hl hr hprod hproduct (hfactors factors[index] hfactorMem) with
      ⟨next, hnextRun, hnextCanonical, hnextPoly⟩
    have hnextPolyNonzero :
        CLPoly.Math.SparsePolyZp.toPoly this._p.toNat next ≠ 0 := by
      rw [hnextPoly]
      exact mul_ne_zero hproductPolyNonzero hfactorPolyNonzero
    have hnextNonempty : 0 < next.size := by
      by_contra hnot
      have hsize : next.size = 0 := Nat.eq_zero_of_not_pos hnot
      have hempty : next = #[] := Array.size_eq_zero_iff.mp hsize
      subst next
      exact hnextPolyNonzero
        (CLPoly.Math.SparsePolyZp.toPoly_empty this._p.toNat)
    simp only [strictHenselTreeBuildRawOps, hnextRun, bind, Except.bind]
    rcases strictHenselTreeProductLoopRawIR_refines this hcfg mulProvider
        factors hfactors hfactorsNonempty hfit hfull stop hstop (index + 1) next
        hnextCanonical hnextNonempty (by rw [hnextPoly, mul_assoc]; exact hdvd) with
      ⟨output, houtputRun, houtputCanonical, houtputNonempty, houtputPoly⟩
    refine ⟨output, houtputRun, houtputCanonical, houtputNonempty, ?_⟩
    rw [houtputPoly, hnextPoly]
    rw [if_pos hmore]
    ring
  · rw [dif_neg hmore]
    exact ⟨product, rfl, hproduct, hproductNonempty, by
      rw [if_neg hmore]
      ring⟩
termination_by index product _ _ _ => stop - index
decreasing_by simp_wf; omega

/-- Total semantic contract for each of the two actual factor-product loops
used by the Hensel tree builder. -/
theorem strictHenselTreeProductRangeRawIR_refines
    (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (hcfg : CLPoly.Impl.StrictWordArithmetic.DensePreinvConfigured this)
    (mulProvider : StrictDDF.RawMulWorkspaceProvider this)
    (factors : Array SparsePolyZp)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat factor)
    (hfactorsNonempty : ∀ factor ∈ factors.toList, 0 < factor.size)
    (hfit : TreeProductFits this._p.toNat factors)
    (start stop : Nat) (hnonempty : start < stop)
    (hstop : stop ≤ factors.size) :
    ∃ output,
      Generated.StrictHensel.henselTreeProductRangeRawIR
          (strictHenselTreeBuildRawOps this mulProvider) factors start stop =
        .ok output ∧
      CLPoly.Math.SparsePolyZp.Canonical this._p.toNat output ∧
      0 < output.size ∧
      CLPoly.Math.SparsePolyZp.toPoly this._p.toNat output =
        henselFactorRangeProduct this._p.toNat factors stop start := by
  have hstart : start < factors.size := lt_of_lt_of_le hnonempty hstop
  have hget : factors[start]? = some factors[start] :=
    Array.getElem?_eq_getElem hstart
  have hfirstCanonical := hfactors factors[start]
    (Array.getElem_mem_toList hstart)
  have hfull : (factors.toList.map (CLPoly.Math.SparsePolyZp.toPoly this._p.toNat)).prod ≠ 0 := by
    apply List.prod_ne_zero
    intro hz
    obtain ⟨x, hx, hzero⟩ := List.mem_map.mp hz
    exact sparsePolyZpToPoly_ne_zero_of_canonical_nonempty _ x
      (hfactors _ hx) (hfactorsNonempty _ hx) hzero
  have hdvd := range_dvd_product this._p.toNat factors start stop hnonempty.le hstop
  rw [henselFactorRangeProduct, if_pos hnonempty, getElem!_pos factors start hstart] at hdvd
  rcases strictHenselTreeProductLoopRawIR_refines this hcfg mulProvider
      factors hfactors hfactorsNonempty hfit hfull stop hstop (start + 1)
      factors[start] hfirstCanonical
      (hfactorsNonempty factors[start] (Array.getElem_mem_toList hstart)) hdvd with
    ⟨output, hrun, hcanonical, houtputNonempty, hpoly⟩
  refine ⟨output, ?_, hcanonical, houtputNonempty, ?_⟩
  · simp [Generated.StrictHensel.henselTreeProductRangeRawIR, hnonempty,
      hget, hrun]
  · rw [henselFactorRangeProduct, if_pos hnonempty, hpoly]
    rw [getElem!_pos factors start hstart]

theorem henselTreeSetNodeRawIR_succeeds
    (nodes : Array HenselNode) (index : Nat)
    (update : HenselNode → HenselNode) (hindex : index < nodes.size) :
    ∃ output,
      Generated.StrictHensel.henselTreeSetNodeRawIR nodes index update =
        .ok output ∧
      output.size = nodes.size := by
  refine ⟨nodes.set! index (update nodes[index]), ?_, by simp⟩
  simp [Generated.StrictHensel.henselTreeSetNodeRawIR,
    Array.getElem?_eq_getElem hindex]

/-- A checked node update has the ordinary array-frame behavior: it changes
the selected element exactly as requested and leaves every other element
unchanged. -/
theorem henselTreeSetNodeRawIR_frame
    (nodes : Array HenselNode) (index : Nat)
    (update : HenselNode → HenselNode) (hindex : index < nodes.size) :
    ∃ output,
      Generated.StrictHensel.henselTreeSetNodeRawIR nodes index update =
        .ok output ∧
      output.size = nodes.size ∧
      ∃ houtput : index < output.size,
      getElem output index houtput = update nodes[index] ∧
      ∀ other, ∀ hother : other < nodes.size, other ≠ index →
        ∀ hotherOutput : other < output.size,
        getElem output other hotherOutput = getElem nodes other hother := by
  let output := nodes.set! index (update nodes[index])
  have hsize : output.size = nodes.size := by simp [output]
  have houtput : index < output.size := by omega
  refine ⟨output, ?_, hsize, houtput, ?_, ?_⟩
  · simp [Generated.StrictHensel.henselTreeSetNodeRawIR,
      Array.getElem?_eq_getElem hindex, output]
  · simp [output]
  · intro other hother hne hotherOutput
    have hset := Array.getElem_setIfInBounds_ne
      (xs := nodes) (i := index) (j := other)
      (a := update nodes[index]) hother hne.symm
    simpa [output] using hset

theorem henselTreeStoreNodeRawIR_succeeds
    (nodes : Array HenselNode) (index : Nat)
    (g h s t : SparsePolyZp) (start stop : Nat)
    (hindex : index < nodes.size) :
    ∃ output,
      Generated.StrictHensel.henselTreeStoreNodeRawIR nodes index g h s t
          start stop = .ok output ∧
      output.size = nodes.size := by
  rcases henselTreeSetNodeRawIR_succeeds nodes index
      (fun node => { node with g :=
        Generated.StrictHensel.henselTreeZpToZZIR g }) hindex with
    ⟨nodes1, hnodes1, hsize1⟩
  have hindex1 : index < nodes1.size := by omega
  rcases henselTreeSetNodeRawIR_succeeds nodes1 index
      (fun node => { node with h :=
        Generated.StrictHensel.henselTreeZpToZZIR h }) hindex1 with
    ⟨nodes2, hnodes2, hsize2⟩
  have hindex2 : index < nodes2.size := by omega
  rcases henselTreeSetNodeRawIR_succeeds nodes2 index
      (fun node => { node with s :=
        Generated.StrictHensel.henselTreeZpToZZIR s }) hindex2 with
    ⟨nodes3, hnodes3, hsize3⟩
  have hindex3 : index < nodes3.size := by omega
  rcases henselTreeSetNodeRawIR_succeeds nodes3 index
      (fun node => { node with t :=
        Generated.StrictHensel.henselTreeZpToZZIR t }) hindex3 with
    ⟨nodes4, hnodes4, hsize4⟩
  have hindex4 : index < nodes4.size := by omega
  rcases henselTreeSetNodeRawIR_succeeds nodes4 index
      (fun node => { node with leaf_start := start.toUInt32.toInt32 })
      hindex4 with ⟨nodes5, hnodes5, hsize5⟩
  have hindex5 : index < nodes5.size := by omega
  rcases henselTreeSetNodeRawIR_succeeds nodes5 index
      (fun node => { node with leaf_end := stop.toUInt32.toInt32 })
      hindex5 with ⟨output, houtput, hsize6⟩
  refine ⟨output, ?_, by omega⟩
  simp only [Generated.StrictHensel.henselTreeStoreNodeRawIR, hnodes1,
    hnodes2, hnodes3, hnodes4, hnodes5, houtput, bind, Except.bind]

/-- The six stores affect no array entry other than the selected node. -/
theorem henselTreeStoreNodeRawIR_frame
    (nodes : Array HenselNode) (index : Nat)
    (g h s t : SparsePolyZp) (start stop : Nat)
    (hindex : index < nodes.size) :
    ∃ output,
      Generated.StrictHensel.henselTreeStoreNodeRawIR nodes index g h s t
          start stop = .ok output ∧
      output.size = nodes.size ∧
      ∀ other, ∀ hother : other < nodes.size, other ≠ index →
        ∀ hotherOutput : other < output.size,
        getElem output other hotherOutput = getElem nodes other hother := by
  rcases henselTreeSetNodeRawIR_frame nodes index
      (fun node => { node with g :=
        Generated.StrictHensel.henselTreeZpToZZIR g }) hindex with
    ⟨nodes1, hrun1, hsize1, hindex1, _, hframe1⟩
  rcases henselTreeSetNodeRawIR_frame nodes1 index
      (fun node => { node with h :=
        Generated.StrictHensel.henselTreeZpToZZIR h }) hindex1 with
    ⟨nodes2, hrun2, hsize2, hindex2, _, hframe2⟩
  rcases henselTreeSetNodeRawIR_frame nodes2 index
      (fun node => { node with s :=
        Generated.StrictHensel.henselTreeZpToZZIR s }) hindex2 with
    ⟨nodes3, hrun3, hsize3, hindex3, _, hframe3⟩
  rcases henselTreeSetNodeRawIR_frame nodes3 index
      (fun node => { node with t :=
        Generated.StrictHensel.henselTreeZpToZZIR t }) hindex3 with
    ⟨nodes4, hrun4, hsize4, hindex4, _, hframe4⟩
  rcases henselTreeSetNodeRawIR_frame nodes4 index
      (fun node => { node with leaf_start := start.toUInt32.toInt32 })
      hindex4 with
    ⟨nodes5, hrun5, hsize5, hindex5, _, hframe5⟩
  rcases henselTreeSetNodeRawIR_frame nodes5 index
      (fun node => { node with leaf_end := stop.toUInt32.toInt32 })
      hindex5 with
    ⟨output, hrun6, hsize6, _, _, hframe6⟩
  refine ⟨output, ?_, by omega, ?_⟩
  · simp only [Generated.StrictHensel.henselTreeStoreNodeRawIR, hrun1,
      hrun2, hrun3, hrun4, hrun5, hrun6, bind, Except.bind]
  intro other hother hne hotherOutput
  have hother1 : other < nodes1.size := by omega
  have hother2 : other < nodes2.size := by omega
  have hother3 : other < nodes3.size := by omega
  have hother4 : other < nodes4.size := by omega
  have hother5 : other < nodes5.size := by omega
  calc
    getElem output other hotherOutput = getElem nodes5 other hother5 :=
      hframe6 other hother5 hne hotherOutput
    _ = getElem nodes4 other hother4 := hframe5 other hother4 hne hother5
    _ = getElem nodes3 other hother3 := hframe4 other hother3 hne hother4
    _ = getElem nodes2 other hother2 := hframe3 other hother2 hne hother3
    _ = getElem nodes1 other hother1 := hframe2 other hother1 hne hother2
    _ = getElem nodes other hother := hframe1 other hother hne hother1

/-- Exact semantic effect of the six checked writes at a tree node. -/
theorem henselTreeStoreNodeRawIR_refines
    (nodes : Array HenselNode) (index : Nat)
    (g h s t : SparsePolyZp) (start stop : Nat)
    (hindex : index < nodes.size) :
    ∃ output,
      Generated.StrictHensel.henselTreeStoreNodeRawIR nodes index g h s t
          start stop = .ok output ∧
      output.size = nodes.size ∧
      ∃ houtput : index < output.size,
      (getElem output index houtput).g =
          Generated.StrictHensel.henselTreeZpToZZIR g ∧
      (getElem output index houtput).h =
          Generated.StrictHensel.henselTreeZpToZZIR h ∧
      (getElem output index houtput).s =
          Generated.StrictHensel.henselTreeZpToZZIR s ∧
      (getElem output index houtput).t =
          Generated.StrictHensel.henselTreeZpToZZIR t ∧
      (getElem output index houtput).leaf_start = start.toUInt32.toInt32 ∧
      (getElem output index houtput).leaf_end = stop.toUInt32.toInt32 := by
  rcases henselTreeSetNodeRawIR_frame nodes index
      (fun node => { node with g :=
        Generated.StrictHensel.henselTreeZpToZZIR g }) hindex with
    ⟨nodes1, hrun1, hsize1, hindex1, hselected1, _⟩
  rcases henselTreeSetNodeRawIR_frame nodes1 index
      (fun node => { node with h :=
        Generated.StrictHensel.henselTreeZpToZZIR h }) hindex1 with
    ⟨nodes2, hrun2, hsize2, hindex2, hselected2, _⟩
  rcases henselTreeSetNodeRawIR_frame nodes2 index
      (fun node => { node with s :=
        Generated.StrictHensel.henselTreeZpToZZIR s }) hindex2 with
    ⟨nodes3, hrun3, hsize3, hindex3, hselected3, _⟩
  rcases henselTreeSetNodeRawIR_frame nodes3 index
      (fun node => { node with t :=
        Generated.StrictHensel.henselTreeZpToZZIR t }) hindex3 with
    ⟨nodes4, hrun4, hsize4, hindex4, hselected4, _⟩
  rcases henselTreeSetNodeRawIR_frame nodes4 index
      (fun node => { node with leaf_start := start.toUInt32.toInt32 })
      hindex4 with
    ⟨nodes5, hrun5, hsize5, hindex5, hselected5, _⟩
  rcases henselTreeSetNodeRawIR_frame nodes5 index
      (fun node => { node with leaf_end := stop.toUInt32.toInt32 })
      hindex5 with
    ⟨output, hrun6, hsize6, houtput, hselected6, _⟩
  refine ⟨output, ?_, by omega, houtput, ?_⟩
  · simp only [Generated.StrictHensel.henselTreeStoreNodeRawIR, hrun1,
      hrun2, hrun3, hrun4, hrun5, hrun6, bind, Except.bind]
  simp [hselected6, hselected5, hselected4, hselected3, hselected2,
    hselected1]

/-- The six checked writes of the concrete tree builder store canonical
integer `g`/`h` fields whenever their generated finite-field sources are
canonical. -/
theorem henselTreeStoreNodeRawIR_canonical
    (p : Nat) (nodes : Array HenselNode) (index : Nat)
    (g h s t : SparsePolyZp) (start stop : Nat)
    (hindex : index < nodes.size)
    (hgCanonical : CLPoly.Math.SparsePolyZp.Canonical p g)
    (hhCanonical : CLPoly.Math.SparsePolyZp.Canonical p h) :
    ∃ output,
      Generated.StrictHensel.henselTreeStoreNodeRawIR nodes index g h s t
          start stop = .ok output ∧
      output.size = nodes.size ∧
      ∃ houtput : index < output.size,
        HenselNodeCanonical (getElem output index houtput) := by
  rcases henselTreeStoreNodeRawIR_refines nodes index g h s t start stop
      hindex with
    ⟨output, hrun, hsize, houtput, houtputG, houtputH, _⟩
  refine ⟨output, hrun, hsize, houtput, ?_⟩
  unfold HenselNodeCanonical
  rw [houtputG, houtputH]
  exact ⟨henselTreeZpToZZIR_canonical p g hgCanonical,
    henselTreeZpToZZIR_canonical p h hhCanonical⟩

/-- The actual six-write builder store exposes both canonicality and the
literal coefficient-one head of its converted right interval product. -/
theorem henselTreeStoreNodeRawIR_canonical_oneHead
    (p : Nat) [Fact (Nat.Prime p)] (nodes : Array HenselNode) (index : Nat)
    (g h s t : SparsePolyZp) (start stop : Nat)
    (hindex : index < nodes.size)
    (hgCanonical : CLPoly.Math.SparsePolyZp.Canonical p g)
    (hhCanonical : CLPoly.Math.SparsePolyZp.Canonical p h)
    (hgNonempty : 0 < g.size)
    (hgMonic : 0 < start → (CLPoly.Math.SparsePolyZp.toPoly p g).Monic)
    (hhNonempty : 0 < h.size)
    (hhMonic : (CLPoly.Math.SparsePolyZp.toPoly p h).Monic) :
    ∃ output,
      Generated.StrictHensel.henselTreeStoreNodeRawIR nodes index g h s t
          start stop = .ok output ∧
      output.size = nodes.size ∧
      ∃ houtput : index < output.size,
        HenselNodeCanonical (getElem output index houtput) ∧
        (0 < start → HasPhysicalOneHead (getElem output index houtput).g) ∧
        HasPhysicalOneHead (getElem output index houtput).h := by
  rcases henselTreeStoreNodeRawIR_refines nodes index g h s t start stop
      hindex with
    ⟨output, hrun, hsize, houtput, houtputG, houtputH, _⟩
  refine ⟨output, hrun, hsize, houtput, ?_, ?_, ?_⟩
  · unfold HenselNodeCanonical
    rw [houtputG, houtputH]
    exact ⟨henselTreeZpToZZIR_canonical p g hgCanonical,
      henselTreeZpToZZIR_canonical p h hhCanonical⟩
  · rw [houtputG]
    intro hstart
    exact henselTreeZpToZZIR_hasPhysicalOneHead_of_monic p g hgCanonical
      hgNonempty (hgMonic hstart)
  · rw [houtputH]
    exact henselTreeZpToZZIR_hasPhysicalOneHead_of_monic p h hhCanonical
      hhNonempty hhMonic

/-- Storing the two concrete range products and the concrete EEA result
establishes the node's exact gcd semantics. -/
theorem henselTreeStoreNodeRawIR_refines_gcd
    (p : Nat) [Fact (Nat.Prime p)] (factors : Array SparsePolyZp)
    (nodes : Array HenselNode)
    (index start stop : Nat) (g h gcd s t : SparsePolyZp)
    (hindex : index < nodes.size)
    (hg : CLPoly.Math.SparsePolyZp.toPoly p g =
      henselFactorRangeProduct p factors ((start + stop) / 2) start)
    (hh : CLPoly.Math.SparsePolyZp.toPoly p h =
      henselFactorRangeProduct p factors stop ((start + stop) / 2))
    (hbezout : CLPoly.Math.SparsePolyZp.toPoly p gcd =
      CLPoly.Math.SparsePolyZp.toPoly p s *
          CLPoly.Math.SparsePolyZp.toPoly p g +
        CLPoly.Math.SparsePolyZp.toPoly p t *
          CLPoly.Math.SparsePolyZp.toPoly p h)
    (hmonic : (CLPoly.Math.SparsePolyZp.toPoly p gcd).Monic)
    (hgcd : CLPoly.Math.SparsePolyZp.toPoly p gcd =
      GCDMonoid.gcd (CLPoly.Math.SparsePolyZp.toPoly p g)
        (CLPoly.Math.SparsePolyZp.toPoly p h)) :
    ∃ output,
      Generated.StrictHensel.henselTreeStoreNodeRawIR nodes index g h s t
          start stop = .ok output ∧
      ∃ houtput : index < output.size,
      output.size = nodes.size ∧
      HenselTreeNodeGCDInvariant p factors start stop
        (getElem output index houtput) := by
  rcases henselTreeStoreNodeRawIR_refines nodes index g h s t start stop
      hindex with
    ⟨output, hrun, hsize, houtput, houtputG, houtputH, houtputS, houtputT,
      houtputStart, houtputStop⟩
  refine ⟨output, hrun, houtput, hsize, ?_⟩
  simp only [HenselTreeNodeGCDInvariant]
  rw [houtputG, houtputH, houtputS, houtputT,
    henselTreeZpToZZIR_toPolyMod, henselTreeZpToZZIR_toPolyMod,
    henselTreeZpToZZIR_toPolyMod, henselTreeZpToZZIR_toPolyMod]
  refine ⟨hg, hh, ?_, ?_⟩
  · rw [← hg, ← hh, ← hgcd, hbezout]
  · rw [← hg, ← hh, ← hgcd]
    exact hmonic

/-- When the two interval products are coprime, the same concrete EEA write
establishes the exact unit Bézout certificate required by Hensel lifting. -/
theorem henselTreeStoreNodeRawIR_refines_initial
    (p : Nat) [Fact (Nat.Prime p)] (factors : Array SparsePolyZp)
    (nodes : Array HenselNode)
    (index start stop : Nat) (g h gcd s t : SparsePolyZp)
    (hindex : index < nodes.size)
    (hg : CLPoly.Math.SparsePolyZp.toPoly p g =
      henselFactorRangeProduct p factors ((start + stop) / 2) start)
    (hh : CLPoly.Math.SparsePolyZp.toPoly p h =
      henselFactorRangeProduct p factors stop ((start + stop) / 2))
    (hbezout : CLPoly.Math.SparsePolyZp.toPoly p gcd =
      CLPoly.Math.SparsePolyZp.toPoly p s *
          CLPoly.Math.SparsePolyZp.toPoly p g +
        CLPoly.Math.SparsePolyZp.toPoly p t *
          CLPoly.Math.SparsePolyZp.toPoly p h)
    (hmonic : (CLPoly.Math.SparsePolyZp.toPoly p gcd).Monic)
    (hgcd : CLPoly.Math.SparsePolyZp.toPoly p gcd =
      GCDMonoid.gcd (CLPoly.Math.SparsePolyZp.toPoly p g)
        (CLPoly.Math.SparsePolyZp.toPoly p h))
    (hcoprime : IsCoprime
      (henselFactorRangeProduct p factors ((start + stop) / 2) start)
      (henselFactorRangeProduct p factors stop ((start + stop) / 2))) :
    ∃ output,
      Generated.StrictHensel.henselTreeStoreNodeRawIR nodes index g h s t
          start stop = .ok output ∧
      ∃ houtput : index < output.size,
      output.size = nodes.size ∧
      HenselTreeNodeInitialInvariant p factors start stop
        (getElem output index houtput) := by
  rcases henselTreeStoreNodeRawIR_refines_gcd p factors nodes index start stop
      g h gcd s t hindex hg hh hbezout hmonic hgcd with
    ⟨output, hrun, houtput, hsize, hinvariant⟩
  have hcoprime' : IsCoprime
      (CLPoly.Math.SparsePolyZp.toPoly p g)
      (CLPoly.Math.SparsePolyZp.toPoly p h) := by
    rw [hg, hh]
    exact hcoprime
  have hunitGCD : IsUnit
      (GCDMonoid.gcd (CLPoly.Math.SparsePolyZp.toPoly p g)
        (CLPoly.Math.SparsePolyZp.toPoly p h)) :=
    (gcd_isUnit_iff _ _).2 hcoprime'
  have hunit : IsUnit (CLPoly.Math.SparsePolyZp.toPoly p gcd) := by
    rw [hgcd]
    exact hunitGCD
  have honeRaw : CLPoly.Math.SparsePolyZp.toPoly p gcd = 1 :=
    hmonic.eq_one_of_isUnit hunit
  have hone : GCDMonoid.gcd (CLPoly.Math.SparsePolyZp.toPoly p g)
      (CLPoly.Math.SparsePolyZp.toPoly p h) = 1 := by
    rw [← hgcd, honeRaw]
  refine ⟨output, hrun, houtput, hsize, ?_⟩
  refine ⟨hinvariant.1, hinvariant.2.1, ?_⟩
  rw [← hone, hg, hh]
  exact hinvariant.2.2.1

/-- Array frame used by recursive construction: the array may grow and the
current node may change, but every other pre-existing node is identical. -/
def HenselTreeArrayFrame (before after : Array HenselNode)
    (current : Nat) : Prop :=
  before.size ≤ after.size ∧
  ∀ index, index ≠ current →
    ∀ (hbefore : index < before.size) (hafter : index < after.size),
      getElem after index hafter = getElem before index hbefore

/-- Equality of the algebraic payload of a node; child pointers are excluded
because installing them must not invalidate polynomial semantics. -/
def HenselTreeNodeAlgebraEq (left right : HenselNode) : Prop :=
  left.g = right.g ∧ left.h = right.h ∧ left.s = right.s ∧ left.t = right.t

theorem HenselTreeNodeAlgebraEq.refl (node : HenselNode) :
    HenselTreeNodeAlgebraEq node node := by
  exact ⟨rfl, rfl, rfl, rfl⟩

theorem HenselTreeNodeAlgebraEq.of_eq {left right : HenselNode}
    (heq : left = right) : HenselTreeNodeAlgebraEq left right := by
  subst right
  exact HenselTreeNodeAlgebraEq.refl left

theorem HenselTreeNodeAlgebraEq.trans {first second third : HenselNode}
    (hfirst : HenselTreeNodeAlgebraEq first second)
    (hsecond : HenselTreeNodeAlgebraEq second third) :
    HenselTreeNodeAlgebraEq first third := by
  exact ⟨hfirst.1.trans hsecond.1,
    hfirst.2.1.trans hsecond.2.1,
    hfirst.2.2.1.trans hsecond.2.2.1,
    hfirst.2.2.2.trans hsecond.2.2.2⟩

theorem HenselNodeCanonical.of_algebraEq
    {source target : HenselNode} (hsource : HenselNodeCanonical source)
    (heq : HenselTreeNodeAlgebraEq target source) :
    HenselNodeCanonical target := by
  rcases heq with ⟨hg, hh, _, _⟩
  simpa [HenselNodeCanonical, hg, hh] using hsource

theorem HasPhysicalOneHead.of_algebraEq
    {source target : HenselNode} (hsource : HasPhysicalOneHead source.h)
    (heq : HenselTreeNodeAlgebraEq target source) :
    HasPhysicalOneHead target.h := by
  simpa [heq.2.1] using hsource

theorem HasPhysicalOneHead.g_of_algebraEq
    {source target : HenselNode} (hsource : HasPhysicalOneHead source.g)
    (heq : HenselTreeNodeAlgebraEq target source) :
    HasPhysicalOneHead target.g := by
  simpa [heq.1] using hsource

theorem HenselTreeArrayFrame.canonical_of_size_eq
    {before after : Array HenselNode} {current : Nat}
    (hframe : HenselTreeArrayFrame before after current)
    (hsize : after.size = before.size)
    (hbefore : HenselArrayCanonical before)
    (hcurrent : current < after.size)
    (hvalue : HenselNodeCanonical after[current]) :
    HenselArrayCanonical after := by
  intro index hindex
  by_cases heq : index = current
  · subst index
    exact hvalue
  · have hindexBefore : index < before.size := by omega
    have hsame := hframe.2 index heq hindexBefore hindex
    rw [hsame]
    exact hbefore index hindexBefore

theorem HenselArrayCanonical.push_source_node
    {nodes : Array HenselNode} (hnodes : HenselArrayCanonical nodes) :
    HenselArrayCanonical (nodes.push Generated.StrictHensel.henselTreeZeroNode) := by
  intro index hindex
  by_cases hbefore : index < nodes.size
  · simpa only [Array.getElem_push, hbefore, ↓reduceDIte] using
      hnodes index hbefore
  · have hindex' : index < nodes.size + 1 := by simpa using hindex
    have heq : index = nodes.size := by omega
    subst index
    simp only [Array.getElem_push, lt_self_iff_false, ↓reduceDIte]
    change StrictPolynomialMod.SparsePolyZZCanonical (#[] : SparsePolyZZ) ∧
      StrictPolynomialMod.SparsePolyZZCanonical (#[] : SparsePolyZZ)
    simp [StrictPolynomialMod.SparsePolyZZCanonical]

theorem HenselArrayCanonical.singleton_source_node :
    HenselArrayCanonical #[Generated.StrictHensel.henselTreeZeroNode] := by
  intro index hindex
  have heq : index = 0 := by simpa using hindex
  subst index
  change StrictPolynomialMod.SparsePolyZZCanonical (#[] : SparsePolyZZ) ∧
    StrictPolynomialMod.SparsePolyZZCanonical (#[] : SparsePolyZZ)
  simp [StrictPolynomialMod.SparsePolyZZCanonical]

theorem HenselTreeNodeGCDInvariant.of_algebraEq
    {p : Nat} [Fact (Nat.Prime p)] {factors : Array SparsePolyZp}
    {start stop : Nat}
    {source target : HenselNode}
    (hinvariant : HenselTreeNodeGCDInvariant p factors start stop source)
    (heq : HenselTreeNodeAlgebraEq target source) :
    HenselTreeNodeGCDInvariant p factors start stop target := by
  rcases heq with ⟨hg, hh, hs, ht⟩
  simpa [HenselTreeNodeGCDInvariant, hg, hh, hs, ht] using hinvariant

theorem HenselTreeNodeGCDInvariant.toInitial
    {p : Nat} [Fact (Nat.Prime p)] {factors : Array SparsePolyZp}
    {start stop : Nat}
    {node : HenselNode}
    (hinvariant : HenselTreeNodeGCDInvariant p factors start stop node)
    (hcoprime : IsCoprime
      (henselFactorRangeProduct p factors ((start + stop) / 2) start)
      (henselFactorRangeProduct p factors stop ((start + stop) / 2))) :
    HenselTreeNodeInitialInvariant p factors start stop node := by
  simp only [HenselTreeNodeGCDInvariant] at hinvariant
  simp only [HenselTreeNodeInitialInvariant]
  have hunit : IsUnit (GCDMonoid.gcd
      (henselFactorRangeProduct p factors ((start + stop) / 2) start)
      (henselFactorRangeProduct p factors stop ((start + stop) / 2))) :=
    (gcd_isUnit_iff _ _).2 hcoprime
  have hone := hinvariant.2.2.2.eq_one_of_isUnit hunit
  exact ⟨hinvariant.1, hinvariant.2.1, by
    simpa [hone] using hinvariant.2.2.1⟩

theorem HenselTreeArrayFrame.refl (nodes : Array HenselNode)
    (current : Nat) : HenselTreeArrayFrame nodes nodes current := by
  exact ⟨by simp, fun _ _ _ _ => rfl⟩

theorem HenselTreeArrayFrame.trans {first second third : Array HenselNode}
    {current : Nat} (hfirst : HenselTreeArrayFrame first second current)
    (hsecond : HenselTreeArrayFrame second third current) :
    HenselTreeArrayFrame first third current := by
  refine ⟨le_trans hfirst.1 hsecond.1, ?_⟩
  intro index hne hfirstIndex hthirdIndex
  have hsecondIndex : index < second.size :=
    lt_of_lt_of_le hfirstIndex hfirst.1
  exact (hsecond.2 index hne hsecondIndex hthirdIndex).trans
    (hfirst.2 index hne hfirstIndex hsecondIndex)

/-- A recursive call at a freshly appended child composes with the parent's
frame because no old index can equal that child index. -/
theorem HenselTreeArrayFrame.trans_fresh
    {first second third : Array HenselNode} {current child : Nat}
    (hfirst : HenselTreeArrayFrame first second current)
    (hsecond : HenselTreeArrayFrame second third child)
    (hfresh : first.size ≤ child) :
    HenselTreeArrayFrame first third current := by
  refine ⟨le_trans hfirst.1 hsecond.1, ?_⟩
  intro index hne hfirstIndex hthirdIndex
  have hchild : index ≠ child := by omega
  have hsecondIndex : index < second.size :=
    lt_of_lt_of_le hfirstIndex hfirst.1
  exact (hsecond.2 index hchild hsecondIndex hthirdIndex).trans
    (hfirst.2 index hne hfirstIndex hsecondIndex)

theorem HenselTreeArrayFrame.preservesFrom
    {before after : Array HenselNode} {current lower : Nat}
    (hframe : HenselTreeArrayFrame before after current)
    (hcurrent : current < lower) :
    HenselTreePreservesFrom lower before after := by
  refine ⟨hframe.1, ?_⟩
  intro index hlower hbefore
  have hafter : index < after.size := lt_of_lt_of_le hbefore hframe.1
  rw [Array.getElem?_eq_getElem hafter,
    Array.getElem?_eq_getElem hbefore]
  exact congrArg some (hframe.2 index (by omega) hbefore hafter)

theorem HenselTreePreservesFrom.trans
    {lower : Nat} {first second third : Array HenselNode}
    (hfirst : HenselTreePreservesFrom lower first second)
    (hsecond : HenselTreePreservesFrom lower second third) :
    HenselTreePreservesFrom lower first third := by
  refine ⟨le_trans hfirst.1 hsecond.1, ?_⟩
  intro index hlower hindex
  exact (hsecond.2 index hlower (lt_of_lt_of_le hindex hfirst.1)).trans
    (hfirst.2 index hlower hindex)

/-- Constructor-shaped certificate emitted alongside the concrete preorder
builder.  It records raw source pointers; their signed interpretation is
deliberately postponed until the entry-level `h_fits_int32` premise. -/
inductive HenselTreeRawBuildCertificate (lower : Nat) :
    Nat → Nat → Nat → Array HenselNode → Prop
  | node
      (start stop parent : Nat) (nodes : Array HenselNode)
      (value : HenselNode)
      (hlower : lower ≤ parent)
      (hnode : nodes[parent]? = some value)
      (htopology : HenselTreeNodeRawTopologyMatches start stop parent value)
      (hleft : 2 ≤ (start + stop) / 2 - start →
        HenselTreeRawBuildCertificate lower start ((start + stop) / 2)
          (parent + 1) nodes)
      (hright : 2 ≤ stop - (start + stop) / 2 →
        HenselTreeRawBuildCertificate lower ((start + stop) / 2) stop
          (parent + 1 + henselTreeInternalNodeCount start
            ((start + stop) / 2)) nodes) :
      HenselTreeRawBuildCertificate lower start stop parent nodes

/-- Constructor-shaped algebraic companion to the raw topology certificate.
Every node is tied to the interval products computed by the actual builder,
and recursive premises use exactly the two source half-intervals. -/
inductive HenselTreeSemanticBuildCertificate (p : Nat) [Fact (Nat.Prime p)]
    (factors : Array SparsePolyZp) (lower : Nat) :
    (start stop : Nat) → Generated.StrictHensel.HenselLiftTree →
      Array HenselNode → Prop
  | node
      (start stop index : Nat)
      (left right : Option Generated.StrictHensel.HenselLiftTree)
      (nodes : Array HenselNode) (value : HenselNode)
      (hlower : lower ≤ index)
      (hnode : nodes[index]? = some value)
      (hinvariant : HenselTreeNodeGCDInvariant p factors start stop value)
      (hGOneHead : 0 < start → HasPhysicalOneHead value.g)
      (hOneHead : HasPhysicalOneHead value.h)
      (hleftCertificate : ∀ child, left = some child →
        HenselTreeSemanticBuildCertificate p factors lower start
          ((start + stop) / 2) child nodes)
      (hrightCertificate : ∀ child, right = some child →
        HenselTreeSemanticBuildCertificate p factors lower
          ((start + stop) / 2) stop child nodes) :
      HenselTreeSemanticBuildCertificate p factors lower start stop
        (.node index left right) nodes

end Refinement.StrictHensel
