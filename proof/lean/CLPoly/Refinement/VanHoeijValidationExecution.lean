import CLPoly.Refinement.VanHoeijPartitionProductExecution

set_option autoImplicit false

namespace Refinement.StrictRecombine
open _root_.Generated.StrictVanHoeij

structure LiftedDegrees (lifted : Array SparsePolyZZ) : Prop where
  canonical : ∀ i, i < lifted.size → StrictPolynomialMod.SparsePolyZZCanonical lifted[i]!
  nonempty : ∀ i, i < lifted.size → 0 < lifted[i]!.size
  degree : ∀ i, i < lifted.size → (SparsePolyZZ.toPoly lifted[i]!).natDegree < 2 ^ 31

theorem groupDegrees_fit (lifted : Array SparsePolyZZ) (group : Array Int32)
    (hd : LiftedDegrees lifted)
    (hvalid : CandidateIndicesValid group (Array.replicate lifted.size false))
    (hsize : group.size ≤ 2 ^ 31) :
    remainingDegrees group lifted 0 < 2 ^ 63 := by
  let weight := fun source : Int32 =>
    (SparsePolyZZ.toPoly lifted[source.toInt64.toNat]!).natDegree
  have each : ∀ source ∈ group.toList, weight source < 2 ^ 31 := by
    intro source hs
    obtain ⟨position, hp, hv⟩ := List.mem_iff_getElem.mp hs
    have hp' : position < group.size := by simpa using hp
    apply hd.degree
    simpa only [Array.size_replicate, ← Array.getElem_toList hp', hv] using (hvalid position hp').2
  have upper : ∀ l : List Int32, (∀ x ∈ l, weight x < 2 ^ 31) →
      (l.map weight).sum ≤ l.length * 2147483648 := by
    intro l
    induction l with
    | nil => simp
    | cons x xs ih =>
      intro hx
      have ha := hx x (by simp)
      have hb := ih (fun y hy => hx y (List.mem_cons_of_mem x hy))
      simp only [List.map_cons, List.sum_cons, List.length_cons]
      omega
  have hb := upper group.toList each
  rw [Array.length_toList] at hb
  unfold remainingDegrees
  rw [List.drop_zero]
  change (group.toList.map weight).sum < 2 ^ 63
  omega

theorem validatePartitionLoop_succeeds (lifted : Array SparsePolyZZ) (modulus : Nat)
    (hm : 0 < modulus) (groups : Array (Array Int32))
    (hvalid : ∀ i (hi : i < groups.size),
      CandidateIndicesValid groups[i] (Array.replicate lifted.size false))
    (hd : LiftedDegrees lifted)
    (hsizes : ∀ i (hi : i < groups.size), groups[i].size ≤ 2 ^ 31)
    (index : Nat) (remaining : SparsePolyZZ) (factors : Array SparsePolyZZ)
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical remaining) :
    ∃ output, validatePartitionLoop lifted (modulus : Int) groups index remaining factors = .ok output := by
  have hmInt : (0 : Int) < modulus := by exact_mod_cast hm
  induction hmeasure : groups.size - index using Nat.strong_induction_on
      generalizing index remaining factors with
  | h measure ih =>
    rw [validatePartitionLoop]
    split
    next hi =>
      split
      next hr =>
        split
        · exact ⟨none, rfl⟩
        next hdegree =>
          obtain ⟨product, degree, hp⟩ := partitionProductLoop_succeeds groups[index] lifted
            (modulus : Int) 0 #[(⟨0⟩, remaining[0].2)] 0 (ne_of_gt hmInt) (hvalid index hi)
            hd.canonical hd.nonempty (by decide)
            (by simpa using groupDegrees_fit lifted groups[index] hd (hvalid index hi) (hsizes index hi))
          have hinitial : StrictPolynomialMod.SparsePolyZZCanonical #[(⟨0⟩, remaining[0].2)] := by
            constructor
            · simp
            · intro term ht
              simp at ht
              subst term
              exact hcanonical.2 remaining[0] (Array.getElem_mem_toList hr)
          have hpc := trialProductLoop_canonical ⟨()⟩ groups[index] lifted (modulus : Int) 0
            #[(⟨0⟩, remaining[0].2)] product hinitial
            (partitionProductLoop_projection groups[index] lifted (modulus : Int) 0 _ product 0 degree hp)
          obtain ⟨symmetric, hs⟩ := symmetricModRaw_complete product (modulus : Int) hmInt
          have hsc := symmetricModRaw_canonical product symmetric modulus hm hpc hs
          obtain ⟨content, factor, hf⟩ := primitiveRaw_complete symmetric hsc
          have hfc := primitiveRaw_canonical symmetric factor content hsc hf
          simp only [hp, hs, hf, bind, Except.bind]
          split
          · exact ⟨none, rfl⟩
          next hcheck =>
            have hfactor : 0 < factor.size := by
              by_contra hn
              have he : factor = #[] := Array.size_eq_zero_iff.mp (by omega)
              simp [he] at hcheck
            obtain ⟨quotient, remainder, hdiv⟩ := exactDivmodRaw_complete remaining factor hcanonical hfc hfactor
            have hqc := exactDivmodRaw_quotient_canonical remaining factor quotient remainder hcanonical.2 hdiv
            simp only [hdiv, bind, Except.bind]
            split
            · exact ih _ (by omega) (index + 1) quotient (factors.push factor) hqc rfl
            · exact ⟨none, rfl⟩
      next hr => exact ⟨none, rfl⟩
    next hi => split <;> exact ⟨_, rfl⟩

theorem validatePartition_succeeds (f : SparsePolyZZ) (lifted : Array SparsePolyZZ)
    (modulus : Nat) (hm : 0 < modulus) (groups : Array (Array Int32))
    (hvalid : ∀ i (hi : i < groups.size),
      CandidateIndicesValid groups[i] (Array.replicate lifted.size false))
    (hd : LiftedDegrees lifted)
    (hsizes : ∀ i (hi : i < groups.size), groups[i].size ≤ 2 ^ 31)
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (answer : VanHoeijResult) :
    ∃ output, validatePartition f lifted (modulus : Int) groups answer = .ok output := by
  unfold validatePartition
  split
  · exact ⟨_, rfl⟩
  · obtain ⟨output, ho⟩ := validatePartitionLoop_succeeds lifted modulus hm groups hvalid hd hsizes 0 f #[] hcanonical
    simp only [ho, bind, Except.bind]
    cases output <;> exact ⟨_, rfl⟩

end Refinement.StrictRecombine
