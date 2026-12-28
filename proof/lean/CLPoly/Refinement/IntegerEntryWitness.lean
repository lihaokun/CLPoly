import CLPoly.Refinement.ProviderWitness
import CLPoly.Refinement.IntegerEntrySafety
import Mathlib.Algebra.Polynomial.SpecificDegree

set_option autoImplicit false
namespace Refinement.StrictSelectPrime
open Polynomial CLPoly.Math _root_.Generated.StrictSelectPrime

/-- The first candidate (2) already has one irreducible quadratic. -/
def witnessZZ : SparsePolyZZ := #[(⟨2⟩, 1), (⟨1⟩, 1), (⟨0⟩, 1)]

private theorem canonical : StrictPolynomialMod.SparsePolyZZCanonical witnessZZ := by
  simp [StrictPolynomialMod.SparsePolyZZCanonical, witnessZZ]

private theorem toPoly : SparsePolyZZ.toPoly witnessZZ = X ^ 2 + (X + 1 : ℤ[X]) := by
  simp [SparsePolyZZ.toPoly, witnessZZ, ← C_mul_X_pow_eq_monomial]

private theorem degree : (SparsePolyZZ.toPoly witnessZZ).natDegree = 2 := by
  rw [toPoly, natDegree_add_eq_left_of_natDegree_lt (by rw [← C_1, natDegree_X_add_C, natDegree_X_pow]; decide)]
  simp

private theorem monic : (SparsePolyZZ.toPoly witnessZZ).Monic := by
  rw [toPoly]
  exact (monic_X_pow 2).add_of_left (by rw [← C_1, degree_X_add_C, degree_X_pow]; norm_num)

private theorem irreducible_mod_two :
    Irreducible (Polynomial.map (Int.castRingHom (ZMod 2)) (SparsePolyZZ.toPoly witnessZZ)) := by
  rw [toPoly]
  simp only [Polynomial.map_add, Polynomial.map_pow, map_X, Polynomial.map_one]
  apply irreducible_of_degree_le_three_of_not_isRoot
  · rw [natDegree_add_eq_left_of_natDegree_lt (by rw [← C_1, natDegree_X_add_C, natDegree_X_pow]; decide)]
    simp
  · intro x
    simp only [IsRoot, eval_add, eval_pow, eval_X, eval_one]
    revert x
    decide

private theorem no_skip {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (s t : State) :
    concreteTryCandidate engine provider witnessZZ 2 1 2 s ≠ .ok (.skip t) := by
  intro h
  unfold concreteTryCandidate at h
  rw [dif_pos (show Nat.Prime (2 : UInt64).toNat by decide)] at h
  simp only [strictCandidateRawOps, tryCandidateRaw, StrictDDF.strictDDFGCDIR] at h
  rw [if_neg (by decide)] at h
  have hm : Generated.StrictPolynomialMod.polynomial_mod_raw_ir witnessZZ 2 =
      .ok (polynomial_mod witnessZZ 2) := by
    simp [Generated.StrictPolynomialMod.polynomial_mod_raw_ir,
      StrictPolynomialMod.polynomialModLoop_eq_model]
  rw [hm] at h
  dsimp only at h
  rw [if_neg (by decide), if_neg (by decide), if_neg (by decide +kernel)] at h
  split at h <;> try contradiction
  split at h <;> try contradiction
  split at h <;> simp at h

private theorem small {factors : Array SparsePolyZp}
    (h : CandidateCorrect (SparsePolyZZ.toPoly witnessZZ) 2 (factorArrayToL2 2 factors)) :
    factors.size ≤ 1 := by
  have hi := h.productAssociated.irreducible_iff.mp irreducible_mod_two
  have hq := h.quality
  suffices (factorArrayToL2 2 factors).length ≤ 1 by simpa [factorArrayToL2] using this
  generalize factorArrayToL2 2 factors = qs at hi hq ⊢
  match qs with
  | [] | [_] => simp
  | x :: y :: ys =>
    rw [List.prod_cons] at hi
    rcases hi.isUnit_or_isUnit rfl with hx | hys
    · exact ((hq x (by simp)).1.not_isUnit hx).elim
    · have hy := isUnit_of_dvd_unit (List.dvd_prod (List.mem_cons_self : y ∈ y :: ys)) hys
      exact ((hq y (by simp)).1.not_isUnit hy).elim

private theorem first_selection {State : Type} (engine : Generated.StrictEDF.RandomEngine State)
    (provider : CandidateRuntimeProvider engine) (s : State) :
    ∃ sel, StrictFactorZZ.concreteSelectPrime engine provider s witnessZZ false = .ok sel ∧
      sel.factors.size ≤ 1 := by
  have hp : Nat.Prime (2 : UInt64).toNat := by decide
  have hbound : (SparsePolyZZ.toPoly witnessZZ).natDegree < 2 ^ 62 := by rw [degree]; decide
  obtain ⟨result, he⟩ := concreteTryCandidate_succeeds engine provider witnessZZ 2 1
    canonical hbound 2 s hp
  cases result with
  | skip t => exact (no_skip engine provider s t he).elim
  | factored fp factors t =>
    have h := concreteTryCandidate_correct engine provider witnessZZ 2 1 canonical hbound
      (by intro p _; rw [monic.leadingCoeff]) 2 s fp factors t hp he
    have hs := small (factors := factors) h.1
    unfold StrictFactorZZ.concreteSelectPrime __select_prime_raw_ir
    rw [dif_neg (by decide)]
    dsimp only
    rw [selectPrimeLoop]
    simp only [selectPrimeRawOps, show get_deg witnessZZ = 2 by decide,
      show (witnessZZ[0]'(by decide)).snd = 1 by decide, Bool.false_eq_true, ↓reduceIte, show ¬ (3 : Nat) ≤ 0 by decide, he, hs]
    refine ⟨_, rfl, ?_⟩
    change (if factors.isEmpty then factors.push fp else factors).size ≤ 1
    split
    next hempty => simp [Array.isEmpty_iff.mp hempty]
    exact hs

open VanHoeijPass8Pipeline

/-- Actual public entry, including its provider, selected candidate and successful
return. This witness exercises the singleton path, which never calls Hensel. -/
theorem integerEntry_nonempty :
    ∃ (provider : CandidateRuntimeProvider StrictEDF.Fair.engine)
      (hc : StrictPolynomialMod.SparsePolyZZCanonical witnessZZ)
      (hn : 0 < witnessZZ.size)
      (hd : 2 ≤ (SparsePolyZZ.toPoly witnessZZ).natDegree)
      (hb : (SparsePolyZZ.toPoly witnessZZ).natDegree < 2 ^ 31),
      concreteFactorSquarefree StrictEDF.Fair.engine provider 0 false witnessZZ
        (by decide) hc hn hd hb = .ok #[witnessZZ] ∧
      FactorZZCorrect (SparsePolyZZ.toPoly witnessZZ) (#[witnessZZ].toList.map SparsePolyZZ.toPoly) := by
  obtain ⟨provider⟩ := candidateRuntimeProvider_nonempty
  have hn : 0 < witnessZZ.size := by decide
  have hd := degree.ge
  have hb : (SparsePolyZZ.toPoly witnessZZ).natDegree < 2 ^ 31 := by rw [degree]; decide
  obtain ⟨sel, hs, hsize⟩ := first_selection StrictEDF.Fair.engine provider 0
  have hrun : concreteFactorSquarefree StrictEDF.Fair.engine provider 0 false witnessZZ
      (by decide) canonical hn hd hb = .ok #[witnessZZ] := by
    unfold concreteFactorSquarefree Generated.Pass8VanHoeijPipeline.factorSquarefree
    rw [if_neg (by decide)]
    split
    next h => rw [hs] at h; contradiction
    next s h =>
      have he := Except.ok.inj (hs.symm.trans h)
      subst s
      simp [hsize]
  have hresult := concreteFactorSquarefree_correct_or_exit StrictEDF.Fair.engine
    provider 0 false witnessZZ (by decide) canonical hn hd hb monic.isPrimitive
    (by rw [monic.leadingCoeff]; decide) (by
      intro s _ he _ _ hcount
      have h := Except.ok.inj (hs.symm.trans he)
      subst s
      omega)
  dsimp only at hresult
  rw [hrun] at hresult
  rcases hresult with ⟨out, heq, hc⟩ | ⟨_, hf, _⟩
  · cases heq
    exact ⟨provider, canonical, hn, hd, hb, hrun, hc⟩
  · contradiction

end Refinement.StrictSelectPrime

namespace Refinement.StrictHensel
open _root_.Generated.StrictHensel Refinement.GCDWitness

def exampleZZ : SparsePolyZZ := #[(⟨2⟩, 1), (⟨1⟩, 1)]

private theorem twoFactors (ops : HenselTreeBuildRawOps) (nodes : Array HenselNode)
    (h : __hensel_tree_build_raw_ir ops #[x, xOne] 7 = .ok nodes) :
    ∃ node, nodes[0]? = some node ∧ node.g[0]? = some (⟨1⟩, 1) := by
  change __hensel_tree_build_recursive_raw_ir ops #[x, xOne] #[henselTreeZeroNode]
    0 2 0 = .ok nodes at h
  rw [__hensel_tree_build_recursive_raw_ir] at h
  have left : henselTreeProductRangeRawIR ops #[x, xOne] 0 1 = .ok x := by
    rw [henselTreeProductRangeRawIR, dif_pos (by decide)]
    change henselTreeProductLoopRawIR ops #[x, xOne] 1 1 x = _
    rw [henselTreeProductLoopRawIR, dif_neg (by decide)]
  have right : henselTreeProductRangeRawIR ops #[x, xOne] 1 2 = .ok xOne := by
    rw [henselTreeProductRangeRawIR, dif_pos (by decide)]
    change henselTreeProductLoopRawIR ops #[x, xOne] 2 2 xOne = _
    rw [henselTreeProductLoopRawIR, dif_neg (by decide)]
  simp only [treeMiddle, show (0 + 2) / 2 = (1 : Nat) by decide, left, right,
    bind, Except.bind, Nat.reduceSub, show 2 ≤ (2 : Nat) by decide,
    show 2 < (2 : Nat) ^ 31 by decide, show ¬ 2 ≤ (1 : Nat) by decide, ↓reduceDIte] at h
  cases he : ops.eea x xOne with
  | error e => simp [he] at h
  | ok result =>
    rw [he] at h
    have heq : #[HenselNode.mk (-1) (-1)
        (henselTreeZpToZZIR x) (henselTreeZpToZZIR xOne)
        (henselTreeZpToZZIR result.2.1) (henselTreeZpToZZIR result.2.2) 0 2] = nodes := Except.ok.inj h
    subst nodes
    refine ⟨_, rfl, ?_⟩
    simp [henselTreeZpToZZIR, x]

/-- A genuine two-factor Hensel call. Exponent one gives target 6, below the
initial modulus 7, so the tree is built and extracted without squaring. -/
theorem hensel_ready_witness :
    HenselLiftRuntimeReadiness seven.dense concreteDivmodTermination seven.mul
      exampleZZ #[x, xOne] 1 := by
  have ht : ∀ target, HenselLiftTargetCorrect exampleZZ seven.dense._p 1 target →
      target.toNat = 6 := by
    intro target h
    cases h with
    | mignotte _ hzero => contradiction
    | explicit => rfl
  constructor
  · intro target adjusted nodes htarget _ _
    rw [ht target htarget]
    refine ⟨by decide, ?_⟩
    intro m ns pre h
    have lower : 7 ≤ m := by
      induction pre with
      | refl => exact le_rfl
      | step m _ _ _ hle _ ih => have := ih hle; omega
    omega
  · intro target adjusted nodes ns outputM extracted htarget hadj hbuild loop ex
    rw [ht target htarget] at loop
    have ha : adjusted = #[x, xOne] := by
      cases hadj with
      | adjusted l first adj hsrc hfirst he =>
        change some (⟨2⟩, (1 : ZZ)) = some l at hsrc
        change some x = some first at hfirst
        cases Option.some.inj hsrc
        cases Option.some.inj hfirst
        subst adj
        change #[x, xOne].set! 0 (SparsePolyZp.normalization (scaleZpCoeffs x (Zp.ofInt 1 7))) = _
        simp [x, SparsePolyZp.normalization, scaleZpCoeffs]
        all_goals rfl
    subst adjusted
    obtain ⟨root, hr, hg⟩ := twoFactors _ _ hbuild
    cases loop with
    | step _ _ _ _ _ h => exact (by decide : ¬ 7 ≤ (6 : Nat)) h |>.elim
    | done =>
      rw [show henselTreeBuildTopology 0 #[x, xOne].size 0 = .node 0 none none by
        rw [henselTreeBuildTopology]; rfl] at ex
      cases ex with
      | leaf _ _ _ _ node hnode hout =>
        rw [hr] at hnode
        cases Option.some.inj hnode
        subst extracted
        constructor
        · intro first hfirst
          change some root.g = some first at hfirst
          cases Option.some.inj hfirst
          exact ⟨_, hg⟩
        · intro first leading hfirst hlead hne
          change some root.g = some first at hfirst
          cases Option.some.inj hfirst
          rw [hg] at hlead
          cases Option.some.inj hlead
          contradiction

end Refinement.StrictHensel
