import CLPoly.Algorithm.EDF

/-! Existence of a successful draw for each non-leaf equal-degree input. -/
set_option autoImplicit false

open Polynomial

namespace Refinement.StrictEDF

variable {p : ℕ} [hp : Fact (Nat.Prime p)]

private noncomputable def tracePoly (R : Type) [CommRing R] : ℕ → R[X]
  | 0 => X
  | n + 1 => tracePoly R n * tracePoly R n + X

private theorem tracePoly_degree (K : Type) [Field K] (n : ℕ) :
    (tracePoly K n).natDegree = 2 ^ n := by
  induction n with
  | zero => simp [tracePoly]
  | succ n ih =>
    have hpos : 0 < 2 ^ n := by positivity
    have hn : tracePoly K n ≠ 0 := by
      intro he
      rw [he, natDegree_zero] at ih
      omega
    have hmul := natDegree_mul hn hn
    rw [ih] at hmul
    rw [tracePoly, natDegree_add_eq_left_of_natDegree_lt, hmul, pow_succ]
    · omega
    · rw [hmul, natDegree_X]
      omega

private theorem tracePoly_zero (R : Type) [CommRing R] (n : ℕ) :
    eval 0 (tracePoly R n) = 0 := by
  induction n with
  | zero => simp [tracePoly]
  | succ n ih => simp [tracePoly, ih]

private theorem trace_exists (h : (ZMod p)[X]) (hi : Irreducible h)
    (hp2 : p = 2) {d : ℕ} (hd : 0 < d) (hdeg : h.natDegree = d) :
    ∃ a : AdjoinRoot h, eval a (tracePoly (AdjoinRoot h) (d - 1)) ≠ 0 := by
  classical
  letI : Fact (Irreducible h) := ⟨hi⟩
  letI : Module.Finite (ZMod p) (AdjoinRoot h) := (AdjoinRoot.powerBasis hi.ne_zero).finite
  letI : Finite (AdjoinRoot h) := Module.finite_of_finite (ZMod p)
  letI : Fintype (AdjoinRoot h) := Fintype.ofFinite _
  have hcard : Fintype.card (AdjoinRoot h) = 2 ^ d := by
    have h1 := Module.card_eq_pow_finrank (K := ZMod p) (V := AdjoinRoot h)
    rw [ZMod.card] at h1
    rw [h1, PowerBasis.finrank, AdjoinRoot.powerBasis_dim hi.ne_zero, hdeg, hp2]
  by_contra! hall
  have hz := eq_zero_of_natDegree_lt_card_of_eval_eq_zero
    (tracePoly (AdjoinRoot h) (d - 1)) Function.injective_id hall (by
      rw [tracePoly_degree, hcard]
      exact Nat.pow_lt_pow_right (by decide) (by omega))
  have hdeg' := tracePoly_degree (AdjoinRoot h) (d - 1)
  rw [hz, natDegree_zero] at hdeg'
  exact (Nat.pow_pos (by decide : 0 < 2) (n := d - 1)).ne hdeg'

private theorem mk_mod {s f : (ZMod p)[X]} (hs : s ∣ f) (r : (ZMod p)[X]) :
    AdjoinRoot.mk s (r %ₘ f) = AdjoinRoot.mk s r := by
  simpa [AdjoinRoot.mk_eq_zero.mpr hs] using
    congrArg (AdjoinRoot.mk s) (modByMonic_add_div r f)

private theorem mk_trace {s f : (ZMod p)[X]} (hs : s ∣ f) (r : (ZMod p)[X]) (n : ℕ) :
    AdjoinRoot.mk s (edfTraceLoop f r n (r %ₘ f)) =
      eval (AdjoinRoot.mk s r) (tracePoly (AdjoinRoot s) n) := by
  suffices ∀ k y, AdjoinRoot.mk s y =
      eval (AdjoinRoot.mk s r) (tracePoly (AdjoinRoot s) k) →
      AdjoinRoot.mk s (edfTraceLoop f r n y) =
        eval (AdjoinRoot.mk s r) (tracePoly (AdjoinRoot s) (k + n)) by
    simpa using this 0 (r %ₘ f) (by simp [mk_mod hs, tracePoly])
  induction n with
  | zero => intro k y hy; exact hy
  | succ n ih =>
    intro k y hy
    rw [edfTraceLoop, show k + (n + 1) = k + 1 + n by omega]
    apply ih
    rw [mk_mod hs, map_add, map_mul, hy, tracePoly, eval_add, eval_mul, eval_X]

private theorem proper_gcd {f g h t : (ZMod p)[X]} (hf : f.Monic)
    (hg : g ∣ f) (hh : h ∣ f) (hpos : 0 < g.natDegree)
    (htg : AdjoinRoot.mk g t = 0) (hth : AdjoinRoot.mk h t ≠ 0) :
    0 < (normalize (EuclideanDomain.gcd t f)).natDegree ∧
      (normalize (EuclideanDomain.gcd t f)).natDegree < f.natDegree := by
  have he := EuclideanDomain.gcd_dvd_right t f
  have hn := ne_zero_of_dvd_ne_zero hf.ne_zero he
  have hm := monic_normalize hn
  refine ⟨hpos.trans_le (natDegree_le_of_dvd (dvd_normalize_iff.mpr
    (EuclideanDomain.dvd_gcd (AdjoinRoot.mk_eq_zero.mp htg) hg)) hm.ne_zero), ?_⟩
  by_contra! hle
  have heq := eq_of_monic_of_dvd_of_natDegree_le hm hf (normalize_dvd_iff.mpr he) hle
  exact hth (AdjoinRoot.mk_eq_zero.mpr (hh.trans
    (heq.symm ▸ (normalize_dvd_iff.mpr (EuclideanDomain.gcd_dvd_left t f)))))

/-- A draw of degree below the input degree can force the *source* candidate
test to succeed. No choice of a factor is supplied to the execution. -/
theorem exists_proper_sample {f : (ZMod p)[X]} {d : ℕ} (hf : f.Monic)
    (hpos : 0 < f.natDegree) (hsq : Squarefree f) (hd : 0 < d)
    (hequal : ∀ h, Irreducible h → h ∣ f → h.natDegree = d)
    (hleaf : f.natDegree ≠ d) :
    ∃ r : (ZMod p)[X], r ≠ 0 ∧ r.natDegree < f.natDegree ∧
      0 < (edfCandidate f d r).natDegree ∧ (edfCandidate f d r).natDegree < f.natDegree := by
  classical
  have hnu : ¬ IsUnit f := fun h => hpos.ne' (natDegree_eq_zero_of_isUnit h)
  obtain ⟨h, hi, hh⟩ := WfDvdMonoid.exists_irreducible_factor hnu hf.ne_zero
  obtain ⟨g, heq⟩ := hh
  have hh : h ∣ f := ⟨g, heq⟩
  have hg : g ∣ f := heq.symm ▸ dvd_mul_left _ _
  have hdeg := hequal h hi hh
  have hgpos : 0 < g.natDegree := by
    have hm := congrArg natDegree heq
    rw [natDegree_mul hi.ne_zero (ne_zero_of_dvd_ne_zero hf.ne_zero hg), hdeg] at hm
    omega
  have hgn : AdjoinRoot.mk h g ≠ 0 := by
    intro hz
    rw [heq] at hsq
    exact hi.not_isUnit ((squarefree_mul_iff.mp hsq).1 (dvd_refl h)
      (AdjoinRoot.mk_eq_zero.mp hz))
  letI : Fact (Irreducible h) := ⟨hi⟩
  -- Correct the residue modulo h by adding a multiple of the whole cofactor.
  have choose : ∀ (c : (ZMod p)[X]) (a : AdjoinRoot h),
      ∃ r : (ZMod p)[X], r.natDegree < f.natDegree ∧
        AdjoinRoot.mk g r = AdjoinRoot.mk g c ∧ AdjoinRoot.mk h r = a := by
    intro c a
    obtain ⟨b, hb⟩ := AdjoinRoot.mk_surjective ((a - AdjoinRoot.mk h c) / AdjoinRoot.mk h g)
    refine ⟨(c + g * b) %ₘ f, natDegree_modByMonic_lt _ hf (fun he => hnu (he ▸ isUnit_one)),
      ?_, ?_⟩
    · rw [mk_mod hg, map_add, map_mul, AdjoinRoot.mk_eq_zero.mpr (dvd_refl g), zero_mul, add_zero]
    · rw [mk_mod hh, map_add, map_mul, hb, mul_div_cancel₀ _ hgn, add_sub_cancel]
  by_cases hp2 : p = 2
  · obtain ⟨a, ha⟩ := trace_exists h hi hp2 hd hdeg
    obtain ⟨r, hr, hrg, hrh⟩ := choose 0 a
    rw [map_zero] at hrg
    refine ⟨r, ?_, hr, ?_⟩
    · intro hz
      rw [← hrh, hz, map_zero, tracePoly_zero] at ha
      contradiction
    · unfold edfCandidate
      rw [if_pos hp2]
      apply proper_gcd hf hg hh hgpos
      · rw [mk_trace hg, hrg, tracePoly_zero]
      · rw [mk_trace hh, hrh]
        exact ha
  · obtain ⟨r, hr, hrg, hrh⟩ := choose 1 0
    have hexp : (p ^ d - 1) / 2 ≠ 0 := by
      have := hp.out.two_le
      have := Nat.le_self_pow (by omega : d ≠ 0) p
      omega
    refine ⟨r, ?_, hr, ?_⟩
    · intro hz
      rw [hz, map_zero] at hrg
      exact hgpos.ne' (natDegree_eq_zero_of_isUnit
        (isUnit_of_dvd_one (AdjoinRoot.mk_eq_zero.mp hrg.symm)))
    · unfold edfCandidate
      rw [if_neg hp2]
      apply proper_gcd hf hg hh hgpos
      · rw [map_sub, mk_mod hg, map_pow, hrg, map_one, one_pow, sub_self]
      · rw [map_sub, mk_mod hh, map_pow, hrh, zero_pow hexp, map_one, zero_sub]
        exact neg_ne_zero.mpr one_ne_zero

end Refinement.StrictEDF
