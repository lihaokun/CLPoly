import CLPoly.Refinement.SquarefreeZp
import CLPoly.Math.Univariate
import CLPoly.Refinement.DDFSubtractX

set_option autoImplicit false

namespace Refinement.Pass8SparseDivision

open CLPoly.Math _root_.SparsePolyZp CLPoly.Math.SparsePolyZp

private theorem wf_of_reducedB (p : UInt64) (f : SparsePolyZp)
    (h : SparsePolyZp.ReducedB f p) :
    SparsePolyZp.WellFormed_arr p.toNat f := by
  have hred : SparsePolyZp.reducedListB p f.toList = true := h
  change SparsePolyZp.AllReduced p.toNat f.toList
  generalize f.toList = terms at *
  induction terms with
  | nil => simp [SparsePolyZp.AllReduced]
  | cons a rest ih =>
    rcases (SparsePolyZp.reducedListB_cons p a rest).mp hred with
      ⟨⟨hval, hprime⟩, hrest⟩
    intro item hitem
    rcases List.mem_cons.mp hitem with rfl | ht
    · exact ⟨by rw [hprime], UInt64.lt_iff_toNat_lt.mp hval⟩
    · exact ih hrest item ht

private theorem pass8_divmodAux_preserves_equation (g : SparsePolyZp) (dg : Nat)
    (inv : Zp) (p : UInt64) (hp : 0 < p.toNat) (hg : ¬g.isEmpty)
    (hgred : SparsePolyZp.ReducedB g p) (hdg : g[0]!.1.deg = dg)
    (hip : inv.prime = p) (hinv : (inv * g[0]!.2).val = 1)
    (hgs : SparsePolyZp.Sorted g)
    (q r : SparsePolyZp) (hrs : SparsePolyZp.Sorted r)
    (hrred : SparsePolyZp.ReducedB r p) (hrnz : SparsePolyZp.NonZeroB r) :
    let out := SparsePolyZp.divmodAux g dg inv p hp hg hgred hdg hip hinv hgs
        q r hrs hrred hrnz
    SparsePolyZp.toPoly p.toNat out.1 * SparsePolyZp.toPoly p.toNat g +
        SparsePolyZp.toPoly p.toNat out.2 =
      SparsePolyZp.toPoly p.toNat q * SparsePolyZp.toPoly p.toNat g +
        SparsePolyZp.toPoly p.toNat r := by
  induction q, r, hrs, hrred, hrnz using
      SparsePolyZp.divmodAux.induct g dg inv p hp hg hgred hdg hip hinv hgs with
  | case1 q r hrs hrred hrnz hempty =>
    rw [SparsePolyZp.divmodAux, dif_pos hempty]
  | case2 q r hrs hrred hrnz hempty dr hlt =>
    rw [SparsePolyZp.divmodAux, dif_neg hempty, dif_pos hlt]
  | case3 q r hrs hrred hrnz hempty dr hlt coeff shift term rNext qNext hrs' hcoeff hprod _ hrred' hrnz' ih =>
    rw [SparsePolyZp.divmodAux, dif_neg hempty, dif_neg hlt]
    dsimp only at ih ⊢
    rw [ih]
    change SparsePolyZp.toPoly p.toNat (q.push (⟨shift⟩, coeff)) * SparsePolyZp.toPoly p.toNat g +
        SparsePolyZp.toPoly p.toNat (r - term * g) = _
    have hrwf := wf_of_reducedB p r hrred
    have hpwf := wf_of_reducedB p _ hprod
    have hgwf := wf_of_reducedB p g hgred
    have hterm : SparsePolyZp.WellFormed_arr p.toNat term := by
      intro item hitem
      have eq : item = (⟨shift⟩, coeff) := by simpa [term] using hitem
      subst item
      refine ⟨by simpa [term] using congrArg UInt64.toNat hcoeff, ?_⟩
      have hpos : 0 < r[0]!.2.prime.toNat := by
        have hprime : (r[0]!.2 * inv).prime = r[0]!.2.prime := rfl
        rw [← hprime, hcoeff]
        exact hp
      have hword := SparsePolyZp.Zp_mul_val_toNat r[0]!.2 inv hpos
      dsimp [coeff]
      rw [hword]
      have hprime : (r[0]!.2 * inv).prime = r[0]!.2.prime := rfl
      rw [← hprime, hcoeff]
      exact Nat.mod_lt _ hp
    rw [SparsePolyZp.toPoly_sub _ hp _ _ hrwf hpwf,
      SparsePolyZp.toPoly_mul _ hp _ _ hterm hgwf]
    have hpush : SparsePolyZp.toPoly p.toNat (q.push (⟨shift⟩, coeff)) =
        SparsePolyZp.toPoly p.toNat q + SparsePolyZp.toPoly p.toNat term := by
      simp [SparsePolyZp.toPoly, Array.toList_push, listSum_append, term]
    rw [hpush]
    ring

private theorem divmodAux_preserves_canonical_remainder (g : SparsePolyZp) (dg : Nat)
    (inv : Zp) (p : UInt64) (hp : 0 < p.toNat) (hg : ¬g.isEmpty)
    (hgred : SparsePolyZp.ReducedB g p) (hdg : g[0]!.1.deg = dg)
    (hip : inv.prime = p) (hinv : (inv * g[0]!.snd).val = 1)
    (hgs : SparsePolyZp.Sorted g)
    (q r : SparsePolyZp) (hrs : SparsePolyZp.Sorted r)
    (hrred : SparsePolyZp.ReducedB r p) (hrnz : SparsePolyZp.NonZeroB r) :
    let rem := (SparsePolyZp.divmodAux g dg inv p hp hg hgred hdg hip hinv hgs
        q r hrs hrred hrnz).2
    SparsePolyZp.Sorted rem ∧ SparsePolyZp.ReducedB rem p ∧ SparsePolyZp.NonZeroB rem := by
  induction q, r, hrs, hrred, hrnz using
      SparsePolyZp.divmodAux.induct g dg inv p hp hg hgred hdg hip hinv hgs with
  | case1 q r hrs hrred hrnz hempty =>
    rw [SparsePolyZp.divmodAux, dif_pos hempty]
    exact ⟨hrs, hrred, hrnz⟩
  | case2 q r hrs hrred hrnz hempty dr hlt =>
    rw [SparsePolyZp.divmodAux, dif_neg hempty, dif_pos hlt]
    exact ⟨hrs, hrred, hrnz⟩
  | case3 q r hrs hrred hrnz hempty dr hlt coeff shift term rNext qNext hrs' hcoeff hprod _ hrred' hrnz' ih =>
    rw [SparsePolyZp.divmodAux, dif_neg hempty, dif_neg hlt]
    exact ih

/-- The residue returned by the Pass 8 binding retains canonical representation. -/
theorem remainder_canonical (p : Nat) [Fact (Nat.Prime p)] (f g : SparsePolyZp)
    (hf : SparsePolyZp.Canonical p f) (hg : SparsePolyZp.Canonical p g) :
    SparsePolyZp.Canonical p (SparsePolyZp.divmod f g).2 := by
  unfold SparsePolyZp.divmod
  split
  next h =>
    have hgSize : 0 < g.size := by
      have := h.1
      simpa [Array.isEmpty_iff] using Array.size_pos_iff.mpr (by
        exact fun hzero => h.1 (by simp [hzero]))
    have hmem : g[0]! ∈ g.toList := by
      rw [getElem!_pos g 0 hgSize]
      exact Array.getElem_mem_toList hgSize
    have hp : g[0]!.2.prime.toNat = p := (hg.1 _ hmem).1
    rw [← hp]
    letI : Fact (Nat.Prime g[0]!.2.prime.toNat) := hp.symm ▸ inferInstanceAs (Fact (Nat.Prime p))
    apply (Refinement.canonicalRep_iff_canonical _).mp
    rcases divmodAux_preserves_canonical_remainder g g[0]!.1.deg g[0]!.2.inv
      g[0]!.2.prime h.2.2.2.2.1 h.1 h.2.2.2.2.2.1 rfl rfl h.2.1 h.2.2.1
      #[] f h.2.2.2.1 h.2.2.2.2.2.2.1 h.2.2.2.2.2.2.2 with
      ⟨hs, hr, hn⟩
    exact ⟨hs, hn, wf_of_reducedB _ _ hr⟩
  next _ => exact hf

private theorem degree_lt_of_canonical_head {p : Nat} [Fact (Nat.Prime p)]
    (r g : SparsePolyZp) (hr : Canonical p r) (hg : Canonical p g)
    (hgSize : 0 < g.size)
    (hlt : r.isEmpty = true ∨ r[0]!.1.deg < g[0]!.1.deg) :
    (toPoly p r).degree < (toPoly p g).degree := by
  rw [Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head p g hg hgSize]
  by_cases hempty : r.size = 0
  · rw [Array.eq_empty_of_size_eq_zero hempty, toPoly_empty]
    simp
  · have hsize := Nat.pos_of_ne_zero hempty
    have hdeg := hlt.resolve_left (by simpa [Array.isEmpty_iff] using hempty)
    rw [Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head p r hr hsize]
    rw [getElem!_pos r 0 hsize, getElem!_pos g 0 hgSize] at hdeg
    exact WithBot.coe_lt_coe.mpr hdeg

private theorem pass8_divmodAux_eq_div_modByMonic
    (f g : SparsePolyZp) (p : UInt64) [Fact (Nat.Prime p.toNat)]
    (inv : Zp) (hp : 0 < p.toNat) (hg : ¬g.isEmpty)
    (hgred : ReducedB g p) (hip : inv.prime = p) (hinv : (inv * g[0]!.2).val = 1)
    (hgs : Sorted g) (hfs : Sorted f) (hfred : ReducedB f p) (hfnz : NonZeroB f)
    (hgc : Canonical p.toNat g) (hmonic : (toPoly p.toNat g).Monic) :
    let out := divmodAux g g[0]!.1.deg inv p hp hg hgred rfl hip hinv hgs #[] f hfs hfred hfnz
    (toPoly p.toNat out.1, toPoly p.toNat out.2) =
      (toPoly p.toNat f /ₘ toPoly p.toNat g, toPoly p.toNat f %ₘ toPoly p.toNat g) := by
  intro out
  have hgSize : 0 < g.size := Nat.pos_of_ne_zero (fun h => hg (by simp [Array.eq_empty_of_size_eq_zero h]))
  have hequation :
      toPoly p.toNat out.1 * toPoly p.toNat g + toPoly p.toNat out.2 =
        toPoly p.toNat f := by
    simpa only [toPoly_empty, zero_mul, zero_add] using
      pass8_divmodAux_preserves_equation g g[0]!.1.deg inv p hp hg hgred rfl hip hinv hgs
        #[] f hfs hfred hfnz
  obtain ⟨hs, hr, hn⟩ := divmodAux_preserves_canonical_remainder g g[0]!.1.deg inv p
    hp hg hgred rfl hip hinv hgs #[] f hfs hfred hfnz
  have hc : Canonical p.toNat out.2 :=
    (Refinement.canonicalRep_iff_canonical _).mp ⟨hs, hn, wf_of_reducedB _ _ hr⟩
  have hlt := divmodAux_snd_deg_lt g g[0]!.1.deg inv p hp hg hgred rfl hip hinv hgs
    #[] f hfs hfred hfnz
  have hdegree := degree_lt_of_canonical_head out.2 g hc hgc hgSize hlt
  obtain ⟨hq, hr⟩ := Polynomial.div_modByMonic_unique
    (toPoly p.toNat out.1) (toPoly p.toNat out.2) hmonic
    ⟨by simpa only [add_comm, mul_comm] using hequation, hdegree⟩
  exact Prod.ext hq.symm hr.symm

private theorem pass8_divmodAux_eq_mod
    (f g : SparsePolyZp) (p : UInt64) [Fact (Nat.Prime p.toNat)]
    (inv : Zp) (hp : 0 < p.toNat) (hg : ¬g.isEmpty)
    (hgred : ReducedB g p) (hip : inv.prime = p) (hinv : (inv * g[0]!.2).val = 1)
    (hgs : Sorted g) (hfs : Sorted f) (hfred : ReducedB f p) (hfnz : NonZeroB f)
    (hgc : Canonical p.toNat g) :
    let out := divmodAux g g[0]!.1.deg inv p hp hg hgred rfl hip hinv hgs #[] f hfs hfred hfnz
    toPoly p.toNat out.2 = toPoly p.toNat f % toPoly p.toNat g := by
  intro out
  have hgSize : 0 < g.size := Nat.pos_of_ne_zero (fun h => hg (by simp [Array.eq_empty_of_size_eq_zero h]))
  have hequation :
      toPoly p.toNat out.1 * toPoly p.toNat g + toPoly p.toNat out.2 =
        toPoly p.toNat f := by
    simpa only [toPoly_empty, zero_mul, zero_add] using
      pass8_divmodAux_preserves_equation g g[0]!.1.deg inv p hp hg hgred rfl hip hinv hgs
        #[] f hfs hfred hfnz
  obtain ⟨hs, hr, hn⟩ := divmodAux_preserves_canonical_remainder g g[0]!.1.deg inv p
    hp hg hgred rfl hip hinv hgs #[] f hfs hfred hfnz
  have hc : Canonical p.toNat out.2 :=
    (Refinement.canonicalRep_iff_canonical _).mp ⟨hs, hn, wf_of_reducedB _ _ hr⟩
  have hlt := divmodAux_snd_deg_lt g g[0]!.1.deg inv p hp hg hgred rfl hip hinv hgs
    #[] f hfs hfred hfnz
  have hdegree := degree_lt_of_canonical_head out.2 g hc hgc hgSize hlt
  have hdivides : toPoly p.toNat g ∣ toPoly p.toNat f - toPoly p.toNat out.2 := by
    refine ⟨toPoly p.toNat out.1, ?_⟩
    rw [← hequation]
    ring
  have hgne : toPoly p.toNat g ≠ 0 := by
    intro hzero
    rw [hzero, Polynomial.degree_zero] at hdegree
    exact (not_lt_bot hdegree)
  rw [Polynomial.mod_eq_of_dvd_sub hdivides, (Polynomial.mod_eq_self_iff hgne).mpr hdegree]

-- Track the Euclidean gcd and both coefficients modulo the word prime.
-- The first remainder is congruent to old_s * a and the second to s * a.
-- The Euclidean update preserves both claims; final normalization of s
-- to the interval [0,p) changes only its representative.
private theorem extGcdCongruence (p : Nat) (a : ZMod p)
    (old_r r old_s s : Int) (hOldNonneg : 0 ≤ old_r) (hNonneg : 0 ≤ r)
    (hOld : (old_r : ZMod p) = (old_s : ZMod p) * a)
    (hCur : (r : ZMod p) = (s : ZMod p) * a) :
    let out := Zp.extGcdAux old_r r old_s s
    out.1 = (Int.gcd old_r r : Int) ∧
      (out.1 : ZMod p) = (out.2 : ZMod p) * a := by
  dsimp only
  by_cases hr : r = 0
  · subst r
    rw [Zp.extGcdAux]
    simp [Int.natAbs_of_nonneg hOldNonneg, hOld]
  · rw [Zp.extGcdAux, dif_neg (by simpa using hr : ¬(r == 0) = true)]
    dsimp only
    have hrem : old_r - old_r / r * r = old_r % r := by
      have h := Int.mul_ediv_add_emod old_r r
      rw [mul_comm r (old_r / r)] at h
      omega
    rw [hrem]
    have hnext : ((old_r % r : Int) : ZMod p) =
        ((old_s - old_r / r * s : Int) : ZMod p) * a := by
      rw [← hrem, Int.cast_sub, Int.cast_mul, Int.cast_sub, Int.cast_mul, hOld, hCur]
      ring
    rw [show Int.gcd old_r r = Int.gcd r (old_r % r) by
      rw [Int.gcd_comm r, Int.gcd_emod]]
    exact extGcdCongruence p a r (old_r % r) s (old_s - old_r / r * s)
      hNonneg (Int.emod_nonneg _ hr) hCur hnext
termination_by r.natAbs
decreasing_by
  have hlt := Int.emod_lt old_r hr
  rw [← Int.natAbs_of_nonneg (Int.emod_nonneg old_r hr)] at hlt
  exact_mod_cast hlt

/-- The inverse used by the Pass 8 coefficient binding is reduced and
multiplies a nonzero reduced coefficient to one. -/
theorem inv_val_toZMod_mul (p : UInt64) [Fact (Nat.Prime p.toNat)] (c : Zp)
    (hprime : c.prime = p) (hval : c.val.toNat < p.toNat) (hnz : c.val ≠ 0) :
    Zp.Reduced p.toNat c.inv ∧ Zp.toZMod p.toNat c.inv * Zp.toZMod p.toNat c = 1 := by
  let a : ZMod p.toNat := Zp.toZMod p.toNat c
  let out := Zp.extGcdAux (p.toNat : Int) (c.val.toNat : Int) 0 1
  have hpgcd : Int.gcd (p.toNat : Int) (c.val.toNat : Int) = 1 := by
    change Nat.Coprime p.toNat c.val.toNat
    apply (Nat.Prime.coprime_iff_not_dvd (Fact.out : Nat.Prime p.toNat)).mpr
    intro hdiv
    have hpos : 0 < c.val.toNat := Nat.pos_of_ne_zero (fun h => hnz (UInt64.toNat_inj.mp h))
    exact (Nat.not_le_of_lt hval) (Nat.le_of_dvd hpos hdiv)
  obtain ⟨hfst, heq⟩ := extGcdCongruence p.toNat a (p.toNat : Int) (c.val.toNat : Int) 0 1
    (by simp) (by simp) (by simp) (by simp [a, Zp.toZMod])
  change out.1 = _ at hfst
  change (out.1 : ZMod p.toNat) = _ at heq
  rw [hpgcd] at hfst
  rw [hfst] at heq
  let rem := out.2 % (p.toNat : Int)
  have hpos : (0 : Int) < (p.toNat : Int) := by exact_mod_cast (Fact.out : Nat.Prime p.toNat).pos
  have hrNonneg : 0 ≤ rem := Int.emod_nonneg _ (ne_of_gt hpos)
  have hrLt : rem < (p.toNat : Int) := Int.emod_lt_of_pos _ hpos
  have hrWord : rem.toNat < UInt64.size := by
    have h : rem.toNat < p.toNat := by omega
    exact h.trans p.toNat_lt
  have hInv : c.inv.val.toNat = rem.toNat := by
    unfold Zp.inv Zp.modInv
    rw [hprime, if_neg (by simpa using hnz : ¬(c.val == 0) = true)]
    change (if rem < 0 then rem + p.toNat else rem).toNat.toUInt64.toNat = rem.toNat
    rw [if_neg (not_lt_of_ge hrNonneg), Nat.toUInt64_eq, UInt64.toNat_ofNat_of_lt' hrWord]
  refine ⟨⟨congrArg UInt64.toNat hprime, ?_⟩, ?_⟩
  · rw [hInv]
    omega
  change (c.inv.val.toNat : ZMod p.toNat) * a = 1
  rw [hInv, ← Int.cast_natCast, Int.toNat_of_nonneg hrNonneg, ZMod.intCast_mod]
  simpa using heq.symm

private theorem pass8_reducedB_of_wellFormed (p : UInt64) (f : SparsePolyZp)
    (hf : WellFormed_arr p.toNat f) : ReducedB f p := by
  change reducedListB p f.toList = true
  change AllReduced p.toNat f.toList at hf
  generalize f.toList = terms at *
  induction terms with
  | nil => rfl
  | cons a rest ih =>
    apply (reducedListB_cons _ _ _).mpr
    have ha := hf a List.mem_cons_self
    refine ⟨⟨UInt64.lt_iff_toNat_lt.mpr ha.2, UInt64.toNat_inj.mp ha.1⟩, ih ?_⟩
    exact fun term ht => hf term (List.mem_cons_of_mem _ ht)

private theorem pass8_divmod_guard (p : UInt64) [Fact (Nat.Prime p.toNat)] (f g : SparsePolyZp)
    (hf : Canonical p.toNat f) (hg : Canonical p.toNat g)
    (hs : 0 < g.size) :
    g[0]!.2.prime = p ∧
    (¬g.isEmpty ∧ ((g[0]!.2.inv * g[0]!.2).val = 1) ∧
      Sorted g ∧ Sorted f ∧ 0 < g[0]!.2.prime.toNat ∧
      ReducedB g g[0]!.2.prime ∧ ReducedB f g[0]!.2.prime ∧ NonZeroB f) := by
  have hprime := (Fact.out : Nat.Prime p.toNat)
  have hhead : g[0]!.2.prime = p := by
    rw [getElem!_pos g 0 hs]
    exact UInt64.toNat_inj.mp (hg.1 _ (Array.getElem_mem_toList hs)).1
  have hmem : g[0]! ∈ g.toList := by
    rw [getElem!_pos g 0 hs]
    exact Array.getElem_mem_toList hs
  have hInv := inv_val_toZMod_mul p g[0]!.2 hhead (hg.1 _ hmem).2 (hg.2.2 _ hmem)
  have hprimeNat : g[0]!.2.prime.toNat = p.toNat := congrArg UInt64.toNat hhead
  have hInvPrime : g[0]!.2.inv.prime.toNat = p.toNat := hprimeNat
  have hfield : Zp.toZMod p.toNat (g[0]!.2.inv * g[0]!.2) = 1 := by
    rw [Zp.toZMod_mul _ _ _ hInvPrime hprimeNat hprime.pos]
    exact hInv.2
  have hinv : (g[0]!.2.inv * g[0]!.2).val = 1 := by
    apply UInt64.toNat_inj.mp
    have hlt : (g[0]!.2.inv * g[0]!.2).val.toNat < p.toNat := by
      rw [Zp_mul_val_toNat _ _ (by rw [hInvPrime]; exact hprime.pos), hInvPrime]
      exact Nat.mod_lt _ hprime.pos
    simpa [Zp.toZMod, ZMod.val_natCast, Nat.mod_eq_of_lt hlt,
      ZMod.val_one_eq_one_mod, Nat.mod_eq_of_lt hprime.one_lt] using congrArg ZMod.val hfield
  have hfr := (Refinement.canonicalRep_iff_canonical f).mpr hf
  have hgr := (Refinement.canonicalRep_iff_canonical g).mpr hg
  refine ⟨hhead, ?_, hinv, hgr.1, hfr.1, ?_, ?_, ?_, hfr.2.1⟩
  · simp only [Array.isEmpty_iff]
    exact fun h => by simp [h] at hs
  · rw [hhead]
    exact hprime.pos
  · rw [hhead]
    exact pass8_reducedB_of_wellFormed p g hg.1
  · rw [hhead]
    exact pass8_reducedB_of_wellFormed p f hf.1



/-- The actual Pass 8 division binding returns the mathematical quotient and
remainder on canonical inputs with a monic divisor, not its invalid-input
fallback. -/
theorem divmod_eq_div_modByMonic
    (p : UInt64) [Fact (Nat.Prime p.toNat)] (f g : SparsePolyZp)
    (hf : Canonical p.toNat f) (hg : Canonical p.toNat g)
    (hs : 0 < g.size) (hm : (toPoly p.toNat g).Monic) :
    (toPoly p.toNat (divmod f g).1, toPoly p.toNat (divmod f g).2) =
      (toPoly p.toNat f /ₘ toPoly p.toNat g, toPoly p.toNat f %ₘ toPoly p.toNat g) := by
  obtain ⟨hprime, hguard⟩ := pass8_divmod_guard p f g hf hg hs
  subst p
  rw [divmod, dif_pos hguard]
  exact pass8_divmodAux_eq_div_modByMonic f g g[0]!.2.prime g[0]!.2.inv
    hguard.2.2.2.2.1 hguard.1 hguard.2.2.2.2.2.1 rfl hguard.2.1
    hguard.2.2.1 hguard.2.2.2.1 hguard.2.2.2.2.2.2.1 hguard.2.2.2.2.2.2.2 hg hm


private theorem canonical_push {p : Nat} (q : SparsePolyZp) (term : UMonomial × Zp)
    (hq : Canonical p q) (hp : term.2.prime.toNat = p)
    (hval : term.2.val.toNat < p) (hnz : term.2.val ≠ 0)
    (hbefore : ∀ x ∈ q.toList, term.1.deg < x.1.deg) :
    Canonical p (q.push term) := by
  refine ⟨?_, ?_, ?_⟩
  · intro x hx
    rw [Array.toList_push, List.mem_append, List.mem_singleton] at hx
    rcases hx with hx | rfl
    · exact hq.1 x hx
    · exact ⟨hp, hval⟩
  · rw [Array.toList_push, List.isChain_iff_pairwise, List.pairwise_append]
    refine ⟨List.isChain_iff_pairwise.mp hq.2.1, List.pairwise_singleton _ _, ?_⟩
    intro a ha b hb
    rw [List.mem_singleton.mp hb]
    exact hbefore a ha
  · intro x hx
    rw [Array.toList_push, List.mem_append, List.mem_singleton] at hx
    rcases hx with hx | rfl
    · exact hq.2.2 x hx
    · exact hnz

private theorem divmodAux_preserves_canonical_quotient
    (g : SparsePolyZp) (dg : Nat) (inv : Zp) (p : UInt64)
    (hp : 0 < p.toNat) (hg : ¬g.isEmpty)
    (hgred : ReducedB g p) (hdg : g[0]!.1.deg = dg)
    (hip : inv.prime = p) (hinv : (inv * g[0]!.2).val = 1)
    (hgs : Sorted g)
    (q r : SparsePolyZp) (hrs : Sorted r) (hrred : ReducedB r p) (hrnz : NonZeroB r)
    (hqc : Canonical p.toNat q)
    (hbefore : ¬r.isEmpty → dg ≤ r[0]!.1.deg →
      ∀ x ∈ q.toList, r[0]!.1.deg - dg < x.1.deg) :
    Canonical p.toNat
      (divmodAux g dg inv p hp hg hgred hdg hip hinv hgs q r hrs hrred hrnz).1 := by
  induction q, r, hrs, hrred, hrnz using
      divmodAux.induct g dg inv p hp hg hgred hdg hip hinv hgs with
  | case1 q r hrs hrred hrnz hempty =>
    rw [divmodAux, dif_pos hempty]
    exact hqc
  | case2 q r hrs hrred hrnz hempty dr hlt =>
    rw [divmodAux, dif_neg hempty, dif_pos hlt]
    exact hqc
  | case3 q r hrs hrred hrnz hempty dr hlt coeff shift term rNext qNext hrs' hcoeff hprod _ hrred' hrnz' ih =>
    rw [divmodAux, dif_neg hempty, dif_neg hlt]
    apply ih
    · have hrhead : r[0]! ∈ r.toList := by
        rw [toList_cons_of_ne_empty r hempty]
        exact List.mem_cons_self
      have hghead : g[0]! ∈ g.toList := by
        rw [toList_cons_of_ne_empty g hg]
        exact List.mem_cons_self
      obtain ⟨hrprime, hrval⟩ := wf_of_reducedB p r hrred _ hrhead
      have hrword := UInt64.toNat_inj.mp hrprime
      have hgword := UInt64.toNat_inj.mp ((wf_of_reducedB p g hgred _ hghead).1)
      have hcoeffVal : coeff.val.toNat < p.toNat := by
        change (r[0]!.2 * inv).val.toNat < p.toNat
        rw [Zp_mul_val_toNat _ _ (by rw [hrword]; exact hp), hrword]
        exact Nat.mod_lt _ hp
      have hnonzero : nonzeroListB r.toList = true := hrnz
      have hrNonZero := ((nonzeroListB_cons _ _).mp
        (toList_cons_of_ne_empty r hempty ▸ hnonzero)).1
      have hmul : (coeff * g[0]!.2).val = r[0]!.2.val :=
        Zp_mul3_lc r[0]!.2 inv g[0]!.2 p hrword hip hgword
          (UInt64.lt_iff_toNat_lt.mpr hrval) hinv hp
      have hcoeffNonZero : coeff.val ≠ 0 := by
        intro hzero
        have hv := Zp_mul_val_toNat coeff g[0]!.2 (by rw [hcoeff]; exact hp)
        rw [hmul, hzero] at hv
        apply hrNonZero
        apply UInt64.toNat_inj.mp
        simpa using hv
      exact canonical_push q (⟨shift⟩, coeff) hqc (congrArg UInt64.toNat hcoeff)
        hcoeffVal hcoeffNonZero (hbefore hempty (Nat.le_of_not_lt hlt))
    · intro hrNext hdgNext x hx
      have hdrop := divmod_step_drop g r dg inv p hp hg hgs hgred hdg hip hinv
        hempty hrs hrred hrnz (Nat.le_of_not_lt hlt)
      have hnextHead : rNext[0]! ∈ rNext.toList := by
        rw [toList_cons_of_ne_empty rNext hrNext]
        exact List.mem_cons_self
      have hdec : rNext[0]!.1.deg < r[0]!.1.deg := hdrop _ hnextHead
      change x ∈ (q.push (⟨shift⟩, coeff)).toList at hx
      rw [Array.toList_push, List.mem_append, List.mem_singleton] at hx
      rcases hx with hx | rfl
      · have hprev := hbefore hempty (Nat.le_of_not_lt hlt) x hx
        omega
      · change rNext[0]!.1.deg - dg < r[0]!.1.deg - dg
        omega

/-- The quotient is already canonical; no re-encoding or repair is needed. -/
theorem quotient_canonical (p : UInt64) [Fact (Nat.Prime p.toNat)] (f g : SparsePolyZp)
    (hf : Canonical p.toNat f) (hg : Canonical p.toNat g)
    (hs : 0 < g.size) :
    Canonical p.toNat (divmod f g).1 := by
  obtain ⟨hprime, hguard⟩ := pass8_divmod_guard p f g hf hg hs
  subst p
  rw [divmod, dif_pos hguard]
  exact divmodAux_preserves_canonical_quotient g g[0]!.1.deg g[0]!.2.inv g[0]!.2.prime
    hguard.2.2.2.2.1 hguard.1 hguard.2.2.2.2.2.1 rfl rfl hguard.2.1
    hguard.2.2.1 #[] f hguard.2.2.2.1 hguard.2.2.2.2.2.2.1 hguard.2.2.2.2.2.2.2
    (by simp [Canonical, WellFormed_arr, AllReduced]) (by simp)

private theorem remainder_eq_mod
    (p : UInt64) [Fact (Nat.Prime p.toNat)] (f g : SparsePolyZp)
    (hf : Canonical p.toNat f) (hg : Canonical p.toNat g)
    (hs : 0 < g.size) :
    toPoly p.toNat (divmod f g).2 = toPoly p.toNat f % toPoly p.toNat g := by
  obtain ⟨hprime, hguard⟩ := pass8_divmod_guard p f g hf hg hs
  subst p
  rw [divmod, dif_pos hguard]
  exact pass8_divmodAux_eq_mod f g g[0]!.2.prime g[0]!.2.inv
    hguard.2.2.2.2.1 hguard.1 hguard.2.2.2.2.2.1 rfl hguard.2.1
    hguard.2.2.1 hguard.2.2.2.1 hguard.2.2.2.2.2.2.1 hguard.2.2.2.2.2.2.2 hg


private theorem normalizedGcd_comm {R : Type*} [EuclideanDomain R]
    [DecidableEq R] [NormalizationMonoid R] (a b : R) :
    normalize (EuclideanDomain.gcd a b) = normalize (EuclideanDomain.gcd b a) :=
  normalize_eq_normalize
    (EuclideanDomain.dvd_gcd (EuclideanDomain.gcd_dvd_right _ _) (EuclideanDomain.gcd_dvd_left _ _))
    (EuclideanDomain.dvd_gcd (EuclideanDomain.gcd_dvd_right _ _) (EuclideanDomain.gcd_dvd_left _ _))

/-- The sparse Euclidean loop computes the same gcd up to a unit, and its
operational fallback is unreachable. -/
private theorem gcdAux_normalize_eq (p : UInt64) [Fact (Nat.Prime p.toNat)]
    (f g : SparsePolyZp) (hf : Canonical p.toNat f) (hg : Canonical p.toNat g) :
    let result := SparsePolyZp.gcdAux f g
    Canonical p.toNat result ∧
      normalize (toPoly p.toNat result) =
        normalize (EuclideanDomain.gcd (toPoly p.toNat f) (toPoly p.toNat g)) := by
  dsimp only
  rw [SparsePolyZp.gcdAux]
  split
  · rename_i hempty
    exact ⟨hf, by simp [Array.empty_of_isEmpty hempty]⟩
  · rename_i hnonempty
    have hsize : 0 < g.size := Nat.pos_of_ne_zero
      (fun h => hnonempty (Array.isEmpty_iff_size_eq_zero.mpr h))
    let r := (divmod f g).2
    have hrem : toPoly p.toNat r = toPoly p.toNat f % toPoly p.toNat g :=
      remainder_eq_mod p f g hf hg hsize
    have hcanon : Canonical p.toNat r := remainder_canonical p.toNat f g hf hg
    have hgcd := calc
      normalize (EuclideanDomain.gcd (toPoly p.toNat f) (toPoly p.toNat g)) =
          normalize (EuclideanDomain.gcd (toPoly p.toNat g) (toPoly p.toNat f)) :=
        normalizedGcd_comm _ _
      _ = normalize (EuclideanDomain.gcd (toPoly p.toNat r) (toPoly p.toNat g)) := by
        rw [EuclideanDomain.gcd_val, hrem]
      _ = normalize (EuclideanDomain.gcd (toPoly p.toNat g) (toPoly p.toNat r)) :=
        normalizedGcd_comm _ _
    dsimp only
    split
    · rename_i hrEmpty
      have hr : r = #[] := Array.empty_of_isEmpty hrEmpty
      exact ⟨hg, by rw [hgcd, hr]; simp⟩
    · rename_i hrNonempty
      have hrsize : 0 < r.size := Nat.pos_of_ne_zero
        (fun h => hrNonempty (Array.isEmpty_iff_size_eq_zero.mpr h))
      have hgDegree := Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
        p.toNat g hg hsize
      have hrDegree := Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head
        p.toNat r hcanon hrsize
      have hgne : toPoly p.toNat g ≠ 0 := by
        intro hzero
        rw [hzero, Polynomial.degree_zero] at hgDegree
        contradiction
      have hdlt := Polynomial.degree_mod_lt (toPoly p.toNat f) hgne
      rw [← hrem, hrDegree, hgDegree] at hdlt
      have hdecrease : r[0]!.1.deg < g[0]!.1.deg := by
        rw [getElem!_pos r 0 hrsize, getElem!_pos g 0 hsize]
        exact WithBot.coe_lt_coe.mp hdlt
      rw [dif_pos hdecrease]
      obtain ⟨hres, hsem⟩ := gcdAux_normalize_eq p g r hg hcanon
      exact ⟨hres, hsem.trans hgcd.symm⟩
termination_by if g.isEmpty then 0 else g[0]!.1.deg + 1
decreasing_by
  change (if r.isEmpty then 0 else r[0]!.1.deg + 1) <
    (if g.isEmpty then 0 else g[0]!.1.deg + 1)
  rw [if_neg (show ¬ r.isEmpty by assumption), if_neg (show ¬ g.isEmpty by assumption)]
  omega


private theorem scalarMul_eq_scaleByMonomial {p : Nat} (f : SparsePolyZp) (c : Zp)
    (hf : Canonical p f) (hc : Zp.Reduced p c) (hnz : c.val ≠ 0) :
    SparsePolyZp.scalarMul c f = SparsePolyZp.scaleByMonomial ⟨0⟩ c f := by
  unfold SparsePolyZp.scalarMul SparsePolyZp.scaleByMonomial
  rw [if_neg hnz, ← Array.toList_inj, Array.toList_filterMap, Array.toList_filterMap]
  apply List.filterMap_congr
  intro x hx
  have hprime : x.2.prime = c.prime := UInt64.toNat_inj.mp ((hf.1 x hx).1.trans hc.1.symm)
  have hmul : x.2 * c = c * x.2 := by
    change Zp.mk ((x.2.val.toNat * c.val.toNat) % x.2.prime.toNat).toUInt64 x.2.prime =
      Zp.mk ((c.val.toNat * x.2.val.toNat) % c.prime.toNat).toUInt64 c.prime
    rw [hprime, Nat.mul_comm x.2.val.toNat c.val.toNat]
  have hmono : UMonomial.mk (0 + x.1.deg) = x.1 := by
    cases x.1
    simp
  cases x with
  | mk m z =>
    change (if (z * c).val = 0 then none else some (m, z * c)) =
      (if (c * z).val = 0 then none else some (UMonomial.mk (0 + m.deg), c * z))
    rw [hmul, hmono]

private theorem makeMonic_refines (p : UInt64) [Fact (Nat.Prime p.toNat)]
    (f : SparsePolyZp) (hf : Canonical p.toNat f) :
    Canonical p.toNat (SparsePolyZp.makeMonic f) ∧
      toPoly p.toNat (SparsePolyZp.makeMonic f) = normalize (toPoly p.toNat f) := by
  unfold SparsePolyZp.makeMonic
  split
  · rename_i hempty
    exact ⟨hf, by simp [Array.empty_of_isEmpty hempty]⟩
  · rename_i hnonempty
    have hs : 0 < f.size := Nat.pos_of_ne_zero
      (fun h => hnonempty (Array.isEmpty_iff_size_eq_zero.mpr h))
    have hin : f[0]! ∈ f.toList := by rw [getElem!_pos f 0 hs]; exact Array.getElem_mem_toList hs
    obtain ⟨hp, hv⟩ := hf.1 _ hin
    have hnz := hf.2.2 _ hin
    let c := f[0]!.2.inv
    obtain ⟨hc, hinverse⟩ := inv_val_toZMod_mul p f[0]!.2 (UInt64.toNat_inj.mp hp) hv hnz
    have hcz : c.val ≠ 0 := by
      intro hzero
      change (c.val.toNat : ZMod p.toNat) * Zp.toZMod p.toNat f[0]!.2 = 1 at hinverse
      simp [hzero] at hinverse
    rw [scalarMul_eq_scaleByMonomial f c hf hc hcz]
    have hpos := (Fact.out : Nat.Prime p.toNat).pos
    refine ⟨SparsePolyZp.Canonical.scaleByMonomial _ hpos _ c hc f hf, ?_⟩
    rw [SparsePolyZp.toPoly_scaleByMonomial _ hpos _ _ hc _ hf.1]
    change Polynomial.monomial 0 (Zp.toZMod p.toNat c) * toPoly p.toNat f =
      normalize (toPoly p.toNat f)
    have hdeg := Refinement.StrictSquarefreeZp.sparsePolyZp_toPoly_degree_eq_head p.toNat f hf hs
    have hnat := Polynomial.natDegree_eq_of_degree_eq_some hdeg
    have hlc : (toPoly p.toNat f).leadingCoeff = Zp.toZMod p.toNat f[0]!.2 := by
      rw [Polynomial.leadingCoeff, hnat, getElem!_pos f 0 hs]
      exact Refinement.StrictSquarefreeZp.listSum_coeff_of_mem_chain _ _ _ hf.2.1
        (Array.getElem_mem_toList hs)
    have hcoeff : Zp.toZMod p.toNat c = ((toPoly p.toNat f).leadingCoeff)⁻¹ := by
      rw [← hlc] at hinverse
      exact eq_inv_of_mul_eq_one_left hinverse
    have hfieldNonzero : (toPoly p.toNat f).leadingCoeff ≠ 0 := by
      intro hzero
      rw [← hlc, hzero, mul_zero] at hinverse
      exact zero_ne_one hinverse
    rw [Polynomial.monomial_zero_left, hcoeff, normalize_apply, Polynomial.coe_normUnit, mul_comm]
    congr 2
    simp [normUnit, hfieldNonzero]

/-- The GCD instance selected by Pass 8 is canonical and denotes the
normalized mathematical GCD. -/
theorem gcd_refines (p : UInt64) [Fact (Nat.Prime p.toNat)]
    (f g : SparsePolyZp) (hf : Canonical p.toNat f) (hg : Canonical p.toNat g) :
    Canonical p.toNat (SparsePolyZp.gcd f g) ∧
      toPoly p.toNat (SparsePolyZp.gcd f g) =
        normalize (EuclideanDomain.gcd (toPoly p.toNat f) (toPoly p.toNat g)) := by
  obtain ⟨hc, hv⟩ := gcdAux_normalize_eq p f g hf hg
  obtain ⟨hc', hv'⟩ := makeMonic_refines p (SparsePolyZp.gcdAux f g) hc
  exact ⟨hc', hv'.trans hv⟩

end Refinement.Pass8SparseDivision
