import CLPoly.Refinement.Recombine

/-! Equality of the concrete integer-array operations selected by Pass 8
and the operations consumed by the Strict Hensel step. -/

set_option autoImplicit false

open Polynomial
open CLPoly.Math

namespace Refinement.StrictHensel

private theorem coeff_zero_of_degree_absent (terms : List (UMonomial × Int)) (d : Nat)
    (h : ∀ term ∈ terms, term.1.deg ≠ d) :
    ((terms.map (fun t => Polynomial.monomial t.1.deg t.2)).sum).coeff d = 0 := by
  induction terms with
  | nil => simp
  | cons t ts ih =>
    simp only [List.map_cons, List.sum_cons, Polynomial.coeff_add, Polynomial.coeff_monomial,
      if_neg (h t (by simp)), zero_add]
    exact ih fun u hu => h u (by simp [hu])

private theorem sparseZZ_toPoly_inj (a b : SparsePolyZZ)
    (ha : StrictPolynomialMod.SparsePolyZZCanonical a)
    (hb : StrictPolynomialMod.SparsePolyZZCanonical b)
    (heq : a.toPoly = b.toPoly) : a = b := by
  let descending := fun (x y : UMonomial × Int) => x.1.deg > y.1.deg
  haveI : Trans descending descending descending := ⟨fun h k => Nat.lt_trans k h⟩
  have ha' : a.toList.Pairwise descending := ha.1.pairwise
  have hb' : b.toList.Pairwise descending := hb.1.pairwise
  have subset (f g : SparsePolyZZ)
      (hf : StrictPolynomialMod.SparsePolyZZCanonical f)
      (hg : StrictPolynomialMod.SparsePolyZZCanonical g)
      (hsame : f.toPoly = g.toPoly) :
      ∀ t ∈ f.toList, t ∈ g.toList := by
    intro t htf
    have hcoeff := StrictRecombine.sparsePolyZZ_toPoly_coeff_of_mem f hf t htf
    rw [hsame] at hcoeff
    by_cases hdegree : ∃ u ∈ g.toList, u.1.deg = t.1.deg
    · obtain ⟨u, hu, hd⟩ := hdegree
      have he := StrictRecombine.sparsePolyZZ_toPoly_coeff_of_mem g hg u hu
      rw [hd, hcoeff] at he
      have hterm : t = u := by
        rcases t with ⟨⟨dt⟩, ct⟩
        rcases u with ⟨⟨du⟩, cu⟩
        change du = dt at hd
        change ct = cu at he
        cases hd
        cases he
        rfl
      exact hterm ▸ hu
    · have hz : g.toPoly.coeff t.1.deg = 0 := by
        unfold SparsePolyZZ.toPoly
        exact coeff_zero_of_degree_absent g.toList _ (fun u hu he => hdegree ⟨u, hu, he⟩)
      exact False.elim (hf.2 t htf (hcoeff.symm.trans hz))
  have nodup (terms : List (UMonomial × Int)) (hp : terms.Pairwise descending) :
      terms.Nodup := by
    change terms.Pairwise (· ≠ ·)
    apply hp.imp
    intro x y hxy he
    subst y
    exact Nat.lt_irrefl _ hxy
  have hperm : a.toList.Perm b.toList :=
    (List.perm_ext_iff_of_nodup (nodup _ ha') (nodup _ hb')).2
      fun t => ⟨subset a b ha hb heq t, subset b a hb ha heq.symm t⟩
  exact Array.toList_inj.mp (hperm.eq_of_pairwise
    (fun _ _ _ _ hab hba => False.elim (Nat.lt_asymm hab hba)) ha' hb')

private theorem toPolyMod_zero_eq (f : SparsePolyZZ) : toPolyMod 0 f = f.toPoly := by
  change Polynomial.map (Int.castRingHom Int) _ = _
  simp

private theorem addReal_toPoly (a b : SparsePolyZZ) :
    (SparsePolyZZ.addReal a b).toPoly = a.toPoly + b.toPoly := by
  rw [SparsePolyZZ.addReal, StrictRecombine.normalization_toPoly]
  simp [SparsePolyZZ.toPoly]

private theorem subReal_toPoly (a b : SparsePolyZZ) :
    (SparsePolyZZ.subReal a b).toPoly = a.toPoly - b.toPoly := by
  rw [SparsePolyZZ.subReal, StrictRecombine.normalization_toPoly]
  simp only [SparsePolyZZ.toPoly, Array.toList_append, Array.toList_map, List.map_append,
    List.sum_append, List.map_map, sub_eq_add_neg]
  congr 1
  induction b.toList with
  | nil => simp
  | cons t ts ih =>
    simp only [Function.comp_def, Polynomial.monomial_neg] at ih
    simp [Function.comp_def, Polynomial.monomial_neg, ih, add_comm]

private theorem mulReal_toPoly (a b : SparsePolyZZ) :
    (SparsePolyZZ.mulReal a b).toPoly = a.toPoly * b.toPoly := by
  rw [SparsePolyZZ.mulReal, StrictRecombine.normalization_toPoly]
  simp only [SparsePolyZZ.toPoly, Array.toList_flatMap, Array.toList_map]
  let mon := fun t : UMonomial × Int => Polynomial.monomial t.1.deg t.2
  have row (t : UMonomial × Int) (xs : List (UMonomial × Int)) :
      ((xs.map fun u => Polynomial.monomial (t.1.deg + u.1.deg) (t.2 * u.2)).sum) =
        mon t * (xs.map mon).sum := by
    induction xs with
    | nil => simp
    | cons u us ih =>
      simp only [List.map_cons, List.sum_cons, mul_add, ← Polynomial.monomial_mul_monomial, mon] at *
      rw [ih]
  induction a.toList with
  | nil => simp
  | cons t ts ih =>
    simp only [List.flatMap_cons, List.map_append, List.sum_append, List.map_map,
      List.map_cons, List.sum_cons, add_mul]
    rw [ih]
    congr 1
    exact row t b.toList

/-- The Pass 8 integer multiplication binding and the Strict multiplication
produce the same canonical array, not just the same decoded product. -/
theorem pass8_hensel_mul (termination : Generated.StrictHensel.DivmodTermination)
    (a b : SparsePolyZZ) :
    (strictHenselRawOps termination).mul a b = .ok (a * b) := by
  obtain ⟨output, hrun, hpoly⟩ := strictHenselRawOps_mul_refines termination 0 a b
  rw [hrun]
  congr 1
  apply sparseZZ_toPoly_inj
  · exact strictHenselRawOps_mul_canonical_of_run termination a b output hrun
  · exact StrictRecombine.normalization_canonical _
  · change output.toPoly = (SparsePolyZZ.mulReal a b).toPoly
    rw [mulReal_toPoly]
    simpa only [toPolyMod_zero_eq] using hpoly

/-- The Pass 8 integer addition binding agrees with the concrete merge on
canonical source operands. -/
theorem pass8_hensel_add (termination : Generated.StrictHensel.DivmodTermination)
    (a b : SparsePolyZZ) (ha : StrictPolynomialMod.SparsePolyZZCanonical a)
    (hb : StrictPolynomialMod.SparsePolyZZCanonical b) :
    (strictHenselRawOps termination).add a b = .ok (a + b) := by
  obtain ⟨output, hrun, hpoly⟩ := strictHenselRawOps_add_refines termination 0 a b
  rw [hrun]
  congr 1
  apply sparseZZ_toPoly_inj
  · exact strictHenselRawOps_add_canonical_of_run termination a b output ha hb hrun
  · exact StrictRecombine.normalization_canonical _
  · change output.toPoly = (SparsePolyZZ.addReal a b).toPoly
    rw [addReal_toPoly]
    simpa only [toPolyMod_zero_eq] using hpoly

/-- The Pass 8 integer subtraction binding agrees with the concrete merge
on canonical source operands. -/
theorem pass8_hensel_sub (termination : Generated.StrictHensel.DivmodTermination)
    (a b : SparsePolyZZ) (ha : StrictPolynomialMod.SparsePolyZZCanonical a)
    (hb : StrictPolynomialMod.SparsePolyZZCanonical b) :
    (strictHenselRawOps termination).sub a b = .ok (a - b) := by
  obtain ⟨output, hrun, hpoly⟩ := strictHenselRawOps_sub_refines termination 0 a b
  rw [hrun]
  congr 1
  apply sparseZZ_toPoly_inj
  · exact strictHenselRawOps_sub_canonical_of_run termination a b output ha hb hrun
  · exact StrictRecombine.normalization_canonical _
  · change output.toPoly = (SparsePolyZZ.subReal a b).toPoly
    rw [subReal_toPoly]
    simpa only [toPolyMod_zero_eq] using hpoly

/-- The signed degree addition in the Pass 8 merge has the same physical
degree as the Strict merge's natural-number addition when the sum fits.
The existing long-division invariant bounds shifted divisor terms by the
current leading degree. -/
theorem pass8_hensel_shifted_degree (degree shift : Nat)
    (hfits : degree + shift < 2 ^ 63) :
    (Int64.ofNat degree + Int64.ofNat shift).toNatClampNeg = degree + shift := by
  have hd : degree < 2 ^ 63 := by omega
  have hs : shift < 2 ^ 63 := by omega
  rw [← Int64.toNat_toInt, Int64.toInt_add, Int64.toInt_ofNat_of_lt hd,
    Int64.toInt_ofNat_of_lt hs]
  have hadd : (↑degree + ↑shift : Int).bmod (2 ^ 64) = ↑(degree + shift) := by
    push_cast
    apply Int.bmod_eq_of_le <;> omega
  rw [hadd, Int.toNat_natCast]

/-- At an active long-division iteration a divisor term cannot be shifted
beyond the current leading remainder degree. Thus the exact signed Pass 8
expression for its shifted degree agrees with the Strict merge. -/
theorem pass8_hensel_shifted_degree_of_active
    (r g : SparsePolyZZ) (hr : 0 < r.size) (hg : 0 < g.size)
    (hrDegree : r[0]!.1.deg < 2 ^ 63) (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hactive : get_deg r ≥ get_deg g) (hgHead : HeadDominates g)
    (term : UMonomial × Int) (hterm : term ∈ g.toList) :
    (Int64.ofNat term.1.deg + (get_deg r - get_deg g)).toNatClampNeg =
      term.1.deg + (get_deg r - get_deg g).toNatClampNeg := by
  have hrInt := get_deg_toInt_eq_head r hr hrDegree
  have hgInt := get_deg_toInt_eq_head g hg hgDegree
  have horder := Int64.le_iff_toInt_le.mp hactive
  have hnonneg : 0 ≤ get_deg r - get_deg g := by
    apply Int64.le_iff_toInt_le.mpr
    change 0 ≤ (get_deg r - get_deg g).toInt
    rw [Int64.toInt_sub, Int.bmod_eq_of_le] <;> omega
  have hshift := get_deg_sub_toNatClampNeg_eq_shift r g hr hg hrDegree hgDegree hactive
  have htermBound := hgHead term hterm
  conv_lhs =>
    rw [← Int64.ofNat_toNatClampNeg (get_deg r - get_deg g) hnonneg]
  exact pass8_hensel_shifted_degree _ _ (by omega)

end Refinement.StrictHensel
