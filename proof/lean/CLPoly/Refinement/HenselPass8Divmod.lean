import CLPoly.Generated.Pass8HenselDivmod
import CLPoly.Refinement.HenselPass8Arithmetic

/-! Finite execution of the open Pass 8 CFG. Opening a back edge keeps its
arguments and does not give the source a new default result. -/

set_option autoImplicit false

namespace Refinement.StrictHensel.Pass8Divmod

open _root_.Generated.Pass8HenselDivmod
open _root_.Generated.StrictHensel

private theorem signedNat_lt {a b : Nat} (ha : a < 2 ^ 63) (hb : b < 2 ^ 63) :
    Int64.ofNat a < Int64.ofNat b ↔ a < b := by
  rw [Int64.lt_iff_toInt_lt, Int64.toInt_ofNat_of_lt ha, Int64.toInt_ofNat_of_lt hb]
  omega

private def mergeStep (r g : SparsePolyZZ) (coefficient m : ZZ)
    (shift : Int64) (ri gi : Nat) (acc : SparsePolyZZ) (safe : MergeSafe r g m shift ri gi) :
    Sum SparsePolyZZ (Nat × Nat × SparsePolyZZ) :=
  mergeBody Sum.inl (fun gNext rNext output _ _ _ _ _ => .inr (rNext, gNext, output))
    gi ri acc coefficient shift g m r safe

/-- Finite runs of the source merge, defined by its generated open body. -/
inductive MergeRun (r g : SparsePolyZZ) (coefficient m : ZZ) (shift : Int64) :
    Nat → Nat → SparsePolyZZ → SparsePolyZZ → Prop
  | done (ri gi : Nat) (acc result : SparsePolyZZ)
      (safe : MergeSafe r g m shift ri gi)
      (hstep : mergeStep r g coefficient m shift ri gi acc safe = .inl result) :
      MergeRun r g coefficient m shift ri gi acc result
  | next (ri gi ri' gi' : Nat) (acc acc' result : SparsePolyZZ)
      (safe : MergeSafe r g m shift ri gi)
      (hstep : mergeStep r g coefficient m shift ri gi acc safe = .inr (ri', gi', acc'))
      (hrest : MergeRun r g coefficient m shift ri' gi' acc' result) :
      MergeRun r g coefficient m shift ri gi acc result

private theorem mergeStep_words (r g : SparsePolyZZ) (coefficient m : ZZ)
    (shift ri gi : Nat) (acc : SparsePolyZZ)
    (hRdegree : r[ri]!.1.deg < 2 ^ 63)
    (hGdegree : g[gi]!.1.deg + shift < 2 ^ 63)
    (safe : MergeSafe r g m (Int64.ofNat shift) ri gi) :
    mergeStep r g coefficient m (Int64.ofNat shift)
      ri gi acc safe =
    if ri < r.size ∨ gi < g.size then
      if gi ≥ g.size then
        .inr (ri+1, gi,
          pushNonzero acc r[ri]!.1.deg (ZZ.fdiv_r r[ri]!.2 r[ri]!.2 m))
      else if ri ≥ r.size then
        let c := m - ((coefficient * g[gi]!.2 % m) % m)
        .inr (ri, gi+1,
          pushNonzero acc (g[gi]!.1.deg + shift) (ZZ.fdiv_r c c m))
      else if r[ri]!.1.deg > g[gi]!.1.deg + shift then
        .inr (ri+1, gi,
          pushNonzero acc r[ri]!.1.deg (ZZ.fdiv_r r[ri]!.2 r[ri]!.2 m))
      else if r[ri]!.1.deg < g[gi]!.1.deg + shift then
        let c := m - ((coefficient * g[gi]!.2 % m) % m)
        .inr (ri, gi+1,
          pushNonzero acc (g[gi]!.1.deg + shift) (ZZ.fdiv_r c c m))
      else
        let c := r[ri]!.2 - coefficient * g[gi]!.2
        .inr (ri+1, gi+1,
          pushNonzero acc r[ri]!.1.deg (ZZ.fdiv_r c c m))
    else .inl acc := by
  simp only [mergeStep, mergeBody, safeShift, safeDegree, safeRead_eq,
    advance, modTwice, reduceCoeff, dite_eq_ite]
  simp only [← Int64.ofNat_add, gt_iff_lt, signedNat_lt hRdegree hGdegree, signedNat_lt hGdegree hRdegree,
    Int64.toNatClampNeg_ofNat_of_lt hGdegree,
    ZZ.toBool, bne_iff_ne, pushNonzero, id_eq]
  split_ifs <;> rfl

private theorem atBang_degree_bound (f : SparsePolyZZ) (i shift : Nat)
    (hshift : shift < 2 ^ 63)
    (hbound : ∀ term ∈ f.toList, term.1.deg + shift < 2 ^ 63) :
    f[i]!.1.deg + shift < 2 ^ 63 := by
  by_cases hi : i < f.size
  · rw [getElem!_pos f i hi]
    exact hbound f[i] (Array.getElem_mem_toList hi)
  · rw [getElem!_neg f i hi]
    change 0 + shift < 2 ^ 63
    simpa using hshift

/-- The natural-index Strict merge produces a finite run of the original
Pass 8 iterator merge, with exactly the same returned sparse array. -/
theorem mergeRun_of_strict (r g : SparsePolyZZ) (coefficient m : ZZ)
    (shift ri gi : Nat) (acc : SparsePolyZZ)
    (hrIdx : ri ≤ r.size) (hgIdx : gi ≤ g.size)
    (hrDegree : DegreesBound r) (hshift : shift < 2 ^ 63)
    (hgDegree : ∀ term ∈ g.toList, term.1.deg + shift < 2 ^ 63)
    (hm : m ≠ 0) :
    MergeRun r g coefficient m (Int64.ofNat shift) ri gi acc
      (divmodMergeLoop r g coefficient m shift ri gi acc) := by
  have hR : r[ri]!.1.deg < 2 ^ 63 := by
    exact (Nat.add_zero _).subst
      (atBang_degree_bound r ri 0 (by decide) (fun term hm => by simpa using hrDegree term hm))
  have hG := atBang_degree_bound g gi shift hshift hgDegree
  have safe : MergeSafe r g m (Int64.ofNat shift) ri gi := by
    refine ⟨hm, hrIdx, hgIdx, ?_, hR, ?_⟩
    · rw [Int64.toInt_ofNat_of_lt hshift]; omega
    · rwa [Int64.toNatClampNeg_ofNat_of_lt hshift]
  have hstep := mergeStep_words r g coefficient m shift ri gi acc hR hG safe
  rw [divmodMergeLoop.eq_1]
  by_cases hmore : ri < r.size ∨ gi < g.size
  · by_cases hgd : gi ≥ g.size
    · simp only [hmore, hgd, ↓reduceDIte, ↓reduceIte] at hstep ⊢
      exact .next _ _ _ _ _ _ _ safe hstep
        (mergeRun_of_strict r g coefficient m shift (ri+1) gi _
          (by omega) hgIdx hrDegree hshift hgDegree hm)
    · by_cases hrd : ri ≥ r.size
      · simp only [hmore, hgd, hrd, ↓reduceDIte, ↓reduceIte] at hstep ⊢
        exact .next _ _ _ _ _ _ _ safe hstep
          (mergeRun_of_strict r g coefficient m shift ri (gi+1) _
            hrIdx (by omega) hrDegree hshift hgDegree hm)
      · by_cases hgreater : r[ri]!.1.deg > g[gi]!.1.deg + shift
        · simp only [hmore, hgd, hrd, hgreater, ↓reduceDIte, ↓reduceIte] at hstep ⊢
          exact .next _ _ _ _ _ _ _ safe hstep
            (mergeRun_of_strict r g coefficient m shift (ri+1) gi _
              (by omega) hgIdx hrDegree hshift hgDegree hm)
        · by_cases hless : r[ri]!.1.deg < g[gi]!.1.deg + shift
          · simp only [hmore, hgd, hrd, hgreater, hless, ↓reduceDIte, ↓reduceIte] at hstep ⊢
            exact .next _ _ _ _ _ _ _ safe hstep
              (mergeRun_of_strict r g coefficient m shift ri (gi+1) _
                hrIdx (by omega) hrDegree hshift hgDegree hm)
          · simp only [hmore, hgd, hrd, hgreater, hless, ↓reduceDIte, ↓reduceIte] at hstep ⊢
            exact .next _ _ _ _ _ _ _ safe hstep
              (mergeRun_of_strict r g coefficient m shift (ri+1) (gi+1) _
                (by omega) (by omega) hrDegree hshift hgDegree hm)
  · simp only [hmore, ↓reduceDIte, ↓reduceIte] at hstep ⊢
    exact .done _ _ _ _ safe hstep
termination_by r.size - ri + (g.size - gi)
decreasing_by all_goals omega

private inductive OuterAction where
  | stop (q r : SparsePolyZZ)
  | next (r q : SparsePolyZZ)
  | merge (gi ri : Nat) (acc : SparsePolyZZ) (coefficient : ZZ) (shift : Int64)
      (g : SparsePolyZZ) (m : ZZ) (r : SparsePolyZZ)
      (resume : Int64 × SparsePolyZZ → OuterAction)

private def outerStep (g : SparsePolyZZ) (inverse m : ZZ) (r q : SparsePolyZZ)
    (hm : m ≠ 0) (hg : 0 ≤ (get_deg g).toInt) : OuterAction :=
  outerBody .stop (fun r' q' _ _ _ _ => .next r' q') .merge
    r q (get_deg g) g inverse m hm hg

/-- Finite Pass 8 outer runs. A nested merge request must itself run the
generated iterator body to completion before its continuation executes. -/
inductive OuterRun (g : SparsePolyZZ) (inverse m : ZZ) :
    SparsePolyZZ → SparsePolyZZ → (SparsePolyZZ × SparsePolyZZ) → Prop
  | done (r q : SparsePolyZZ) (output : SparsePolyZZ × SparsePolyZZ)
      (hm : m ≠ 0) (hg : 0 ≤ (get_deg g).toInt)
      (step : outerStep g inverse m r q hm hg = .stop output.1 output.2) :
      OuterRun g inverse m r q output
  | next (r q r' q' : SparsePolyZZ) (output : SparsePolyZZ × SparsePolyZZ)
      (hm : m ≠ 0) (hg : 0 ≤ (get_deg g).toInt)
      (step : outerStep g inverse m r q hm hg = .next r' q')
      (rest : OuterRun g inverse m r' q' output) :
      OuterRun g inverse m r q output
  | merge (r q : SparsePolyZZ) (gi ri : Nat) (acc : SparsePolyZZ)
      (coefficient : ZZ) (shift : Int64) (g' : SparsePolyZZ) (m' : ZZ) (r₀ : SparsePolyZZ)
      (resume : Int64 × SparsePolyZZ → OuterAction)
      (r' q' merged : SparsePolyZZ) (output : SparsePolyZZ × SparsePolyZZ)
      (hm : m ≠ 0) (hg : 0 ≤ (get_deg g).toInt)
      (step : outerStep g inverse m r q hm hg = .merge gi ri acc coefficient shift g' m' r₀ resume)
      (nested : MergeRun r₀ g' coefficient m' shift ri gi acc merged)
      (continues : resume (0, merged) = .next r' q')
      (rest : OuterRun g inverse m r' q' output) :
      OuterRun g inverse m r q output

private theorem nonempty_of_active (r g : SparsePolyZZ)
    (active : !r.isEmpty && get_deg r ≥ get_deg g) : 0 < r.size := by
  have hn : r.isEmpty = false := (show r.isEmpty = false ∧ get_deg r ≥ get_deg g by
    simpa using active).1
  have he : r ≠ #[] := by simpa [Array.isEmpty_iff] using hn
  exact Nat.pos_of_ne_zero fun h => he (Array.eq_empty_of_size_eq_zero h)

/-- Under actual signed degree bounds, the finite trace consumed by
Strict is a finite run of the opened Pass 8 outer loop. This fixes the exact
quotient and remainder arrays, including the output of each nested merge. -/
theorem outerRun_of_strict (g : SparsePolyZZ) (inverse m : ZZ)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hgNonempty : 0 < g.size)
    (hgBound : DegreesBound g) {r q : SparsePolyZZ}
    (trace : DivmodTrace g inverse m r q)
    (hr : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hrBound : DegreesBound r) (hm : m ≠ 0) :
    OuterRun g inverse m r q (divmodLoop g inverse m trace) := by
  have hgDegree := hgBound g[0]! (by
    rw [getElem!_pos g 0 hgNonempty]
    exact Array.getElem_mem_toList hgNonempty)
  have hgWord : 0 ≤ (get_deg g).toInt := by
    rw [get_deg_toInt_eq_head g hgNonempty hgDegree]
    omega
  induction trace with
  | done r q inactive =>
    exact .done r q (q, r) hm hgWord (by simp [outerStep, outerBody, inactive])
  | vanished r q active zero next ih =>
    have hrNonempty := nonempty_of_active r g active
    have hzero : ZZ.fdiv_r (r[0]!.2 * inverse) (r[0]!.2 * inverse) m = 0 := by
      simpa only [divmodCoefficient] using zero
    refine .next r q (r.eraseIdxIfInBounds 0) q _ hm hgWord ?_ ?_
    · simp [outerStep, outerBody, active, liveHead_eq, reduceCoeff, CheckedInt.difference64, ZZ.toBool, Array.eraseAny, hrNonempty]
      simpa only [getElem!_pos r 0 hrNonempty] using hzero
    · exact ih (eraseLeading_canonical r hrNonempty hr) (degreesBound_eraseIdxIfInBounds r 0 hrBound)
  | subtract r q active nonzero next ih =>
    have hrNonempty := nonempty_of_active r g active
    have hrDegree := hrBound r[0]! (by
      rw [getElem!_pos r 0 hrNonempty]
      exact Array.getElem_mem_toList hrNonempty)
    have hactive : get_deg r ≥ get_deg g := (show r.isEmpty = false ∧ get_deg r ≥ get_deg g by
      simpa using active).2
    let d := get_deg r - get_deg g
    let shift := d.toNatClampNeg
    let c := divmodCoefficient r inverse m
    let merged := divmodRemainder r g c m shift
    let q' := q.push (UMonomial.mk shift, c)
    have hd : 0 ≤ d := by
      apply Int64.le_iff_toInt_le.mpr
      change 0 ≤ (get_deg r - get_deg g).toInt
      have horder := Int64.le_iff_toInt_le.mp hactive
      have hrSigned := get_deg_toInt_eq_head r hrNonempty hrDegree
      have hgSigned := get_deg_toInt_eq_head g hgNonempty hgDegree
      rw [Int64.toInt_sub, Int.bmod_eq_of_le] <;> omega
    have hshift := get_deg_sub_toNatClampNeg_eq_shift r g hrNonempty hgNonempty hrDegree
      hgDegree hactive
    have hgShift : ∀ term ∈ g.toList, term.1.deg + shift < 2 ^ 63 := by
      intro term ht
      have hle := canonical_headDominates g hgNonempty hg term ht
      change r[0]!.1.deg = g[0]!.1.deg + shift at hshift
      omega
    have hshiftBound : shift < 2 ^ 63 := by
      change r[0]!.1.deg = g[0]!.1.deg + shift at hshift
      omega
    have hmerge : MergeRun r g c m d 1 1 #[] merged := by
      rw [← Int64.ofNat_toNatClampNeg d hd]
      exact mergeRun_of_strict r g c m shift 1 1 #[] (by omega) (by omega)
        hrBound hshiftBound hgShift hm
    have hcanon := divmodRemainder_canonical r g c m shift hr hg
    have hbelow := divmodRemainder_degreesBelow_head r g c m hrNonempty hgNonempty hr hg
      hrDegree hgDegree hactive
    have hbound : DegreesBound merged :=
      fun term ht => Nat.lt_trans (hbelow term ht) hrDegree
    have hc : ZZ.fdiv_r (r[0]!.2 * inverse) (r[0]!.2 * inverse) m ≠ 0 := by
      simpa only [divmodCoefficient] using nonzero
    refine .merge r q 1 1 #[] c d g m r (fun out => .next out.2 q')
      merged q' merged _ hm hgWord ?_ hmerge rfl ?_
    · simp [outerStep, outerBody, active, liveHead_eq, reduceCoeff, CheckedInt.difference64, hc, ZZ.toBool, c, d, q',
        shift, divmodCoefficient, SparsePolyZZ.empty]
    · exact ih hcanon hbound

/-- Result predicate on the actual Pass 8 entry, with its outer call opened.
The latent C++ assertions are treated as domain conditions, not as successful
returns of the unchecked Pass 8 syntax. -/
def EntryRun (initialQ initialR f g : SparsePolyZZ) (m : ZZ)
    (result : SparsePolyZZ × SparsePolyZZ) : Prop :=
  ∃ (hg : 0 < g.size) (hm : m ≠ 0) (hinv : (ZZ.invert 0 g[0]!.2 m).1 = true),
  entryBody (fun returned => returned = result)
    (fun r q degree divisor inverse modulus resume =>
      degree = get_deg divisor ∧
      ∃ out, OuterRun divisor inverse modulus r q out ∧ resume (0, out.1, out.2))
    initialQ initialR f g m hg hm hinv

private theorem modCoeff_eq (f : SparsePolyZZ) (m : ZZ) (hm : m ≠ 0) :
    __upoly_mod_coeff_upoly_ir f m hm = modCoeffOutput f m := rfl

/-- A successful Strict modular division reproduces the finite execution of
the Pass 8 entry on the defined source domain. The initial output arrays are
overwritten by the source, and the exact final quotient and remainder
are shared. No claim is made about executions violating source assertions. -/
theorem pass8_modDivmod_of_strict_success (termination : DivmodTermination)
    (initialQ initialR f g : SparsePolyZZ) (m : ZZ)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hfBound : DegreesBound f) (hgBound : DegreesBound g)
    (result : SparsePolyZZ × SparsePolyZZ)
    (hrun : __upoly_divmod_mod_raw_ir termination f g m = .ok result) :
    EntryRun initialQ initialR f g m result := by
  simp only [__upoly_divmod_mod_raw_ir, __upoly_mod_coeff_raw_ir] at hrun
  split at hrun <;> try contradiction
  next hgNotEmpty =>
    split at hrun <;> try contradiction
    next hvalid =>
      split at hrun <;> try contradiction
      next hinvert =>
        have hgNonempty : 0 < g.size := by
          by_contra hzero
          apply hgNotEmpty
          simp [Array.eq_empty_of_size_eq_zero (by omega : g.size = 0)]
        have hm : m ≠ 0 := by
          intro he
          subst m
          simp [ZZ.invert, ZZ.invertImpl] at hinvert
        let reduced := modCoeffOutput f m
        let inverse := (ZZ.invert 0 g[0]!.2 m).2
        let trace := termination.trace f g reduced m rfl hvalid
        have hfinite := outerRun_of_strict g inverse m hg hgNonempty hgBound trace
          (modCoeffOutput_canonical f m hf) (modCoeffOutput_degreesBound f m hfBound) hm
        have hresult : divmodLoop g inverse m trace = result := Except.ok.inj hrun
        refine ⟨hgNonempty, hm, hinvert, ?_⟩
        unfold entryBody
        simp only [Array.clearVec, liveHead_eq, modCoeff_eq, true_and]
        exact ⟨result, hresult ▸ hfinite, rfl⟩

/-- Opening the source back edge does not add nondeterminism. -/
theorem MergeRun.unique {r g : SparsePolyZZ} {c m : ZZ} {shift : Int64} {ri gi : Nat}
    {acc a b : SparsePolyZZ}
    (left : MergeRun r g c m shift ri gi acc a)
    (right : MergeRun r g c m shift ri gi acc b) : a = b := by
  induction left generalizing b with
  | done _ _ _ _ _ h =>
    cases right with
    | done _ _ _ _ _ other => exact Sum.inl.inj (h.symm.trans other)
    | next _ _ _ _ _ _ _ _ other _ => cases h.symm.trans other
  | next _ _ _ _ _ _ _ _ h _ ih =>
    cases right with
    | done _ _ _ _ _ other => cases h.symm.trans other
    | next _ _ _ _ _ _ _ _ other tail =>
      have same := Sum.inr.inj (h.symm.trans other)
      simp only [Prod.mk.injEq] at same
      obtain ⟨he₁, he₂, he₃⟩ := same
      subst_vars
      exact ih tail

theorem OuterRun.unique {g : SparsePolyZZ} {inverse m : ZZ} {r q : SparsePolyZZ}
    {a b : SparsePolyZZ × SparsePolyZZ}
    (left : OuterRun g inverse m r q a) (right : OuterRun g inverse m r q b) : a = b := by
  induction left generalizing b with
  | done _ _ _ _ _ h =>
    cases right with
    | done _ _ _ _ _ other =>
      have he := OuterAction.stop.inj (h.symm.trans other)
      exact Prod.ext he.1 he.2
    | next _ _ _ _ _ _ _ other _ => cases h.symm.trans other
    | merge _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ other _ _ _ => cases h.symm.trans other
  | next _ _ _ _ _ _ _ h _ ih =>
    cases right with
    | done _ _ _ _ _ other => cases h.symm.trans other
    | next _ _ _ _ _ _ _ other tail =>
      obtain ⟨he₁, he₂⟩ := OuterAction.next.inj (h.symm.trans other)
      subst_vars
      exact ih tail
    | merge _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ other _ _ _ => cases h.symm.trans other
  | merge _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ h nested resume _ ih =>
    cases right with
    | done _ _ _ _ _ other => cases h.symm.trans other
    | next _ _ _ _ _ _ _ other _ => cases h.symm.trans other
    | merge _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ other rightNested rightResume tail =>
      have hfields := OuterAction.merge.inj (h.symm.trans other)
      rcases hfields with ⟨i, j, acc, c, d, divisor, modulus, remainder, continuation⟩
      subst_vars
      have hmerged := nested.unique rightNested
      subst_vars
      obtain ⟨he₁, he₂⟩ := OuterAction.next.inj (resume.symm.trans rightResume)
      subst_vars
      exact ih tail

/-- The reified source entry has a unique result for each starting state. -/
theorem EntryRun.unique {q₀ r₀ f g : SparsePolyZZ} {m : ZZ}
    {a b : SparsePolyZZ × SparsePolyZZ}
    (left : EntryRun q₀ r₀ f g m a) (right : EntryRun q₀ r₀ f g m b) : a = b := by
  obtain ⟨hg, hm, hi, left⟩ := left
  obtain ⟨_, _, _, right⟩ := right
  simp only [entryBody, true_and] at left right
  obtain ⟨a', ha, hea⟩ := left
  obtain ⟨b', hb, heb⟩ := right
  exact hea.symm.trans ((ha.unique hb).trans heb)

/-- On the domain where the source assertions and representation bounds hold,
Pass 8 has a finite execution with this result exactly when the Strict
execution returns it. This is an equality of the two output arrays. -/
theorem pass8_modDivmod_iff_strict (termination : DivmodTermination)
    (initialQ initialR f g : SparsePolyZZ) (m : ZZ)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hfBound : DegreesBound f) (hgBound : DegreesBound g)
    (hgNonempty : 0 < g.size)
    (hvalid : termination.inputValid g (modCoeffOutput f m))
    (hinvert : (ZZ.invert 0 g[0]!.2 m).1 = true)
    (result : SparsePolyZZ × SparsePolyZZ) :
    EntryRun initialQ initialR f g m result ↔
      __upoly_divmod_mod_raw_ir termination f g m = .ok result := by
  have checked := pass8_modDivmod_of_strict_success termination initialQ initialR f g m
    hf hg hfBound hgBound
  refine ⟨?_, checked result⟩
  intro hpass
  let reduced := modCoeffOutput f m
  let trace := termination.trace f g reduced m rfl hvalid
  let actual := divmodLoop g (ZZ.invert 0 g[0]!.2 m).2 m trace
  have hrun : __upoly_divmod_mod_raw_ir termination f g m = .ok actual := by
    have hnonempty : g.isEmpty = false := by simp [Array.isEmpty, Nat.ne_of_gt hgNonempty]
    simp [__upoly_divmod_mod_raw_ir, __upoly_mod_coeff_raw_ir, hnonempty, hvalid,
      hinvert, actual, trace, reduced]
  rw [← (checked actual hrun).unique hpass]
  exact hrun

end Refinement.StrictHensel.Pass8Divmod
