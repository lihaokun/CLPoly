import CLPoly.Refinement.Hensel.Step
import CLPoly.Refinement.DDFSubtractX
import CLPoly.Impl.StrictPolynomialGCDRefinement

/-! Factor normalization, adjustment of the first factor and the precision target. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

/-- Safety premises for the final normalization block of `__hensel_lift`.
They state only that the source `front()` and `ZZ::invert` assertions are
valid on the branch where they execute. -/
structure HenselNormalizeExecutionInvariant
    (result : Array SparsePolyZZ) (m : ZZ) : Prop where
  firstNonempty : ∀ first, result[0]? = some first → ∃ leading,
    first[0]? = some leading
  inverseSucceeds : ∀ first leading,
    result[0]? = some first → first[0]? = some leading → leading.2 != 1 →
    (ZZ.invert 0 leading.2 m).1 = true

/-- Exact semantic trace of the source normalization branch. -/
inductive HenselNormalizeCorrect
    (result : Array SparsePolyZZ) (m : ZZ) :
    Array SparsePolyZZ → Prop
  | empty (hresult : result[0]? = none) :
      HenselNormalizeCorrect result m result
  | alreadyOne (first : SparsePolyZZ) (leading : UMonomial × ZZ)
      (hresult : result[0]? = some first)
      (hfirst : first[0]? = some leading)
      (hone : ¬ (leading.2 != 1) = true) :
      HenselNormalizeCorrect result m result
  | normalized (first : SparsePolyZZ) (leading : UMonomial × ZZ)
      (inverse : ZZ) (scaled normalized : SparsePolyZZ)
      (hresult : result[0]? = some first)
      (hfirst : first[0]? = some leading) (hnotOne : (leading.2 != 1) = true)
      (hinverse : ZZ.invert 0 leading.2 m = (true, inverse))
      (hscaled : scaled = Generated.StrictHensel.scaleCoeffs first inverse)
      (hnormalized : Generated.StrictHensel.__upoly_mod_coeff_raw_ir scaled m =
        .ok normalized) :
      HenselNormalizeCorrect result m (result.set! 0 normalized)

private theorem hasPhysicalOneHead_of_first_lookup
    (factor : SparsePolyZZ) (leading : UMonomial × Int)
    (hfirst : factor[0]? = some leading) (hone : leading.2 = 1) :
    HasPhysicalOneHead factor := by
  have hhead : factor.toList.head? = some leading := by
    rw [List.head?_eq_getElem?, Array.getElem?_toList]
    exact hfirst
  rcases List.head?_eq_some_iff.mp hhead with ⟨tail, htail⟩
  rcases leading with ⟨degree, coefficient⟩
  simp only [Prod.snd] at hone
  subst coefficient
  exact ⟨degree, tail, htail⟩

/-- The exact final normalization branch makes the distinguished first
factor physically monic and leaves every already-monic later cell unchanged.
The normalized case follows the concrete `invert`, coefficient map, and
floor-remainder/filter execution rather than a semantic scaling oracle. -/
theorem HenselNormalizeCorrect.outputOneHead
    {m : Nat} {before after : Array SparsePolyZZ}
    (hcorrect : HenselNormalizeCorrect before (m : Int) after)
    (hm : 1 < m)
    (htail : HenselFactorArrayOneHeadFrom 1 before) :
    HenselFactorArrayOneHeadFrom 0 after := by
  cases hcorrect with
  | empty hresult =>
      intro index hlower hindex
      have hzero : 0 < before.size := lt_of_le_of_lt (Nat.zero_le index) hindex
      rw [Array.getElem?_eq_getElem hzero] at hresult
      contradiction
  | alreadyOne first leading hresult hfirst hone =>
      intro index hlower hindex
      by_cases hindexZero : index = 0
      · subst index
        have hcoefficient : leading.2 = 1 := by
          simpa using hone
        have hfirstHead := hasPhysicalOneHead_of_first_lookup first leading
          hfirst hcoefficient
        have hfirstGet : before[0] = first :=
          Option.some.inj
            ((Array.getElem?_eq_getElem hindex).symm.trans hresult)
        simpa [hfirstGet] using hfirstHead
      · exact htail index (by omega) hindex
  | normalized first leading inverse scaled normalized hresult hfirst hnotOne
      hinverse hscaled hnormalized =>
      have hzero : 0 < before.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hresult
        contradiction
      have hfirstGet : before[0] = first :=
        Option.some.inj ((Array.getElem?_eq_getElem hzero).symm.trans hresult)
      have hhead : first.toList.head? = some leading := by
        rw [List.head?_eq_getElem?, Array.getElem?_toList]
        exact hfirst
      rcases List.head?_eq_some_iff.mp hhead with ⟨firstTail, hfirstList⟩
      have hscaledList : scaled.toList =
          (leading.1, leading.2 * inverse) ::
            firstTail.map (fun term => (term.1, term.2 * inverse)) := by
        rw [hscaled, Generated.StrictHensel.scaleCoeffs,
          Array.toList_map, hfirstList]
        rfl
      have hinverseSuccess :
          (ZZ.invert 0 leading.2 (m : Int)).1 = true := by
        rw [hinverse]
      have hinverseM :
          (leading.2 : ZMod m) * (inverse : ZMod m) = 1 := by
        simpa [hinverse] using
          (CLPoly.Math.ZZ.invert_success_mul_eq_one leading.2 m
            hinverseSuccess)
      have hcast : ((leading.2 * inverse : Int) : ZMod m) =
          ((1 : Int) : ZMod m) := by
        simpa only [Int.cast_mul, Int.cast_one] using hinverseM
      rw [ZMod.intCast_eq_intCast_iff] at hcast
      have hdvd : (m : Int) ∣ leading.2 * inverse - 1 := by
        have : (m : Int) ∣ 1 - leading.2 * inverse :=
          Int.modEq_iff_dvd.mp hcast
        simpa only [neg_sub] using dvd_neg.mpr this
      have hemod : (leading.2 * inverse) % (m : Int) =
          (1 : Int) % (m : Int) := by
        rw [Int.emod_eq_emod_iff_emod_sub_eq_zero]
        exact Int.emod_eq_zero_of_dvd hdvd
      have hremainder : ZZ.fdiv_r (leading.2 * inverse)
          (leading.2 * inverse) (m : Int) = 1 := by
        unfold ZZ.fdiv_r
        rw [Int.fmod_eq_emod_of_nonneg _ (by omega), hemod,
          Int.emod_eq_of_lt (by omega) (by omega)]
      have hnormalizedEq : normalized =
          Generated.StrictHensel.modCoeffOutput scaled (m : Int) := by
        simpa only [Generated.StrictHensel.__upoly_mod_coeff_raw_ir,
          Except.ok.injEq] using hnormalized.symm
      have hnormalizedHead : HasPhysicalOneHead normalized := by
        rcases modCoeffOutput_maps_head scaled (m : Int) leading.1
            (leading.2 * inverse) 1 _ hscaledList hremainder (by norm_num) with
          ⟨suffix, hsuffix⟩
        exact ⟨leading.1, suffix, by simpa [hnormalizedEq] using hsuffix⟩
      intro index hlower hindex
      have hindexBefore : index < before.size := by simpa using hindex
      by_cases hindexZero : index = 0
      · subst index
        simpa [Array.set!, hzero] using hnormalizedHead
      · change HasPhysicalOneHead
          (before.setIfInBounds 0 normalized)[index]
        have hget : (before.setIfInBounds 0 normalized)[index] =
            before[index] := by
          simpa [Ne.symm hindexZero] using
            (@Array.getElem_setIfInBounds _ before 0 normalized index
              hindexBefore)
        rw [hget]
        exact htail index (by omega) hindexBefore

/-- Pointwise semantic effect of the final source normalization: each output
factor differs from the corresponding input by a unit scalar modulo `p`. -/
def HenselNormalizeUnitRel (p : Nat)
    (before after : Array SparsePolyZZ) : Prop :=
  before.size = after.size ∧
  ∀ index (hbefore : index < before.size) (hafter : index < after.size),
    ∃ scale : ZMod p, IsUnit scale ∧
      toPolyMod p after[index] =
        Polynomial.C scale * toPolyMod p before[index]

theorem HenselNormalizeUnitRel.irreducible
    {p : Nat} {before after : Array SparsePolyZZ}
    (hrel : HenselNormalizeUnitRel p before after)
    (hirreducible : ∀ index (hindex : index < before.size),
      Irreducible (toPolyMod p before[index])) :
    ∀ index (hindex : index < after.size),
      Irreducible (toPolyMod p after[index]) := by
  intro index hafter
  have hbefore : index < before.size := by rw [hrel.1]; exact hafter
  rcases hrel.2 index hbefore hafter with ⟨scale, hscale, heq⟩
  rw [heq]
  exact (irreducible_isUnit_mul (Polynomial.isUnit_C.mpr hscale)).2
    (hirreducible index hbefore)

private theorem isCoprime_unit_mul_unit_mul {R : Type*} [CommRing R]
    {left right leftUnit rightUnit : R}
    (hleftUnit : IsUnit leftUnit) (hrightUnit : IsUnit rightUnit)
    (hcoprime : IsCoprime left right) :
    IsCoprime (leftUnit * left) (rightUnit * right) := by
  rcases hleftUnit with ⟨leftUnit, rfl⟩
  rcases hrightUnit with ⟨rightUnit, rfl⟩
  rcases hcoprime with ⟨a, b, hab⟩
  refine ⟨(↑leftUnit⁻¹ : R) * a, (↑rightUnit⁻¹ : R) * b, ?_⟩
  calc
    (↑leftUnit⁻¹ : R) * a * (↑leftUnit * left) +
        (↑rightUnit⁻¹ : R) * b * (↑rightUnit * right) =
      ((↑leftUnit⁻¹ : R) * ↑leftUnit) * (a * left) +
        ((↑rightUnit⁻¹ : R) * ↑rightUnit) * (b * right) := by ring
    _ = a * left + b * right := by simp
    _ = 1 := hab

/-- Pairwise coprimality is invariant under the exact pointwise unit scaling
performed by the generated final Hensel normalization block. -/
theorem HenselNormalizeUnitRel.isCoprime
    {p : Nat} {before after : Array SparsePolyZZ}
    (hrel : HenselNormalizeUnitRel p before after)
    {left right : Nat} (hleft : left < after.size)
    (hright : right < after.size)
    (hcoprime : IsCoprime (toPolyMod p before[left]!)
      (toPolyMod p before[right]!)) :
    IsCoprime (toPolyMod p after[left]!) (toPolyMod p after[right]!) := by
  have hleftBefore : left < before.size := by rw [hrel.1]; exact hleft
  have hrightBefore : right < before.size := by rw [hrel.1]; exact hright
  rcases hrel.2 left hleftBefore hleft with
    ⟨leftScale, hleftScale, hleftEq⟩
  rcases hrel.2 right hrightBefore hright with
    ⟨rightScale, hrightScale, hrightEq⟩
  rw [getElem!_pos after left hleft,
    getElem!_pos after right hright]
  rw [hleftEq, hrightEq]
  have hcoprime' : IsCoprime (toPolyMod p before[left])
      (toPolyMod p before[right]) := by
    simpa [getElem!_pos before left hleftBefore,
      getElem!_pos before right hrightBefore] using hcoprime
  exact isCoprime_unit_mul_unit_mul
    (Polynomial.isUnit_C.mpr hleftScale)
    (Polynomial.isUnit_C.mpr hrightScale) hcoprime'

theorem HenselNormalizeCorrect.unitRel
    {p m : Nat} {before after : Array SparsePolyZZ}
    (hdiv : p ∣ m)
    (hcorrect : HenselNormalizeCorrect before (m : Int) after) :
    HenselNormalizeUnitRel p before after := by
  cases hcorrect with
  | empty hresult =>
      exact ⟨rfl, fun index hbefore hafter =>
        ⟨1, isUnit_one, by simp⟩⟩
  | alreadyOne first leading hresult hfirst hone =>
      exact ⟨rfl, fun index hbefore hafter =>
        ⟨1, isUnit_one, by simp⟩⟩
  | normalized first leading inverse scaled normalized hresult hfirst hnotOne
      hinverse hscaled hnormalized =>
      have hzero : 0 < before.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hresult
        contradiction
      have hfirstGet : before[0] = first :=
        Option.some.inj ((Array.getElem?_eq_getElem hzero).symm.trans hresult)
      have hinverseSuccess :
          (ZZ.invert 0 leading.2 (m : Int)).1 = true := by
        rw [hinverse]
      have hinverseM :
          (leading.2 : ZMod m) * (inverse : ZMod m) = 1 := by
        simpa [hinverse] using
          (CLPoly.Math.ZZ.invert_success_mul_eq_one leading.2 m
            hinverseSuccess)
      have hinverseP : (leading.2 : ZMod p) * (inverse : ZMod p) = 1 := by
        have hprojected := congrArg
          (ZMod.castHom hdiv (ZMod p)) hinverseM
        simpa only [map_mul, map_one, ZMod.castHom_apply,
          ZMod.cast_intCast hdiv] using hprojected
      have hinverseUnit : IsUnit (inverse : ZMod p) :=
        isUnit_iff_exists_inv.mpr ⟨(leading.2 : ZMod p), by
          simpa [mul_comm] using hinverseP⟩
      have hnormalizedSemantic :=
        __upoly_mod_coeff_raw_ir_preserves_divisor_of_run hdiv scaled
          normalized hnormalized
      rw [hscaled, scaleCoeffs_toPolyMod] at hnormalizedSemantic
      refine ⟨by simp [Array.set!, hzero], ?_⟩
      intro index hbefore hafter
      by_cases hindex : index = 0
      · subst index
        refine ⟨(inverse : ZMod p), hinverseUnit, ?_⟩
        simpa [Array.set!, hzero, hfirstGet] using hnormalizedSemantic
      · refine ⟨1, isUnit_one, ?_⟩
        change toPolyMod p (before.setIfInBounds 0 normalized)[index] = _
        have hzeroIndex : 0 ≠ index := by omega
        have hget : (before.setIfInBounds 0 normalized)[index] =
            before[index] := by
          simpa [hzeroIndex] using
            (@Array.getElem_setIfInBounds _ before 0 normalized index hbefore)
        rw [hget]
        simp

/-- Product-level form of the exact generated normalization trace.  The
source block either leaves the array unchanged or scales only its first
factor by the concrete modular inverse that it computed. -/
theorem HenselNormalizeCorrect.product_eq_unit_mul
    {m : Nat} {before after : Array SparsePolyZZ}
    (hcorrect : HenselNormalizeCorrect before (m : Int) after) :
    ∃ scale : ZMod m, IsUnit scale ∧
      (after.toList.map (toPolyMod m)).prod =
        Polynomial.C scale * (before.toList.map (toPolyMod m)).prod := by
  cases hcorrect with
  | empty hresult =>
      exact ⟨1, isUnit_one, by simp⟩
  | alreadyOne first leading hresult hfirst hone =>
      exact ⟨1, isUnit_one, by simp⟩
  | normalized first leading inverse scaled normalized hresult hfirst hnotOne
      hinverse hscaled hnormalized =>
      have hzero : 0 < before.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hresult
        contradiction
      have hfirstGet : before[0] = first :=
        Option.some.inj ((Array.getElem?_eq_getElem hzero).symm.trans hresult)
      have hinverseSuccess :
          (ZZ.invert 0 leading.2 (m : Int)).1 = true := by
        rw [hinverse]
      have hinverseM :
          (leading.2 : ZMod m) * (inverse : ZMod m) = 1 := by
        simpa [hinverse] using
          (CLPoly.Math.ZZ.invert_success_mul_eq_one leading.2 m
            hinverseSuccess)
      have hinverseUnit : IsUnit (inverse : ZMod m) :=
        isUnit_iff_exists_inv.mpr ⟨(leading.2 : ZMod m), by
          simpa [mul_comm] using hinverseM⟩
      have hnormalizedSemantic :=
        __upoly_mod_coeff_raw_ir_preserves_divisor_of_run (dvd_refl m)
          scaled normalized hnormalized
      rw [hscaled, scaleCoeffs_toPolyMod] at hnormalizedSemantic
      refine ⟨(inverse : ZMod m), hinverseUnit, ?_⟩
      change (List.map (toPolyMod m)
        (before.setIfInBounds 0 normalized).toList).prod = _
      rw [Array.toList_setIfInBounds]
      have hlist : before.toList = first :: before.toList.drop 1 := by
        rw [← hfirstGet]
        simpa using (List.getElem_cons_drop (as := before.toList) (i := 0)
          (by simpa using hzero)).symm
      rw [hlist]
      simp only [List.set_cons_zero, List.map_cons, List.prod_cons]
      rw [hnormalizedSemantic]
      ring

/-- The exact generated final-normalization branch preserves the sparse
integer representation invariant pointwise.  Only index zero can be
rewritten, and its replacement is the concrete scale/filter output. -/
theorem HenselNormalizeCorrect.canonical
    {before after : Array SparsePolyZZ} {m : ZZ}
    (hcorrect : HenselNormalizeCorrect before m after)
    (hbefore : ∀ index (hindex : index < before.size),
      StrictPolynomialMod.SparsePolyZZCanonical before[index]) :
    ∀ index (hindex : index < after.size),
      StrictPolynomialMod.SparsePolyZZCanonical after[index] := by
  cases hcorrect with
  | empty hresult => exact hbefore
  | alreadyOne first leading hresult hfirst hone => exact hbefore
  | normalized first leading inverse scaled normalized hresult hfirst hnotOne
      hinverse hscaled hnormalized =>
      intro index hafter
      have hzero : 0 < before.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hresult
        contradiction
      have hbeforeIndex : index < before.size := by simpa using hafter
      by_cases hindex : index = 0
      · subst index
        have hfirstGet : before[0] = first :=
          Option.some.inj
            ((Array.getElem?_eq_getElem hzero).symm.trans hresult)
        have hfirstCanonical := hbefore 0 hzero
        rw [hfirstGet] at hfirstCanonical
        have hnormalizedCanonical :=
          modCoeffOutput_scaleCoeffs_canonical first inverse m hfirstCanonical
        have hnormalizedEq : normalized =
            Generated.StrictHensel.modCoeffOutput
              (Generated.StrictHensel.scaleCoeffs first inverse) m := by
          rw [hscaled] at hnormalized
          simpa [Generated.StrictHensel.__upoly_mod_coeff_raw_ir] using
            (Except.ok.inj hnormalized).symm
        simpa [Array.set!, hzero, hnormalizedEq] using hnormalizedCanonical
      · change StrictPolynomialMod.SparsePolyZZCanonical
          (before.setIfInBounds 0 normalized)[index]
        have hget : (before.setIfInBounds 0 normalized)[index] =
            before[index] := by
          simpa [Ne.symm hindex] using
            (@Array.getElem_setIfInBounds _ before 0 normalized index
              hbeforeIndex)
        rw [hget]
        exact hbefore index hbeforeIndex

/-- Array-level form of `HenselNormalizeCorrect.canonical`, matching the
canonicality contract carried by extraction and consumed by recombination. -/
theorem HenselNormalizeCorrect.outputCanonical
    {before after : Array SparsePolyZZ} {m : ZZ}
    (hcorrect : HenselNormalizeCorrect before m after)
    (hbefore : HenselFactorArrayCanonical before) :
    HenselFactorArrayCanonical after := by
  intro factor hfactor
  rcases List.mem_iff_get.mp hfactor with ⟨index, hget⟩
  have hindex : index.1 < after.size := by simpa using index.2
  have hget' : after[index.1] = factor := by simpa using hget
  rw [← hget']
  exact hcorrect.canonical
    (fun beforeIndex hbeforeIndex =>
      hbefore before[beforeIndex] (Array.getElem_mem_toList hbeforeIndex))
    index.1 hindex

private theorem henselMapSuffix {α : Type} [Inhabited α] (step : α → α)
    (run : Nat → Array α → Array α)
    (hstep : ∀ i a, run i a =
      if hi : i < a.size then run (i + 1) (a.set! i (step a[i])) else a)
    (index : Nat) (source : Array α) :
    let output := run index source
    output.size = source.size ∧
      ∀ j (ho : j < output.size) (hs : j < source.size),
        output[j] = if j < index then source[j] else
          step source[j] := by
  rw [hstep]
  split
  next hi =>
    let term := step source[index]
    let next := source.set! index term
    have hn : next.size = source.size := by simp [next]
    have hrec := henselMapSuffix step run hstep (index + 1) next
    dsimp only at hrec ⊢
    refine ⟨hrec.1.trans hn, ?_⟩
    intro j ho hs
    have hj : j < next.size := by omega
    rw [hrec.2 j ho hj]
    by_cases heq : j = index
    · subst j
      simp [next, term]
    · have hget : next[j] = source[j] := by
        simpa only [next, Array.set!_eq_setIfInBounds] using
          (Array.getElem_setIfInBounds_ne (xs := source) (i := index)
            (a := term) (j := j) hs (by omega))
      rw [hget]
      by_cases hjlt : j < index
      · simp [hjlt, show j < index + 1 by omega]
      · simp [hjlt, show ¬j < index + 1 by omega]
  next hi =>
    exact ⟨rfl, fun j _ hs => if_pos (by omega) |>.symm⟩
termination_by source.size - index
decreasing_by simp; omega

private theorem henselMapFromZero {α : Type} [Inhabited α] (step : α → α)
    (run : Nat → Array α → Array α)
    (hstep : ∀ i a, run i a =
      if hi : i < a.size then run (i + 1) (a.set! i (step a[i])) else a)
    (source : Array α) :
    run 0 source = source.map step := by
  have h := henselMapSuffix step run hstep 0 source
  apply Array.ext
  · simpa using h.1
  · intro j ho hm
    have hs : j < source.size := by simpa using hm
    simpa using h.2 j ho hs

private theorem henselScaleFirstFromZero (f : SparsePolyZp) (c : Zp) :
    (Generated.StrictHensel._loop___hensel_lift_upoly_1_ir 0 f c).2 = f.map (fun x => (x.1, x.2 * c)) := by
  apply henselMapFromZero (run := fun i input => (Generated.StrictHensel._loop___hensel_lift_upoly_1_ir i input c).2)
  intro i a
  rw [Generated.StrictHensel._loop___hensel_lift_upoly_1_ir]
  split <;> rename_i hi <;> simp [hi]

private theorem henselScaleFromZero (f : SparsePolyZZ) (c : ZZ) :
    (Generated.StrictHensel._loop___hensel_lift_upoly_3_ir 0 f c).2 = f.map (fun x => (x.1, x.2 * c)) := by
  apply henselMapFromZero (run := fun i input => (Generated.StrictHensel._loop___hensel_lift_upoly_3_ir i input c).2)
  intro i a
  rw [Generated.StrictHensel._loop___hensel_lift_upoly_3_ir]
  split <;> rename_i hi <;> simp [hi]

/-- Genuine raw-to-safe and semantic refinement bridge for the final source
normalization block.  The output is obtained only by executing the strict raw
program; the invariant cannot supply an output polynomial. -/
theorem __hensel_normalize_result_raw_ir_refines
    (result : Array SparsePolyZZ) (m : ZZ)
    (hinvariant : HenselNormalizeExecutionInvariant result m) :
    ∃ output,
      Generated.StrictHensel.__hensel_normalize_result_raw_ir result m =
        .ok output ∧
      HenselNormalizeCorrect result m output := by
  rw [Generated.StrictHensel.__hensel_normalize_result_raw_ir]
  generalize hresult : result[0]? = firstOption
  cases firstOption with
  | none =>
      exact ⟨result, rfl, .empty hresult⟩
  | some first =>
      rcases hinvariant.firstNonempty first hresult with ⟨leading, hfirst⟩
      simp only
      rw [hfirst]
      simp only
      split
      · rename_i hnotOne
        have hinverseTrue :=
          hinvariant.inverseSucceeds first leading hresult hfirst hnotOne
        generalize hinverse : ZZ.invert 0 leading.2 m = inverseRun at hinverseTrue ⊢
        cases inverseRun with
        | mk succeeded inverse =>
            simp only at hinverseTrue
            subst succeeded
            simp only [ite_true, henselScaleFromZero,
              Generated.StrictHensel.__upoly_mod_coeff_raw_ir, bind, Except.bind]
            exact ⟨_, rfl, .normalized first leading inverse
              (Generated.StrictHensel.scaleCoeffs first inverse)
              (Generated.StrictHensel.modCoeffOutput
                (Generated.StrictHensel.scaleCoeffs first inverse) m)
              hresult hfirst hnotOne hinverse rfl rfl⟩
      · rename_i hone
        exact ⟨result, rfl, .alreadyOne first leading hresult hfirst hone⟩

/-- Bounds premises for the two source reads in the leading-coefficient
baking block. -/
structure HenselAdjustFirstFactorInvariant
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) : Prop where
  sourceLeading : ∃ leading, f[0]? = some leading
  firstFactor : ∃ first, factors[0]? = some first

/-- Exact trace of multiplying factor zero by `lc(f) mod p`, normalizing it,
and writing it back. -/
inductive HenselAdjustFirstFactorCorrect
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64) :
    Array SparsePolyZp → Prop
  | adjusted (leading : UMonomial × ZZ) (first adjusted : SparsePolyZp)
      (hsource : f[0]? = some leading)
      (hfirst : factors[0]? = some first)
      (hadjusted : adjusted = SparsePolyZp.normalization
        (Generated.StrictHensel.scaleZpCoeffs first
          (Zp.ofInt leading.2 p))) :
      HenselAdjustFirstFactorCorrect f factors p
        (factors.set! 0 adjusted)

/-- The generated leading-coefficient baking write changes only array slot
zero, so every positive-index factor is definitionally the original one. -/
theorem HenselAdjustFirstFactorCorrect.getElem_eq_of_pos
    {f : SparsePolyZZ} {factors adjusted : Array SparsePolyZp} {p : UInt64}
    (hcorrect : HenselAdjustFirstFactorCorrect f factors p adjusted)
    (index : Nat) (hindex : index < adjusted.size) (hpos : 0 < index) :
    ∃ hsource : index < factors.size,
      getElem adjusted index hindex = getElem factors index hsource := by
  cases hcorrect with
  | adjusted leading first value hsource hfirst hvalue =>
      have hzero : 0 < factors.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hfirst
        contradiction
      have hsourceIndex : index < factors.size := by
        simpa using hindex
      refine ⟨hsourceIndex, ?_⟩
      simpa only [Array.set!_eq_setIfInBounds] using
        (Array.getElem_setIfInBounds_ne (xs := factors) (i := 0)
          (a := value) (j := index) hsourceIndex (by omega))

/-- Hence monicity of the finite-field factors produced by `__factor_Zp` is
preserved at every positive slot of the concrete adjusted array. -/
theorem HenselAdjustFirstFactorCorrect.monic_of_pos
    {f : SparsePolyZZ} {factors adjusted : Array SparsePolyZp} {p : UInt64}
    (hcorrect : HenselAdjustFirstFactorCorrect f factors p adjusted)
    (hmonic : ∀ index (hindex : index < factors.size),
      (CLPoly.Math.SparsePolyZp.toPoly p.toNat
        (getElem factors index hindex)).Monic)
    (index : Nat) (hindex : index < adjusted.size) (hpos : 0 < index) :
    (CLPoly.Math.SparsePolyZp.toPoly p.toNat
      (getElem adjusted index hindex)).Monic := by
  rcases hcorrect.getElem_eq_of_pos index hindex hpos with
    ⟨hsource, heq⟩
  rw [heq]
  exact hmonic index hsource

private theorem henselAdjustNormalization_toPoly
    (p : Nat) (factor : SparsePolyZp) :
    CLPoly.Math.SparsePolyZp.toPoly p (SparsePolyZp.normalization factor) =
      CLPoly.Math.SparsePolyZp.toPoly p factor := by
  unfold SparsePolyZp.normalization CLPoly.Math.SparsePolyZp.toPoly
  rw [Array.toList_filter]
  induction factor.toList with
  | nil => simp [CLPoly.Math.listSum]
  | cons term rest ih =>
      rcases term with ⟨monomial, coefficient⟩
      by_cases hzero : coefficient.val = 0
      · simpa [hzero, CLPoly.Math.listSum, CLPoly.Math.Zp.toZMod] using ih
      · simp [hzero, CLPoly.Math.listSum, ih]

private theorem scaleZpCoeffsList_toPoly
    (p : Nat) (coefficient : Zp)
    (hcoefficient : CLPoly.Math.Zp.Reduced p coefficient) :
    ∀ terms : List (UMonomial × Zp),
      CLPoly.Math.SparsePolyZp.AllReduced p terms →
      CLPoly.Math.listSum p
          (terms.map fun term => (term.1, term.2 * coefficient)) =
        Polynomial.C (CLPoly.Math.Zp.toZMod p coefficient) *
          CLPoly.Math.listSum p terms := by
  intro terms hterms
  induction terms with
  | nil => simp [CLPoly.Math.listSum]
  | cons term rest ih =>
      have hterm := hterms term List.mem_cons_self
      have hrest : CLPoly.Math.SparsePolyZp.AllReduced p rest :=
        fun item hitem => hterms item (List.mem_cons_of_mem term hitem)
      have hp : 0 < p := Nat.zero_lt_of_lt hterm.2
      have hpWord : p < UInt64.size := by
        rw [← hcoefficient.1]
        exact UInt64.toNat_lt_size coefficient.prime
      have hmul :=
        CLPoly.Impl.StrictPolynomialGCDRefinement.zp_toZMod_mul_same_prime
          p term.2 coefficient hterm.1 hcoefficient.1 hp hpWord
      rcases term with ⟨monomial, value⟩
      simp only [List.map_cons, CLPoly.Math.listSum_cons]
      rw [hmul, ih hrest, mul_add, Polynomial.C_mul_monomial]
      ring

/-- The exact coefficient map used by the source first-factor adjustment is
multiplication by the represented field constant. -/
theorem scaleZpCoeffs_toPoly
    (p : Nat) (coefficient : Zp)
    (hcoefficient : CLPoly.Math.Zp.Reduced p coefficient)
    (factor : SparsePolyZp)
    (hfactor : CLPoly.Math.SparsePolyZp.AllReduced p factor.toList) :
    CLPoly.Math.SparsePolyZp.toPoly p
        (Generated.StrictHensel.scaleZpCoeffs factor coefficient) =
      Polynomial.C (CLPoly.Math.Zp.toZMod p coefficient) *
        CLPoly.Math.SparsePolyZp.toPoly p factor := by
  unfold Generated.StrictHensel.scaleZpCoeffs
    CLPoly.Math.SparsePolyZp.toPoly
  rw [Array.toList_map]
  exact scaleZpCoeffsList_toPoly p coefficient hcoefficient
    factor.toList hfactor

private theorem zpMul_reduced (p : Nat) (left right : Zp)
    (hleft : CLPoly.Math.Zp.Reduced p left)
    (_hright : CLPoly.Math.Zp.Reduced p right)
    (hp : 0 < p) (hpWord : p < UInt64.size) :
    CLPoly.Math.Zp.Reduced p (left * right) := by
  refine ⟨hleft.1, ?_⟩
  show (((left.val.toNat * right.val.toNat) %
    left.prime.toNat).toUInt64).toNat < p
  have hmodLtP :
      (left.val.toNat * right.val.toNat) % left.prime.toNat < p := by
    rw [hleft.1]
    exact Nat.mod_lt _ hp
  have hmodLtWord :
      (left.val.toNat * right.val.toNat) % left.prime.toNat < UInt64.size :=
    hmodLtP.trans hpWord
  change (OfNat.ofNat
      ((left.val.toNat * right.val.toNat) % left.prime.toNat) :
        UInt64).toNat < p
  rw [UInt64.toNat_ofNat, Nat.mod_eq_of_lt hmodLtWord]
  exact hmodLtP

/-- The literal coefficient map used by the first-factor adjustment preserves
degree order and reduced residues, and its following zero filter therefore
produces a physically canonical sparse factor. -/
theorem scaleZpCoeffs_normalization_canonical
    (p : Nat) [Fact (Nat.Prime p)]
    (factor : SparsePolyZp) (coefficient : Zp)
    (hfactor : CLPoly.Math.SparsePolyZp.Canonical p factor)
    (hcoefficient : CLPoly.Math.Zp.Reduced p coefficient)
    (hp : 0 < p) (hpWord : p < UInt64.size) :
    CLPoly.Math.SparsePolyZp.Canonical p
      (SparsePolyZp.normalization
        (Generated.StrictHensel.scaleZpCoeffs factor coefficient)) := by
  apply normalization_canonical_of_chain_allReduced
  · unfold Generated.StrictHensel.scaleZpCoeffs
    rw [Array.toList_map, List.isChain_map]
    simpa using hfactor.2.1
  · intro term hterm
    unfold Generated.StrictHensel.scaleZpCoeffs at hterm
    rw [Array.toList_map, List.mem_map] at hterm
    rcases hterm with ⟨source, hsource, rfl⟩
    exact zpMul_reduced p source.2 coefficient
      (hfactor.1 source hsource) hcoefficient hp hpWord

/-- The complete literal first-factor adjustment preserves physical
canonicality at every array slot.  Slot zero is proved from the executed
coefficient map and normalization; positive slots are carried by the source
array frame theorem. -/
theorem HenselAdjustFirstFactorCorrect.canonical
    {f : SparsePolyZZ} {factors adjusted : Array SparsePolyZp}
    {p : UInt64} [Fact (Nat.Prime p.toNat)]
    (hcorrect : HenselAdjustFirstFactorCorrect f factors p adjusted)
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical p.toNat factor) :
    ∀ factor ∈ adjusted.toList,
      CLPoly.Math.SparsePolyZp.Canonical p.toNat factor := by
  intro factor hfactor
  rcases List.mem_iff_get.mp hfactor with ⟨index, hget⟩
  have hindex : index.1 < adjusted.size := by simpa using index.2
  have hfactorEq : adjusted[index.1] = factor := by simpa using hget
  rw [← hfactorEq]
  by_cases hzeroIndex : index.1 = 0
  · cases hcorrect with
    | adjusted leading first value hsource hfirst hvalue =>
        have hzero : 0 < factors.size := by
          by_contra hnot
          rw [Array.getElem?_eq_none (by omega)] at hfirst
          contradiction
        have hfirstGet : factors[0] = first :=
          Option.some.inj
            ((Array.getElem?_eq_getElem hzero).symm.trans hfirst)
        have hfirstCanonical :
            CLPoly.Math.SparsePolyZp.Canonical p.toNat first := by
          rw [← hfirstGet]
          exact hfactors factors[0] (Array.getElem_mem_toList hzero)
        have hcoefficient : CLPoly.Math.Zp.Reduced p.toNat
            (Zp.ofInt leading.2 p) := by
          constructor
          · simp [Zp.ofInt]
          · unfold Zp.ofInt
            have hpInt : (0 : Int) < p.toNat := by
              exact_mod_cast (Fact.out : Nat.Prime p.toNat).pos
            have hnonneg : 0 ≤ leading.2.emod p.toNat :=
              Int.emod_nonneg _ (by omega)
            have hltInt : leading.2.emod p.toNat < p.toNat :=
              Int.emod_lt_of_pos _ hpInt
            have hltNatP : (leading.2.emod p.toNat).toNat < p.toNat :=
              (Int.toNat_lt hnonneg).2 hltInt
            have hltSize : (leading.2.emod p.toNat).toNat < UInt64.size :=
              hltNatP.trans (UInt64.toNat_lt_size p)
            have hword :
                ((leading.2.emod p.toNat).toNat.toUInt64).toNat =
                  (leading.2.emod p.toNat).toNat :=
              UInt64.toNat_ofNat_of_lt hltSize
            have hremNonneg : ¬leading.2 % (p.toNat : Int) < 0 :=
              not_lt_of_ge hnonneg
            simp only [hremNonneg, ↓reduceIte]
            change ((leading.2.emod p.toNat).toNat.toUInt64).toNat < p.toNat
            rw [hword]
            exact hltNatP
        have hcanonical := scaleZpCoeffs_normalization_canonical p.toNat
          first (Zp.ofInt leading.2 p) hfirstCanonical hcoefficient
          (Fact.out : Nat.Prime p.toNat).pos (UInt64.toNat_lt_size p)
        simpa [Array.set!, hzero, hvalue, hzeroIndex] using hcanonical
  · have hpositive : 0 < index.1 := Nat.pos_of_ne_zero hzeroIndex
    rcases hcorrect.getElem_eq_of_pos index.1 hindex hpositive with
      ⟨hsourceIndex, heq⟩
    rw [heq]
    exact hfactors factors[index.1]
      (Array.getElem_mem_toList hsourceIndex)

theorem zpOfInt_reduced (coefficient : Int) (p : UInt64)
    (hp : 0 < p.toNat) :
    CLPoly.Math.Zp.Reduced p.toNat (Zp.ofInt coefficient p) := by
  constructor
  · simp [Zp.ofInt]
  · unfold Zp.ofInt
    have hpInt : (0 : Int) < p.toNat := by exact_mod_cast hp
    have hnonneg : 0 ≤ coefficient.emod p.toNat :=
      Int.emod_nonneg _ (by omega)
    have hltInt : coefficient.emod p.toNat < p.toNat :=
      Int.emod_lt_of_pos _ hpInt
    have hltNatP : (coefficient.emod p.toNat).toNat < p.toNat :=
      (Int.toNat_lt hnonneg).2 hltInt
    have hltSize : (coefficient.emod p.toNat).toNat < UInt64.size :=
      lt_trans hltNatP (UInt64.toNat_lt_size p)
    have hword : ((coefficient.emod p.toNat).toNat.toUInt64).toNat =
        (coefficient.emod p.toNat).toNat :=
      UInt64.toNat_ofNat_of_lt hltSize
    have hremNonneg : ¬coefficient % (p.toNat : Int) < 0 :=
      not_lt_of_ge hnonneg
    simp only [hremNonneg, ↓reduceIte]
    change ((coefficient.emod p.toNat).toNat.toUInt64).toNat < p.toNat
    rw [hword]
    exact hltNatP

theorem zpOfInt_toZMod (coefficient : Int) (p : UInt64)
    (hp : 0 < p.toNat) :
    CLPoly.Math.Zp.toZMod p.toNat (Zp.ofInt coefficient p) =
      (coefficient : ZMod p.toNat) := by
  unfold CLPoly.Math.Zp.toZMod Zp.ofInt
  have hpInt : (0 : Int) < p.toNat := by exact_mod_cast hp
  have hnonneg : 0 ≤ coefficient.emod p.toNat :=
    Int.emod_nonneg _ (by omega)
  have hltInt : coefficient.emod p.toNat < p.toNat :=
    Int.emod_lt_of_pos _ hpInt
  have hltNatP : (coefficient.emod p.toNat).toNat < p.toNat :=
    (Int.toNat_lt hnonneg).2 hltInt
  have hltSize : (coefficient.emod p.toNat).toNat < UInt64.size :=
    lt_trans hltNatP (UInt64.toNat_lt_size p)
  have hword : ((coefficient.emod p.toNat).toNat.toUInt64).toNat =
      (coefficient.emod p.toNat).toNat :=
    UInt64.toNat_ofNat_of_lt hltSize
  have hremNonneg : ¬coefficient % (p.toNat : Int) < 0 :=
    not_lt_of_ge hnonneg
  simp only [hremNonneg, ↓reduceIte]
  change (((coefficient.emod p.toNat).toNat.toUInt64).toNat :
      ZMod p.toNat) = (coefficient : ZMod p.toNat)
  rw [hword]
  have htoInt : ((coefficient.emod p.toNat).toNat : Int) =
      coefficient.emod p.toNat := Int.toNat_of_nonneg hnonneg
  calc
    ((coefficient.emod p.toNat).toNat : ZMod p.toNat) =
        (((coefficient.emod p.toNat).toNat : Int) : ZMod p.toNat) := by
          exact_mod_cast rfl
    _ = (coefficient.emod p.toNat : Int) := by rw [htoInt]
    _ = (coefficient : ZMod p.toNat) :=
      ZMod.intCast_mod coefficient p.toNat

/-- Pointwise effect of the source leading-coefficient baking block. -/
def HenselAdjustUnitRel (p : Nat)
    (before after : Array SparsePolyZp) : Prop :=
  before.size = after.size ∧
  ∀ index (hbefore : index < before.size) (hafter : index < after.size),
    ∃ scale : ZMod p, IsUnit scale ∧
      CLPoly.Math.SparsePolyZp.toPoly p after[index] =
        Polynomial.C scale *
          CLPoly.Math.SparsePolyZp.toPoly p before[index]

theorem HenselAdjustUnitRel.irreducible
    {p : Nat} {before after : Array SparsePolyZp}
    (hrel : HenselAdjustUnitRel p before after)
    (hirreducible : ∀ index (hindex : index < before.size),
      Irreducible (CLPoly.Math.SparsePolyZp.toPoly p before[index])) :
    ∀ index (hindex : index < after.size),
      Irreducible (CLPoly.Math.SparsePolyZp.toPoly p after[index]) := by
  intro index hafter
  have hbefore : index < before.size := by rw [hrel.1]; exact hafter
  rcases hrel.2 index hbefore hafter with ⟨scale, hscale, heq⟩
  rw [heq]
  exact (irreducible_isUnit_mul (Polynomial.isUnit_C.mpr hscale)).2
    (hirreducible index hbefore)

theorem HenselAdjustFirstFactorCorrect.unitRel
    {f : SparsePolyZZ} {factors adjusted : Array SparsePolyZp}
    {p : UInt64} [Fact (Nat.Prime p.toNat)]
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical p.toNat factor)
    (hleadingNonzero : ∀ leading, f[0]? = some leading →
      (leading.2 : ZMod p.toNat) ≠ 0)
    (hcorrect : HenselAdjustFirstFactorCorrect f factors p adjusted) :
    HenselAdjustUnitRel p.toNat factors adjusted := by
  cases hcorrect with
  | adjusted leading first value hsource hfirst hvalue =>
      have hp : 0 < p.toNat := Nat.Prime.pos Fact.out
      have hzero : 0 < factors.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hfirst
        contradiction
      have hfirstGet : factors[0] = first :=
        Option.some.inj ((Array.getElem?_eq_getElem hzero).symm.trans hfirst)
      have hfirstMem : first ∈ factors.toList := by
        rw [← hfirstGet]
        exact Array.getElem_mem_toList hzero
      have hfirstCanonical := hfactors first hfirstMem
      let coefficient := Zp.ofInt leading.2 p
      have hcoefficient : CLPoly.Math.Zp.Reduced p.toNat coefficient :=
        zpOfInt_reduced leading.2 p hp
      have hcoefficientValue :
          CLPoly.Math.Zp.toZMod p.toNat coefficient =
            (leading.2 : ZMod p.toNat) :=
        zpOfInt_toZMod leading.2 p hp
      have hadjustedPoly :
          CLPoly.Math.SparsePolyZp.toPoly p.toNat value =
            Polynomial.C (leading.2 : ZMod p.toNat) *
              CLPoly.Math.SparsePolyZp.toPoly p.toNat first := by
        rw [hvalue, henselAdjustNormalization_toPoly,
          scaleZpCoeffs_toPoly p.toNat coefficient hcoefficient first
            hfirstCanonical.1, hcoefficientValue]
      have hscaleUnit : IsUnit (leading.2 : ZMod p.toNat) :=
        isUnit_iff_ne_zero.mpr (hleadingNonzero leading hsource)
      refine ⟨by simp [Array.set!, hzero], ?_⟩
      intro index hbefore hafter
      by_cases hindex : index = 0
      · subst index
        refine ⟨(leading.2 : ZMod p.toNat), hscaleUnit, ?_⟩
        simpa [Array.set!, hzero, hfirstGet] using hadjustedPoly
      · refine ⟨1, isUnit_one, ?_⟩
        have hzeroIndex : 0 ≠ index := by omega
        have hget : (factors.setIfInBounds 0 value)[index] =
            factors[index] := by
          simpa [hzeroIndex] using
            (@Array.getElem_setIfInBounds _ factors 0 value index hbefore)
        change CLPoly.Math.SparsePolyZp.toPoly p.toNat
            (factors.setIfInBounds 0 value)[index] = _
        rw [hget]
        simp

/-- Exact product effect of the source leading-coefficient baking block.
Unlike `unitRel`, this theorem retains the concrete scalar written by the
generated C++ execution and is therefore strong enough to seed the Hensel
tree product invariant without an associatedness oracle. -/
theorem HenselAdjustFirstFactorCorrect.product_eq
    {f : SparsePolyZZ} {factors adjusted : Array SparsePolyZp}
    {p : UInt64} [Fact (Nat.Prime p.toNat)]
    (hfactors : ∀ factor ∈ factors.toList,
      CLPoly.Math.SparsePolyZp.Canonical p.toNat factor)
    (hcorrect : HenselAdjustFirstFactorCorrect f factors p adjusted) :
    ∃ leading, f[0]? = some leading ∧
      (adjusted.toList.map
        (CLPoly.Math.SparsePolyZp.toPoly p.toNat)).prod =
        Polynomial.C (leading.2 : ZMod p.toNat) *
          (factors.toList.map
            (CLPoly.Math.SparsePolyZp.toPoly p.toNat)).prod := by
  cases hcorrect with
  | adjusted leading first value hsource hfirst hvalue =>
      have hp : 0 < p.toNat := Nat.Prime.pos Fact.out
      have hsize : 0 < factors.size := by
        by_contra hnot
        rw [Array.getElem?_eq_none (by omega)] at hfirst
        contradiction
      have hfirstGet : factors[0] = first :=
        Option.some.inj ((Array.getElem?_eq_getElem hsize).symm.trans hfirst)
      have hfirstMem : first ∈ factors.toList := by
        rw [← hfirstGet]
        exact Array.getElem_mem_toList hsize
      have hfirstCanonical := hfactors first hfirstMem
      let coefficient := Zp.ofInt leading.2 p
      have hcoefficient : CLPoly.Math.Zp.Reduced p.toNat coefficient :=
        zpOfInt_reduced leading.2 p hp
      have hvaluePoly :
          CLPoly.Math.SparsePolyZp.toPoly p.toNat value =
            Polynomial.C (leading.2 : ZMod p.toNat) *
              CLPoly.Math.SparsePolyZp.toPoly p.toNat first := by
        rw [hvalue, henselAdjustNormalization_toPoly,
          scaleZpCoeffs_toPoly p.toNat coefficient hcoefficient first
            hfirstCanonical.1,
          zpOfInt_toZMod leading.2 p hp]
      have hlist : factors.toList = first :: factors.toList.drop 1 := by
        rw [← hfirstGet]
        simpa using (List.getElem_cons_drop (as := factors.toList) (i := 0)
          (by simpa using hsize)).symm
      refine ⟨leading, hsource, ?_⟩
      change (List.map (CLPoly.Math.SparsePolyZp.toPoly p.toNat)
        (factors.setIfInBounds 0 value).toList).prod = _
      rw [Array.toList_setIfInBounds, hlist]
      simp only [List.set_cons_zero, List.map_cons, List.prod_cons]
      rw [hvaluePoly]
      ring

/-- Raw-to-safe semantic refinement for the exact coefficient-baking block. -/
theorem __hensel_adjust_first_factor_raw_ir_refines
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64)
    (hinvariant : HenselAdjustFirstFactorInvariant f factors) :
    ∃ output,
      Generated.StrictHensel.__hensel_adjust_first_factor_raw_ir
          f factors p = .ok output ∧
      HenselAdjustFirstFactorCorrect f factors p output := by
  rcases hinvariant.sourceLeading with ⟨leading, hsource⟩
  rcases hinvariant.firstFactor with ⟨first, hfirst⟩
  rw [Generated.StrictHensel.__hensel_adjust_first_factor_raw_ir,
    hsource, hfirst]
  simp only [henselScaleFirstFromZero]
  exact ⟨_, rfl, .adjusted leading first _ hsource hfirst rfl⟩

private theorem henselExplicitTarget_eq (p : UInt64) (limit index : Int32) (target : ZZ) :
    (Generated.StrictHensel._loop___hensel_lift_upoly_0_ir index target limit p).2 =
      target * (p.toNat : ZZ) ^ (limit.toInt - index.toInt).toNat := by
  rw [Generated.StrictHensel._loop___hensel_lift_upoly_0_ir]
  split
  · rename_i hmore
    let step := CheckedInt.increment32 index (CheckedInt.notMax_of_lt index limit hmore)
    have hstep := step.property
    have hlt := Int32.lt_iff_toInt_lt.mp hmore
    have hdistance : (limit.toInt - index.toInt).toNat =
        (limit.toInt - step.val.toInt).toNat + 1 := by omega
    dsimp only
    rw [henselExplicitTarget_eq p limit step.val (target * (p.toNat : ZZ)),
      hdistance, pow_succ']
    ring
  · rename_i hdone
    have hle : limit.toInt ≤ index.toInt :=
      le_of_not_gt (fun hlt => hdone (Int32.lt_iff_toInt_lt.mpr hlt))
    have hzero : (limit.toInt - index.toInt).toNat = 0 := by omega
    simp [hzero]
termination_by (limit.toInt - index.toInt).toNat
decreasing_by exact Nat.lt_of_succ_le (le_of_eq hdistance.symm)

/-- L2 meaning of the explicit-precision source branch. -/
def HenselExplicitTargetCorrect
    (p : UInt64) (aTarget : Int32) (target : ZZ) : Prop :=
  target = (p.toNat : ZZ) ^ aTarget.toNatClampNeg - 1

/-- Exact refinement of the positive-`a_target` precision computation. -/
theorem __hensel_explicit_target_raw_ir_refines
    (p : UInt64) (aTarget : Int32) (hpositive : aTarget > 0) :
    ∃ target,
      Generated.StrictHensel.__hensel_explicit_target_raw_ir p aTarget =
        .ok target ∧
      HenselExplicitTargetCorrect p aTarget target := by
  refine ⟨(Generated.StrictHensel._loop___hensel_lift_upoly_0_ir 0 1 aTarget p).2 - 1,
    ?_, ?_⟩
  · simp only [Generated.StrictHensel.__hensel_explicit_target_raw_ir, if_pos hpositive]
  · rw [HenselExplicitTargetCorrect, henselExplicitTarget_eq]
    simp

/-- Semantic value selected by the two source target branches.  The default
branch names the concrete generated Mignotte computation, rather than an L2
oracle for the desired precision. -/
inductive HenselLiftTargetCorrect (f : SparsePolyZZ) (p : UInt64)
    (aTarget : Int32) : ZZ → Prop
  | mignotte (leading : UMonomial × ZZ)
      (hzero : aTarget = 0) (hleading : f[0]? = some leading) :
      HenselLiftTargetCorrect f p aTarget
        (2 * Int.natAbs leading.2 *
          (Generated.StrictHensel.__binomial_raw_ir
            (Int64.ofInt leading.1.deg)
            (Int64.ofInt leading.1.deg / 2) *
           Generated.StrictHensel.__isqrt_ceil_raw_ir
            (Generated.StrictHensel.__upoly_norm_l2_sq_upoly_raw_ir f)))
  | explicit (hpositive : 0 < aTarget) :
      HenselLiftTargetCorrect f p aTarget
        ((p.toNat : ZZ) ^ aTarget.toNatClampNeg - 1)

/-- Raw-to-safe refinement for the complete target-selection conditional. -/
theorem __hensel_lift_target_raw_ir_refines
    (f : SparsePolyZZ) (p : UInt64) (aTarget : Int32)
    (hleading : ∃ leading, f[0]? = some leading)
    (hdegree : ∀ leading, f[0]? = some leading → leading.1.deg < 2 ^ 63)
    (hexponent : aTarget = 0 ∨ aTarget > 0) :
    ∃ target,
      Generated.StrictHensel.__hensel_lift_target_raw_ir f p aTarget =
        .ok target ∧
      HenselLiftTargetCorrect f p aTarget target := by
  rcases hleading with ⟨leading, hleading⟩
  by_cases hzero : aTarget = 0
  · subst aTarget
    rw [Generated.StrictHensel.__hensel_lift_target_raw_ir]
    simp only [ite_true, Generated.StrictHensel.__mignotte_bound_upoly_raw_ir,
      hleading, hdegree leading hleading, bind, Except.bind]
    exact ⟨_, rfl, .mignotte leading rfl hleading⟩
  · have hpositive : aTarget > 0 := hexponent.resolve_left hzero
    rcases __hensel_explicit_target_raw_ir_refines p aTarget hpositive with
      ⟨target, hrun, hcorrect⟩
    refine ⟨target, ?_, ?_⟩
    · simp [Generated.StrictHensel.__hensel_lift_target_raw_ir, hzero, hrun]
    · rw [HenselExplicitTargetCorrect] at hcorrect
      subst target
      exact .explicit hpositive

end Refinement.StrictHensel
