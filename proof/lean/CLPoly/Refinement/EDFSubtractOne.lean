/-
Direct structural refinement lemmas for the generated C++
`__upoly_subtract_one` range loop.
-/
import CLPoly.Generated.StrictEDF
import CLPoly.Refinement.DDFSubtractX

set_option autoImplicit false
set_option maxHeartbeats 0

namespace Refinement.StrictEDF

open Polynomial
open CLPoly.Math

open Generated.StrictEDF (_loop___upoly_subtract_one_0_raw_ir _loop___upoly_subtract_one_0_ir)

private theorem subtractOneLoop_eq (idx : Nat) (found : Bool)
    (result input : SparsePolyZp) (p : UInt64) :
    _loop___upoly_subtract_one_0_raw_ir idx found result input p =
      if hi : idx < input.size then
        let term := input[idx]
        let next :=
          if term.fst.deg == (0 : Int64) then
            let coefficient := term.snd - Generated.StrictEDF.__make_zp_ir 1 p
            if coefficient.val != 0 then
              (true, result.push (UMonomial.mk 0, coefficient))
            else (true, result)
          else (found, result.push term)
        _loop___upoly_subtract_one_0_raw_ir (idx + 1) next.1 next.2 input p
      else (found, result) := by
  conv_lhs => rw [_loop___upoly_subtract_one_0_raw_ir, _loop___upoly_subtract_one_0_ir]
  by_cases hi : idx < input.size
  · simp only [dif_pos hi, getElem!_pos input idx hi]
    by_cases hdegree : (input[idx].1.deg == (0 : Int64)) = true
    · simp only [hdegree, ↓reduceIte]
      split <;> simp_all only [_loop___upoly_subtract_one_0_raw_ir, ↓reduceIte] <;> rfl
    · simp only [hdegree, Bool.false_eq_true, ↓reduceIte, _loop___upoly_subtract_one_0_raw_ir]
  · simp only [dif_neg hi]

private theorem subtractOneRaw_eq (h : SparsePolyZp) (p : UInt64) :
    Generated.StrictEDF.__upoly_subtract_one_raw_ir h p =
      let out := _loop___upoly_subtract_one_0_raw_ir 0 false #[] h p
      if !out.1 then
        .ok (SparsePolyZp.normalization (out.2.push (UMonomial.mk 0, Zp.ofInt (p - 1).toInt p)))
      else .ok out.2 := by
  unfold Generated.StrictEDF.__upoly_subtract_one_raw_ir Generated.StrictEDF.__upoly_subtract_one_ir
  simp only [_loop___upoly_subtract_one_0_raw_ir, SparsePolyZp.empty]
  split <;> first | rfl | (simp only [*] <;> rfl)

private lemma drop_eq_getElem_cons (input : SparsePolyZp) (i : Nat)
    (hi : i < input.size) :
    input.toList.drop i = input[i] :: input.toList.drop (i + 1) := by
  have hlen : i < input.toList.length := by simpa using hi
  have hdrop := drop_eq_get_cons_general input.toList i hlen
  simpa using hdrop

private lemma pairwise_drop_tail (input : SparsePolyZp) (i : Nat)
    (hi : i < input.size)
    (hs : (input.toList.drop i).Pairwise
      (fun a b => b.1.deg < a.1.deg)) :
    (input.toList.drop (i + 1)).Pairwise
      (fun a b => b.1.deg < a.1.deg) := by
  rw [drop_eq_getElem_cons input i hi, List.pairwise_cons] at hs
  exact hs.2

private lemma no_constant_in_tail_of_constant
    (input : SparsePolyZp) (i : Nat) (hi : i < input.size)
    (hs : (input.toList.drop i).Pairwise
      (fun a b => b.1.deg < a.1.deg))
    (hzero : input[i].1.deg = 0) :
    ∀ x ∈ input.toList.drop (i + 1),
      x.1.deg.toUInt64.toInt64 ≠ (0 : Int64) := by
  rw [drop_eq_getElem_cons input i hi, List.pairwise_cons] at hs
  intro x hx
  have hlt := hs.1 x hx
  rw [hzero] at hlt
  omega

/-- List trace of the generated branch order.  This is not an L2 polynomial
operation: it mirrors the concrete coefficient tests and array actions. -/
private def subtractOneTerms (p : UInt64) :
    List (UMonomial × Zp) → List (UMonomial × Zp)
  | [] => [(UMonomial.mk 0, Zp.ofInt (p - 1).toInt p)]
  | term :: rest =>
      if term.1.deg = 0 then
        let coefficient := term.2 - Generated.StrictEDF.__make_zp_ir 1 p
        if coefficient.val = 0 then rest
        else (UMonomial.mk 0, coefficient) :: rest
      else
        term :: subtractOneTerms p rest

/-- Polynomial meaning of the structural trace.  The induction follows the
same coefficient tests as the generated loop. -/
theorem subtractOneTerms_toPoly (q : UInt64) [Fact (Nat.Prime q.toNat)] :
    ∀ terms : List (UMonomial × Zp),
      SparsePolyZp.AllReduced q.toNat terms →
      listSum q.toNat (subtractOneTerms q terms) =
        listSum q.toNat terms - 1 := by
  intro terms
  induction terms with
  | nil =>
      intro _
      simp [subtractOneTerms, listSum, strict_minus_one_toZMod q rfl,
        sub_eq_add_neg]
  | cons term rest ih =>
      intro hreduced
      have hterm := hreduced term List.mem_cons_self
      have hrest : SparsePolyZp.AllReduced q.toNat rest :=
        fun x hx => hreduced x (List.mem_cons_of_mem _ hx)
      by_cases hzero : term.1.deg = 0
      · let coefficient :=
          term.2 - Generated.StrictEDF.__make_zp_ir 1 q
        have hcoefficient : Zp.toZMod q.toNat coefficient =
            Zp.toZMod q.toNat term.2 - 1 := by
          simpa [coefficient, Generated.StrictEDF.__make_zp_ir,
            Generated.StrictDDF.__make_zp_ir] using
            strict_sub_one_toZMod term.2 q hterm.1 hterm.2 rfl
        by_cases hc : coefficient.val = 0
        · have hczero : Zp.toZMod q.toNat coefficient = 0 := by
            simp [Zp.toZMod, hc]
          have htermOne : Zp.toZMod q.toNat term.2 - 1 = 0 :=
            hcoefficient.symm.trans hczero
          rw [subtractOneTerms, if_pos hzero, if_pos hc]
          simp only [listSum]
          rw [hzero]
          simp only [Polynomial.monomial_zero_left]
          have ht : Zp.toZMod q.toNat term.2 = 1 := sub_eq_zero.mp htermOne
          rw [ht]
          simp
        · rw [subtractOneTerms, if_pos hzero, if_neg hc]
          simp only [listSum]
          rw [hzero, hcoefficient]
          simp only [Polynomial.monomial_zero_left]
          rw [map_sub, map_one]
          ring
      · rw [subtractOneTerms, if_neg hzero, listSum, ih hrest, listSum]
        ring

private lemma strict_minus_one_nonzero (q : UInt64)
    [Fact (Nat.Prime q.toNat)] :
    (Zp.ofInt (q - 1).toInt q).val ≠ 0 := by
  intro hz
  have hzero : Zp.toZMod q.toNat
      (Zp.ofInt (q - 1).toInt q) = 0 := by
    simp [Zp.toZMod, hz]
  have hminus := strict_minus_one_toZMod q rfl
  rw [hzero] at hminus
  have hone : (1 : ZMod q.toNat) = 0 := neg_eq_zero.mp hminus.symm
  exact one_ne_zero hone

private theorem subtractOneTerms_degree_lt (q : UInt64) (bound : Nat) :
    ∀ terms : List (UMonomial × Zp),
      0 < bound →
      (∀ x ∈ terms, x.1.deg < bound) →
      ∀ x ∈ subtractOneTerms q terms, x.1.deg < bound := by
  intro terms
  induction terms with
  | nil =>
      intro hbound _ x hx
      simp [subtractOneTerms] at hx
      rcases hx with rfl
      exact hbound
  | cons term rest ih =>
      intro hboundPos hbound x hx
      have hterm := hbound term List.mem_cons_self
      have hrest : ∀ y ∈ rest, y.1.deg < bound :=
        fun y hy => hbound y (List.mem_cons_of_mem _ hy)
      by_cases hzero : term.1.deg = 0
      · by_cases hc :
            (term.2 - Generated.StrictEDF.__make_zp_ir 1 q).val = 0
        · exact hrest x (by
            simpa [subtractOneTerms, hzero, hc] using hx)
        · simp [subtractOneTerms, hzero, hc] at hx
          rcases hx with rfl | hx
          · exact hboundPos
          · exact hrest x hx
      · simp [subtractOneTerms, hzero] at hx
        rcases hx with rfl | hx
        · exact hterm
        · exact ih hboundPos hrest x hx

private theorem subtractOneTerms_pairwise (q : UInt64) :
    ∀ terms : List (UMonomial × Zp),
      terms.Pairwise (fun a b => b.1.deg < a.1.deg) →
      (subtractOneTerms q terms).Pairwise
        (fun a b => b.1.deg < a.1.deg) := by
  intro terms
  induction terms with
  | nil => simp [subtractOneTerms]
  | cons term rest ih =>
      intro hs
      rw [List.pairwise_cons] at hs
      by_cases hzero : term.1.deg = 0
      · let coefficient :=
          term.2 - Generated.StrictEDF.__make_zp_ir 1 q
        by_cases hc : coefficient.val = 0
        · simpa [subtractOneTerms, hzero, coefficient, hc] using hs.2
        · rw [subtractOneTerms, if_pos hzero, if_neg hc,
            List.pairwise_cons]
          exact ⟨by
            intro x hx
            have := hs.1 x hx
            simpa [hzero] using this, hs.2⟩
      · rw [subtractOneTerms, if_neg hzero, List.pairwise_cons]
        refine ⟨?_, ih hs.2⟩
        exact subtractOneTerms_degree_lt q term.1.deg rest
          (Nat.pos_of_ne_zero hzero) hs.1

private theorem subtractOneTerms_allReduced (q : UInt64)
    [Fact (Nat.Prime q.toNat)] :
    ∀ terms : List (UMonomial × Zp),
      SparsePolyZp.AllReduced q.toNat terms →
      SparsePolyZp.AllReduced q.toNat (subtractOneTerms q terms) := by
  intro terms
  induction terms with
  | nil =>
      intro _ x hx
      simp [subtractOneTerms] at hx
      subst x
      exact strict_minus_one_reduced q rfl
  | cons term rest ih =>
      intro hreduced
      have hterm := hreduced term List.mem_cons_self
      have hrest : SparsePolyZp.AllReduced q.toNat rest :=
        fun x hx => hreduced x (List.mem_cons_of_mem _ hx)
      by_cases hzero : term.1.deg = 0
      · let coefficient :=
          term.2 - Generated.StrictEDF.__make_zp_ir 1 q
        by_cases hc : coefficient.val = 0
        · simpa [subtractOneTerms, hzero, coefficient, hc] using hrest
        · rw [subtractOneTerms, if_pos hzero, if_neg hc]
          intro x hx
          rcases List.mem_cons.mp hx with rfl | hx
          · exact zp_sub_reduced term.2 _ hterm
          · exact hrest x hx
      · rw [subtractOneTerms, if_neg hzero]
        intro x hx
        rcases List.mem_cons.mp hx with rfl | hx
        · exact hterm
        · exact ih hrest x hx

private theorem subtractOneTerms_nonzero (q : UInt64)
    [Fact (Nat.Prime q.toNat)] :
    ∀ terms : List (UMonomial × Zp),
      (∀ x ∈ terms, x.2.val ≠ 0) →
      ∀ x ∈ subtractOneTerms q terms, x.2.val ≠ 0 := by
  intro terms
  induction terms with
  | nil =>
      intro _ x hx
      simp [subtractOneTerms] at hx
      subst x
      exact strict_minus_one_nonzero q
  | cons term rest ih =>
      intro hnz x hx
      have hterm := hnz term List.mem_cons_self
      have hrest : ∀ y ∈ rest, y.2.val ≠ 0 :=
        fun y hy => hnz y (List.mem_cons_of_mem _ hy)
      by_cases hzero : term.1.deg = 0
      · by_cases hc :
            (term.2 - Generated.StrictEDF.__make_zp_ir 1 q).val = 0
        · exact hrest x (by
            simpa [subtractOneTerms, hzero, hc] using hx)
        · simp [subtractOneTerms, hzero, hc] at hx
          rcases hx with rfl | hx
          · exact hc
          · exact hrest x hx
      · simp [subtractOneTerms, hzero] at hx
        rcases hx with rfl | hx
        · exact hterm
        · exact ih hrest x hx

/-- Once the constant term has been processed, strict ordering means the
remaining suffix has no second constant term.  The generated loop therefore
copies that suffix verbatim. -/
theorem subtractOneLoop_after_found
    (p : UInt64) : ∀ (i : Nat) (result input : SparsePolyZp),
    (∀ term ∈ input.toList.drop i,
      term.1.deg.toUInt64.toInt64 ≠ (0 : Int64)) →
    let out := Generated.StrictEDF._loop___upoly_subtract_one_0_raw_ir
      i true result input p
    out.1 = true ∧
      out.2.toList = result.toList ++ input.toList.drop i := by
  intro i result input hno
  induction hn : input.size - i using Nat.strongRecOn generalizing i result with
  | ind n ih =>
      rw [subtractOneLoop_eq]
      by_cases hi : i < input.size
      · simp only [hi, ↓reduceDIte]
        let term := input[i]
        have hdrop : input.toList.drop i =
            term :: input.toList.drop (i + 1) := by
          simpa [term] using drop_eq_getElem_cons input i hi
        have hterm : term.1.deg.toUInt64.toInt64 ≠ (0 : Int64) :=
          hno term (by rw [hdrop]; simp)
        have hdegree : term.1.deg ≠ 0 := by
          intro hzero
          rw [hzero] at hterm
          simp at hterm
        have hguard :
            (input[i].1.deg == Int64.toNatClampNeg (0 : Int64)) = false := by
          simp [term, hdegree]
        have htail : ∀ x ∈ input.toList.drop (i + 1),
            x.1.deg.toUInt64.toInt64 ≠ (0 : Int64) := by
          intro x hx
          exact hno x (by rw [hdrop]; exact List.mem_cons_of_mem _ hx)
        have hdec : input.size - (i + 1) < n := by omega
        have hrec := ih (input.size - (i + 1)) hdec (i + 1)
          (result.push term) htail rfl
        simp only [hguard, Bool.false_eq_true, ↓reduceIte]
        refine ⟨hrec.1, ?_⟩
        rw [hrec.2, Array.toList_push, hdrop]
        simp [List.append_assoc]
      · have hdrop : input.toList.drop i = [] := by
          apply List.drop_eq_nil_of_le
          simpa using Nat.le_of_not_gt hi
        simp [hi, hdrop]

/-- If the concrete input suffix contains no constant term, the generated loop
never takes its update branch: it preserves `found = false` and copies the
suffix verbatim.  This is the exact execution fact used by the source
epilogue which appends the representation of `-1`. -/
theorem subtractOneLoop_no_constant
    (p : UInt64) : ∀ (i : Nat) (result input : SparsePolyZp),
    (∀ term ∈ input.toList.drop i,
      term.1.deg.toUInt64.toInt64 ≠ (0 : Int64)) →
    let out := Generated.StrictEDF._loop___upoly_subtract_one_0_raw_ir
      i false result input p
    out.1 = false ∧
      out.2.toList = result.toList ++ input.toList.drop i := by
  intro i result input hno
  induction hn : input.size - i using Nat.strongRecOn generalizing i result with
  | ind n ih =>
      rw [subtractOneLoop_eq]
      by_cases hi : i < input.size
      · simp only [hi, ↓reduceDIte]
        let term := input[i]
        have hdrop : input.toList.drop i =
            term :: input.toList.drop (i + 1) := by
          simpa [term] using drop_eq_getElem_cons input i hi
        have hterm : term.1.deg.toUInt64.toInt64 ≠ (0 : Int64) :=
          hno term (by rw [hdrop]; simp)
        have hdegree : term.1.deg ≠ 0 := by
          intro hzero
          rw [hzero] at hterm
          simp at hterm
        have hguard :
            (input[i].1.deg == Int64.toNatClampNeg (0 : Int64)) = false := by
          simp [term, hdegree]
        have htail : ∀ x ∈ input.toList.drop (i + 1),
            x.1.deg.toUInt64.toInt64 ≠ (0 : Int64) := by
          intro x hx
          exact hno x (by rw [hdrop]; exact List.mem_cons_of_mem _ hx)
        have hdec : input.size - (i + 1) < n := by omega
        have hrec := ih (input.size - (i + 1)) hdec (i + 1)
          (result.push term) htail rfl
        simp only [hguard, Bool.false_eq_true, ↓reduceIte]
        refine ⟨hrec.1, ?_⟩
        rw [hrec.2, Array.toList_push, hdrop]
        simp [List.append_assoc]
      · have hdrop : input.toList.drop i = [] := by
          apply List.drop_eq_nil_of_le
          simpa using Nat.le_of_not_gt hi
        simp [hi, hdrop]

/-- Starting from `found = false`, the exact generated loop and its source
epilogue produce the structural trace above for every strictly ordered suffix. -/
theorem subtractOneLoop_trace
    (p : UInt64) : ∀ (i : Nat) (result input : SparsePolyZp),
    (input.toList.drop i).Pairwise
      (fun a b => b.1.deg < a.1.deg) →
    let out := Generated.StrictEDF._loop___upoly_subtract_one_0_raw_ir
      i false result input p
    (if !out.1 then
      (out.2.push (UMonomial.mk 0, Zp.ofInt (p - 1).toInt p)).toList
    else out.2.toList) =
      result.toList ++ subtractOneTerms p (input.toList.drop i) := by
  intro i result input hs
  induction hn : input.size - i using Nat.strongRecOn generalizing i result with
  | ind n ih =>
      rw [subtractOneLoop_eq]
      by_cases hi : i < input.size
      · simp only [hi, ↓reduceDIte]
        let term := input[i]
        have hdrop : input.toList.drop i =
            term :: input.toList.drop (i + 1) := by
          simpa [term] using drop_eq_getElem_cons input i hi
        have hsTail := pairwise_drop_tail input i hi hs
        have hdec : input.size - (i + 1) < n := by omega
        by_cases hzero : term.1.deg = 0
        · have hguard :
              (input[i].1.deg == Int64.toNatClampNeg (0 : Int64)) = true := by
            simp [term, hzero]
          let coefficient := term.2 - Generated.StrictEDF.__make_zp_ir 1 p
          let nextResult := if coefficient.val = 0 then result
            else result.push (UMonomial.mk 0, coefficient)
          have hnoTail := no_constant_in_tail_of_constant input i hi hs (by
            simpa [term] using hzero)
          have hpost := subtractOneLoop_after_found p (i + 1)
            nextResult input hnoTail
          simp only [hguard, ↓reduceIte]
          by_cases hcoefficient : coefficient.val = 0
          · have hbool :
                ((input[i].2 - Generated.StrictEDF.__make_zp_ir 1 p).val != 0) =
                  false := by
              simp [coefficient, term, hcoefficient]
            simp only [hbool, Bool.false_eq_true, ↓reduceIte]
            have hnext : nextResult = result := by
              simp [nextResult, hcoefficient]
            rw [hnext] at hpost
            rw [hpost.1]
            simp only [Bool.not_true, ↓reduceIte]
            rw [hpost.2, hdrop, subtractOneTerms, if_pos hzero]
            simp [coefficient, hcoefficient]
          · have hbool :
                ((input[i].2 - Generated.StrictEDF.__make_zp_ir 1 p).val != 0) =
                  true := by
              simp [coefficient, term, hcoefficient]
            simp only [hbool, ↓reduceIte]
            have hnext : nextResult =
                result.push (UMonomial.mk 0, coefficient) := by
              simp [nextResult, hcoefficient]
            rw [hnext] at hpost
            rw [hpost.1]
            simp only [Bool.not_true, ↓reduceIte]
            rw [hpost.2, hdrop, subtractOneTerms, if_pos hzero]
            simp [coefficient, hcoefficient, Array.toList_push,
              List.append_assoc]
        · have hguard :
              (input[i].1.deg == Int64.toNatClampNeg (0 : Int64)) = false := by
            simp [term, hzero]
          have hrec := ih (input.size - (i + 1)) hdec (i + 1)
            (result.push term) hsTail rfl
          simp only [hguard, Bool.false_eq_true, ↓reduceIte]
          rw [hrec, hdrop, subtractOneTerms, if_neg hzero,
            Array.toList_push]
          simp [List.append_assoc]
      · have hdrop : input.toList.drop i = [] := by
          apply List.drop_eq_nil_of_le
          simpa using Nat.le_of_not_gt hi
        simp [hi, hdrop, subtractOneTerms, Array.toList_push]

/-- Direct raw-entry equation for the C++ branch where the input has no
constant term.  The result is obtained from the actual generated loop and its
actual normalization epilogue. -/
theorem subtractOneRaw_no_constant (h : SparsePolyZp) (p : UInt64)
    (hno : ∀ term ∈ h.toList,
      term.1.deg.toUInt64.toInt64 ≠ (0 : Int64)) :
    Generated.StrictEDF.__upoly_subtract_one_raw_ir h p =
      .ok (SparsePolyZp.normalization
        (h.push (UMonomial.mk 0, Zp.ofInt (p - 1).toInt p))) := by
  let out := Generated.StrictEDF._loop___upoly_subtract_one_0_raw_ir
    0 false #[] h p
  have hloop := subtractOneLoop_no_constant p 0 #[] h (by simpa using hno)
  change out.1 = false ∧ out.2.toList = h.toList at hloop
  have hout : out.2 = h := Array.toList_inj.mp hloop.2
  simp [subtractOneRaw_eq, out,
    hloop.1, hout]

/-- Semantic refinement of the same concrete no-constant execution branch. -/
theorem subtractOneRaw_no_constant_refines
    (h : SparsePolyZp) (p : UInt64) [Fact (Nat.Prime p.toNat)]
    (hno : ∀ term ∈ h.toList,
      term.1.deg.toUInt64.toInt64 ≠ (0 : Int64)) :
    ∃ output,
      Generated.StrictEDF.__upoly_subtract_one_raw_ir h p = .ok output ∧
      SparsePolyZp.toPoly p.toNat output =
        SparsePolyZp.toPoly p.toNat h - 1 := by
  let output := SparsePolyZp.normalization
    (h.push (UMonomial.mk 0, Zp.ofInt (p - 1).toInt p))
  refine ⟨output, subtractOneRaw_no_constant h p hno, ?_⟩
  simp only [output, normalization_toPoly, toPoly_push]
  rw [strict_minus_one_toZMod p rfl]
  simp [sub_eq_add_neg]

/-- The exact generated C++ entry always terminates on a canonical sparse
input and decodes to subtraction by one.  Both source epilogue branches are
covered: normalization is used only when the generated loop found no constant
term, exactly as in `__upoly_subtract_one_raw_ir`. -/
theorem __upoly_subtract_one_raw_ir_refines
    (h : SparsePolyZp) (p : UInt64) [Fact (Nat.Prime p.toNat)]
    (hcanonical : SparsePolyZp.Canonical p.toNat h) :
    ∃ output,
      Generated.StrictEDF.__upoly_subtract_one_raw_ir h p = .ok output ∧
      SparsePolyZp.toPoly p.toNat output =
        SparsePolyZp.toPoly p.toNat h - 1 := by
  let out := Generated.StrictEDF._loop___upoly_subtract_one_0_raw_ir
    0 false #[] h p
  have htrace := subtractOneLoop_trace p 0 #[] h
    (List.isChain_iff_pairwise.mp hcanonical.2.1)
  change (if !out.1 then
      (out.2.push (UMonomial.mk 0,
        Zp.ofInt (p - 1).toInt p)).toList
    else out.2.toList) = subtractOneTerms p h.toList at htrace
  by_cases hfound : out.1 = true
  · refine ⟨out.2, ?_, ?_⟩
    · simp [subtractOneRaw_eq, out,
        hfound]
    · simp [hfound] at htrace
      change listSum p.toNat out.2.toList =
        listSum p.toNat h.toList - 1
      rw [htrace]
      exact subtractOneTerms_toPoly p h.toList hcanonical.1
  · have hnotFound : out.1 = false := Bool.eq_false_of_not_eq_true hfound
    let output := SparsePolyZp.normalization
      (out.2.push (UMonomial.mk 0, Zp.ofInt (p - 1).toInt p))
    refine ⟨output, ?_, ?_⟩
    · simp [subtractOneRaw_eq, out,
        hnotFound, output]
    · rw [show SparsePolyZp.toPoly p.toNat output =
          SparsePolyZp.toPoly p.toNat
            (out.2.push (UMonomial.mk 0,
              Zp.ofInt (p - 1).toInt p)) by
          exact normalization_toPoly _]
      simp [hnotFound] at htrace
      change listSum p.toNat
          (out.2.push (UMonomial.mk 0,
            Zp.ofInt (p - 1).toInt p)).toList =
        listSum p.toNat h.toList - 1
      rw [Array.toList_push]
      rw [htrace]
      exact subtractOneTerms_toPoly p h.toList hcanonical.1

/-- Every successful result of the exact generated entry is a canonical sparse
representation.  This is a representation theorem, not a consequence of the
semantic polynomial equality above. -/
theorem __upoly_subtract_one_raw_ir_canonical
    (h : SparsePolyZp) (p : UInt64) [Fact (Nat.Prime p.toNat)]
    (hcanonical : SparsePolyZp.Canonical p.toNat h)
    (output : SparsePolyZp)
    (hrun : Generated.StrictEDF.__upoly_subtract_one_raw_ir h p =
      .ok output) :
    SparsePolyZp.Canonical p.toNat output := by
  let out := Generated.StrictEDF._loop___upoly_subtract_one_0_raw_ir
    0 false #[] h p
  have htrace := subtractOneLoop_trace p 0 #[] h
    (List.isChain_iff_pairwise.mp hcanonical.2.1)
  change (if !out.1 then
      (out.2.push (UMonomial.mk 0,
        Zp.ofInt (p - 1).toInt p)).toList
    else out.2.toList) = subtractOneTerms p h.toList at htrace
  have hpair := subtractOneTerms_pairwise p h.toList
    (List.isChain_iff_pairwise.mp hcanonical.2.1)
  have hreduced := subtractOneTerms_allReduced p h.toList hcanonical.1
  have hnonzero := subtractOneTerms_nonzero p h.toList hcanonical.2.2
  by_cases hfound : out.1 = true
  · have hout : output = out.2 := by
      simpa [subtractOneRaw_eq, out,
        hfound] using hrun.symm
    subst output
    simp [hfound] at htrace
    refine ⟨?_, ?_, ?_⟩
    · change SparsePolyZp.AllReduced p.toNat out.2.toList
      rw [htrace]
      exact hreduced
    · rw [htrace]
      exact hpair.isChain
    · rw [htrace]
      exact hnonzero
  · have hnotFound : out.1 = false := Bool.eq_false_of_not_eq_true hfound
    let pending := out.2.push
      (UMonomial.mk 0, Zp.ofInt (p - 1).toInt p)
    have hout : output = SparsePolyZp.normalization pending := by
      simpa [subtractOneRaw_eq, out,
        hnotFound, pending] using hrun.symm
    subst output
    simp [hnotFound] at htrace
    have hpending : pending.toList = subtractOneTerms p h.toList := by
      simpa [pending, Array.toList_push] using htrace
    apply normalization_canonical_of_chain_allReduced pending
    · rw [hpending]
      exact hpair.isChain
    · rw [hpending]
      exact hreduced

/-- Combined execution contract consumed by the strict EDF raw-operations
instance. -/
theorem __upoly_subtract_one_raw_ir_certified
    (h : SparsePolyZp) (p : UInt64) [Fact (Nat.Prime p.toNat)]
    (hcanonical : SparsePolyZp.Canonical p.toNat h) :
    ∃ output,
      Generated.StrictEDF.__upoly_subtract_one_raw_ir h p = .ok output ∧
      SparsePolyZp.toPoly p.toNat output =
        SparsePolyZp.toPoly p.toNat h - 1 ∧
      SparsePolyZp.Canonical p.toNat output := by
  rcases __upoly_subtract_one_raw_ir_refines h p hcanonical with
    ⟨output, hrun, hsem⟩
  exact ⟨output, hrun, hsem,
    __upoly_subtract_one_raw_ir_canonical h p hcanonical output hrun⟩

end Refinement.StrictEDF
