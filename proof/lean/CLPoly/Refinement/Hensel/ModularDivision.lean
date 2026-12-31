import CLPoly.Refinement.Hensel.Basic

/-! Sparse integer arithmetic, modular long division and coefficient reduction. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

@[simp] theorem termsToPolyMod_nil (m : Nat) :
    termsToPolyMod m [] = 0 := by
  simp [termsToPolyMod]

@[simp] theorem termsToPolyMod_cons (m : Nat) (term : UMonomial × Int)
    (terms : List (UMonomial × Int)) :
    termsToPolyMod m (term :: terms) =
      Polynomial.monomial term.1.deg (term.2 : ZMod m) +
        termsToPolyMod m terms := by
  simp [termsToPolyMod]

private theorem drop_eq_getElem_cons {α : Type} [Inhabited α] (input : Array α)
    (i : Nat) (hi : i < input.size) :
    input.toList.drop i = input[i]! :: input.toList.drop (i + 1) := by
  have hlen : i < input.toList.length := by simpa using hi
  have hdrop := List.drop_eq_getElem_cons (l := input.toList) (i := i) hlen
  have hget : input.toList[i] = input[i]! := by
    calc
      input.toList[i] = input[i] := by simp
      _ = input[i]! := by
        rw [getElem!_def, getElem?_def]
        simp [hi]
  rw [hget] at hdrop
  exact hdrop

set_option maxHeartbeats 0 in
/-- Semantic invariant of the generated C++ `pair_vec_add` iterator merge.
The output accumulator plus both unconsumed suffixes is preserved in every
source branch. -/
theorem pairVecAddLoop_toPolyMod (m : Nat) (a b : SparsePolyZZ) :
    ∀ (aIndex bIndex : Nat) (result : SparsePolyZZ),
      toPolyMod m
          (Generated.StrictHensel.pairVecAddLoop a b aIndex bIndex result) =
        toPolyMod m result + termsToPolyMod m (a.toList.drop aIndex) +
          termsToPolyMod m (b.toList.drop bIndex) := by
  intro aIndex bIndex result
  refine Generated.StrictHensel.pairVecAddLoop.induct a b
    (motive := fun aIndex bIndex result =>
      toPolyMod m
          (Generated.StrictHensel.pairVecAddLoop a b aIndex bIndex result) =
        toPolyMod m result + termsToPolyMod m (a.toList.drop aIndex) +
          termsToPolyMod m (b.toList.drop bIndex)) ?_ ?_ ?_ ?_ ?_ ?_
    aIndex bIndex result
  · intro ai bi acc hmore haDone ih
    have hbi : bi < b.size := by omega
    have hbDrop := drop_eq_getElem_cons b bi hbi
    have haDrop : a.toList.drop ai = [] := by
      apply List.drop_eq_nil_of_le
      simpa using haDone
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haDone]
    rw [ih, toPolyMod_push, haDrop, hbDrop, termsToPolyMod_cons,
      termsToPolyMod_nil]
    ring
  · intro ai bi acc hmore haMore hbDone ih
    have hai : ai < a.size := by omega
    have haDrop := drop_eq_getElem_cons a ai hai
    have hbDrop : b.toList.drop bi = [] := by
      apply List.drop_eq_nil_of_le
      simpa using hbDone
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haMore, hbDone]
    rw [ih, toPolyMod_push, haDrop, hbDrop, termsToPolyMod_cons,
      termsToPolyMod_nil]
    ring
  · intro ai bi acc hmore haMore hbMore hdegree ih
    have hbi : bi < b.size := by omega
    have hbDrop := drop_eq_getElem_cons b bi hbi
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haMore, hbMore, hdegree]
    rw [ih, toPolyMod_push, hbDrop, termsToPolyMod_cons]
    ring
  · intro ai bi acc hmore haMore hbMore hnotGreater hequal ih
    have hai : ai < a.size := by omega
    have hbi : bi < b.size := by omega
    have haDrop := drop_eq_getElem_cons a ai hai
    have hbDrop := drop_eq_getElem_cons b bi hbi
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haMore, hbMore, hnotGreater, hequal]
    rw [ih, pushNonzero_toPolyMod, haDrop, hbDrop,
      termsToPolyMod_cons]
    simp only [Int.cast_add, termsToPolyMod_cons]
    rw [hequal]
    rw [Polynomial.monomial_add]
    ring
  · intro ai bi acc hmore haMore hbMore hnotGreater hnotEqual ih
    have hai : ai < a.size := by omega
    have haDrop := drop_eq_getElem_cons a ai hai
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haMore, hbMore, hnotGreater, hnotEqual]
    rw [ih, toPolyMod_push, haDrop, termsToPolyMod_cons]
    ring
  · intro ai bi acc hdone
    have haDrop : a.toList.drop ai = [] := by
      apply List.drop_eq_nil_of_le
      simp only [not_or] at hdone
      simpa using hdone.1
    have hbDrop : b.toList.drop bi = [] := by
      apply List.drop_eq_nil_of_le
      simp only [not_or] at hdone
      simpa using hdone.2
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hdone, haDrop, hbDrop]

theorem __upoly_add_raw_ir_refines (m : Nat) (a b : SparsePolyZZ) :
    ∃ output,
      Generated.StrictHensel.__upoly_add_raw_ir a b = .ok output ∧
      toPolyMod m output = toPolyMod m a + toPolyMod m b := by
  refine ⟨Generated.StrictHensel.pairVecAddLoop a b 0 0 #[], rfl, ?_⟩
  rw [pairVecAddLoop_toPolyMod]
  simp [toPolyMod_eq_termsToPolyMod]

set_option maxHeartbeats 0 in
/-- Semantic invariant of the generated C++ `pair_vec_sub` iterator merge. -/
theorem pairVecSubLoop_toPolyMod (m : Nat) (a b : SparsePolyZZ) :
    ∀ (aIndex bIndex : Nat) (result : SparsePolyZZ),
      toPolyMod m
          (Generated.StrictHensel.pairVecSubLoop a b aIndex bIndex result) =
        toPolyMod m result + termsToPolyMod m (a.toList.drop aIndex) -
          termsToPolyMod m (b.toList.drop bIndex) := by
  intro aIndex bIndex result
  refine Generated.StrictHensel.pairVecSubLoop.induct a b
    (motive := fun aIndex bIndex result =>
      toPolyMod m
          (Generated.StrictHensel.pairVecSubLoop a b aIndex bIndex result) =
        toPolyMod m result + termsToPolyMod m (a.toList.drop aIndex) -
          termsToPolyMod m (b.toList.drop bIndex)) ?_ ?_ ?_ ?_ ?_ ?_
    aIndex bIndex result
  · intro ai bi acc hmore haDone ih
    have hbi : bi < b.size := by omega
    have hbDrop := drop_eq_getElem_cons b bi hbi
    have haDrop : a.toList.drop ai = [] := by
      apply List.drop_eq_nil_of_le
      simpa using haDone
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp [hmore, haDone]
    rw [ih, toPolyMod_push, haDrop, hbDrop, termsToPolyMod_cons,
      termsToPolyMod_nil]
    simp only [Int.cast_neg, Prod.fst, Prod.snd]
    rw [Polynomial.monomial_neg]
    ring
  · intro ai bi acc hmore haMore hbDone ih
    have hai : ai < a.size := by omega
    have haDrop := drop_eq_getElem_cons a ai hai
    have hbDrop : b.toList.drop bi = [] := by
      apply List.drop_eq_nil_of_le
      simpa using hbDone
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp [hmore, haMore, hbDone]
    rw [ih, toPolyMod_push, haDrop, hbDrop, termsToPolyMod_cons,
      termsToPolyMod_nil]
    ring
  · intro ai bi acc hmore haMore hbMore hdegree ih
    have hbi : bi < b.size := by omega
    have hbDrop := drop_eq_getElem_cons b bi hbi
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp [hmore, haMore, hbMore, hdegree]
    rw [ih, toPolyMod_push, hbDrop, termsToPolyMod_cons]
    simp only [Int.cast_neg, Prod.fst, Prod.snd]
    rw [Polynomial.monomial_neg]
    ring
  · intro ai bi acc hmore haMore hbMore hnotGreater hequal ih
    have hai : ai < a.size := by omega
    have hbi : bi < b.size := by omega
    have haDrop := drop_eq_getElem_cons a ai hai
    have hbDrop := drop_eq_getElem_cons b bi hbi
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp [hmore, haMore, hbMore, hnotGreater, hequal]
    rw [ih, pushNonzero_toPolyMod, haDrop, hbDrop,
      termsToPolyMod_cons]
    simp only [Int.cast_sub, termsToPolyMod_cons]
    rw [hequal, Polynomial.monomial_sub]
    ring
  · intro ai bi acc hmore haMore hbMore hnotGreater hnotEqual ih
    have hai : ai < a.size := by omega
    have haDrop := drop_eq_getElem_cons a ai hai
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp [hmore, haMore, hbMore, hnotGreater, hnotEqual]
    rw [ih, toPolyMod_push, haDrop, termsToPolyMod_cons]
    ring
  · intro ai bi acc hdone
    have haDrop : a.toList.drop ai = [] := by
      apply List.drop_eq_nil_of_le
      simp only [not_or] at hdone
      simpa using hdone.1
    have hbDrop : b.toList.drop bi = [] := by
      apply List.drop_eq_nil_of_le
      simp only [not_or] at hdone
      simpa using hdone.2
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp [hdone, haDrop, hbDrop]

theorem __upoly_sub_raw_ir_refines (m : Nat) (a b : SparsePolyZZ) :
    ∃ output,
      Generated.StrictHensel.__upoly_sub_raw_ir a b = .ok output ∧
      toPolyMod m output = toPolyMod m a - toPolyMod m b := by
  refine ⟨Generated.StrictHensel.pairVecSubLoop a b 0 0 #[], rfl, ?_⟩
  rw [pairVecSubLoop_toPolyMod]
  simp [toPolyMod_eq_termsToPolyMod]

noncomputable def mulProductsToPolyMod (m : Nat) :
    List Generated.StrictHensel.MulProduct → Polynomial (ZMod m)
  | [] => 0
  | product :: products =>
      Polynomial.monomial product.degree (product.coefficient : ZMod m) +
        mulProductsToPolyMod m products

theorem mulProductsToPolyMod_append (m : Nat)
    (left right : List Generated.StrictHensel.MulProduct) :
    mulProductsToPolyMod m (left ++ right) =
      mulProductsToPolyMod m left + mulProductsToPolyMod m right := by
  induction left with
  | nil => simp [mulProductsToPolyMod]
  | cons product products ih =>
      simp [mulProductsToPolyMod, ih, add_assoc]

/-- The `addmul` accumulator for one heap key is exactly the polynomial sum
of all frontier contributions with that degree. -/
theorem mulDegreeCoefficient_toPolyMod (m degree : Nat)
    (products : List Generated.StrictHensel.MulProduct) :
    Polynomial.monomial degree
        (Generated.StrictHensel.mulDegreeCoefficient degree products : ZMod m) =
      mulProductsToPolyMod m
        (products.filter fun product => product.degree = degree) := by
  induction products with
  | nil => simp [mulProductsToPolyMod,
      Generated.StrictHensel.mulDegreeCoefficient]
  | cons product products ih =>
      by_cases hdegree : product.degree = degree
      · simp [hdegree, mulProductsToPolyMod,
          Generated.StrictHensel.mulDegreeCoefficient,
          Polynomial.monomial_add, ih]
      · simp [hdegree, mulProductsToPolyMod,
          Generated.StrictHensel.mulDegreeCoefficient, ih]

/-- Partitioning the heap frontier at one degree preserves its represented
polynomial. -/
theorem mulProducts_partition (m degree : Nat)
    (products : List Generated.StrictHensel.MulProduct) :
    mulProductsToPolyMod m products =
      mulProductsToPolyMod m
          (products.filter fun product => product.degree = degree) +
        mulProductsToPolyMod m
          (products.filter fun product => product.degree != degree) := by
  induction products with
  | nil => simp [mulProductsToPolyMod]
  | cons product products ih =>
      by_cases hdegree : product.degree = degree
      · simp [mulProductsToPolyMod, hdegree]
        rw [ih]
        ring
      · simp [mulProductsToPolyMod, hdegree]
        rw [ih]
        ring

set_option maxHeartbeats 0 in
/-- Conservation law of the generated multiplication heap loop. -/
theorem pairVecMulHeapLoop_toPolyMod (m : Nat) :
    ∀ (products : List Generated.StrictHensel.MulProduct)
      (result : SparsePolyZZ),
      toPolyMod m
          (Generated.StrictHensel.pairVecMulHeapLoop products result) =
        toPolyMod m result + mulProductsToPolyMod m products := by
  intro products result
  refine Generated.StrictHensel.pairVecMulHeapLoop.induct
    (motive := fun products result =>
      toPolyMod m
          (Generated.StrictHensel.pairVecMulHeapLoop products result) =
        toPolyMod m result + mulProductsToPolyMod m products) ?_ ?_
    products result
  · intro result
    rw [Generated.StrictHensel.pairVecMulHeapLoop.eq_1]
    simp [mulProductsToPolyMod]
  · intro products result hempty
    dsimp only
    intro ih
    rw [Generated.StrictHensel.pairVecMulHeapLoop.eq_1]
    simp [hempty]
    have ih' :
        toPolyMod m
            (Generated.StrictHensel.pairVecMulHeapLoop
              (products.filter fun product =>
                product.degree != Generated.StrictHensel.mulMaxDegree products)
              (Generated.StrictHensel.pushNonzero result
                (Generated.StrictHensel.mulMaxDegree products)
                (Generated.StrictHensel.mulDegreeCoefficient
                  (Generated.StrictHensel.mulMaxDegree products) products))) =
          toPolyMod m
              (Generated.StrictHensel.pushNonzero result
                (Generated.StrictHensel.mulMaxDegree products)
                (Generated.StrictHensel.mulDegreeCoefficient
                  (Generated.StrictHensel.mulMaxDegree products) products)) +
            mulProductsToPolyMod m
              (products.filter fun product =>
                product.degree != Generated.StrictHensel.mulMaxDegree products) := by
      simpa using ih
    rw [ih', pushNonzero_toPolyMod,
      mulDegreeCoefficient_toPolyMod]
    rw [mulProducts_partition m
      (Generated.StrictHensel.mulMaxDegree products) products]
    ring

private theorem mulProductsForTerm_toPolyMod (m : Nat)
    (term : UMonomial × Int) (terms : List (UMonomial × Int)) :
    mulProductsToPolyMod m
        (terms.map fun other : UMonomial × Int =>
          Generated.StrictHensel.MulProduct.mk
            (term.1.deg + other.1.deg) (term.2 * other.2)) =
      Polynomial.monomial term.1.deg (term.2 : ZMod m) *
        termsToPolyMod m terms := by
  induction terms with
  | nil => simp [mulProductsToPolyMod]
  | cons other terms ih =>
      simp only [List.map_cons, mulProductsToPolyMod,
        termsToPolyMod_cons, Int.cast_mul]
      rw [ih, mul_add, Polynomial.monomial_mul_monomial]

theorem pairVecMulProducts_toPolyMod (m : Nat) (a b : SparsePolyZZ) :
    mulProductsToPolyMod m
        (Generated.StrictHensel.pairVecMulProducts a b) =
      toPolyMod m a * toPolyMod m b := by
  rw [toPolyMod_eq_termsToPolyMod, toPolyMod_eq_termsToPolyMod]
  unfold Generated.StrictHensel.pairVecMulProducts
  induction a.toList with
  | nil => simp [mulProductsToPolyMod]
  | cons term terms ih =>
      simp only [List.flatMap_cons, termsToPolyMod_cons]
      rw [show mulProductsToPolyMod m
          ((b.toList.map fun tb =>
              Generated.StrictHensel.MulProduct.mk
                (term.1.deg + tb.1.deg) (term.2 * tb.2)) ++
            terms.flatMap fun ta =>
              b.toList.map fun tb =>
                Generated.StrictHensel.MulProduct.mk
                  (ta.1.deg + tb.1.deg) (ta.2 * tb.2)) =
          mulProductsToPolyMod m
              (b.toList.map fun tb =>
                Generated.StrictHensel.MulProduct.mk
                  (term.1.deg + tb.1.deg) (term.2 * tb.2)) +
            mulProductsToPolyMod m
              (terms.flatMap fun ta =>
                b.toList.map fun tb =>
                  Generated.StrictHensel.MulProduct.mk
                    (ta.1.deg + tb.1.deg) (ta.2 * tb.2)) by
        exact mulProductsToPolyMod_append m _ _]
      rw [mulProductsForTerm_toPolyMod, ih, add_mul]

theorem __upoly_mul_raw_ir_refines (m : Nat) (a b : SparsePolyZZ) :
    ∃ output,
      Generated.StrictHensel.__upoly_mul_raw_ir a b = .ok output ∧
      toPolyMod m output = toPolyMod m a * toPolyMod m b := by
  refine ⟨Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts a b) #[], rfl, ?_⟩
  rw [pairVecMulHeapLoop_toPolyMod, pairVecMulProducts_toPolyMod]
  rw [toPolyMod_empty, zero_add]

/-- The sole concrete operation bundle used by the strict Hensel entry.  All
three arithmetic fields execute generated C++ L1 control flow; none points to
the `SparsePolyZZ` model instances or an L2 polynomial operation. -/
def strictHenselRawOps
    (termination : Generated.StrictHensel.DivmodTermination) :
    Generated.StrictHensel.HenselStepRawOps where
  mul := Generated.StrictHensel.__upoly_mul_raw_ir
  add := Generated.StrictHensel.__upoly_add_raw_ir
  sub := Generated.StrictHensel.__upoly_sub_raw_ir
  divmodTermination := termination

theorem strictHenselRawOps_mul_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (m : Nat) (a b : SparsePolyZZ) :
    ∃ output,
      (strictHenselRawOps termination).mul a b = .ok output ∧
      toPolyMod m output = toPolyMod m a * toPolyMod m b :=
  __upoly_mul_raw_ir_refines m a b

theorem strictHenselRawOps_add_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (m : Nat) (a b : SparsePolyZZ) :
    ∃ output,
      (strictHenselRawOps termination).add a b = .ok output ∧
      toPolyMod m output = toPolyMod m a + toPolyMod m b :=
  __upoly_add_raw_ir_refines m a b

theorem strictHenselRawOps_sub_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (m : Nat) (a b : SparsePolyZZ) :
    ∃ output,
      (strictHenselRawOps termination).sub a b = .ok output ∧
      toPolyMod m output = toPolyMod m a - toPolyMod m b :=
  __upoly_sub_raw_ir_refines m a b

/-- Deterministic, explicit-output forms used when threading a successful raw
execution through the generated `do` sequence. -/
theorem strictHenselRawOps_mul_refines_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (m : Nat) (a b output : SparsePolyZZ)
    (hrun : (strictHenselRawOps termination).mul a b = .ok output) :
    toPolyMod m output = toPolyMod m a * toPolyMod m b := by
  rcases strictHenselRawOps_mul_refines termination m a b with
    ⟨actual, hactual, hsemantic⟩
  rw [hrun] at hactual
  cases hactual
  exact hsemantic

theorem strictHenselRawOps_add_refines_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (m : Nat) (a b output : SparsePolyZZ)
    (hrun : (strictHenselRawOps termination).add a b = .ok output) :
    toPolyMod m output = toPolyMod m a + toPolyMod m b := by
  rcases strictHenselRawOps_add_refines termination m a b with
    ⟨actual, hactual, hsemantic⟩
  rw [hrun] at hactual
  cases hactual
  exact hsemantic

theorem strictHenselRawOps_sub_refines_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (m : Nat) (a b output : SparsePolyZZ)
    (hrun : (strictHenselRawOps termination).sub a b = .ok output) :
    toPolyMod m output = toPolyMod m a - toPolyMod m b := by
  rcases strictHenselRawOps_sub_refines termination m a b with
    ⟨actual, hactual, hsemantic⟩
  rw [hrun] at hactual
  cases hactual
  exact hsemantic

/-- Shifting a concrete divisor term by the current quotient degree and
scaling it by the quotient coefficient is exactly multiplication by the
corresponding monomial in `ZMod m`. -/
theorem shiftedTerm_toPolyMod (m degreeShift : Nat) (coefficient : Int)
    (term : UMonomial × Int) :
    Polynomial.monomial (term.1.deg + degreeShift)
        ((coefficient * term.2 : Int) : ZMod m) =
      Polynomial.monomial degreeShift (coefficient : ZMod m) *
        Polynomial.monomial term.1.deg (term.2 : ZMod m) := by
  rw [Polynomial.monomial_mul_monomial]
  simp only [Int.cast_mul]
  rw [add_comm]

theorem shiftedMonomial (m degreeShift degree : Nat) (a b : ZMod m) :
    Polynomial.monomial (degree + degreeShift) (a * b) =
      Polynomial.monomial degreeShift a * Polynomial.monomial degree b := by
  rw [Polynomial.monomial_mul_monomial, add_comm]


private theorem intCast_fmod_natCast (m : Nat) (q : Int) :
    ((Int.fmod q (m : Int) : Int) : ZMod m) = (q : ZMod m) := by
  rw [Int.fmod_eq_emod_of_nonneg q (by omega)]
  rw [ZMod.intCast_eq_intCast_iff]
  refine (Int.modEq_iff_dvd).mpr ?_
  use q / (m : Int)
  have h := Int.mul_ediv_add_emod q (m : Int)
  omega

private theorem intCast_negative_product_remainder (m : Nat) (a b : Int) :
    ((Int.fmod ((m : Int) - (a * b % (m : Int)))
        (m : Int) : Int) : ZMod m) = -(a : ZMod m) * (b : ZMod m) := by
  rw [intCast_fmod_natCast]
  simp

private theorem intCast_difference_remainder (m : Nat) (a b c : Int) :
    ((Int.fmod (a - b * c) (m : Int) : Int) : ZMod m) =
      (a : ZMod m) - (b : ZMod m) * (c : ZMod m) := by
  rw [intCast_fmod_natCast]
  simp

set_option maxHeartbeats 0 in
/-- Exact semantic invariant of the generated ordered merge.  It follows the
well-founded recursion emitted for the C++ iterator loop and accounts for the
two unprocessed array suffixes; no polynomial-division specification is used
to define or replace the result. -/
theorem divmodMergeLoop_toPolyMod (m degreeShift : Nat)
    (r g : SparsePolyZZ) (coefficient : Int) :
    ∀ (rIndex gIndex : Nat) (result : SparsePolyZZ),
      toPolyMod m
          (Generated.StrictHensel.divmodMergeLoop r g coefficient (m : Int)
            degreeShift rIndex gIndex result) =
        toPolyMod m result + termsToPolyMod m (r.toList.drop rIndex) -
          Polynomial.monomial degreeShift (coefficient : ZMod m) *
            termsToPolyMod m (g.toList.drop gIndex) := by
  intro rIndex gIndex result
  refine Generated.StrictHensel.divmodMergeLoop.induct r g coefficient
    (m : Int) degreeShift
    (motive := fun rIndex gIndex result =>
      toPolyMod m
          (Generated.StrictHensel.divmodMergeLoop r g coefficient (m : Int)
            degreeShift rIndex gIndex result) =
        toPolyMod m result + termsToPolyMod m (r.toList.drop rIndex) -
          Polynomial.monomial degreeShift (coefficient : ZMod m) *
            termsToPolyMod m (g.toList.drop gIndex)) ?_ ?_ ?_ ?_ ?_ ?_
    rIndex gIndex result
  · intro ri gi acc hmore hgDone
    dsimp only
    intro ih
    have hri : ri < r.size := by omega
    have hrDrop := drop_eq_getElem_cons r ri hri
    have hgDrop : g.toList.drop gi = [] := by
      apply List.drop_eq_nil_of_le
      simpa using hgDone
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgDone]
    simp only [ZZ.fdiv_r] at ih
    simp only [ZZ.fdiv_r]
    rw [ih, pushNonzero_toPolyMod, hrDrop, hgDrop,
      termsToPolyMod_cons, termsToPolyMod_nil,
      intCast_fmod_natCast]
    ring
  · intro ri gi acc hmore hgMore hrDone
    dsimp only
    intro ih
    have hgi : gi < g.size := by omega
    have hgDrop := drop_eq_getElem_cons g gi hgi
    have hrDrop : r.toList.drop ri = [] := by
      apply List.drop_eq_nil_of_le
      simpa using hrDone
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrDone]
    simp only [Int.emod_emod] at ih
    simp only [ZZ.fdiv_r] at ih
    simp only [ZZ.fdiv_r]
    rw [ih, pushNonzero_toPolyMod, hrDrop, hgDrop,
      termsToPolyMod_cons, termsToPolyMod_nil,
      intCast_negative_product_remainder]
    rw [show -(coefficient : ZMod m) * (g[gi]!.2 : ZMod m) =
      -((coefficient : ZMod m) * (g[gi]!.2 : ZMod m)) by ring,
      map_neg, shiftedMonomial]
    ring
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hdegree
    intro ih
    have hri : ri < r.size := by omega
    have hrDrop := drop_eq_getElem_cons r ri hri
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrMore, hdegree]
    simp only [ZZ.fdiv_r] at ih
    simp only [ZZ.fdiv_r]
    rw [ih, pushNonzero_toPolyMod, hrDrop, termsToPolyMod_cons,
      intCast_fmod_natCast]
    ring
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hnotGreater hless
    intro ih
    have hgi : gi < g.size := by omega
    have hgDrop := drop_eq_getElem_cons g gi hgi
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrMore, hnotGreater, hless]
    simp only [Int.emod_emod] at ih
    simp only [ZZ.fdiv_r] at ih
    simp only [ZZ.fdiv_r]
    rw [ih, pushNonzero_toPolyMod, hgDrop, termsToPolyMod_cons,
      intCast_negative_product_remainder]
    rw [show -(coefficient : ZMod m) * (g[gi]!.2 : ZMod m) =
      -((coefficient : ZMod m) * (g[gi]!.2 : ZMod m)) by ring,
      map_neg, shiftedMonomial]
    ring
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hnotGreater hnotLess
    intro ih
    have hri : ri < r.size := by omega
    have hgi : gi < g.size := by omega
    have hrDrop := drop_eq_getElem_cons r ri hri
    have hgDrop := drop_eq_getElem_cons g gi hgi
    have hdegrees : r[ri]!.1.deg = g[gi]!.1.deg + degreeShift := by omega
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrMore, hnotGreater, hnotLess]
    simp only [ZZ.fdiv_r] at ih
    simp only [ZZ.fdiv_r]
    rw [ih, pushNonzero_toPolyMod, hrDrop, hgDrop,
      termsToPolyMod_cons, intCast_difference_remainder]
    rw [map_sub, hdegrees, shiftedMonomial]
    simp only [termsToPolyMod_cons]
    ring
  · intro ri gi acc hdone
    have hrDrop : r.toList.drop ri = [] := by
      apply List.drop_eq_nil_of_le
      simp only [not_or] at hdone
      simpa using hdone.1
    have hgDrop : g.toList.drop gi = [] := by
      apply List.drop_eq_nil_of_le
      simp only [not_or] at hdone
      simpa using hdone.2
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hdone, hrDrop, hgDrop]

/-- Direct semantic equation for the concrete source subtraction helper.  The
source deliberately starts both iterators at one because their leading terms
are cancelled by the outer long-division step. -/
theorem divmodRemainder_toPolyMod (m degreeShift : Nat)
    (r g : SparsePolyZZ) (coefficient : Int) :
    toPolyMod m
        (Generated.StrictHensel.divmodRemainder r g coefficient (m : Int)
          degreeShift) =
      termsToPolyMod m (r.toList.drop 1) -
        Polynomial.monomial degreeShift (coefficient : ZMod m) *
          termsToPolyMod m (g.toList.drop 1) := by
  rw [Generated.StrictHensel.divmodRemainder,
    divmodMergeLoop_toPolyMod]
  simp

/-- When the concrete quotient coefficient cancels the two leading terms,
the generated helper represents subtraction of that quotient monomial times
the complete divisor. -/
theorem divmodRemainder_eq_sub (m degreeShift : Nat)
    (r g : SparsePolyZZ) (coefficient : Int)
    (hr : 0 < r.size) (hg : 0 < g.size)
    (hdegree : r[0]!.1.deg = g[0]!.1.deg + degreeShift)
    (hcoefficient : (r[0]!.2 : ZMod m) =
      (coefficient : ZMod m) * (g[0]!.2 : ZMod m)) :
    toPolyMod m
        (Generated.StrictHensel.divmodRemainder r g coefficient (m : Int)
          degreeShift) =
      toPolyMod m r -
        Polynomial.monomial degreeShift (coefficient : ZMod m) *
          toPolyMod m g := by
  have hrDrop := drop_eq_getElem_cons r 0 hr
  have hgDrop := drop_eq_getElem_cons g 0 hg
  have hrFull : r.toList = r[0]! :: r.toList.drop 1 := by
    simpa using hrDrop
  have hgFull : g.toList = g[0]! :: g.toList.drop 1 := by
    simpa using hgDrop
  have hrPoly : toPolyMod m r =
      Polynomial.monomial r[0]!.1.deg (r[0]!.2 : ZMod m) +
        termsToPolyMod m (r.toList.drop 1) := by
    rw [toPolyMod_eq_termsToPolyMod]
    calc
      termsToPolyMod m r.toList =
          termsToPolyMod m (r[0]! :: r.toList.drop 1) :=
        congrArg (termsToPolyMod m) hrFull
      _ = _ := termsToPolyMod_cons m r[0]! (r.toList.drop 1)
  have hgPoly : toPolyMod m g =
      Polynomial.monomial g[0]!.1.deg (g[0]!.2 : ZMod m) +
        termsToPolyMod m (g.toList.drop 1) := by
    rw [toPolyMod_eq_termsToPolyMod]
    calc
      termsToPolyMod m g.toList =
          termsToPolyMod m (g[0]! :: g.toList.drop 1) :=
        congrArg (termsToPolyMod m) hgFull
      _ = _ := termsToPolyMod_cons m g[0]! (g.toList.drop 1)
  rw [divmodRemainder_toPolyMod, hrPoly, hgPoly, hdegree,
    hcoefficient, shiftedMonomial]
  ring

/-- The coefficient computed by the concrete `fmod(r₀ * inverse, m)` source
expression cancels the divisor's leading coefficient.  The only premise is
the success bit returned by the actual `ZZ.invert` implementation. -/
theorem divmodCoefficient_mul_leading (m : Nat) (r g : SparsePolyZZ)
    (hinvert : (ZZ.invert 0 g[0]!.2 (m : Int)).1 = true) :
    (Generated.StrictHensel.divmodCoefficient r
        (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) : ZMod m) *
      (g[0]!.2 : ZMod m) = (r[0]!.2 : ZMod m) := by
  have hinv := CLPoly.Math.ZZ.invert_success_mul_eq_one g[0]!.2 m hinvert
  rw [Generated.StrictHensel.divmodCoefficient]
  simp only [ZZ.fdiv_r]
  rw [intCast_fmod_natCast]
  simp only [Int.cast_mul]
  ring_nf at hinv ⊢
  rw [hinv]
  simp

/-- Exact natural value of the signed C++ degree word for a nonempty sparse
integer polynomial whose leading exponent fits the source's signed range. -/
theorem get_deg_toNatClampNeg_eq_head (f : SparsePolyZZ)
    (hnonempty : 0 < f.size) (hdegree : f[0]!.1.deg < 2 ^ 63) :
    (get_deg f).toNatClampNeg = f[0]!.1.deg := by
  have hne : f ≠ #[] := by
    intro hempty
    subst f
    simp at hnonempty
  have hwordNat : f[0]!.1.deg.toUInt64.toNat = f[0]!.1.deg := by
    change (OfNat.ofNat f[0]!.1.deg : UInt64).toNat = f[0]!.1.deg
    rw [UInt64.toNat_ofNat, Nat.mod_eq_of_lt]
    omega
  have hsignedNat : f[0]!.1.deg.toUInt64.toInt64.toNatClampNeg =
      f[0]!.1.deg := by
    rw [UInt64_toInt64_toNatClampNeg_eq_toNat_of_lt (by
      simpa [hwordNat] using hdegree), hwordNat]
  have hget : get_deg f = f[0]!.1.deg.toUInt64.toInt64 := by
    simp [get_deg, Array.isEmpty_iff, hne, getElem!_pos f 0 hnonempty]
  rw [hget, hsignedNat]

/-- Signed-integer view of the same exact source degree read. -/
theorem get_deg_toInt_eq_head (f : SparsePolyZZ)
    (hnonempty : 0 < f.size) (hdegree : f[0]!.1.deg < 2 ^ 63) :
    (get_deg f).toInt = (f[0]!.1.deg : Int) := by
  have hne : f ≠ #[] := by
    intro hempty
    subst f
    simp at hnonempty
  have hget : get_deg f = f[0]!.1.deg.toUInt64.toInt64 := by
    simp [get_deg, Array.isEmpty_iff, hne, getElem!_pos f 0 hnonempty]
  rw [hget]
  change f[0]!.1.deg.toInt64.toInt = (f[0]!.1.deg : Int)
  exact Int64.toInt_ofNat_of_lt hdegree

private theorem int64_sub_toNatClampNeg (a b : Int64)
    (hb : (0 : Int64) ≤ b) (hba : b ≤ a) :
    (a - b).toNatClampNeg = a.toNatClampNeg - b.toNatClampNeg := by
  change (a - b).toInt.toNat = a.toInt.toNat - b.toInt.toNat
  rw [Int64.toInt_sub, Int.bmod_eq_of_le]
  · have hbInt : 0 ≤ b.toInt := by
      simpa [Int64.le_iff_toInt_le] using hb
    have hbaInt : b.toInt ≤ a.toInt := by
      simpa [Int64.le_iff_toInt_le] using hba
    omega
  · have hbInt : 0 ≤ b.toInt := by
      simpa [Int64.le_iff_toInt_le] using hb
    have hbaInt : b.toInt ≤ a.toInt := by
      simpa [Int64.le_iff_toInt_le] using hba
    have haUpper := Int64.toInt_lt a
    omega
  · have hbInt : 0 ≤ b.toInt := by
      simpa [Int64.le_iff_toInt_le] using hb
    have hbaInt : b.toInt ≤ a.toInt := by
      simpa [Int64.le_iff_toInt_le] using hba
    have haUpper := Int64.toInt_lt a
    omega

/-- The source's signed degree subtraction and clamp compute the exact
natural exponent shift used to cancel the current leading term. -/
theorem get_deg_sub_toNatClampNeg_eq_shift (r g : SparsePolyZZ)
    (hr : 0 < r.size) (hg : 0 < g.size)
    (hrDegree : r[0]!.1.deg < 2 ^ 63)
    (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hactive : get_deg r ≥ get_deg g) :
    r[0]!.1.deg = g[0]!.1.deg +
      (get_deg r - get_deg g).toNatClampNeg := by
  have hrNat := get_deg_toNatClampNeg_eq_head r hr hrDegree
  have hgNat := get_deg_toNatClampNeg_eq_head g hg hgDegree
  have hgNonneg : (0 : Int64) ≤ get_deg g := by
    by_cases hz : g[0]!.1.deg = 0
    · have hgne : g ≠ #[] := by
        intro hempty
        subst g
        simp at hg
      have hget : get_deg g = g[0]!.1.deg.toUInt64.toInt64 := by
        simp [get_deg, Array.isEmpty_iff, hgne, getElem!_pos g 0 hg]
      rw [hget, hz]
      decide
    · have hpos : 0 < (get_deg g).toNatClampNeg := by omega
      exact Int64.le_of_lt
        ((Int64.toNatClampNeg_pos_iff (get_deg g)).mp hpos)
  rw [int64_sub_toNatClampNeg _ _ hgNonneg hactive, hrNat, hgNat]
  have hnat : g[0]!.1.deg ≤ r[0]!.1.deg := by
    rw [← hgNat, ← hrNat]
    exact Int64.toNatClampNeg_le hactive
  omega

/-- The source's zero-quotient branch erases a leading term whose coefficient
is zero modulo `m`; therefore the decoded polynomial is unchanged. -/
theorem eraseLeading_of_divmodCoefficient_zero (m : Nat)
    (r g : SparsePolyZZ) (hr : 0 < r.size)
    (hinvert : (ZZ.invert 0 g[0]!.2 (m : Int)).1 = true)
    (hzero : Generated.StrictHensel.divmodCoefficient r
      (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) = 0) :
    toPolyMod m (r.eraseIdxIfInBounds 0) = toPolyMod m r := by
  have hcancel := divmodCoefficient_mul_leading m r g hinvert
  rw [hzero] at hcancel
  simp only [Int.cast_zero, zero_mul] at hcancel
  have hrDrop := drop_eq_getElem_cons r 0 hr
  have hrFull : r.toList = r[0]! :: r.toList.drop 1 := by
    simpa using hrDrop
  rw [toPolyMod_eq_termsToPolyMod, toPolyMod_eq_termsToPolyMod]
  simp only [Array.toList_eraseIdxIfInBounds, List.eraseIdx_zero]
  rw [hrFull]
  simp [hcancel]

/-- Every concrete exponent fits the signed degree range used by the C++
long-division loop. -/
def DegreesBound (f : SparsePolyZZ) : Prop :=
  ∀ term ∈ f.toList, term.1.deg < 2 ^ 63

/-- The first array term is a genuine maximum exponent, as required by the
source sparse-polynomial representation. -/
def HeadDominates (f : SparsePolyZZ) : Prop :=
  ∀ term ∈ f.toList, term.1.deg ≤ f[0]!.1.deg

private theorem degreesBound_pushNonzero (f : SparsePolyZZ)
    (degree : Nat) (coefficient : Int) (hf : DegreesBound f)
    (hdegree : degree < 2 ^ 63) :
    DegreesBound (Generated.StrictHensel.pushNonzero f degree coefficient) := by
  intro term hterm
  by_cases hzero : coefficient = 0
  · simp [Generated.StrictHensel.pushNonzero, hzero] at hterm
    exact hf term (by simpa using hterm)
  · simp [Generated.StrictHensel.pushNonzero, hzero] at hterm
    rcases hterm with hterm | rfl
    · exact hf term (by simpa using hterm)
    · exact hdegree

/-- Degree-range preservation for all six branches of the concrete merge.
The assumptions describe exactly the two input suffix sources: raw remainder
terms and shifted divisor terms. -/
theorem divmodMergeLoop_degreesBound (r g : SparsePolyZZ)
    (coefficient m : Int) (degreeShift : Nat)
    (hr : DegreesBound r)
    (hgShift : ∀ term ∈ g.toList,
      term.1.deg + degreeShift < 2 ^ 63) :
    ∀ (rIndex gIndex : Nat) (result : SparsePolyZZ),
      DegreesBound result →
      DegreesBound (Generated.StrictHensel.divmodMergeLoop r g coefficient m
        degreeShift rIndex gIndex result) := by
  intro rIndex gIndex result
  refine Generated.StrictHensel.divmodMergeLoop.induct r g coefficient m
    degreeShift
    (motive := fun rIndex gIndex result => DegreesBound result →
      DegreesBound (Generated.StrictHensel.divmodMergeLoop r g coefficient m
        degreeShift rIndex gIndex result)) ?_ ?_ ?_ ?_ ?_ ?_
    rIndex gIndex result
  · intro ri gi acc hmore hgDone
    dsimp only
    intro ih hacc
    have hri : ri < r.size := by omega
    have hrmem : r[ri]! ∈ r.toList := by
      rw [getElem!_pos r ri hri]
      exact Array.getElem_mem_toList hri
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgDone]
    exact ih (degreesBound_pushNonzero acc r[ri]!.1.deg _ hacc
      (hr r[ri]! hrmem))
  · intro ri gi acc hmore hgMore hrDone
    dsimp only
    intro ih hacc
    have hgi : gi < g.size := by omega
    have hgmem : g[gi]! ∈ g.toList := by
      rw [getElem!_pos g gi hgi]
      exact Array.getElem_mem_toList hgi
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrDone]
    simp only [Int.emod_emod] at ih
    exact ih (degreesBound_pushNonzero acc
      (g[gi]!.1.deg + degreeShift) _ hacc (hgShift g[gi]! hgmem))
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hdegree ih hacc
    have hri : ri < r.size := by omega
    have hrmem : r[ri]! ∈ r.toList := by
      rw [getElem!_pos r ri hri]
      exact Array.getElem_mem_toList hri
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrMore, hdegree]
    exact ih (degreesBound_pushNonzero acc r[ri]!.1.deg _ hacc
      (hr r[ri]! hrmem))
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hnotGreater hless ih hacc
    have hgi : gi < g.size := by omega
    have hgmem : g[gi]! ∈ g.toList := by
      rw [getElem!_pos g gi hgi]
      exact Array.getElem_mem_toList hgi
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrMore, hnotGreater, hless]
    simp only [Int.emod_emod] at ih
    exact ih (degreesBound_pushNonzero acc
      (g[gi]!.1.deg + degreeShift) _ hacc (hgShift g[gi]! hgmem))
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hnotGreater hnotLess ih hacc
    have hri : ri < r.size := by omega
    have hrmem : r[ri]! ∈ r.toList := by
      rw [getElem!_pos r ri hri]
      exact Array.getElem_mem_toList hri
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrMore, hnotGreater, hnotLess]
    exact ih (degreesBound_pushNonzero acc r[ri]!.1.deg _ hacc
      (hr r[ri]! hrmem))
  · intro ri gi acc hdone hacc
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simpa [hdone] using hacc

theorem divmodRemainder_degreesBound (r g : SparsePolyZZ)
    (coefficient m : Int) (hr : 0 < r.size) (hg : 0 < g.size)
    (hrBound : DegreesBound r) (hgHead : HeadDominates g)
    (hrDegree : r[0]!.1.deg < 2 ^ 63)
    (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hactive : get_deg r ≥ get_deg g) :
    DegreesBound (Generated.StrictHensel.divmodRemainder r g coefficient m
      (get_deg r - get_deg g).toNatClampNeg) := by
  have hdegree := get_deg_sub_toNatClampNeg_eq_shift r g hr hg hrDegree
    hgDegree hactive
  have hgShift : ∀ term ∈ g.toList,
      term.1.deg + (get_deg r - get_deg g).toNatClampNeg < 2 ^ 63 := by
    intro term hterm
    have hle := hgHead term hterm
    omega
  rw [Generated.StrictHensel.divmodRemainder]
  apply divmodMergeLoop_degreesBound r g coefficient m _ hrBound hgShift
  simp [DegreesBound]

theorem degreesBound_eraseIdxIfInBounds (f : SparsePolyZZ) (i : Nat)
    (hf : DegreesBound f) : DegreesBound (f.eraseIdxIfInBounds i) := by
  intro term hterm
  rw [Array.toList_eraseIdxIfInBounds] at hterm
  exact hf term (List.mem_of_mem_eraseIdx hterm)

theorem modCoeffOutput_degreesBound (f : SparsePolyZZ) (m : Int)
    (hf : DegreesBound f) :
    DegreesBound (Generated.StrictHensel.modCoeffOutput f m) := by
  intro term hterm
  simp only [Generated.StrictHensel.modCoeffOutput,
    Array.toList_filterMap, List.mem_filterMap] at hterm
  rcases hterm with ⟨source, hsource, hterm⟩
  split at hterm
  · injection hterm with hterm
    subst term
    exact hf source (by simpa using hsource)
  · simp_all

/-- Coefficient reduction only filters terms and leaves every retained
degree untouched, so it preserves the source `upolynomial_` representation
invariant needed by modular long division. -/
theorem modCoeffOutput_canonical (f : SparsePolyZZ) (m : Int)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.modCoeffOutput f m) := by
  unfold StrictPolynomialMod.SparsePolyZZCanonical
  constructor
  · let degreeGreater : (UMonomial × Int) → (UMonomial × Int) → Prop :=
      fun a b => a.1.deg > b.1.deg
    letI : Trans degreeGreater degreeGreater degreeGreater :=
      ⟨by
        intro a b c hab hbc
        dsimp [degreeGreater] at hab hbc ⊢
        omega⟩
    apply List.isChain_iff_pairwise.mpr
    rw [Generated.StrictHensel.modCoeffOutput, Array.toList_filterMap]
    apply List.Pairwise.filterMap (R := degreeGreater) (S := degreeGreater)
      (fun term =>
        let coefficient := ZZ.fdiv_r term.2 term.2 m
        if coefficient != 0 then some (term.1, coefficient) else none)
      (fun a b hab outputA ha outputB hb => by
        dsimp only at ha hb
        split at ha <;> try contradiction
        split at hb <;> try contradiction
        simp only [Option.some.injEq] at ha hb
        subst outputA
        subst outputB
        exact hab)
    exact List.isChain_iff_pairwise.mp hf.1
  · intro term hterm
    rw [Generated.StrictHensel.modCoeffOutput,
      Array.toList_filterMap, List.mem_filterMap] at hterm
    rcases hterm with ⟨source, _, hsource⟩
    dsimp only at hsource
    split at hsource
    next hnonzero =>
      simp only [Option.some.injEq] at hsource
      subst term
      simpa using hnonzero
    next hzero => contradiction

/-- Every coefficient retained by the generated floor-remainder/filter loop
lies in the exact canonical interval of its positive natural modulus. -/
theorem modCoeffOutput_coefficientsReduced
    (f : SparsePolyZZ) (m : Nat) (hm : 0 < m) :
    CoefficientsReduced m
      (Generated.StrictHensel.modCoeffOutput f (m : Int)) := by
  intro term hterm
  rw [Generated.StrictHensel.modCoeffOutput, Array.toList_filterMap,
    List.mem_filterMap] at hterm
  rcases hterm with ⟨source, _hsource, houtput⟩
  dsimp only at houtput
  split at houtput
  next hnonzero =>
    simp only [Option.some.injEq] at houtput
    subst term
    exact ⟨ZZ.fdiv_r_nonneg source.2 source.2 (m : Int)
        (by exact_mod_cast hm),
      ZZ.fdiv_r_lt source.2 source.2 (m : Int) (by exact_mod_cast hm)⟩
  next hzero => contradiction

/-- The generated coefficient-scaling range-for preserves the canonical
sparse representation when its integer scalar is nonzero. -/
theorem scaleCoeffs_canonical (f : SparsePolyZZ) (scale : Int)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hscale : scale ≠ 0) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.scaleCoeffs f scale) := by
  unfold StrictPolynomialMod.SparsePolyZZCanonical
  constructor
  · rw [Generated.StrictHensel.scaleCoeffs, Array.toList_map,
      List.isChain_map]
    simpa using hf.1
  · intro term hterm
    rw [Generated.StrictHensel.scaleCoeffs, Array.toList_map,
      List.mem_map] at hterm
    rcases hterm with ⟨source, hsource, rfl⟩
    exact mul_ne_zero (hf.2 source hsource) hscale

/-- The generated divide/reduce coefficient loop preserves strict degree
order and removes every zero coefficient it creates. -/
theorem divideThenReduceCoeffs_canonical (f : SparsePolyZZ) (modulus : Int)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.divideThenReduceCoeffs f modulus) := by
  unfold StrictPolynomialMod.SparsePolyZZCanonical
  constructor
  · let degreeGreater : (UMonomial × Int) → (UMonomial × Int) → Prop :=
      fun a b => a.1.deg > b.1.deg
    letI : Trans degreeGreater degreeGreater degreeGreater :=
      ⟨by
        intro a b c hab hbc
        dsimp [degreeGreater] at hab hbc ⊢
        omega⟩
    apply List.isChain_iff_pairwise.mpr
    rw [Generated.StrictHensel.divideThenReduceCoeffs,
      Array.toList_filterMap]
    apply List.Pairwise.filterMap (R := degreeGreater) (S := degreeGreater)
      (fun term =>
        let quotient := ZZ.fdiv_q term.2 term.2 modulus
        let coefficient := ZZ.fdiv_r quotient quotient modulus
        if coefficient != 0 then some (term.1, coefficient) else none)
      (fun a b hab outputA ha outputB hb => by
        dsimp only at ha hb
        split at ha <;> try contradiction
        split at hb <;> try contradiction
        simp only [Option.some.injEq] at ha hb
        subst outputA
        subst outputB
        exact hab)
    exact List.isChain_iff_pairwise.mp hf.1
  · intro term hterm
    rw [Generated.StrictHensel.divideThenReduceCoeffs,
      Array.toList_filterMap, List.mem_filterMap] at hterm
    rcases hterm with ⟨source, _, hsource⟩
    dsimp only at hsource
    split at hsource
    next hnonzero =>
      simp only [Option.some.injEq] at hsource
      subst term
      simpa using hnonzero
    next hzero => contradiction

/-- The exact composition used by the final Hensel normalization is canonical
whenever its source factor is canonical.  This is proved directly for the
generated map/filter traversal: the intermediate scaled array may contain
zero coefficients and therefore need not itself satisfy the invariant. -/
theorem modCoeffOutput_scaleCoeffs_canonical (f : SparsePolyZZ)
    (scale modulus : Int)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.modCoeffOutput
        (Generated.StrictHensel.scaleCoeffs f scale) modulus) := by
  unfold StrictPolynomialMod.SparsePolyZZCanonical
  constructor
  · let degreeGreater : (UMonomial × Int) → (UMonomial × Int) → Prop :=
      fun a b => a.1.deg > b.1.deg
    letI : Trans degreeGreater degreeGreater degreeGreater :=
      ⟨by
        intro a b c hab hbc
        dsimp [degreeGreater] at hab hbc ⊢
        omega⟩
    apply List.isChain_iff_pairwise.mpr
    rw [Generated.StrictHensel.modCoeffOutput, Array.toList_filterMap,
      Generated.StrictHensel.scaleCoeffs, Array.toList_map]
    apply List.Pairwise.filterMap (R := degreeGreater) (S := degreeGreater)
      (fun term =>
        let coefficient := ZZ.fdiv_r term.2 term.2 modulus
        if coefficient != 0 then some (term.1, coefficient) else none)
      (fun a b hab outputA ha outputB hb => by
        dsimp only at ha hb
        split at ha <;> try contradiction
        split at hb <;> try contradiction
        simp only [Option.some.injEq] at ha hb
        subst outputA
        subst outputB
        exact hab)
    rw [List.pairwise_map]
    simpa [degreeGreater] using List.isChain_iff_pairwise.mp hf.1
  · intro term hterm
    rw [Generated.StrictHensel.modCoeffOutput, Array.toList_filterMap,
      Generated.StrictHensel.scaleCoeffs, Array.toList_map,
      List.mem_filterMap] at hterm
    rcases hterm with ⟨source, _, hsource⟩
    dsimp only at hsource
    split at hsource
    next hnonzero =>
      simp only [Option.some.injEq] at hsource
      subst term
      simpa using hnonzero
    next hzero => contradiction

/-- Removing the leading array cell preserves strict degree order and all
remaining nonzero coefficients. -/
theorem eraseLeading_canonical (f : SparsePolyZZ) (hfsize : 0 < f.size)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f) :
    StrictPolynomialMod.SparsePolyZZCanonical (f.eraseIdxIfInBounds 0) := by
  unfold StrictPolynomialMod.SparsePolyZZCanonical at hf ⊢
  rw [Array.toList_eraseIdxIfInBounds, List.eraseIdx_zero]
  exact ⟨hf.1.tail, fun term hterm => hf.2 term (List.mem_of_mem_tail hterm)⟩

/-- In a nonempty canonical sparse polynomial, every stored term after the
front cell has strictly smaller degree than the front cell. -/
theorem canonical_tail_degree_lt_head (f : SparsePolyZZ) (hfsize : 0 < f.size)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f) :
    ∀ term ∈ f.toList.drop 1, term.1.deg < f[0]!.1.deg := by
  have hfull : f.toList = f[0]! :: f.toList.drop 1 := by
    rw [getElem!_pos f 0 hfsize]
    simpa using List.drop_eq_getElem_cons
      (l := f.toList) (i := 0) (by simpa using hfsize)
  have hpairwise : List.Pairwise
      (fun a b : UMonomial × Int => a.1.deg > b.1.deg) f.toList := by
    let degreeGreater : (UMonomial × Int) → (UMonomial × Int) → Prop :=
      fun a b => a.1.deg > b.1.deg
    letI : Trans degreeGreater degreeGreater degreeGreater :=
      ⟨by
        intro a b c hab hbc
        dsimp [degreeGreater] at hab hbc ⊢
        omega⟩
    exact List.isChain_iff_pairwise.mp hf.1
  rw [hfull, List.pairwise_cons] at hpairwise
  exact hpairwise.1

theorem eraseLeading_size_lt (f : SparsePolyZZ) (hfsize : 0 < f.size) :
    (f.eraseIdxIfInBounds 0).size < f.size := by
  unfold Array.eraseIdxIfInBounds
  rw [dif_pos hfsize, Array.size_eraseIdx]
  omega

private theorem pushNonzero_canonical (result : SparsePolyZZ) (degree : Nat)
    (coefficient : Int)
    (hresult : StrictPolynomialMod.SparsePolyZZCanonical result)
    (habove : ∀ term ∈ result.toList, degree < term.1.deg) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.pushNonzero result degree coefficient) := by
  by_cases hzero : coefficient = 0
  · subst coefficient
    simpa [Generated.StrictHensel.pushNonzero] using hresult
  · unfold Generated.StrictHensel.pushNonzero
    simp only [bne_iff_ne]
    rw [if_pos hzero]
    unfold StrictPolynomialMod.SparsePolyZZCanonical at hresult ⊢
    rw [Array.toList_push]
    constructor
    · let degreeGreater : (UMonomial × Int) → (UMonomial × Int) → Prop :=
        fun a b => a.1.deg > b.1.deg
      letI : Trans degreeGreater degreeGreater degreeGreater :=
        ⟨by
          intro a b c hab hbc
          dsimp [degreeGreater] at hab hbc ⊢
          omega⟩
      apply List.isChain_iff_pairwise.mpr
      rw [List.pairwise_append]
      refine ⟨List.isChain_iff_pairwise.mp hresult.1, by simp, ?_⟩
      intro term hterm added hadd
      simp only [List.mem_singleton] at hadd
      subst added
      exact habove term hterm
    · intro term hterm
      simp only [List.mem_append, List.mem_singleton] at hterm
      rcases hterm with hold | rfl
      · exact hresult.2 term hold
      · exact hzero

private theorem canonical_pairwise_drop (f : SparsePolyZZ) (index : Nat)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f) :
    (f.toList.drop index).Pairwise
      (fun a b : UMonomial × Int => b.1.deg < a.1.deg) := by
  let degreeGreater : (UMonomial × Int) → (UMonomial × Int) → Prop :=
    fun a b => a.1.deg > b.1.deg
  letI : Trans degreeGreater degreeGreater degreeGreater :=
    ⟨by
      intro a b c hab hbc
      dsimp [degreeGreater] at hab hbc ⊢
      omega⟩
  exact (List.isChain_iff_pairwise.mp hf.1).drop

private theorem sparseDrop_eq_getElem_cons (f : SparsePolyZZ) (index : Nat)
    (hindex : index < f.size) :
    f.toList.drop index = f[index]! :: f.toList.drop (index + 1) := by
  have hlength : index < f.toList.length := by simpa using hindex
  have hdrop := List.drop_eq_getElem_cons
    (l := f.toList) (i := index) hlength
  rw [getElem!_pos f index hindex]
  simpa using hdrop

private theorem canonical_cursor_tail_lt (f : SparsePolyZZ) (index : Nat)
    (hindex : index < f.size)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f) :
    ∀ term ∈ f.toList.drop (index + 1),
      term.1.deg < f[index]!.1.deg := by
  have hordered := canonical_pairwise_drop f index hf
  rw [sparseDrop_eq_getElem_cons f index hindex,
    List.pairwise_cons] at hordered
  exact hordered.1

private theorem canonical_cursor_degree_le (f : SparsePolyZZ) (index : Nat)
    (hindex : index < f.size)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f) :
    ∀ term ∈ f.toList.drop index, term.1.deg ≤ f[index]!.1.deg := by
  rw [sparseDrop_eq_getElem_cons f index hindex]
  intro term hterm
  simp only [List.mem_cons] at hterm
  rcases hterm with rfl | htail
  · exact le_rfl
  · exact (canonical_cursor_tail_lt f index hindex hf term htail).le

private structure PairVecAddCursorValid (a b : SparsePolyZZ)
    (aIndex bIndex : Nat) (result : SparsePolyZZ) : Prop where
  result_canonical : StrictPolynomialMod.SparsePolyZZCanonical result
  result_above_a : ∀ output ∈ result.toList,
    ∀ term ∈ a.toList.drop aIndex, term.1.deg < output.1.deg
  result_above_b : ∀ output ∈ result.toList,
    ∀ term ∈ b.toList.drop bIndex, term.1.deg < output.1.deg

private theorem PairVecAddCursorValid.pushNonzero
    (a b : SparsePolyZZ) (aIndex bIndex nextA nextB : Nat)
    (result : SparsePolyZZ) (degree : Nat) (coefficient : Int)
    (hvalid : PairVecAddCursorValid a b aIndex bIndex result)
    (hdegree : ∀ output ∈ result.toList, degree < output.1.deg)
    (haBelow : ∀ term ∈ a.toList.drop nextA, term.1.deg < degree)
    (hbBelow : ∀ term ∈ b.toList.drop nextB, term.1.deg < degree) :
    PairVecAddCursorValid a b nextA nextB
      (Generated.StrictHensel.pushNonzero result degree coefficient) := by
  refine ⟨pushNonzero_canonical result degree coefficient
      hvalid.result_canonical hdegree, ?_, ?_⟩
  · intro output houtput term hterm
    by_cases hzero : coefficient = 0
    · subst coefficient
      have hold : output ∈ result.toList := by
        simpa [Generated.StrictHensel.pushNonzero] using houtput
      exact lt_trans (haBelow term hterm) (hdegree output hold)
    · rw [Generated.StrictHensel.pushNonzero, if_pos (by simpa using hzero),
        Array.toList_push] at houtput
      simp only [List.mem_append, List.mem_singleton] at houtput
      rcases houtput with hold | rfl
      · exact lt_trans (haBelow term hterm) (hdegree output hold)
      · exact haBelow term hterm
  · intro output houtput term hterm
    by_cases hzero : coefficient = 0
    · subst coefficient
      have hold : output ∈ result.toList := by
        simpa [Generated.StrictHensel.pushNonzero] using houtput
      exact lt_trans (hbBelow term hterm) (hdegree output hold)
    · rw [Generated.StrictHensel.pushNonzero, if_pos (by simpa using hzero),
        Array.toList_push] at houtput
      simp only [List.mem_append, List.mem_singleton] at houtput
      rcases houtput with hold | rfl
      · exact lt_trans (hbBelow term hterm) (hdegree output hold)
      · exact hbBelow term hterm

private theorem PairVecAddCursorValid.push
    (a b : SparsePolyZZ) (aIndex bIndex nextA nextB : Nat)
    (result : SparsePolyZZ) (degree : Nat) (coefficient : Int)
    (hcoefficient : coefficient ≠ 0)
    (hvalid : PairVecAddCursorValid a b aIndex bIndex result)
    (hdegree : ∀ output ∈ result.toList, degree < output.1.deg)
    (haBelow : ∀ term ∈ a.toList.drop nextA, term.1.deg < degree)
    (hbBelow : ∀ term ∈ b.toList.drop nextB, term.1.deg < degree) :
    PairVecAddCursorValid a b nextA nextB
      (result.push (UMonomial.mk degree, coefficient)) := by
  simpa [Generated.StrictHensel.pushNonzero, hcoefficient] using
    hvalid.pushNonzero a b aIndex bIndex nextA nextB result degree coefficient
      hdegree haBelow hbBelow

set_option maxHeartbeats 0 in
/-- The exact generated `pair_vec_add` merge preserves the canonical sparse
integer representation at every cursor state satisfying the emitted-prefix
frontier invariant. -/
theorem pairVecAddLoop_canonical (a b : SparsePolyZZ)
    (ha : StrictPolynomialMod.SparsePolyZZCanonical a)
    (hb : StrictPolynomialMod.SparsePolyZZCanonical b) :
    ∀ aIndex bIndex result,
      PairVecAddCursorValid a b aIndex bIndex result →
      StrictPolynomialMod.SparsePolyZZCanonical
        (Generated.StrictHensel.pairVecAddLoop a b aIndex bIndex result) := by
  intro aIndex bIndex result hvalid
  refine Generated.StrictHensel.pairVecAddLoop.induct a b
    (motive := fun aIndex bIndex result =>
      PairVecAddCursorValid a b aIndex bIndex result →
      StrictPolynomialMod.SparsePolyZZCanonical
        (Generated.StrictHensel.pairVecAddLoop a b aIndex bIndex result))
    ?_ ?_ ?_ ?_ ?_ ?_ aIndex bIndex result hvalid
  · intro ai bi acc hmore haDone ih hcursor
    have hbi : bi < b.size := by omega
    have hbmem : b[bi]! ∈ b.toList := by
      rw [getElem!_pos b bi hbi]
      exact Array.getElem_mem_toList hbi
    have hcoeff : b[bi]!.2 ≠ 0 := hb.2 b[bi]! hbmem
    have haDrop : a.toList.drop ai = [] := List.drop_eq_nil_of_le (by
      simpa using haDone)
    have hnext := hcursor.push a b ai bi ai (bi + 1) acc b[bi]!.1.deg
      b[bi]!.2 hcoeff
      (fun output houtput => hcursor.result_above_b output houtput b[bi]!
        (by rw [drop_eq_getElem_cons b bi hbi]; simp))
      (by simp [haDrop])
      (canonical_cursor_tail_lt b bi hbi hb)
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp only [hmore, haDone, ↓reduceIte]
    exact ih hnext
  · intro ai bi acc hmore haMore hbDone ih hcursor
    have hai : ai < a.size := by omega
    have hamem : a[ai]! ∈ a.toList := by
      rw [getElem!_pos a ai hai]
      exact Array.getElem_mem_toList hai
    have hcoeff : a[ai]!.2 ≠ 0 := ha.2 a[ai]! hamem
    have hbDrop : b.toList.drop bi = [] := List.drop_eq_nil_of_le (by
      simpa using hbDone)
    have hnext := hcursor.push a b ai bi (ai + 1) bi acc a[ai]!.1.deg
      a[ai]!.2 hcoeff
      (fun output houtput => hcursor.result_above_a output houtput a[ai]!
        (by rw [drop_eq_getElem_cons a ai hai]; simp))
      (canonical_cursor_tail_lt a ai hai ha)
      (by simp [hbDrop])
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp only [hmore, haMore, hbDone, ↓reduceIte]
    exact ih hnext
  · intro ai bi acc hmore haMore hbMore hdegree ih hcursor
    have hai : ai < a.size := by omega
    have hbi : bi < b.size := by omega
    have hbmem : b[bi]! ∈ b.toList := by
      rw [getElem!_pos b bi hbi]
      exact Array.getElem_mem_toList hbi
    have hcoeff : b[bi]!.2 ≠ 0 := hb.2 b[bi]! hbmem
    have hnext := hcursor.push a b ai bi ai (bi + 1) acc b[bi]!.1.deg
      b[bi]!.2 hcoeff
      (fun output houtput => hcursor.result_above_b output houtput b[bi]!
        (by rw [drop_eq_getElem_cons b bi hbi]; simp))
      (fun term hterm => lt_of_le_of_lt
        (canonical_cursor_degree_le a ai hai ha term hterm) hdegree)
      (canonical_cursor_tail_lt b bi hbi hb)
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp only [hmore, haMore, hbMore, hdegree, ↓reduceIte]
    exact ih hnext
  · intro ai bi acc hmore haMore hbMore hnotGreater hequal ih hcursor
    have hai : ai < a.size := by omega
    have hbi : bi < b.size := by omega
    have habove : ∀ output ∈ acc.toList,
        a[ai]!.1.deg < output.1.deg := by
      intro output houtput
      exact hcursor.result_above_a output houtput a[ai]!
        (by rw [drop_eq_getElem_cons a ai hai]; simp)
    have hnext := hcursor.pushNonzero a b ai bi (ai + 1) (bi + 1) acc
      a[ai]!.1.deg (b[bi]!.2 + a[ai]!.2) habove
      (canonical_cursor_tail_lt a ai hai ha)
      (fun term hterm => by
        have hlt := canonical_cursor_tail_lt b bi hbi hb term hterm
        omega)
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haMore, hbMore, hnotGreater, hequal]
    exact ih hnext
  · intro ai bi acc hmore haMore hbMore hnotGreater hnotEqual ih hcursor
    have hai : ai < a.size := by omega
    have hbi : bi < b.size := by omega
    have hless : a[ai]!.1.deg > b[bi]!.1.deg := by omega
    have hamem : a[ai]! ∈ a.toList := by
      rw [getElem!_pos a ai hai]
      exact Array.getElem_mem_toList hai
    have hcoeff : a[ai]!.2 ≠ 0 := ha.2 a[ai]! hamem
    have hnext := hcursor.push a b ai bi (ai + 1) bi acc a[ai]!.1.deg
      a[ai]!.2 hcoeff
      (fun output houtput => hcursor.result_above_a output houtput a[ai]!
        (by rw [drop_eq_getElem_cons a ai hai]; simp))
      (canonical_cursor_tail_lt a ai hai ha)
      (fun term hterm => lt_of_le_of_lt
        (canonical_cursor_degree_le b bi hbi hb term hterm) hless)
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp only [hmore, haMore, hbMore, hnotGreater, hnotEqual, ↓reduceIte]
    exact ih hnext
  · intro ai bi acc hdone hcursor
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simpa [hdone] using hcursor.result_canonical

/-- Canonicality of the public generated sparse-add entry. -/
theorem pairVecAdd_canonical (a b : SparsePolyZZ)
    (ha : StrictPolynomialMod.SparsePolyZZCanonical a)
    (hb : StrictPolynomialMod.SparsePolyZZCanonical b) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.pairVecAddLoop a b 0 0 #[]) := by
  apply pairVecAddLoop_canonical a b ha hb 0 0 #[]
  exact ⟨by simp [StrictPolynomialMod.SparsePolyZZCanonical], by simp,
    by simp⟩

/-- The generated sparse merge only appends to its explicit result cursor.
This frame fact follows the actual six-way source recursion and is used to
retain a leading term after the first merge step emits it. -/
theorem pairVecAddLoop_result_prefix (a b : SparsePolyZZ) :
    ∀ aIndex bIndex result,
      ∃ suffix,
        (Generated.StrictHensel.pairVecAddLoop a b aIndex bIndex result).toList =
          result.toList ++ suffix := by
  intro aIndex bIndex result
  refine Generated.StrictHensel.pairVecAddLoop.induct a b
    (motive := fun aIndex bIndex result => ∃ suffix,
      (Generated.StrictHensel.pairVecAddLoop a b aIndex bIndex result).toList =
        result.toList ++ suffix)
    ?_ ?_ ?_ ?_ ?_ ?_ aIndex bIndex result
  · intro ai bi acc hmore haDone ih
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haDone]
    rcases ih with ⟨suffix, hsuffix⟩
    refine ⟨b[bi]! :: suffix, ?_⟩
    rw [hsuffix, Array.toList_push]
    simp
  · intro ai bi acc hmore haMore hbDone ih
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haMore, hbDone]
    rcases ih with ⟨suffix, hsuffix⟩
    refine ⟨a[ai]! :: suffix, ?_⟩
    rw [hsuffix, Array.toList_push]
    simp
  · intro ai bi acc hmore haMore hbMore hdegree ih
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haMore, hbMore, hdegree]
    rcases ih with ⟨suffix, hsuffix⟩
    refine ⟨b[bi]! :: suffix, ?_⟩
    rw [hsuffix, Array.toList_push]
    simp
  · intro ai bi acc hmore haMore hbMore hnotGreater hequal ih
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    by_cases hcoefficient : b[bi]!.2 + a[ai]!.2 != 0
    · simp [hmore, haMore, hbMore, hnotGreater, hequal,
        Generated.StrictHensel.pushNonzero, hcoefficient] at ih ⊢
      rcases ih with ⟨suffix, hsuffix⟩
      refine ⟨(a[ai]!.1, b[bi]!.2 + a[ai]!.2) :: suffix, ?_⟩
      simpa using hsuffix
    · simpa [hmore, haMore, hbMore, hnotGreater, hequal,
        Generated.StrictHensel.pushNonzero, hcoefficient] using ih
  · intro ai bi acc hmore haMore hbMore hnotGreater hnotEqual ih
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    simp [hmore, haMore, hbMore, hnotGreater, hnotEqual]
    rcases ih with ⟨suffix, hsuffix⟩
    refine ⟨a[ai]! :: suffix, ?_⟩
    rw [hsuffix, Array.toList_push]
    simp
  · intro ai bi acc hdone
    rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
    exact ⟨[], by simp [hdone]⟩

/-- If every term on the right is below the concrete left head, the actual
merge emits that left head first and the recursive frame keeps it there. -/
theorem pairVecAddLoop_preserves_left_head
    (a b : SparsePolyZZ) (ha : 0 < a.size)
    (hbelow : ∀ term ∈ b.toList, term.1.deg < a[0].1.deg) :
    ∃ suffix,
      (Generated.StrictHensel.pairVecAddLoop a b 0 0 #[]).toList =
        a[0] :: suffix := by
  rw [Generated.StrictHensel.pairVecAddLoop.eq_1]
  have hmore : 0 < a.size ∨ 0 < b.size := Or.inl ha
  have haMore : ¬0 ≥ a.size := by omega
  simp only [hmore, haMore, ↓reduceDIte, ↓reduceIte]
  by_cases hb : 0 < b.size
  · have hbDone : ¬0 ≥ b.size := by omega
    have hbmem : b[0] ∈ b.toList := Array.getElem_mem_toList hb
    have hdegree : ¬b[0]!.1.deg > a[0]!.1.deg := by
      rw [getElem!_pos b 0 hb, getElem!_pos a 0 ha]
      exact Nat.not_lt.mpr (Nat.le_of_lt (hbelow b[0] hbmem))
    have hequal : ¬b[0]!.1.deg = a[0]!.1.deg := by
      rw [getElem!_pos b 0 hb, getElem!_pos a 0 ha]
      exact Nat.ne_of_lt (hbelow b[0] hbmem)
    simp only [hbDone, hdegree, hequal, ↓reduceIte]
    rcases pairVecAddLoop_result_prefix a b 1 0
        ((#[] : SparsePolyZZ).push a[0]!) with
      ⟨suffix, hsuffix⟩
    refine ⟨suffix, ?_⟩
    simpa [getElem!_pos a 0 ha] using hsuffix
  · have hbDone : 0 ≥ b.size := by omega
    simp only [hbDone, ↓reduceIte]
    rcases pairVecAddLoop_result_prefix a b 1 0
        ((#[] : SparsePolyZZ).push a[0]!) with
      ⟨suffix, hsuffix⟩
    refine ⟨suffix, ?_⟩
    simpa [getElem!_pos a 0 ha] using hsuffix

/-- The generated coefficient-scaling range-for changes only coefficients;
every emitted correction term retains its source degree. -/
theorem scaleCoeffs_degrees_below (input : SparsePolyZZ) (scale : Int)
    (bound : Nat) (hbelow : ∀ term ∈ input.toList, term.1.deg < bound) :
    ∀ term ∈ (Generated.StrictHensel.scaleCoeffs input scale).toList,
      term.1.deg < bound := by
  intro term hterm
  rw [Generated.StrictHensel.scaleCoeffs, Array.toList_map,
    List.mem_map] at hterm
  rcases hterm with ⟨source, hsource, rfl⟩
  exact hbelow source hsource

/-- The generated coefficient-reduction/filter loop retains a concrete head
whose floor remainder is itself and whose coefficient is nonzero.  The
statement records the physical output-list head, not merely a modular
polynomial equality. -/
theorem modCoeffOutput_preserves_head
    (input : SparsePolyZZ) (modulus : Int) (head : UMonomial × Int)
    (tail : List (UMonomial × Int))
    (hinput : input.toList = head :: tail)
    (hremainder : ZZ.fdiv_r head.2 head.2 modulus = head.2)
    (hcoefficient : head.2 ≠ 0) :
    ∃ suffix,
      (Generated.StrictHensel.modCoeffOutput input modulus).toList =
        head :: suffix := by
  rw [Generated.StrictHensel.modCoeffOutput, Array.toList_filterMap, hinput]
  simp only [List.filterMap_cons]
  rw [hremainder]
  simp [hcoefficient]

/-- The generated reduction/filter traversal maps a concrete input head to
its concrete floor remainder and retains it when that remainder is nonzero. -/
theorem modCoeffOutput_maps_head
    (input : SparsePolyZZ) (modulus : Int) (head : UMonomial)
    (coefficient reduced : Int) (tail : List (UMonomial × Int))
    (hinput : input.toList = (head, coefficient) :: tail)
    (hremainder : ZZ.fdiv_r coefficient coefficient modulus = reduced)
    (hnonzero : reduced ≠ 0) :
    ∃ suffix,
      (Generated.StrictHensel.modCoeffOutput input modulus).toList =
        (head, reduced) :: suffix := by
  rw [Generated.StrictHensel.modCoeffOutput, Array.toList_filterMap, hinput]
  simp only [List.filterMap_cons]
  rw [hremainder]
  simp [hnonzero]

/-- In particular, reduction modulo a positive modulus greater than one
physically retains a leading coefficient equal to one. -/
theorem modCoeffOutput_preserves_one_head
    (input : SparsePolyZZ) (modulus : Nat) (head : UMonomial)
    (tail : List (UMonomial × Int))
    (hinput : input.toList = (head, 1) :: tail)
    (hmodulus : 1 < modulus) :
    ∃ suffix,
      (Generated.StrictHensel.modCoeffOutput input (modulus : Int)).toList =
        (head, 1) :: suffix := by
  apply modCoeffOutput_preserves_head input (modulus : Int) (head, 1) tail
    hinput
  · unfold ZZ.fdiv_r
    change (1 : Int).fmod (modulus : Int) = 1
    exact Int.fmod_eq_of_lt (by omega) (by exact_mod_cast hmodulus)
  · norm_num

/-- The complete concrete `h` correction fragment from `__hensel_step`
preserves a coefficient-one head whenever the actual modular-division
remainder lies below it.  This composes the generated scale, merge, and
coefficient-reduction traversals in source order. -/
theorem henselHCorrection_preserves_one_head
    (h remainder : SparsePolyZZ) (m : Nat) (head : UMonomial)
    (tail : List (UMonomial × Int))
    (hh : h.toList = (head, 1) :: tail)
    (hremainderBelow : ∀ term ∈ remainder.toList,
      term.1.deg < head.deg)
    (hm : 1 < m) :
    ∃ suffix,
      (Generated.StrictHensel.modCoeffOutput
        (Generated.StrictHensel.pairVecAddLoop h
          (Generated.StrictHensel.scaleCoeffs remainder (m : Int))
          0 0 #[]) (m ^ 2 : Int)).toList = (head, 1) :: suffix := by
  have hhsize : 0 < h.size := by
    have hlength := congrArg List.length hh
    have hsizeEq : h.size = tail.length + 1 := by simpa using hlength
    omega
  have hhhead : h[0] = (head, 1) := by
    have hheadList := congrArg List.head? hh
    have hheadOption : h[0]? = some (head, 1) := by
      rw [List.head?_eq_getElem?, Array.getElem?_toList] at hheadList
      exact hheadList
    exact Option.some.inj
      ((Array.getElem?_eq_getElem hhsize).symm.trans hheadOption)
  have hscaledBelow := scaleCoeffs_degrees_below remainder (m : Int)
    head.deg hremainderBelow
  have hadd := pairVecAddLoop_preserves_left_head h
    (Generated.StrictHensel.scaleCoeffs remainder (m : Int)) hhsize (by
      simpa [hhhead] using hscaledBelow)
  rcases hadd with ⟨mergedTail, hmerged⟩
  rw [hhhead] at hmerged
  apply modCoeffOutput_preserves_one_head _ (m ^ 2) head mergedTail hmerged
  nlinarith

set_option maxHeartbeats 0 in
/-- The exact generated `pair_vec_sub` merge preserves the canonical sparse
integer representation under the same emitted-prefix frontier invariant. -/
theorem pairVecSubLoop_canonical (a b : SparsePolyZZ)
    (ha : StrictPolynomialMod.SparsePolyZZCanonical a)
    (hb : StrictPolynomialMod.SparsePolyZZCanonical b) :
    ∀ aIndex bIndex result,
      PairVecAddCursorValid a b aIndex bIndex result →
      StrictPolynomialMod.SparsePolyZZCanonical
        (Generated.StrictHensel.pairVecSubLoop a b aIndex bIndex result) := by
  intro aIndex bIndex result hvalid
  refine Generated.StrictHensel.pairVecSubLoop.induct a b
    (motive := fun aIndex bIndex result =>
      PairVecAddCursorValid a b aIndex bIndex result →
      StrictPolynomialMod.SparsePolyZZCanonical
        (Generated.StrictHensel.pairVecSubLoop a b aIndex bIndex result))
    ?_ ?_ ?_ ?_ ?_ ?_ aIndex bIndex result hvalid
  · intro ai bi acc hmore haDone ih hcursor
    have hbi : bi < b.size := by omega
    have hbmem : b[bi]! ∈ b.toList := by
      rw [getElem!_pos b bi hbi]
      exact Array.getElem_mem_toList hbi
    have hcoeff : -b[bi]!.2 ≠ 0 := neg_ne_zero.mpr (hb.2 b[bi]! hbmem)
    have haDrop : a.toList.drop ai = [] := List.drop_eq_nil_of_le (by
      simpa using haDone)
    have hnext := hcursor.push a b ai bi ai (bi + 1) acc b[bi]!.1.deg
      (-b[bi]!.2) hcoeff
      (fun output houtput => hcursor.result_above_b output houtput b[bi]!
        (by rw [drop_eq_getElem_cons b bi hbi]; simp))
      (by simp [haDrop])
      (canonical_cursor_tail_lt b bi hbi hb)
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp only [hmore, haDone, ↓reduceIte]
    exact ih hnext
  · intro ai bi acc hmore haMore hbDone ih hcursor
    have hai : ai < a.size := by omega
    have hamem : a[ai]! ∈ a.toList := by
      rw [getElem!_pos a ai hai]
      exact Array.getElem_mem_toList hai
    have hcoeff : a[ai]!.2 ≠ 0 := ha.2 a[ai]! hamem
    have hbDrop : b.toList.drop bi = [] := List.drop_eq_nil_of_le (by
      simpa using hbDone)
    have hnext := hcursor.push a b ai bi (ai + 1) bi acc a[ai]!.1.deg
      a[ai]!.2 hcoeff
      (fun output houtput => hcursor.result_above_a output houtput a[ai]!
        (by rw [drop_eq_getElem_cons a ai hai]; simp))
      (canonical_cursor_tail_lt a ai hai ha)
      (by simp [hbDrop])
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp only [hmore, haMore, hbDone, ↓reduceIte]
    exact ih hnext
  · intro ai bi acc hmore haMore hbMore hdegree ih hcursor
    have hai : ai < a.size := by omega
    have hbi : bi < b.size := by omega
    have hbmem : b[bi]! ∈ b.toList := by
      rw [getElem!_pos b bi hbi]
      exact Array.getElem_mem_toList hbi
    have hcoeff : -b[bi]!.2 ≠ 0 := neg_ne_zero.mpr (hb.2 b[bi]! hbmem)
    have hnext := hcursor.push a b ai bi ai (bi + 1) acc b[bi]!.1.deg
      (-b[bi]!.2) hcoeff
      (fun output houtput => hcursor.result_above_b output houtput b[bi]!
        (by rw [drop_eq_getElem_cons b bi hbi]; simp))
      (fun term hterm => lt_of_le_of_lt
        (canonical_cursor_degree_le a ai hai ha term hterm) hdegree)
      (canonical_cursor_tail_lt b bi hbi hb)
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp only [hmore, haMore, hbMore, hdegree, ↓reduceIte]
    exact ih hnext
  · intro ai bi acc hmore haMore hbMore hnotGreater hequal ih hcursor
    have hai : ai < a.size := by omega
    have hbi : bi < b.size := by omega
    have habove : ∀ output ∈ acc.toList,
        a[ai]!.1.deg < output.1.deg := by
      intro output houtput
      exact hcursor.result_above_a output houtput a[ai]!
        (by rw [drop_eq_getElem_cons a ai hai]; simp)
    have hnext := hcursor.pushNonzero a b ai bi (ai + 1) (bi + 1) acc
      a[ai]!.1.deg (a[ai]!.2 - b[bi]!.2) habove
      (canonical_cursor_tail_lt a ai hai ha)
      (fun term hterm => by
        have hlt := canonical_cursor_tail_lt b bi hbi hb term hterm
        omega)
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp [hmore, haMore, hbMore, hnotGreater, hequal]
    exact ih hnext
  · intro ai bi acc hmore haMore hbMore hnotGreater hnotEqual ih hcursor
    have hai : ai < a.size := by omega
    have hbi : bi < b.size := by omega
    have hless : a[ai]!.1.deg > b[bi]!.1.deg := by omega
    have hamem : a[ai]! ∈ a.toList := by
      rw [getElem!_pos a ai hai]
      exact Array.getElem_mem_toList hai
    have hcoeff : a[ai]!.2 ≠ 0 := ha.2 a[ai]! hamem
    have hnext := hcursor.push a b ai bi (ai + 1) bi acc a[ai]!.1.deg
      a[ai]!.2 hcoeff
      (fun output houtput => hcursor.result_above_a output houtput a[ai]!
        (by rw [drop_eq_getElem_cons a ai hai]; simp))
      (canonical_cursor_tail_lt a ai hai ha)
      (fun term hterm => lt_of_le_of_lt
        (canonical_cursor_degree_le b bi hbi hb term hterm) hless)
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simp only [hmore, haMore, hbMore, hnotGreater, hnotEqual, ↓reduceIte]
    exact ih hnext
  · intro ai bi acc hdone hcursor
    rw [Generated.StrictHensel.pairVecSubLoop.eq_1]
    simpa [hdone] using hcursor.result_canonical

/-- Canonicality of the public generated sparse-subtraction entry. -/
theorem pairVecSub_canonical (a b : SparsePolyZZ)
    (ha : StrictPolynomialMod.SparsePolyZZCanonical a)
    (hb : StrictPolynomialMod.SparsePolyZZCanonical b) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.pairVecSubLoop a b 0 0 #[]) := by
  apply pairVecSubLoop_canonical a b ha hb 0 0 #[]
  exact ⟨by simp [StrictPolynomialMod.SparsePolyZZCanonical], by simp,
    by simp⟩

private theorem mulMaxDegree_spec
    (products : List Generated.StrictHensel.MulProduct)
    (hnonempty : products ≠ []) :
    (∃ product ∈ products,
      product.degree = Generated.StrictHensel.mulMaxDegree products) ∧
    ∀ product ∈ products,
      product.degree ≤ Generated.StrictHensel.mulMaxDegree products := by
  have hsome :
      (products.map (fun product => product.degree)).max? =
        some (Generated.StrictHensel.mulMaxDegree products) := by
    unfold Generated.StrictHensel.mulMaxDegree
    cases hmax : (products.map (fun product => product.degree)).max? with
    | none =>
        have hempty := List.max?_eq_none_iff.mp hmax
        simp at hempty
        contradiction
    | some maximum => simp [hmax]
  have hspec := hsome
  rw [List.max?_eq_some_iff] at hspec
  constructor
  · rcases List.mem_map.mp hspec.1 with ⟨product, hproduct, heq⟩
    exact ⟨product, hproduct, heq⟩
  · intro product hproduct
    exact hspec.2 product.degree (List.mem_map.mpr ⟨product, hproduct, rfl⟩)

private structure PairVecMulHeapCursorValid
    (products : List Generated.StrictHensel.MulProduct)
    (result : SparsePolyZZ) : Prop where
  result_canonical : StrictPolynomialMod.SparsePolyZZCanonical result
  result_above_products : ∀ output ∈ result.toList,
    ∀ product ∈ products, product.degree < output.1.deg

private theorem PairVecMulHeapCursorValid.next
    (products : List Generated.StrictHensel.MulProduct)
    (result : SparsePolyZZ) (hnonempty : products ≠ [])
    (hvalid : PairVecMulHeapCursorValid products result) :
    let degree := Generated.StrictHensel.mulMaxDegree products
    let coefficient := Generated.StrictHensel.mulDegreeCoefficient degree products
    let remaining := products.filter fun product => product.degree != degree
    PairVecMulHeapCursorValid remaining
      (Generated.StrictHensel.pushNonzero result degree coefficient) := by
  dsimp only
  have hspec := mulMaxDegree_spec products hnonempty
  let degree := Generated.StrictHensel.mulMaxDegree products
  let coefficient := Generated.StrictHensel.mulDegreeCoefficient degree products
  let remaining := products.filter fun product => product.degree != degree
  have habove : ∀ output ∈ result.toList, degree < output.1.deg := by
    intro output houtput
    rcases hspec.1 with ⟨product, hproduct, hdegree⟩
    have hlt := hvalid.result_above_products output houtput product hproduct
    simpa [degree, hdegree] using hlt
  refine ⟨pushNonzero_canonical result degree coefficient
      hvalid.result_canonical habove, ?_⟩
  intro output houtput product hproduct
  have hproductSource : product ∈ products := by
    exact List.mem_of_mem_filter hproduct
  have hproductNe : product.degree ≠ degree := by
    simpa [degree] using List.of_mem_filter hproduct
  have hproductLt : product.degree < degree :=
    lt_of_le_of_ne (hspec.2 product hproductSource) hproductNe
  by_cases hzero : coefficient = 0
  · have hzero' : Generated.StrictHensel.mulDegreeCoefficient
        (Generated.StrictHensel.mulMaxDegree products) products = 0 := by
      simpa [coefficient, degree] using hzero
    have hold : output ∈ result.toList := by
      simpa [Generated.StrictHensel.pushNonzero, hzero'] using houtput
    exact lt_trans hproductLt (habove output hold)
  · have hzero' : Generated.StrictHensel.mulDegreeCoefficient
        (Generated.StrictHensel.mulMaxDegree products) products ≠ 0 := by
      simpa [coefficient, degree] using hzero
    rw [Generated.StrictHensel.pushNonzero, if_pos (by simpa using hzero'),
      Array.toList_push] at houtput
    simp only [List.mem_append, List.mem_singleton] at houtput
    rcases houtput with hold | rfl
    · exact lt_trans hproductLt (habove output hold)
    · exact hproductLt

set_option maxHeartbeats 0 in
/-- The exact generated multiplication heap traversal emits a canonical
sparse integer polynomial from every valid emitted-prefix frontier. -/
theorem pairVecMulHeapLoop_canonical :
    ∀ (products : List Generated.StrictHensel.MulProduct)
      (result : SparsePolyZZ),
      PairVecMulHeapCursorValid products result →
      StrictPolynomialMod.SparsePolyZZCanonical
        (Generated.StrictHensel.pairVecMulHeapLoop products result) := by
  intro products result hvalid
  refine Generated.StrictHensel.pairVecMulHeapLoop.induct
    (motive := fun products result =>
      PairVecMulHeapCursorValid products result →
      StrictPolynomialMod.SparsePolyZZCanonical
        (Generated.StrictHensel.pairVecMulHeapLoop products result))
    ?_ ?_ products result hvalid
  · intro result hcursor
    rw [Generated.StrictHensel.pairVecMulHeapLoop.eq_1]
    simpa using hcursor.result_canonical
  · intro products result hempty
    dsimp only
    intro ih hcursor
    have hnext := PairVecMulHeapCursorValid.next products result hempty hcursor
    have hremaining :
        (products.attach.filter fun product =>
          product.1.degree != Generated.StrictHensel.mulMaxDegree products).unattach =
          products.filter fun product =>
            product.degree != Generated.StrictHensel.mulMaxDegree products := by
      simp
    rw [hremaining] at ih
    rw [Generated.StrictHensel.pairVecMulHeapLoop.eq_1]
    simp only [hempty, ↓reduceDIte]
    exact ih hnext

/-- Canonicality of the public generated sparse-multiplication entry. -/
theorem pairVecMul_canonical (a b : SparsePolyZZ) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts a b) #[]) := by
  apply pairVecMulHeapLoop_canonical _ #[]
  exact ⟨by simp [StrictPolynomialMod.SparsePolyZZCanonical], by simp⟩

theorem strictHenselRawOps_mul_canonical_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (a b output : SparsePolyZZ)
    (hrun : (strictHenselRawOps termination).mul a b = .ok output) :
    StrictPolynomialMod.SparsePolyZZCanonical output := by
  simp only [strictHenselRawOps,
    Generated.StrictHensel.__upoly_mul_raw_ir] at hrun
  injection hrun with houtput
  subst output
  exact pairVecMul_canonical a b

theorem strictHenselRawOps_add_canonical_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (a b output : SparsePolyZZ)
    (ha : StrictPolynomialMod.SparsePolyZZCanonical a)
    (hb : StrictPolynomialMod.SparsePolyZZCanonical b)
    (hrun : (strictHenselRawOps termination).add a b = .ok output) :
    StrictPolynomialMod.SparsePolyZZCanonical output := by
  simp only [strictHenselRawOps,
    Generated.StrictHensel.__upoly_add_raw_ir] at hrun
  injection hrun with houtput
  subst output
  exact pairVecAdd_canonical a b ha hb

theorem strictHenselRawOps_sub_canonical_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (a b output : SparsePolyZZ)
    (ha : StrictPolynomialMod.SparsePolyZZCanonical a)
    (hb : StrictPolynomialMod.SparsePolyZZCanonical b)
    (hrun : (strictHenselRawOps termination).sub a b = .ok output) :
    StrictPolynomialMod.SparsePolyZZCanonical output := by
  simp only [strictHenselRawOps,
    Generated.StrictHensel.__upoly_sub_raw_ir] at hrun
  injection hrun with houtput
  subst output
  exact pairVecSub_canonical a b ha hb

theorem modCoeffOutput_canonical_of_run
    (f output : SparsePolyZZ) (m : Int)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hrun : Generated.StrictHensel.__upoly_mod_coeff_raw_ir f m =
      .ok output) :
    StrictPolynomialMod.SparsePolyZZCanonical output := by
  simp only [Generated.StrictHensel.__upoly_mod_coeff_raw_ir] at hrun
  injection hrun with houtput
  subst output
  exact modCoeffOutput_canonical f m hf

private structure DivmodMergeCursorValid (r g : SparsePolyZZ)
    (degreeShift rIndex gIndex : Nat) (result : SparsePolyZZ) : Prop where
  result_canonical : StrictPolynomialMod.SparsePolyZZCanonical result
  result_above_r : ∀ output ∈ result.toList,
    ∀ term ∈ r.toList.drop rIndex, term.1.deg < output.1.deg
  result_above_g : ∀ output ∈ result.toList,
    ∀ term ∈ g.toList.drop gIndex,
      term.1.deg + degreeShift < output.1.deg

private theorem DivmodMergeCursorValid.push
    (r g : SparsePolyZZ) (degreeShift rIndex gIndex : Nat)
    (result : SparsePolyZZ) (degree : Nat) (coefficient : Int)
    (hresult : StrictPolynomialMod.SparsePolyZZCanonical result)
    (habove : ∀ output ∈ result.toList, degree < output.1.deg)
    (hrBelow : ∀ term ∈ r.toList.drop rIndex, term.1.deg < degree)
    (hgBelow : ∀ term ∈ g.toList.drop gIndex,
      term.1.deg + degreeShift < degree) :
    DivmodMergeCursorValid r g degreeShift rIndex gIndex
      (Generated.StrictHensel.pushNonzero result degree coefficient) := by
  refine ⟨pushNonzero_canonical result degree coefficient hresult habove,
    ?_, ?_⟩
  · intro output houtput term hterm
    by_cases hzero : coefficient = 0
    · subst coefficient
      have hout : output ∈ result.toList := by
        simpa [Generated.StrictHensel.pushNonzero] using houtput
      exact lt_trans (hrBelow term hterm) (habove output hout)
    · unfold Generated.StrictHensel.pushNonzero at houtput
      simp only [bne_iff_ne] at houtput
      rw [if_pos hzero, Array.toList_push] at houtput
      simp only [List.mem_append, List.mem_singleton] at houtput
      rcases houtput with hold | rfl
      · exact lt_trans (hrBelow term hterm) (habove output hold)
      · exact hrBelow term hterm
  · intro output houtput term hterm
    by_cases hzero : coefficient = 0
    · subst coefficient
      have hout : output ∈ result.toList := by
        simpa [Generated.StrictHensel.pushNonzero] using houtput
      exact lt_trans (hgBelow term hterm) (habove output hout)
    · unfold Generated.StrictHensel.pushNonzero at houtput
      simp only [bne_iff_ne] at houtput
      rw [if_pos hzero, Array.toList_push] at houtput
      simp only [List.mem_append, List.mem_singleton] at houtput
      rcases houtput with hold | rfl
      · exact lt_trans (hgBelow term hterm) (habove output hold)
      · exact hgBelow term hterm

private theorem DivmodMergeCursorValid.takeR
    (r g : SparsePolyZZ) (degreeShift rIndex gIndex : Nat)
    (result : SparsePolyZZ) (coefficient : Int)
    (hr : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hrIndex : rIndex < r.size)
    (hcursor : DivmodMergeCursorValid r g degreeShift rIndex gIndex result)
    (hgBelow : ∀ term ∈ g.toList.drop gIndex,
      term.1.deg + degreeShift < r[rIndex]!.1.deg) :
    DivmodMergeCursorValid r g degreeShift (rIndex + 1) gIndex
      (Generated.StrictHensel.pushNonzero result r[rIndex]!.1.deg
        coefficient) := by
  apply DivmodMergeCursorValid.push r g degreeShift (rIndex + 1) gIndex
    result r[rIndex]!.1.deg coefficient hcursor.result_canonical
  · intro output houtput
    apply hcursor.result_above_r output houtput r[rIndex]!
    rw [sparseDrop_eq_getElem_cons r rIndex hrIndex]
    simp
  · exact canonical_cursor_tail_lt r rIndex hrIndex hr
  · exact hgBelow

private theorem DivmodMergeCursorValid.takeG
    (r g : SparsePolyZZ) (degreeShift rIndex gIndex : Nat)
    (result : SparsePolyZZ) (coefficient : Int)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hgIndex : gIndex < g.size)
    (hcursor : DivmodMergeCursorValid r g degreeShift rIndex gIndex result)
    (hrBelow : ∀ term ∈ r.toList.drop rIndex,
      term.1.deg < g[gIndex]!.1.deg + degreeShift) :
    DivmodMergeCursorValid r g degreeShift rIndex (gIndex + 1)
      (Generated.StrictHensel.pushNonzero result
        (g[gIndex]!.1.deg + degreeShift) coefficient) := by
  apply DivmodMergeCursorValid.push r g degreeShift rIndex (gIndex + 1)
    result (g[gIndex]!.1.deg + degreeShift) coefficient
    hcursor.result_canonical
  · intro output houtput
    apply hcursor.result_above_g output houtput g[gIndex]!
    rw [sparseDrop_eq_getElem_cons g gIndex hgIndex]
    simp
  · exact hrBelow
  · intro term hterm
    have hlt := canonical_cursor_tail_lt g gIndex hgIndex hg term hterm
    omega

private theorem DivmodMergeCursorValid.takeBoth
    (r g : SparsePolyZZ) (degreeShift rIndex gIndex : Nat)
    (result : SparsePolyZZ) (coefficient : Int)
    (hr : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hrIndex : rIndex < r.size) (hgIndex : gIndex < g.size)
    (hcursor : DivmodMergeCursorValid r g degreeShift rIndex gIndex result)
    (hdegree : r[rIndex]!.1.deg = g[gIndex]!.1.deg + degreeShift) :
    DivmodMergeCursorValid r g degreeShift (rIndex + 1) (gIndex + 1)
      (Generated.StrictHensel.pushNonzero result r[rIndex]!.1.deg
        coefficient) := by
  apply DivmodMergeCursorValid.push r g degreeShift (rIndex + 1)
    (gIndex + 1) result r[rIndex]!.1.deg coefficient
    hcursor.result_canonical
  · intro output houtput
    apply hcursor.result_above_r output houtput r[rIndex]!
    rw [sparseDrop_eq_getElem_cons r rIndex hrIndex]
    simp
  · exact canonical_cursor_tail_lt r rIndex hrIndex hr
  · intro term hterm
    have hlt := canonical_cursor_tail_lt g gIndex hgIndex hg term hterm
    omega

theorem divmodMergeLoop_canonical (r g : SparsePolyZZ)
    (coefficient m : Int) (degreeShift rIndex gIndex : Nat)
    (result : SparsePolyZZ)
    (hr : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hcursor : DivmodMergeCursorValid r g degreeShift rIndex gIndex result) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.divmodMergeLoop r g coefficient m degreeShift
        rIndex gIndex result) := by
  refine Generated.StrictHensel.divmodMergeLoop.induct r g coefficient m
    degreeShift
    (motive := fun ri gi acc =>
      DivmodMergeCursorValid r g degreeShift ri gi acc →
        StrictPolynomialMod.SparsePolyZZCanonical
          (Generated.StrictHensel.divmodMergeLoop r g coefficient m
            degreeShift ri gi acc)) ?_ ?_ ?_ ?_ ?_ ?_ rIndex gIndex result
    hcursor
  · intro ri gi acc hmore hgDone
    dsimp only
    intro ih hvalid
    have hri : ri < r.size := by omega
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp only [hmore, hgDone, ↓reduceDIte, ↓reduceIte]
    apply ih
    apply DivmodMergeCursorValid.takeR r g degreeShift ri gi acc _ hr hri
      hvalid
    intro term hterm
    have hgNil : g.toList.drop gi = [] :=
      List.drop_eq_nil_iff.mpr (by simpa using hgDone)
    rw [hgNil] at hterm
    contradiction
  · intro ri gi acc hmore hgMore hrDone
    dsimp only
    intro ih hvalid
    have hgi : gi < g.size := by omega
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp only [hmore, hgMore, hrDone, ↓reduceDIte, ↓reduceIte]
    apply ih
    apply DivmodMergeCursorValid.takeG r g degreeShift ri gi acc _ hg hgi
      hvalid
    intro term hterm
    have hrNil : r.toList.drop ri = [] :=
      List.drop_eq_nil_iff.mpr (by simpa using hrDone)
    rw [hrNil] at hterm
    contradiction
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hdegree ih hvalid
    have hri : ri < r.size := by omega
    have hgi : gi < g.size := by omega
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp only [hmore, hgMore, hrMore, hdegree, ↓reduceDIte, ↓reduceIte]
    apply ih
    apply DivmodMergeCursorValid.takeR r g degreeShift ri gi acc _ hr hri
      hvalid
    intro term hterm
    have hle := canonical_cursor_degree_le g gi hgi hg term hterm
    omega
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hnotGreater hless ih hvalid
    have hri : ri < r.size := by omega
    have hgi : gi < g.size := by omega
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp only [hmore, hgMore, hrMore, hnotGreater, hless, ↓reduceDIte,
      ↓reduceIte]
    apply ih
    apply DivmodMergeCursorValid.takeG r g degreeShift ri gi acc _ hg hgi
      hvalid
    intro term hterm
    have hle := canonical_cursor_degree_le r ri hri hr term hterm
    omega
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hnotGreater hnotLess ih hvalid
    have hri : ri < r.size := by omega
    have hgi : gi < g.size := by omega
    have hequal : r[ri]!.1.deg = g[gi]!.1.deg + degreeShift := by omega
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp only [hmore, hgMore, hrMore, hnotGreater, hnotLess, ↓reduceDIte,
      ↓reduceIte]
    apply ih
    exact DivmodMergeCursorValid.takeBoth r g degreeShift ri gi acc _ hr hg
      hri hgi hvalid hequal
  · intro ri gi acc hdone hvalid
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simpa [hdone] using hvalid.result_canonical

theorem divmodRemainder_canonical (r g : SparsePolyZZ)
    (coefficient m : Int) (degreeShift : Nat)
    (hr : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.divmodRemainder r g coefficient m degreeShift) := by
  unfold Generated.StrictHensel.divmodRemainder
  apply divmodMergeLoop_canonical r g coefficient m degreeShift 1 1 #[] hr hg
  exact ⟨by simp [StrictPolynomialMod.SparsePolyZZCanonical], by simp,
    by simp⟩

/-- Every exact finite trace consumed by the generated modular long-division
loop returns a canonical remainder when its current remainder and fixed
divisor are canonical. -/
theorem Generated.StrictHensel.DivmodTrace.remainder_canonical
    {g : SparsePolyZZ} {inverse m : ZZ} {r q : SparsePolyZZ}
    (trace : Generated.StrictHensel.DivmodTrace g inverse m r q)
    (hr : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g) :
    StrictPolynomialMod.SparsePolyZZCanonical
      (Generated.StrictHensel.divmodLoop g inverse m trace).2 := by
  induction trace with
  | done r q inactive =>
      simpa [Generated.StrictHensel.divmodLoop] using hr
  | vanished r q active zero next ih =>
      have hparts : r.isEmpty = false ∧ get_deg r ≥ get_deg g := by
        simpa using active
      have hrsize : 0 < r.size := by
        have hne : r ≠ #[] := by
          intro hempty
          subst r
          simp at hparts
        have hsizeNe : r.size ≠ 0 := by
          intro hzero
          exact hne (Array.eq_empty_of_size_eq_zero hzero)
        omega
      rw [Generated.StrictHensel.divmodLoop]
      exact ih (eraseLeading_canonical r hrsize hr)
  | subtract r q active nonzero next ih =>
      rw [Generated.StrictHensel.divmodLoop]
      exact ih (divmodRemainder_canonical r g
        (Generated.StrictHensel.divmodCoefficient r inverse m) m
        (get_deg r - get_deg g).toNatClampNeg hr hg)

private def DegreesBelow (bound : Nat) (f : SparsePolyZZ) : Prop :=
  ∀ term ∈ f.toList, term.1.deg < bound

private theorem degreesBelow_pushNonzero (bound : Nat) (f : SparsePolyZZ)
    (degree : Nat) (coefficient : Int) (hf : DegreesBelow bound f)
    (hdegree : degree < bound) :
    DegreesBelow bound
      (Generated.StrictHensel.pushNonzero f degree coefficient) := by
  intro term hterm
  by_cases hzero : coefficient = 0
  · subst coefficient
    apply hf term
    simpa [Generated.StrictHensel.pushNonzero] using hterm
  · unfold Generated.StrictHensel.pushNonzero at hterm
    simp only [bne_iff_ne] at hterm
    rw [if_pos hzero, Array.toList_push] at hterm
    simp only [List.mem_append, List.mem_singleton] at hterm
    rcases hterm with hold | rfl
    · exact hf term hold
    · exact hdegree

private theorem mem_drop_of_mem_drop_succ {alpha : Type*} (input : List alpha)
    (index : Nat) {value : alpha} (hvalue : value ∈ input.drop (index + 1)) :
    value ∈ input.drop index := by
  have heq : input.drop (index + 1) = (input.drop index).drop 1 := by
    rw [List.drop_drop]
  rw [heq] at hvalue
  exact List.mem_of_mem_drop hvalue

theorem divmodMergeLoop_degreesBelow (bound : Nat) (r g : SparsePolyZZ)
    (coefficient m : Int) (degreeShift : Nat) :
    ∀ (rIndex gIndex : Nat) (result : SparsePolyZZ),
      DegreesBelow bound result →
      (∀ term ∈ r.toList.drop rIndex, term.1.deg < bound) →
      (∀ term ∈ g.toList.drop gIndex,
        term.1.deg + degreeShift < bound) →
      DegreesBelow bound
        (Generated.StrictHensel.divmodMergeLoop r g coefficient m degreeShift
          rIndex gIndex result) := by
  intro rIndex gIndex result
  refine Generated.StrictHensel.divmodMergeLoop.induct r g coefficient m
    degreeShift
    (motive := fun ri gi acc => DegreesBelow bound acc →
      (∀ term ∈ r.toList.drop ri, term.1.deg < bound) →
      (∀ term ∈ g.toList.drop gi,
        term.1.deg + degreeShift < bound) →
      DegreesBelow bound
        (Generated.StrictHensel.divmodMergeLoop r g coefficient m degreeShift
          ri gi acc)) ?_ ?_ ?_ ?_ ?_ ?_ rIndex gIndex result
  · intro ri gi acc hmore hgDone
    dsimp only
    intro ih hacc hr hg
    have hri : ri < r.size := by omega
    have hcurrent : r[ri]!.1.deg < bound := by
      apply hr r[ri]!
      rw [sparseDrop_eq_getElem_cons r ri hri]
      simp
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgDone]
    exact ih (degreesBelow_pushNonzero bound acc r[ri]!.1.deg _ hacc hcurrent)
      (fun term hterm => hr term
        (mem_drop_of_mem_drop_succ r.toList ri hterm)) hg
  · intro ri gi acc hmore hgMore hrDone
    dsimp only
    intro ih hacc hr hg
    have hgi : gi < g.size := by omega
    have hcurrent : g[gi]!.1.deg + degreeShift < bound := by
      apply hg g[gi]!
      rw [sparseDrop_eq_getElem_cons g gi hgi]
      simp
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrDone]
    simp only [Int.emod_emod] at ih
    exact ih (degreesBelow_pushNonzero bound acc
      (g[gi]!.1.deg + degreeShift) _ hacc hcurrent) hr
      (fun term hterm => hg term
        (mem_drop_of_mem_drop_succ g.toList gi hterm))
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hdegree ih hacc hr hg
    have hri : ri < r.size := by omega
    have hcurrent : r[ri]!.1.deg < bound := by
      apply hr r[ri]!
      rw [sparseDrop_eq_getElem_cons r ri hri]
      simp
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrMore, hdegree]
    exact ih (degreesBelow_pushNonzero bound acc r[ri]!.1.deg _ hacc hcurrent)
      (fun term hterm => hr term
        (mem_drop_of_mem_drop_succ r.toList ri hterm)) hg
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hnotGreater hless ih hacc hr hg
    have hgi : gi < g.size := by omega
    have hcurrent : g[gi]!.1.deg + degreeShift < bound := by
      apply hg g[gi]!
      rw [sparseDrop_eq_getElem_cons g gi hgi]
      simp
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrMore, hnotGreater, hless]
    simp only [Int.emod_emod] at ih
    exact ih (degreesBelow_pushNonzero bound acc
      (g[gi]!.1.deg + degreeShift) _ hacc hcurrent) hr
      (fun term hterm => hg term
        (mem_drop_of_mem_drop_succ g.toList gi hterm))
  · intro ri gi acc hmore hgMore hrMore
    dsimp only
    intro hnotGreater hnotLess ih hacc hr hg
    have hri : ri < r.size := by omega
    have hcurrent : r[ri]!.1.deg < bound := by
      apply hr r[ri]!
      rw [sparseDrop_eq_getElem_cons r ri hri]
      simp
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simp [hmore, hgMore, hrMore, hnotGreater, hnotLess]
    exact ih (degreesBelow_pushNonzero bound acc r[ri]!.1.deg _ hacc hcurrent)
      (fun term hterm => hr term
        (mem_drop_of_mem_drop_succ r.toList ri hterm))
      (fun term hterm => hg term
        (mem_drop_of_mem_drop_succ g.toList gi hterm))
  · intro ri gi acc hdone hacc hr hg
    rw [Generated.StrictHensel.divmodMergeLoop.eq_1]
    simpa [hdone] using hacc

theorem divmodRemainder_degreesBelow_head (r g : SparsePolyZZ)
    (coefficient m : Int) (hrsize : 0 < r.size) (hgsize : 0 < g.size)
    (hrCanonical : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hgCanonical : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hrDegree : r[0]!.1.deg < 2 ^ 63)
    (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hactive : get_deg r ≥ get_deg g) :
    DegreesBelow r[0]!.1.deg
      (Generated.StrictHensel.divmodRemainder r g coefficient m
        (get_deg r - get_deg g).toNatClampNeg) := by
  have hshift := get_deg_sub_toNatClampNeg_eq_shift r g hrsize hgsize
    hrDegree hgDegree hactive
  unfold Generated.StrictHensel.divmodRemainder
  apply divmodMergeLoop_degreesBelow r[0]!.1.deg r g coefficient m
    (get_deg r - get_deg g).toNatClampNeg 1 1 #[]
  · simp [DegreesBelow]
  · exact canonical_cursor_tail_lt r 0 hrsize hrCanonical
  · intro term hterm
    have hlt := canonical_cursor_tail_lt g 0 hgsize hgCanonical term hterm
    omega

theorem divmodRemainder_head_lt (r g output : SparsePolyZZ)
    (coefficient m : Int) (hrsize : 0 < r.size) (hgsize : 0 < g.size)
    (houtputSize : 0 < output.size)
    (hrCanonical : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hgCanonical : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hrDegree : r[0]!.1.deg < 2 ^ 63)
    (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hactive : get_deg r ≥ get_deg g)
    (houtput : Generated.StrictHensel.divmodRemainder r g coefficient m
      (get_deg r - get_deg g).toNatClampNeg = output) :
    output[0]!.1.deg < r[0]!.1.deg := by
  have hbelow := divmodRemainder_degreesBelow_head r g coefficient m hrsize
    hgsize hrCanonical hgCanonical hrDegree hgDegree hactive
  rw [houtput] at hbelow
  apply hbelow output[0]!
  rw [getElem!_pos output 0 houtputSize]
  exact Array.getElem_mem_toList houtputSize

private def divmodDegreeRank (r : SparsePolyZZ) : Nat :=
  if r.isEmpty then 0 else r[0]!.1.deg + 1

theorem eraseLeading_divmodDegreeRank_lt (r : SparsePolyZZ)
    (hrsize : 0 < r.size)
    (hrCanonical : StrictPolynomialMod.SparsePolyZZCanonical r) :
    divmodDegreeRank (r.eraseIdxIfInBounds 0) < divmodDegreeRank r := by
  have hrNonempty : r.isEmpty = false := by
    apply Bool.eq_false_of_not_eq_true
    rw [Array.isEmpty_iff]
    intro hempty
    subst r
    simp at hrsize
  unfold divmodDegreeRank
  rw [hrNonempty]
  simp only [Bool.false_eq_true, if_false]
  by_cases hnext : (r.eraseIdxIfInBounds 0).isEmpty
  · rw [hnext]
    simp
  · rw [show (r.eraseIdxIfInBounds 0).isEmpty = false by
        exact Bool.eq_false_of_not_eq_true hnext]
    simp only [Bool.false_eq_true, if_false]
    have hnextSize : 0 < (r.eraseIdxIfInBounds 0).size := by
      have hne : r.eraseIdxIfInBounds 0 ≠ #[] := by
        simpa [Array.isEmpty_iff] using hnext
      have hsizeNe : (r.eraseIdxIfInBounds 0).size ≠ 0 := by
        intro hzero
        exact hne (Array.eq_empty_of_size_eq_zero hzero)
      omega
    have hcanonical := eraseLeading_canonical r hrsize hrCanonical
    have hhead := canonical_tail_degree_lt_head r hrsize hrCanonical
      (r.eraseIdxIfInBounds 0)[0]! (by
        have hmem : (r.eraseIdxIfInBounds 0)[0]! ∈
            (r.eraseIdxIfInBounds 0).toList := by
          rw [getElem!_pos _ 0 hnextSize]
          exact Array.getElem_mem_toList hnextSize
        rw [Array.toList_eraseIdxIfInBounds, List.eraseIdx_zero] at hmem
        simpa only [List.drop_one] using hmem)
    exact Nat.add_lt_add_right hhead 1

theorem divmodRemainder_divmodDegreeRank_lt (r g : SparsePolyZZ)
    (coefficient m : Int) (hrsize : 0 < r.size) (hgsize : 0 < g.size)
    (hrCanonical : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hgCanonical : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hrDegree : r[0]!.1.deg < 2 ^ 63)
    (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hactive : get_deg r ≥ get_deg g) :
    divmodDegreeRank
        (Generated.StrictHensel.divmodRemainder r g coefficient m
          (get_deg r - get_deg g).toNatClampNeg) <
      divmodDegreeRank r := by
  let output := Generated.StrictHensel.divmodRemainder r g coefficient m
    (get_deg r - get_deg g).toNatClampNeg
  have hrNonempty : r.isEmpty = false := by
    apply Bool.eq_false_of_not_eq_true
    rw [Array.isEmpty_iff]
    intro hempty
    subst r
    simp at hrsize
  unfold divmodDegreeRank
  rw [hrNonempty]
  simp only [Bool.false_eq_true, if_false]
  by_cases houtputEmpty : output.isEmpty
  · rw [show output.isEmpty = true from houtputEmpty]
    simp
  · have houtputFalse : output.isEmpty = false :=
      Bool.eq_false_of_not_eq_true houtputEmpty
    rw [houtputFalse]
    simp only [Bool.false_eq_true, if_false]
    have houtputSize : 0 < output.size := by
      have hne : output ≠ #[] := by
        simpa [Array.isEmpty_iff] using houtputEmpty
      have hsizeNe : output.size ≠ 0 := by
        intro hzero
        exact hne (Array.eq_empty_of_size_eq_zero hzero)
      omega
    have hhead := divmodRemainder_head_lt r g output coefficient m hrsize
      hgsize houtputSize hrCanonical hgCanonical hrDegree hgDegree hactive rfl
    exact Nat.add_lt_add_right hhead 1

theorem canonical_headDominates (f : SparsePolyZZ) (hfsize : 0 < f.size)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f) : HeadDominates f := by
  intro term hterm
  have hle := canonical_cursor_degree_le f 0 hfsize hf term (by
    simpa using hterm)
  exact hle

/-- Concrete well-founded trace of the C++ modular long-division while-loop.
The proof-erased recursion follows the source active/coefficient branches and
uses the current remainder's leading degree as its well-founded rank. -/
def concreteDivmodTrace (g : SparsePolyZZ) (inverse m : Int)
    (hgsize : 0 < g.size)
    (hgCanonical : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (r q : SparsePolyZZ)
    (hrCanonical : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hrBound : DegreesBound r) :
    Generated.StrictHensel.DivmodTrace g inverse m r q :=
  if hactive : !r.isEmpty && get_deg r ≥ get_deg g then
    have hparts : r.isEmpty = false ∧ get_deg r ≥ get_deg g := by
      simpa using hactive
    have hrsize : 0 < r.size := by
      have hne : r ≠ #[] := by
        intro hempty
        subst r
        simp at hparts
      have hsizeNe : r.size ≠ 0 := by
        intro hzero
        exact hne (Array.eq_empty_of_size_eq_zero hzero)
      omega
    if hzero : Generated.StrictHensel.divmodCoefficient r inverse m = 0 then
      .vanished r q hactive hzero
        (concreteDivmodTrace g inverse m hgsize hgCanonical hgDegree
          (r.eraseIdxIfInBounds 0) q
          (eraseLeading_canonical r hrsize hrCanonical)
          (degreesBound_eraseIdxIfInBounds r 0 hrBound))
    else
      let next := Generated.StrictHensel.divmodRemainder r g
        (Generated.StrictHensel.divmodCoefficient r inverse m) m
        (get_deg r - get_deg g).toNatClampNeg
      .subtract r q hactive hzero
        (concreteDivmodTrace g inverse m hgsize hgCanonical hgDegree next
          (q.push (UMonomial.mk (get_deg r - get_deg g).toNatClampNeg,
            Generated.StrictHensel.divmodCoefficient r inverse m))
          (divmodRemainder_canonical r g
            (Generated.StrictHensel.divmodCoefficient r inverse m) m
            (get_deg r - get_deg g).toNatClampNeg hrCanonical hgCanonical)
          (divmodRemainder_degreesBound r g
            (Generated.StrictHensel.divmodCoefficient r inverse m) m
            hrsize
            hgsize hrBound (canonical_headDominates g hgsize hgCanonical)
            (by
              exact hrBound r[0]! (by
                rw [getElem!_pos r 0 hrsize]
                exact Array.getElem_mem_toList hrsize))
            hgDegree hparts.2))
  else .done r q hactive
termination_by divmodDegreeRank r
decreasing_by
  · apply eraseLeading_divmodDegreeRank_lt r
    · exact hrsize
    · exact hrCanonical
  · apply divmodRemainder_divmodDegreeRank_lt r g
      (Generated.StrictHensel.divmodCoefficient r inverse m) m
    · exact hrsize
    · exact hgsize
    · exact hrCanonical
    · exact hgCanonical
    · exact hrBound r[0]! (by
        rw [getElem!_pos r 0 hrsize]
        exact Array.getElem_mem_toList hrsize)
    · exact hgDegree
    · exact hparts.2

private def sparseCanonicalCheck : List (UMonomial × Int) → Bool
  | [] => true
  | term :: [] => term.2 != 0
  | term :: next :: rest =>
      term.2 != 0 && term.1.deg > next.1.deg &&
        sparseCanonicalCheck (next :: rest)

private theorem sparseCanonicalCheck_eq_true (xs : List (UMonomial × Int)) :
    sparseCanonicalCheck xs = true ↔
      List.IsChain (fun a b : UMonomial × Int => a.1.deg > b.1.deg) xs ∧
      ∀ term ∈ xs, term.2 ≠ 0 := by
  induction xs with
  | nil => simp [sparseCanonicalCheck]
  | cons term xs ih =>
      cases xs with
      | nil => simp [sparseCanonicalCheck]
      | cons next rest =>
          simp [sparseCanonicalCheck, ih, and_assoc, and_left_comm, and_comm]

private def degreesBoundCheck (xs : List (UMonomial × Int)) : Bool :=
  xs.all fun term => decide (term.1.deg < 2 ^ 63)

private theorem degreesBoundCheck_eq_true (xs : List (UMonomial × Int)) :
    degreesBoundCheck xs = true ↔
      ∀ term ∈ xs, term.1.deg < 2 ^ 63 := by
  simp [degreesBoundCheck]

/-- Executable check of exactly the source representation domain on which
modular long division is called.  It checks a nonempty canonical divisor and
a canonical reduced dividend, with all exponents representable by the signed
C++ degree type.  It contains no quotient, remainder, trace, or semantic
polynomial result. -/
def concreteDivmodInputValidCheck (g r : SparsePolyZZ) : Bool :=
  decide (0 < g.size) &&
  sparseCanonicalCheck g.toList && degreesBoundCheck g.toList &&
  sparseCanonicalCheck r.toList && degreesBoundCheck r.toList

def ConcreteDivmodInputValid (g r : SparsePolyZZ) : Prop :=
  concreteDivmodInputValidCheck g r = true

theorem concreteDivmodInputValid_iff (g r : SparsePolyZZ) :
    ConcreteDivmodInputValid g r ↔
      0 < g.size ∧
      StrictPolynomialMod.SparsePolyZZCanonical g ∧
      DegreesBound g ∧
      StrictPolynomialMod.SparsePolyZZCanonical r ∧
      DegreesBound r := by
  simp [ConcreteDivmodInputValid, concreteDivmodInputValidCheck,
    sparseCanonicalCheck_eq_true, degreesBoundCheck_eq_true,
    StrictPolynomialMod.SparsePolyZZCanonical, DegreesBound]
  tauto

/-- The unique concrete termination provider used by the strict Hensel and
recombination executions.  Its trace is constructed by well-founded recursion
over the actual generated C++ remainder update. -/
def concreteDivmodTermination : Generated.StrictHensel.DivmodTermination where
  inputValid := ConcreteDivmodInputValid
  inputValidDecidable := by
    intro g r
    unfold ConcreteDivmodInputValid
    infer_instance
  trace := by
    intro f g reduced m _ hvalid
    rw [concreteDivmodInputValid_iff] at hvalid
    rcases hvalid with
      ⟨hgsize, hgCanonical, hgBound, hrCanonical, hrBound⟩
    have hgDegree : g[0]!.1.deg < 2 ^ 63 := by
      apply hgBound g[0]!
      rw [getElem!_pos g 0 hgsize]
      exact Array.getElem_mem_toList hgsize
    exact concreteDivmodTrace g (ZZ.invert 0 g[0]!.2 m).2 m
      hgsize hgCanonical hgDegree reduced #[] hrCanonical hrBound

/-- Representation facts needed at every active state of the exact generated
division trace.  This predicate contains no result polynomial: it certifies
only that the source's signed degree arithmetic is within range. -/
def DivmodTraceDegreeSafe (g : SparsePolyZZ) (inverse : Int) (m : Nat) :
    {r q : SparsePolyZZ} →
      Generated.StrictHensel.DivmodTrace g inverse (m : Int) r q → Prop
  | _, _, .done _ _ _ => True
  | _, _, .vanished r _ _ _ next =>
      0 < r.size ∧ r[0]!.1.deg < 2 ^ 63 ∧ get_deg r ≥ get_deg g ∧
        DivmodTraceDegreeSafe g inverse m next
  | _, _, .subtract r _ _ _ next =>
      0 < r.size ∧ r[0]!.1.deg < 2 ^ 63 ∧ get_deg r ≥ get_deg g ∧
        DivmodTraceDegreeSafe g inverse m next

/-- The machine-degree certificate is derived from the concrete trace and
the ordinary sparse-representation bounds.  In particular, neither the trace
provider nor the public refinement theorem needs to supply this certificate
as an independent assumption. -/
theorem divmodTrace_degreeSafe (m : Nat) (g : SparsePolyZZ)
    (hg : 0 < g.size) (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hgHead : HeadDominates g) :
    ∀ {r q : SparsePolyZZ}
      (trace : Generated.StrictHensel.DivmodTrace g
        (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) r q),
      DegreesBound r →
      DivmodTraceDegreeSafe g
        (ZZ.invert 0 g[0]!.2 (m : Int)).2 m trace := by
  intro r q trace hrBound
  induction trace with
  | done r q inactive =>
      trivial
  | vanished r q active zero next ih =>
      have hactive : r.isEmpty = false ∧ get_deg r ≥ get_deg g := by
        simpa using active
      have hr : 0 < r.size := by
        have hrne : r ≠ #[] := by
          simpa [Array.isEmpty_iff] using hactive.1
        have : r.size ≠ 0 := by
          intro hzero
          apply hrne
          exact Array.eq_empty_of_size_eq_zero hzero
        omega
      have hrmem : r[0]! ∈ r.toList := by
        rw [getElem!_pos r 0 hr]
        exact Array.getElem_mem_toList hr
      simp only [DivmodTraceDegreeSafe]
      exact ⟨hr, hrBound r[0]! hrmem, hactive.2,
        ih (degreesBound_eraseIdxIfInBounds r 0 hrBound)⟩
  | subtract r q active nonzero next ih =>
      have hactive : r.isEmpty = false ∧ get_deg r ≥ get_deg g := by
        simpa using active
      have hr : 0 < r.size := by
        have hrne : r ≠ #[] := by
          simpa [Array.isEmpty_iff] using hactive.1
        have : r.size ≠ 0 := by
          intro hzero
          apply hrne
          exact Array.eq_empty_of_size_eq_zero hzero
        omega
      have hrmem : r[0]! ∈ r.toList := by
        rw [getElem!_pos r 0 hr]
        exact Array.getElem_mem_toList hr
      have hrDegree := hrBound r[0]! hrmem
      simp only [DivmodTraceDegreeSafe]
      exact ⟨hr, hrDegree, hactive.2, ih
        (divmodRemainder_degreesBound r g
          (Generated.StrictHensel.divmodCoefficient r
            (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int))
          (m : Int) hr hg hrBound hgHead hrDegree hgDegree hactive.2)⟩

/-- Every transition of the exact generated division trace preserves the
machine exponent bound, so the physical remainder returned by `divmodLoop`
inherits it from the concrete reduced input. -/
theorem divmodLoop_remainder_degreesBound (m : Nat) (g : SparsePolyZZ)
    (hg : 0 < g.size) (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hgHead : HeadDominates g) :
    ∀ {r q : SparsePolyZZ}
      (trace : Generated.StrictHensel.DivmodTrace g
        (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) r q),
      DegreesBound r →
      DegreesBound (Generated.StrictHensel.divmodLoop g
        (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) trace).2 := by
  intro r q trace hrBound
  induction trace with
  | done r q inactive => exact hrBound
  | vanished r q active zero next ih =>
      exact ih (degreesBound_eraseIdxIfInBounds r 0 hrBound)
  | subtract r q active nonzero next ih =>
      have hactive : r.isEmpty = false ∧ get_deg r ≥ get_deg g := by
        simpa using active
      have hr : 0 < r.size := by
        have hrne : r ≠ #[] := by
          simpa [Array.isEmpty_iff] using hactive.1
        have hrsize : r.size ≠ 0 := by
          intro hzero
          exact hrne (Array.eq_empty_of_size_eq_zero hzero)
        omega
      have hrDegree : r[0]!.1.deg < 2 ^ 63 := by
        apply hrBound r[0]!
        rw [getElem!_pos r 0 hr]
        exact Array.getElem_mem_toList hr
      exact ih (divmodRemainder_degreesBound r g
        (Generated.StrictHensel.divmodCoefficient r
          (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int))
        (m : Int) hr hg hrBound hgHead hrDegree hgDegree hactive.2)

/-- Induction over the exact finite C++ long-division trace preserves the
decoded equation `remainder + quotient * divisor`.  Both recursive branches
use their concrete array updates. -/
theorem divmodLoop_preserves (m : Nat) (g : SparsePolyZZ)
    (hg : 0 < g.size) (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hinvert : (ZZ.invert 0 g[0]!.2 (m : Int)).1 = true) :
    ∀ {r q : SparsePolyZZ}
      (trace : Generated.StrictHensel.DivmodTrace g
        (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) r q),
      DivmodTraceDegreeSafe g
          (ZZ.invert 0 g[0]!.2 (m : Int)).2 m trace →
      let output := Generated.StrictHensel.divmodLoop g
        (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) trace
      toPolyMod m output.2 + toPolyMod m output.1 * toPolyMod m g =
        toPolyMod m r + toPolyMod m q * toPolyMod m g := by
  intro r q trace hsafe
  induction trace with
  | done r q inactive =>
      rfl
  | vanished r q active zero next ih =>
      simp only [DivmodTraceDegreeSafe] at hsafe
      rw [Generated.StrictHensel.divmodLoop]
      dsimp only
      rw [ih hsafe.2.2.2]
      rw [eraseLeading_of_divmodCoefficient_zero m r g hsafe.1 hinvert zero]
  | subtract r q active nonzero next ih =>
      simp only [DivmodTraceDegreeSafe] at hsafe
      rw [Generated.StrictHensel.divmodLoop]
      dsimp only
      rw [ih hsafe.2.2.2]
      have hdegree := get_deg_sub_toNatClampNeg_eq_shift r g hsafe.1 hg
        hsafe.2.1 hgDegree hsafe.2.2.1
      have hcoefficient := divmodCoefficient_mul_leading m r g hinvert
      rw [divmodRemainder_eq_sub m
        (get_deg r - get_deg g).toNatClampNeg r g
        (Generated.StrictHensel.divmodCoefficient r
          (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int))
        hsafe.1 hg hdegree hcoefficient.symm]
      rw [toPolyMod_push]
      ring

/-- Publicly usable form of trace conservation: the trace safety certificate
is reconstructed from the concrete initial remainder representation. -/
theorem divmodLoop_preserves_of_bounds (m : Nat) (g : SparsePolyZZ)
    (hg : 0 < g.size) (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hgHead : HeadDominates g)
    (hinvert : (ZZ.invert 0 g[0]!.2 (m : Int)).1 = true)
    {r q : SparsePolyZZ}
    (trace : Generated.StrictHensel.DivmodTrace g
      (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) r q)
    (hrBound : DegreesBound r) :
    let output := Generated.StrictHensel.divmodLoop g
      (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) trace
    toPolyMod m output.2 + toPolyMod m output.1 * toPolyMod m g =
      toPolyMod m r + toPolyMod m q * toPolyMod m g := by
  exact divmodLoop_preserves m g hg hgDegree hinvert trace
    (divmodTrace_degreeSafe m g hg hgDegree hgHead trace hrBound)

/-- The remainder returned by the concrete finite division trace is exactly
the state at which the source while-condition became false.  This executable
fact is stronger than the quotient equation alone and is needed to show that
the Hensel correction cannot change a lifted factor's leading term. -/
theorem Generated.StrictHensel.DivmodTrace.output_inactive
    (g : SparsePolyZZ) (inverse m : Int) :
    ∀ {r q : SparsePolyZZ}
      (trace : Generated.StrictHensel.DivmodTrace g inverse m r q),
      let output := Generated.StrictHensel.divmodLoop g inverse m trace
      ¬(!output.2.isEmpty && get_deg output.2 ≥ get_deg g) := by
  intro r q trace
  induction trace with
  | done r q inactive => exact inactive
  | vanished r q active zero next ih => exact ih
  | subtract r q active nonzero next ih => exact ih

/-- Explicit-output form of the actual modular long-division stopping
condition.  No Euclidean-division oracle is used: the result is obtained by
inverting the generated raw call and following its stored finite trace. -/
theorem __upoly_divmod_mod_raw_ir_remainder_inactive_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (f g q r : SparsePolyZZ) (m : Int)
    (hrun : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      f g m = .ok (q, r)) :
    ¬(!r.isEmpty && get_deg r ≥ get_deg g) := by
  simp only [Generated.StrictHensel.__upoly_divmod_mod_raw_ir,
    Generated.StrictHensel.__upoly_mod_coeff_raw_ir] at hrun
  split at hrun <;> try contradiction
  next hnotEmpty =>
    split at hrun <;> try contradiction
    next hvalid =>
      split at hrun <;> try contradiction
      next hinvertible =>
        have houtput := Generated.StrictHensel.DivmodTrace.output_inactive
          g (ZZ.invert 0 g[0]!.2 m).2 m
          (termination.trace f g
            (Generated.StrictHensel.modCoeffOutput f m) m rfl hvalid)
        have heq := Except.ok.inj hrun
        rw [heq] at houtput
        exact houtput

/-- The remainder of a successful generated modular-division call preserves
the concrete machine-exponent bound of its input.  This follows the supplied
well-founded trace; it does not replace the generated execution by an
abstract Euclidean remainder. -/
theorem __upoly_divmod_mod_raw_ir_remainder_degreesBound_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (f g q r : SparsePolyZZ) (m : Nat)
    (hg : 0 < g.size) (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hgHead : HeadDominates g) (hfBound : DegreesBound f)
    (hrun : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      f g (m : Int) = .ok (q, r)) :
    DegreesBound r := by
  simp only [Generated.StrictHensel.__upoly_divmod_mod_raw_ir,
    Generated.StrictHensel.__upoly_mod_coeff_raw_ir] at hrun
  split at hrun <;> try contradiction
  next hnotEmpty =>
    split at hrun <;> try contradiction
    next hvalid =>
      split at hrun <;> try contradiction
      next hinvertible =>
        let trace := termination.trace f g
          (Generated.StrictHensel.modCoeffOutput f (m : Int)) (m : Int)
          rfl hvalid
        have hbound := divmodLoop_remainder_degreesBound m g hg hgDegree
          hgHead trace (modCoeffOutput_degreesBound f (m : Int) hfBound)
        have heq := Except.ok.inj hrun
        rw [heq] at hbound
        exact hbound

/-- On the nonempty branch, the concrete stopping condition is the strict
source-degree inequality used by Hensel correction. -/
theorem __upoly_divmod_mod_raw_ir_remainder_get_deg_lt_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (f g q r : SparsePolyZZ) (m : Int)
    (hrun : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      f g m = .ok (q, r)) (hr : 0 < r.size) :
    get_deg r < get_deg g := by
  have hinactive :=
    __upoly_divmod_mod_raw_ir_remainder_inactive_of_run termination
      f g q r m hrun
  by_contra hnot
  have hnotInt : ¬(get_deg r).toInt < (get_deg g).toInt := by
    simpa only [Int64.lt_iff_toInt_lt] using hnot
  have hgeInt : (get_deg g).toInt ≤ (get_deg r).toInt :=
    le_of_not_gt hnotInt
  have hge : get_deg r ≥ get_deg g := by
    simpa only [Int64.le_iff_toInt_le] using hgeInt
  apply hinactive
  simp only [Bool.and_eq_true]
  exact ⟨by simp [Array.isEmpty, Nat.ne_of_gt hr], decide_eq_true hge⟩

/-- Every concrete term returned in the generated modular remainder lies
strictly below the divisor's physical head.  This combines the actual loop
stop with canonical sparse ordering and exact signed machine-degree reads. -/
theorem __upoly_divmod_mod_raw_ir_remainder_terms_below_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (f g q r : SparsePolyZZ) (m : Int)
    (hrun : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      f g m = .ok (q, r))
    (hg : 0 < g.size) (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hrCanonical : StrictPolynomialMod.SparsePolyZZCanonical r)
    (hrDegrees : DegreesBound r) :
    ∀ term ∈ r.toList, term.1.deg < g[0]!.1.deg := by
  intro term hterm
  have hr : 0 < r.size := by
    have hlength : 0 < r.toList.length := List.length_pos_iff.mpr
      (List.ne_nil_of_mem hterm)
    simpa using hlength
  have hrHeadMem : r[0]! ∈ r.toList := by
    rw [getElem!_pos r 0 hr]
    exact Array.getElem_mem_toList hr
  have hrDegree : r[0]!.1.deg < 2 ^ 63 := hrDegrees r[0]! hrHeadMem
  have hgetLt :=
    __upoly_divmod_mod_raw_ir_remainder_get_deg_lt_of_run termination
      f g q r m hrun hr
  have hheadLt : r[0]!.1.deg < g[0]!.1.deg := by
    have hgetLtInt : (get_deg r).toInt < (get_deg g).toInt := by
      simpa only [Int64.lt_iff_toInt_lt] using hgetLt
    rw [get_deg_toInt_eq_head r hr hrDegree,
      get_deg_toInt_eq_head g hg hgDegree] at hgetLtInt
    exact_mod_cast hgetLtInt
  exact lt_of_le_of_lt
    (canonical_cursor_degree_le r 0 hr hrCanonical term (by
      simpa using hterm)) hheadLt

/-- The concrete generated `__upoly_mod_coeff` call always succeeds and
preserves the decoded polynomial modulo the requested modulus. -/
theorem __upoly_mod_coeff_raw_ir_refines (f : SparsePolyZZ) (m : Nat) :
    ∃ output,
      Generated.StrictHensel.__upoly_mod_coeff_raw_ir f (m : Int) =
        .ok output ∧
      toPolyMod m output = toPolyMod m f := by
  let output := f.filterMap fun term =>
    let coefficient := ZZ.fdiv_r term.snd term.snd (m : Int)
    if coefficient != 0 then some (term.fst, coefficient) else none
  refine ⟨output, rfl, ?_⟩
  unfold toPolyMod output
  simp only [SparsePolyZZ.toPoly, Array.toList_filterMap]
  induction f.toList with
  | nil => simp
  | cons term terms ih =>
      have ihtail := ih
      simp only [ZZ.fdiv_r, bne_iff_ne, ne_eq] at ihtail
      rw [show (fun x : UMonomial × Int =>
          if ¬x.2.fmod (m : Int) = 0 then
            some (x.1, x.2.fmod (m : Int)) else none) =
          (fun x => if x.2.fmod (m : Int) = 0 then none
            else some (x.1, x.2.fmod (m : Int))) by
            funext x
            simp [ite_not]] at ihtail
      have hcast : ((Int.fmod term.2 (m : Int) : Int) : ZMod m) =
          (term.2 : ZMod m) := intCast_fmod_natCast m term.2
      by_cases hz : Int.fmod term.2 (m : Int) = 0
      · have htermzero : (term.2 : ZMod m) = 0 := by
          rw [← hcast, hz]
          simp
        simp [ZZ.fdiv_r, hz, htermzero, ihtail]
      · simp [ZZ.fdiv_r, hz, hcast, ihtail]

/-- Reducing coefficients modulo a stronger modulus also preserves the
represented polynomial at every divisor modulus.  In particular, the `m²`
stores performed by `__hensel_step` preserve all four fields modulo `m`. -/
theorem __upoly_mod_coeff_raw_ir_preserves_divisor
    {smaller larger : Nat} (hdiv : smaller ∣ larger)
    (f : SparsePolyZZ) :
    ∃ output,
      Generated.StrictHensel.__upoly_mod_coeff_raw_ir f (larger : Int) =
        .ok output ∧
      toPolyMod smaller output = toPolyMod smaller f := by
  rcases __upoly_mod_coeff_raw_ir_refines f larger with
    ⟨output, hrun, hsem⟩
  refine ⟨output, hrun, ?_⟩
  have projected := congrArg
    (Polynomial.map (ZMod.castHom hdiv (ZMod smaller))) hsem
  rw [map_toPolyMod_of_dvd hdiv, map_toPolyMod_of_dvd hdiv] at projected
  exact projected

theorem __upoly_mod_coeff_raw_ir_refines_of_run
    (f output : SparsePolyZZ) (m : Nat)
    (hrun : Generated.StrictHensel.__upoly_mod_coeff_raw_ir f (m : Int) =
      .ok output) :
    toPolyMod m output = toPolyMod m f := by
  rcases __upoly_mod_coeff_raw_ir_refines f m with
    ⟨actual, hactual, hsemantic⟩
  rw [hrun] at hactual
  cases hactual
  exact hsemantic

theorem __upoly_mod_coeff_raw_ir_preserves_divisor_of_run
    {smaller larger : Nat} (hdiv : smaller ∣ larger)
    (f output : SparsePolyZZ)
    (hrun : Generated.StrictHensel.__upoly_mod_coeff_raw_ir f
      (larger : Int) = .ok output) :
    toPolyMod smaller output = toPolyMod smaller f := by
  rcases __upoly_mod_coeff_raw_ir_preserves_divisor hdiv f with
    ⟨actual, hactual, hsemantic⟩
  rw [hrun] at hactual
  cases hactual
  exact hsemantic

/-- A valid divisor and successful concrete GMP inverse make the strict
generated modular long-division entry execute to the unique result obtained
from its exact finite source trace. -/
theorem __upoly_divmod_mod_raw_ir_terminates
    (termination : Generated.StrictHensel.DivmodTermination)
    (f g : SparsePolyZZ) (m : ZZ)
    (hg : g.isEmpty = false)
    (hvalid : termination.inputValid g
      (Generated.StrictHensel.modCoeffOutput f m))
    (hinvert : (ZZ.invert 0 g[0]!.2 m).1 = true) :
    ∃ q r,
      Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination f g m =
        .ok (q, r) := by
  let reduced := Generated.StrictHensel.modCoeffOutput f m
  let output := Generated.StrictHensel.divmodLoop g
    (ZZ.invert 0 g[0]!.2 m).2 m
      (termination.trace f g reduced m (by rfl) hvalid)
  refine ⟨output.1, output.2, ?_⟩
  simp [Generated.StrictHensel.__upoly_divmod_mod_raw_ir, hg, hvalid, hinvert,
    Generated.StrictHensel.__upoly_mod_coeff_raw_ir, reduced, output]

/-- Full semantic refinement of the generated C++ modular long-division
entry.  The returned concrete arrays satisfy the quotient/remainder equation;
execution is the exact finite trace and not an L2 division call. -/
theorem __upoly_divmod_mod_raw_ir_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (f g : SparsePolyZZ) (m : Nat)
    (hg : 0 < g.size) (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hgHead : HeadDominates g) (hfBound : DegreesBound f)
    (hvalid : termination.inputValid g
      (Generated.StrictHensel.modCoeffOutput f (m : Int)))
    (hinvert : (ZZ.invert 0 g[0]!.2 (m : Int)).1 = true) :
    ∃ q r,
      Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination f g
          (m : Int) = .ok (q, r) ∧
      toPolyMod m r + toPolyMod m q * toPolyMod m g = toPolyMod m f := by
  let reduced := Generated.StrictHensel.modCoeffOutput f (m : Int)
  let trace := termination.trace f g reduced (m : Int) (by rfl) hvalid
  let output := Generated.StrictHensel.divmodLoop g
    (ZZ.invert 0 g[0]!.2 (m : Int)).2 (m : Int) trace
  have hgFalse : g.isEmpty = false := by
    simpa [Array.isEmpty_iff] using (show g ≠ #[] by
      intro hempty
      subst g
      simp at hg)
  have hrun :
      Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination f g
          (m : Int) = .ok (output.1, output.2) := by
    simp [Generated.StrictHensel.__upoly_divmod_mod_raw_ir, hgFalse,
      hvalid, hinvert, Generated.StrictHensel.__upoly_mod_coeff_raw_ir,
      reduced, trace, output]
  have hpreserve := divmodLoop_preserves_of_bounds m g hg hgDegree hgHead
    hinvert trace (modCoeffOutput_degreesBound f (m : Int) hfBound)
  have hmod : toPolyMod m reduced = toPolyMod m f := by
    obtain ⟨modOutput, hmodRun, hmodPoly⟩ :=
      __upoly_mod_coeff_raw_ir_refines f m
    have : modOutput = reduced := by
      simpa [Generated.StrictHensel.__upoly_mod_coeff_raw_ir, reduced] using
        hmodRun.symm
    subst modOutput
    exact hmodPoly
  refine ⟨output.1, output.2, hrun, ?_⟩
  simpa [output, trace, hmod] using hpreserve

/-- Explicit-output form of modular long-division refinement. -/
theorem __upoly_divmod_mod_raw_ir_refines_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (f g q r : SparsePolyZZ) (m : Nat)
    (hg : 0 < g.size) (hgDegree : g[0]!.1.deg < 2 ^ 63)
    (hgHead : HeadDominates g) (hfBound : DegreesBound f)
    (hinvert : (ZZ.invert 0 g[0]!.2 (m : Int)).1 = true)
    (hrun : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      f g (m : Int) = .ok (q, r)) :
    toPolyMod m r + toPolyMod m q * toPolyMod m g = toPolyMod m f := by
  have hvalid : termination.inputValid g
      (Generated.StrictHensel.modCoeffOutput f (m : Int)) := by
    simp only [Generated.StrictHensel.__upoly_divmod_mod_raw_ir,
      Generated.StrictHensel.__upoly_mod_coeff_raw_ir] at hrun
    split at hrun <;> try contradiction
    split at hrun <;> try contradiction
    next h => exact h
  rcases __upoly_divmod_mod_raw_ir_refines termination f g m hg hgDegree
      hgHead hfBound hvalid hinvert with
    ⟨actualQ, actualR, hactual, hsemantic⟩
  rw [hrun] at hactual
  cases hactual
  exact hsemantic

/-- A successful generated modular-divmod call returns the remainder of its
actual finite trace.  Canonicality follows from that trace, not from a
specification-level quotient/remainder oracle. -/
theorem __upoly_divmod_mod_raw_ir_remainder_canonical_of_run
    (termination : Generated.StrictHensel.DivmodTermination)
    (f g q r : SparsePolyZZ) (m : Int)
    (hf : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (hrun : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      f g m = .ok (q, r)) :
    StrictPolynomialMod.SparsePolyZZCanonical r := by
  have hgFalse : g.isEmpty = false := by
    simp only [Generated.StrictHensel.__upoly_divmod_mod_raw_ir,
      Generated.StrictHensel.__upoly_mod_coeff_raw_ir] at hrun
    split at hrun
    · contradiction
    · rename_i hnotEmpty
      exact Bool.eq_false_of_not_eq_true hnotEmpty
  have hvalid : termination.inputValid g
      (Generated.StrictHensel.modCoeffOutput f m) := by
    simp only [Generated.StrictHensel.__upoly_divmod_mod_raw_ir,
      Generated.StrictHensel.__upoly_mod_coeff_raw_ir] at hrun
    split at hrun <;> try contradiction
    split at hrun <;> try contradiction
    next h => exact h
  have hinvert : (ZZ.invert 0 g[0]!.2 m).1 = true := by
    by_contra hinvert
    have hinvertFalse : (ZZ.invert 0 g[0]!.2 m).1 = false :=
      Bool.eq_false_of_not_eq_true hinvert
    simp [Generated.StrictHensel.__upoly_divmod_mod_raw_ir, hgFalse,
      hvalid, Generated.StrictHensel.__upoly_mod_coeff_raw_ir,
      hinvertFalse] at hrun
  let reduced := Generated.StrictHensel.modCoeffOutput f m
  let trace := termination.trace f g reduced m (by rfl) hvalid
  let actual := Generated.StrictHensel.divmodLoop g
    (ZZ.invert 0 g[0]!.2 m).2 m trace
  have hactual :
      Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination f g m =
        .ok (actual.1, actual.2) := by
    simp [Generated.StrictHensel.__upoly_divmod_mod_raw_ir, hgFalse,
      hvalid, hinvert, Generated.StrictHensel.__upoly_mod_coeff_raw_ir,
      reduced, trace, actual]
  have hcanonical : StrictPolynomialMod.SparsePolyZZCanonical actual.2 := by
    exact Refinement.StrictHensel.Generated.StrictHensel.DivmodTrace.remainder_canonical
      trace
      (modCoeffOutput_canonical f m hf) hg
  rw [hrun] at hactual
  cases hactual
  exact hcanonical

/-- The generated divide/reduce/compact loop represents the exact coefficient
quotient modulo `m`; removing coefficients whose residues are zero does not
change the decoded `ZMod m` polynomial. -/
theorem divideThenReduceCoeffs_toPolyMod (f : SparsePolyZZ) (m : Nat) :
    toPolyMod m (Generated.StrictHensel.divideThenReduceCoeffs f (m : Int)) =
      toPolyMod m (Generated.StrictHensel.divideCoeffs f (m : Int)) := by
  unfold toPolyMod
  simp only [Generated.StrictHensel.divideThenReduceCoeffs,
    Generated.StrictHensel.divideCoeffs, SparsePolyZZ.toPoly,
    Array.toList_filterMap, Array.toList_map, List.map_map]
  induction f.toList with
  | nil => simp
  | cons term terms ih =>
      have ihtail := ih
      simp only [ZZ.fdiv_q, ZZ.fdiv_r, bne_iff_ne, ne_eq] at ihtail
      rw [show (fun x : UMonomial × Int =>
          if ¬(x.2.fdiv (m : Int)).fmod (m : Int) = 0 then
            some (x.1, (x.2.fdiv (m : Int)).fmod (m : Int)) else none) =
          (fun x => if (x.2.fdiv (m : Int)).fmod (m : Int) = 0 then
            none else some (x.1, (x.2.fdiv (m : Int)).fmod (m : Int))) by
            funext x
            simp [ite_not]] at ihtail
      let q := Int.fdiv term.2 (m : Int)
      have hcast : ((Int.fmod q (m : Int) : Int) : ZMod m) =
          (q : ZMod m) := intCast_fmod_natCast m q
      by_cases hz : Int.fmod q (m : Int) = 0
      · have hqzero : (q : ZMod m) = 0 := by
          rw [← hcast, hz]
          simp
        simp [ZZ.fdiv_q, ZZ.fdiv_r, q, hz, hqzero, ihtail]
      · simp [ZZ.fdiv_q, ZZ.fdiv_r, q, hz, hcast, ihtail]

end Refinement.StrictHensel
