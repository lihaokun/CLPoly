import CLPoly.Algorithm.Hensel
import CLPoly.Generated.StrictHensel
import CLPoly.Math.Bigint
import CLPoly.Refinement.Basic
import CLPoly.Refinement.PolynomialMod

/-! Modular interpretation, node invariants and shared array and tree relations. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

noncomputable def toPolyMod (m : Nat) (f : SparsePolyZZ) :
    Polynomial (ZMod m) :=
  Polynomial.map (Int.castRingHom (ZMod m)) (SparsePolyZZ.toPoly f)

/-- Every stored integer coefficient is the canonical nonnegative floor
remainder for a positive modulus. -/
def CoefficientsReduced (m : Nat) (f : SparsePolyZZ) : Prop :=
  ∀ term ∈ f.toList, 0 ≤ term.2 ∧ term.2 < (m : Int)

/-- L2 invariant represented by a concrete C++ Hensel tree node at modulus
`m`: its two factors multiply to the target and its stored coefficients form
a Bézout certificate. Both clauses decode arrays to mathematical
polynomials; they do not call model implementations of C++ operations. -/
def HenselNodeInvariant (f : SparsePolyZZ) (m : Nat)
    (node : HenselNode) : Prop :=
  toPolyMod m node.g * toPolyMod m node.h = toPolyMod m f ∧
  toPolyMod m node.s * toPolyMod m node.g +
      toPolyMod m node.t * toPolyMod m node.h = 1

/-- Precise L2 postcondition of the original C++ `__hensel_step` entry.
Besides establishing the factor and Bézout invariants at `m²`, all four
updated polynomials reduce to their concrete input values modulo `m`. -/
def HenselStepCorrect (f : SparsePolyZZ) (m : Nat)
    (input output : HenselNode) : Prop :=
  HenselNodeInvariant f (m ^ 2) output ∧
  toPolyMod m output.g = toPolyMod m input.g ∧
  toPolyMod m output.h = toPolyMod m input.h ∧
  toPolyMod m output.s = toPolyMod m input.s ∧
  toPolyMod m output.t = toPolyMod m input.t ∧
  StrictPolynomialMod.SparsePolyZZCanonical output.g ∧
  StrictPolynomialMod.SparsePolyZZCanonical output.h ∧
  (∀ head tail, input.h.toList = (head, 1) :: tail → 1 < m →
    ∃ suffix, output.h.toList = (head, 1) :: suffix) ∧
  CoefficientsReduced (m ^ 2) output.g

@[simp] theorem toPolyMod_empty (m : Nat) :
    toPolyMod m (#[] : SparsePolyZZ) = 0 := by
  simp [toPolyMod, SparsePolyZZ.toPoly]

@[simp] theorem toPolyMod_push (m : Nat) (f : SparsePolyZZ)
    (degree : Nat) (coefficient : Int) :
    toPolyMod m (f.push (UMonomial.mk degree, coefficient)) =
      toPolyMod m f + Polynomial.monomial degree (coefficient : ZMod m) := by
  simp [toPolyMod, SparsePolyZZ.toPoly]

/-- Exact semantic effect of the source helper which conditionally appends a
nonzero coefficient. -/
theorem pushNonzero_toPolyMod (m : Nat) (f : SparsePolyZZ)
    (degree : Nat) (coefficient : Int) :
    toPolyMod m (Generated.StrictHensel.pushNonzero f degree coefficient) =
      toPolyMod m f + Polynomial.monomial degree (coefficient : ZMod m) := by
  by_cases hzero : coefficient = 0
  · simp [Generated.StrictHensel.pushNonzero, hzero]
  · simp [Generated.StrictHensel.pushNonzero, hzero, toPolyMod_push]

/-- Polynomial represented by an arbitrary suffix of the concrete sparse
array.  Keeping this definition on lists lets the merge-loop invariant follow
the two source iterator indices exactly. -/
noncomputable def termsToPolyMod (m : Nat) (xs : List (UMonomial × Int)) :
    Polynomial (ZMod m) :=
  (xs.map fun term =>
    Polynomial.monomial term.1.deg (term.2 : ZMod m)).sum

theorem toPolyMod_eq_termsToPolyMod (m : Nat) (f : SparsePolyZZ) :
    toPolyMod m f = termsToPolyMod m f.toList := by
  unfold toPolyMod SparsePolyZZ.toPoly termsToPolyMod
  induction f.toList with
  | nil => simp
  | cons term terms ih => simp [ih]

/-- Decoding commutes with the canonical projection from a stronger modulus
to a divisor modulus.  This is the raw representation bridge needed to show
that every quadratic update still reduces to its input modulo `m`. -/
theorem map_toPolyMod_of_dvd {smaller larger : Nat}
    (hdiv : smaller ∣ larger) (f : SparsePolyZZ) :
    Polynomial.map (ZMod.castHom hdiv (ZMod smaller))
        (toPolyMod larger f) =
      toPolyMod smaller f := by
  unfold toPolyMod
  rw [Polynomial.map_map]
  congr 1
  ext coefficient
  simp [ZMod.castHom_apply, ZMod.cast_intCast hdiv]

/-- In `ZMod (m²)`, multiplying a coefficient that vanishes modulo `m` by
`m` gives zero.  This is the exact algebraic fact used by quadratic Hensel
correction; it does not appeal to the L2 Hensel implementation. -/
theorem zmod_scale_eq_zero_of_cast_eq_zero (m : Nat) (hm : 0 < m)
    (a : ZMod (m ^ 2))
    (ha : ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0))
      (ZMod m) a = 0) :
    (m : ZMod (m ^ 2)) * a = 0 := by
  haveI : NeZero (m ^ 2) := ⟨by positivity⟩
  simp only [ZMod.castHom_apply] at ha
  rw [ZMod.cast_eq_val, ZMod.natCast_eq_zero_iff] at ha
  obtain ⟨k, hk⟩ := ha
  have ha' : a = ((m * k : Nat) : ZMod (m ^ 2)) := by
    rw [← hk, ZMod.natCast_zmod_val]
  rw [ha']
  push_cast
  have hmm : (m : ZMod (m ^ 2)) * (m : ZMod (m ^ 2)) = 0 := by
    rw [← Nat.cast_mul, show m * m = m ^ 2 by ring]
    exact ZMod.natCast_self (m ^ 2)
  rw [← mul_assoc, hmm, zero_mul]

/-- Polynomial form of `zmod_scale_eq_zero_of_cast_eq_zero`. -/
theorem C_scale_mul_eq_zero_of_map_eq_zero (m : Nat) (hm : 0 < m)
    (p : Polynomial (ZMod (m ^ 2)))
    (hp : Polynomial.map
      (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m)) p = 0) :
    Polynomial.C (m : ZMod (m ^ 2)) * p = 0 := by
  ext degree
  rw [Polynomial.coeff_C_mul, Polynomial.coeff_zero]
  apply zmod_scale_eq_zero_of_cast_eq_zero m hm
  have hcoeff := congrArg (fun q => q.coeff degree) hp
  simpa [Polynomial.coeff_map] using hcoeff

/-- Algebraic core of the concrete factor-correction phase.  Every premise
is exactly one semantic fact supplied by a generated raw operation: the
integer error quotient, modular long division, and the `tau` construction.
There is no existentially selected correction polynomial. -/
theorem henselFactorCorrection_algebra
    (m : Nat) (hm : 0 < m)
    (F G H S T E Q R Tau : Polynomial (ZMod (m ^ 2)))
    (herror : F = G * H + Polynomial.C (m : ZMod (m ^ 2)) * E)
    (hbezout : Polynomial.map
      (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m))
      (S * G + T * H) = 1)
    (hdivmod : Polynomial.map
      (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m))
      (R + Q * H) =
      Polynomial.map
        (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m))
        (S * E))
    (htau : Polynomial.map
      (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m)) Tau =
      Polynomial.map
        (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m))
        (T * E + Q * G)) :
    (G + Polynomial.C (m : ZMod (m ^ 2)) * Tau) *
        (H + Polynomial.C (m : ZMod (m ^ 2)) * R) = F := by
  let π := ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m)
  let c : Polynomial (ZMod (m ^ 2)) :=
    Polynomial.C (m : ZMod (m ^ 2))
  have hcMap : Polynomial.map π c = 0 := by
    ext degree
    simp [π, c, ZMod.castHom_apply]
  have hcc : c * c = 0 :=
    C_scale_mul_eq_zero_of_map_eq_zero m hm c hcMap
  let delta := G * R + Tau * H - E
  have hdeltaMap : Polynomial.map π delta = 0 := by
    simp only [delta, Polynomial.map_sub, Polynomial.map_add,
      Polynomial.map_mul]
    have hbezout' :
        Polynomial.map π S * Polynomial.map π G +
            Polynomial.map π T * Polynomial.map π H = 1 := by
      simpa [π, Polynomial.map_add, Polynomial.map_mul] using hbezout
    have hdivmod' :
        Polynomial.map π R + Polynomial.map π Q * Polynomial.map π H =
          Polynomial.map π S * Polynomial.map π E := by
      simpa [π, Polynomial.map_add, Polynomial.map_mul] using hdivmod
    have htau' : Polynomial.map π Tau =
        Polynomial.map π T * Polynomial.map π E +
          Polynomial.map π Q * Polynomial.map π G := by
      simpa [π, Polynomial.map_add, Polynomial.map_mul] using htau
    rw [htau']
    calc
      Polynomial.map π G * Polynomial.map π R +
            (Polynomial.map π T * Polynomial.map π E +
              Polynomial.map π Q * Polynomial.map π G) *
              Polynomial.map π H - Polynomial.map π E =
          Polynomial.map π G *
              (Polynomial.map π R +
                Polynomial.map π Q * Polynomial.map π H) +
            Polynomial.map π T * Polynomial.map π H *
              Polynomial.map π E - Polynomial.map π E := by ring
      _ = (Polynomial.map π S * Polynomial.map π G +
              Polynomial.map π T * Polynomial.map π H - 1) *
            Polynomial.map π E := by rw [hdivmod']; ring
      _ = 0 := by rw [hbezout']; simp
  have hcdelta : c * delta = 0 :=
    C_scale_mul_eq_zero_of_map_eq_zero m hm delta hdeltaMap
  change (G + c * Tau) * (H + c * R) = F
  calc
    (G + c * Tau) * (H + c * R) =
        G * H + c * delta + c * E + (c * c) * (Tau * R) := by
          simp only [delta]
          ring
    _ = G * H + c * E := by rw [hcdelta, hcc]; simp
    _ = F := herror.symm

/-- Algebraic core of the second generated phase.  It lifts the stored
Bezout identity from `m` to `m²` using exactly the correction returned by the
second concrete modular divmod. -/
theorem henselBezoutCorrection_algebra
    (m : Nat) (hm : 0 < m)
    (G H S T E Q R Tau : Polynomial (ZMod (m ^ 2)))
    (herror : (1 : Polynomial (ZMod (m ^ 2))) =
      S * G + T * H + Polynomial.C (m : ZMod (m ^ 2)) * E)
    (hbezout : Polynomial.map
      (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m))
      (S * G + T * H) = 1)
    (hdivmod : Polynomial.map
      (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m))
      (R + Q * H) =
      Polynomial.map
        (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m))
        (S * E))
    (htau : Polynomial.map
      (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m)) Tau =
      Polynomial.map
        (ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m))
        (T * E + Q * G)) :
    (S + Polynomial.C (m : ZMod (m ^ 2)) * R) * G +
      (T + Polynomial.C (m : ZMod (m ^ 2)) * Tau) * H = 1 := by
  let π := ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m)
  let c : Polynomial (ZMod (m ^ 2)) :=
    Polynomial.C (m : ZMod (m ^ 2))
  let delta := R * G + Tau * H - E
  have hdeltaMap : Polynomial.map π delta = 0 := by
    simp only [delta, Polynomial.map_sub, Polynomial.map_add,
      Polynomial.map_mul]
    have hbezout' :
        Polynomial.map π S * Polynomial.map π G +
            Polynomial.map π T * Polynomial.map π H = 1 := by
      simpa [π, Polynomial.map_add, Polynomial.map_mul] using hbezout
    have hdivmod' :
        Polynomial.map π R + Polynomial.map π Q * Polynomial.map π H =
          Polynomial.map π S * Polynomial.map π E := by
      simpa [π, Polynomial.map_add, Polynomial.map_mul] using hdivmod
    have htau' : Polynomial.map π Tau =
        Polynomial.map π T * Polynomial.map π E +
          Polynomial.map π Q * Polynomial.map π G := by
      simpa [π, Polynomial.map_add, Polynomial.map_mul] using htau
    rw [htau']
    calc
      Polynomial.map π R * Polynomial.map π G +
            (Polynomial.map π T * Polynomial.map π E +
              Polynomial.map π Q * Polynomial.map π G) *
              Polynomial.map π H - Polynomial.map π E =
          Polynomial.map π G *
              (Polynomial.map π R +
                Polynomial.map π Q * Polynomial.map π H) +
            Polynomial.map π T * Polynomial.map π H *
              Polynomial.map π E - Polynomial.map π E := by ring
      _ = (Polynomial.map π S * Polynomial.map π G +
              Polynomial.map π T * Polynomial.map π H - 1) *
            Polynomial.map π E := by rw [hdivmod']; ring
      _ = 0 := by rw [hbezout']; simp
  have hcdelta : c * delta = 0 :=
    C_scale_mul_eq_zero_of_map_eq_zero m hm delta hdeltaMap
  change (S + c * R) * G + (T + c * Tau) * H = 1
  calc
    (S + c * R) * G + (T + c * Tau) * H =
        S * G + T * H + c * E + c * delta := by
          simp only [delta]
          ring
    _ = S * G + T * H + c * E := by rw [hcdelta, add_zero]
    _ = 1 := herror.symm

def liftChildMatches (field : Int32) :
    Option Generated.StrictHensel.HenselLiftTree → Prop
  | none => field = -1
  | some child => field.toInt = child.rootIndex

/-- The exact generated Hensel step updates only `g`, `h`, `s`, and `t`.
Consequently every successful raw execution preserves the two source child
indices and leaf interval fields. -/
theorem __hensel_step_raw_ir_preserves_topology
    (ops : Generated.StrictHensel.HenselStepRawOps)
    (node output : HenselNode) (f : SparsePolyZZ) (m : ZZ)
    (hrun : Generated.StrictHensel.__hensel_step_raw_ir ops node f m =
      .ok output) :
    output.left = node.left ∧ output.right = node.right ∧
      output.leaf_start = node.leaf_start ∧ output.leaf_end = node.leaf_end := by
  have bind_ok {α β : Type} {value : Except RawFault α}
      {next : α → Except RawFault β} {result : β}
      (h : value >>= next = .ok result) :
      ∃ intermediate, value = .ok intermediate ∧
        next intermediate = .ok result := by
    cases value with
    | error fault =>
        change (.error fault : Except RawFault β) = .ok result at h
        contradiction
    | ok intermediate => exact ⟨intermediate, rfl, h⟩
  rw [Generated.StrictHensel.__hensel_step_raw_ir] at hrun
  rcases bind_ok hrun with ⟨factorNode, hfactor, hbezout⟩
  have hfactorTopology :
      factorNode.left = node.left ∧ factorNode.right = node.right ∧
      factorNode.leaf_start = node.leaf_start ∧
      factorNode.leaf_end = node.leaf_end := by
    simp only [Generated.StrictHensel.__hensel_step_factor_phase_raw_ir,
      bind, Except.bind] at hfactor
    repeat' split at hfactor <;> simp_all
    injection hfactor with hfactorEq
    subst factorNode
    simp
  have hbezoutTopology :
      output.left = factorNode.left ∧ output.right = factorNode.right ∧
      output.leaf_start = factorNode.leaf_start ∧
      output.leaf_end = factorNode.leaf_end := by
    simp only [Generated.StrictHensel.__hensel_step_bezout_phase_raw_ir,
      bind, Except.bind] at hbezout
    repeat' split at hbezout <;> simp_all
    injection hbezout with hbezoutEq
    subst output
    simp
  exact ⟨hbezoutTopology.1.trans hfactorTopology.1,
    hbezoutTopology.2.1.trans hfactorTopology.2.1,
    hbezoutTopology.2.2.1.trans hfactorTopology.2.2.1,
    hbezoutTopology.2.2.2.trans hfactorTopology.2.2.2⟩

def HenselNodeTopologyEq (left right : HenselNode) : Prop :=
  left.left = right.left ∧ left.right = right.right ∧
    left.leaf_start = right.leaf_start ∧ left.leaf_end = right.leaf_end

def HenselArrayTopologyEq
    (left right : Array HenselNode) : Prop :=
  left.size = right.size ∧
    ∀ index (hleft : index < left.size) (hright : index < right.size),
      HenselNodeTopologyEq left[index] right[index]

theorem HenselNodeTopologyEq.refl (node : HenselNode) :
    HenselNodeTopologyEq node node := by
  simp [HenselNodeTopologyEq]

theorem HenselNodeTopologyEq.of_eq {left right : HenselNode}
    (h : left = right) : HenselNodeTopologyEq left right := by
  subst right
  exact .refl _

theorem HenselNodeTopologyEq.trans {first second third : HenselNode}
    (hfirst : HenselNodeTopologyEq first second)
    (hsecond : HenselNodeTopologyEq second third) :
    HenselNodeTopologyEq first third := by
  simp only [HenselNodeTopologyEq] at hfirst hsecond ⊢
  exact ⟨hfirst.1.trans hsecond.1,
    hfirst.2.1.trans hsecond.2.1,
    hfirst.2.2.1.trans hsecond.2.2.1,
    hfirst.2.2.2.trans hsecond.2.2.2⟩

theorem HenselNodeTopologyEq.symm {left right : HenselNode}
    (h : HenselNodeTopologyEq left right) :
    HenselNodeTopologyEq right left := by
  simp only [HenselNodeTopologyEq] at h ⊢
  exact ⟨h.1.symm, h.2.1.symm, h.2.2.1.symm, h.2.2.2.symm⟩

theorem HenselArrayTopologyEq.refl (nodes : Array HenselNode) :
    HenselArrayTopologyEq nodes nodes := by
  exact ⟨rfl, fun index hleft hright => .refl _⟩

theorem HenselArrayTopologyEq.trans {first second third : Array HenselNode}
    (hfirst : HenselArrayTopologyEq first second)
    (hsecond : HenselArrayTopologyEq second third) :
    HenselArrayTopologyEq first third := by
  refine ⟨hfirst.1.trans hsecond.1, ?_⟩
  intro index hfirstIndex hthirdIndex
  have hsecondIndex : index < second.size := by simpa [← hfirst.1]
  exact (hfirst.2 index hfirstIndex hsecondIndex).trans
    (hsecond.2 index hsecondIndex hthirdIndex)

theorem henselArrayTopologyEq_set
    (nodes : Array HenselNode) (index : Nat) (value : HenselNode)
    (hindex : index < nodes.size)
    (hvalue : HenselNodeTopologyEq nodes[index]! value) :
    HenselArrayTopologyEq nodes (nodes.set! index value) := by
  refine ⟨by simp, ?_⟩
  intro other hbefore hafter
  by_cases heq : other = index
  · subst other
    simpa [Array.getElem_set, hindex] using hvalue
  · simpa only [Array.set!_eq_setIfInBounds, Array.setIfInBounds_def,
      dif_pos hindex, Array.getElem_set_ne hindex hbefore (Ne.symm heq)] using
      HenselNodeTopologyEq.refl nodes[other]

/-- Algebraic fields of `after` reduce to the corresponding fields of
`before` modulo `m`.  Pointer/topology fields are deliberately excluded: they
are tracked independently by `HenselNodeTopologyEq`. -/
def HenselNodeReduces (m : Nat) (before after : HenselNode) : Prop :=
  toPolyMod m after.g = toPolyMod m before.g ∧
  toPolyMod m after.h = toPolyMod m before.h ∧
  toPolyMod m after.s = toPolyMod m before.s ∧
  toPolyMod m after.t = toPolyMod m before.t

def HenselArrayReduces (m : Nat)
    (before after : Array HenselNode) : Prop :=
  before.size = after.size ∧
  ∀ index (hbefore : index < before.size) (hafter : index < after.size),
    HenselNodeReduces m before[index] after[index]

/-- Representation invariant for the two factor fields stored at a concrete
C++ Hensel node. -/
def HenselNodeCanonical (node : HenselNode) : Prop :=
  StrictPolynomialMod.SparsePolyZZCanonical node.g ∧
  StrictPolynomialMod.SparsePolyZZCanonical node.h

/-- Every allocated node in the concrete Hensel array stores canonical sparse
factor fields. -/
def HenselArrayCanonical (nodes : Array HenselNode) : Prop :=
  ∀ index (hindex : index < nodes.size), HenselNodeCanonical nodes[index]

/-- A physical sparse factor is monic when coefficient one is stored at its
first array position.  This representation-level property is intentionally
stronger than mathematical monicity of its decoded polynomial. -/
def HasPhysicalOneHead (factor : SparsePolyZZ) : Prop :=
  ∃ head tail, factor.toList = (head, 1) :: tail

private theorem henselSparseZZTail_coeff_zero_above
    (degree : Nat) (terms : List (UMonomial × Int))
    (hbelow : ∀ term ∈ terms, term.1.deg < degree) :
    ((terms.map fun term =>
      Polynomial.monomial term.1.deg term.2).sum).coeff degree = 0 := by
  induction terms with
  | nil => simp
  | cons term terms ih =>
      have hterm := hbelow term (by simp)
      have htail : ∀ item ∈ terms, item.1.deg < degree := by
        intro item hitem
        exact hbelow item (by simp [hitem])
      simp [Polynomial.coeff_monomial, ne_of_lt hterm, ih htail]

private theorem henselSparseZZ_chain_head_gt_all
    (head : UMonomial × Int) (rest : List (UMonomial × Int))
    (hchain : List.IsChain
      (fun a b : UMonomial × Int => a.1.deg > b.1.deg) (head :: rest)) :
    ∀ item ∈ rest, item.1.deg < head.1.deg := by
  induction rest generalizing head with
  | nil => simp
  | cons next rest ih =>
      rw [List.isChain_cons_cons] at hchain
      intro item hitem
      rcases List.mem_cons.mp hitem with rfl | htail
      · exact hchain.1
      · exact Nat.lt_trans (ih next hchain.2 item htail) hchain.1

/-- The first stored coefficient of a nonempty canonical sparse integer
factor is its mathematical leading coefficient. -/
theorem henselSparsePolyZZ_leadingCoeff_eq_head (poly : SparsePolyZZ)
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical poly)
    (hnonempty : 0 < poly.size) :
    (SparsePolyZZ.toPoly poly).leadingCoeff = poly[0].2 := by
  have hlistNonempty : poly.toList ≠ [] := by
    intro hempty
    have hlength := congrArg List.length hempty
    have hsizeZero : poly.size = 0 := by simpa using hlength
    omega
  obtain ⟨head, rest, hlist⟩ := List.exists_cons_of_ne_nil hlistNonempty
  have hheadEq : head = poly[0] := by
    have hget := Array.getElem_toList hnonempty
    simpa [hlist] using hget
  have hheadMem : head ∈ poly.toList := by simp [hlist]
  have hheadNonzero : head.2 ≠ 0 := hcanonical.2 head hheadMem
  have hchain : List.IsChain
      (fun a b : UMonomial × Int => a.1.deg > b.1.deg)
      (head :: rest) := by
    simpa [hlist] using hcanonical.1
  have hrestLt : ∀ item ∈ rest, item.1.deg < head.1.deg :=
    henselSparseZZ_chain_head_gt_all head rest hchain
  have hrestDegree :
      ((rest.map fun term =>
        Polynomial.monomial term.1.deg term.2).sum).degree < head.1.deg := by
    rw [Polynomial.degree_lt_iff_coeff_zero]
    intro degree hdegree
    apply henselSparseZZTail_coeff_zero_above
    intro item hitem
    exact Nat.lt_of_lt_of_le (hrestLt item hitem) hdegree
  have hheadDegree :
      (Polynomial.monomial head.1.deg head.2).degree = head.1.deg :=
    Polynomial.degree_monomial _ hheadNonzero
  have hdegree : (SparsePolyZZ.toPoly poly).degree = head.1.deg := by
    unfold SparsePolyZZ.toPoly
    rw [hlist, List.map_cons, List.sum_cons,
      Polynomial.degree_add_eq_left_of_degree_lt (by
        simpa [hheadDegree] using hrestDegree), hheadDegree]
  have hnatDegree : (SparsePolyZZ.toPoly poly).natDegree = head.1.deg :=
    Polynomial.natDegree_eq_of_degree_eq_some hdegree
  rw [Polynomial.leadingCoeff, hnatDegree]
  unfold SparsePolyZZ.toPoly
  rw [hlist, List.map_cons, List.sum_cons, Polynomial.coeff_add,
    Polynomial.coeff_monomial, if_pos rfl,
    henselSparseZZTail_coeff_zero_above head.1.deg rest hrestLt, add_zero,
    hheadEq]

theorem HasPhysicalOneHead.toPoly_monic
    {factor : SparsePolyZZ}
    (hhead : HasPhysicalOneHead factor)
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical factor) :
    (SparsePolyZZ.toPoly factor).Monic := by
  rcases hhead with ⟨head, tail, hlist⟩
  have hsize : 0 < factor.size := by
    have hlength := congrArg List.length hlist
    have hsizeEq : factor.size = tail.length + 1 := by simpa using hlength
    omega
  have hfirst : factor[0].2 = 1 := by
    have hget := Array.getElem_toList hsize
    simpa [hlist] using (congrArg Prod.snd hget).symm
  rw [Polynomial.Monic,
    henselSparsePolyZZ_leadingCoeff_eq_head factor hcanonical hsize,
    hfirst]

theorem HasPhysicalOneHead.toPolyMod_monic
    {m : Nat} {factor : SparsePolyZZ}
    (hhead : HasPhysicalOneHead factor)
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical factor) :
    (toPolyMod m factor).Monic := by
  exact (hhead.toPoly_monic hcanonical).map (Int.castRingHom (ZMod m))

/-- A canonical, fully reduced concrete factor whose decoded modular
polynomial is monic must literally store coefficient one at its head. -/
theorem hasPhysicalOneHead_of_reduced_monic
    {m : Nat} {factor : SparsePolyZZ} (hm : 1 < m)
    (hcanonical : StrictPolynomialMod.SparsePolyZZCanonical factor)
    (hreduced : CoefficientsReduced m factor)
    (hmonic : (toPolyMod m factor).Monic) :
    HasPhysicalOneHead factor := by
  letI : Fact (1 < m) := ⟨hm⟩
  letI : NeZero m := ⟨by omega⟩
  have hsize : 0 < factor.size := by
    by_contra hnot
    have hzero : factor.size = 0 := by omega
    have hempty : factor = #[] := Array.size_eq_zero_iff.mp hzero
    subst factor
    exact hmonic.ne_zero (toPolyMod_empty m)
  have hheadMem : factor[0] ∈ factor.toList :=
    Array.getElem_mem_toList hsize
  have hheadBounds := hreduced factor[0] hheadMem
  have hheadNonzeroInt : factor[0].2 ≠ 0 :=
    hcanonical.2 factor[0] hheadMem
  have hheadCastNonzero : (factor[0].2 : ZMod m) ≠ 0 := by
    intro hzero
    have hdvd : (m : Int) ∣ factor[0].2 :=
      (ZMod.intCast_zmod_eq_zero_iff_dvd factor[0].2 m).mp hzero
    have hemodZero := Int.emod_eq_zero_of_dvd hdvd
    have hemodSelf : factor[0].2 % (m : Int) = factor[0].2 :=
      Int.emod_eq_of_lt hheadBounds.1 hheadBounds.2
    exact hheadNonzeroInt (by omega)
  have hleadingMap : (toPolyMod m factor).leadingCoeff =
      (factor[0].2 : ZMod m) := by
    unfold toPolyMod
    rw [Polynomial.leadingCoeff_map_of_leadingCoeff_ne_zero]
    · rw [henselSparsePolyZZ_leadingCoeff_eq_head factor hcanonical hsize]
      rfl
    · rw [henselSparsePolyZZ_leadingCoeff_eq_head factor hcanonical hsize]
      exact hheadCastNonzero
  have hcast : (factor[0].2 : ZMod m) = ((1 : Int) : ZMod m) := by
    rw [← hleadingMap]
    simpa using hmonic.leadingCoeff
  rw [ZMod.intCast_eq_intCast_iff] at hcast
  have hdvdDifference : (m : Int) ∣ factor[0].2 - 1 := by
    have : (m : Int) ∣ 1 - factor[0].2 := Int.modEq_iff_dvd.mp hcast
    simpa only [neg_sub] using dvd_neg.mpr this
  have hemodEq : factor[0].2 % (m : Int) = (1 : Int) % (m : Int) := by
    rw [Int.emod_eq_emod_iff_emod_sub_eq_zero]
    exact Int.emod_eq_zero_of_dvd hdvdDifference
  have hheadOne : factor[0].2 = 1 := by
    rw [Int.emod_eq_of_lt hheadBounds.1 hheadBounds.2,
      Int.emod_eq_of_lt (by omega) (by omega)] at hemodEq
    exact hemodEq
  have hheadList : factor.toList.head? = some factor[0] := by
    rw [List.head?_eq_getElem?, Array.getElem?_toList,
      Array.getElem?_eq_getElem hsize]
  rcases List.head?_eq_some_iff.mp hheadList with ⟨tail, htail⟩
  have hpair : factor[0] = (factor[0].1, 1) := by
    apply Prod.ext
    · rfl
    · exact hheadOne
  rw [hpair] at htail
  exact ⟨factor[0].1, tail, htail⟩

/-- A real generated Hensel step preserves physical monicity of `g` whenever
the concrete target and the input `h` are physically monic.  The proof uses
the step's actual product equation and actual reduced output coefficients. -/
theorem HenselStepCorrect.gOneHead_of_target
    {f : SparsePolyZZ} {m : Nat} {input output : HenselNode}
    (hcorrect : HenselStepCorrect f m input output) (hm : 1 < m)
    (hfCanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hfHead : HasPhysicalOneHead f)
    (hinputH : HasPhysicalOneHead input.h) :
    HasPhysicalOneHead output.g := by
  have houtputH : HasPhysicalOneHead output.h := by
    rcases hinputH with ⟨head, tail, htail⟩
    rcases hcorrect.2.2.2.2.2.2.2.1 head tail htail hm with
      ⟨suffix, hsuffix⟩
    exact ⟨head, suffix, hsuffix⟩
  have hfMonic := hfHead.toPolyMod_monic hfCanonical (m := m ^ 2)
  have hhMonic := houtputH.toPolyMod_monic
    hcorrect.2.2.2.2.2.2.1 (m := m ^ 2)
  have hgMonic : (toPolyMod (m ^ 2) output.g).Monic := by
    rw [Polynomial.Monic]
    calc
      (toPolyMod (m ^ 2) output.g).leadingCoeff =
          (toPolyMod (m ^ 2) output.g *
            toPolyMod (m ^ 2) output.h).leadingCoeff :=
        (Polynomial.leadingCoeff_mul_monic hhMonic).symm
      _ = (toPolyMod (m ^ 2) f).leadingCoeff := by
        rw [hcorrect.1.1]
      _ = 1 := hfMonic.leadingCoeff
  exact hasPhysicalOneHead_of_reduced_monic (by nlinarith)
    hcorrect.2.2.2.2.2.1 hcorrect.2.2.2.2.2.2.2.2 hgMonic

/-- Representation result of one actual Hensel step for a concrete tree
interval.  The right factor is always physically monic; the left factor is
physically monic exactly away from the distinguished first interval. -/
theorem HenselStepCorrect.intervalPhysicalHeads
    {target : SparsePolyZZ} {m start : Nat} {input output : HenselNode}
    (hcorrect : HenselStepCorrect target m input output)
    (hm : 1 < m)
    (htargetCanonical : 0 < start →
      StrictPolynomialMod.SparsePolyZZCanonical target)
    (htargetHead : 0 < start → HasPhysicalOneHead target)
    (hinputH : HasPhysicalOneHead input.h) :
    (0 < start → HasPhysicalOneHead output.g) ∧
      HasPhysicalOneHead output.h := by
  constructor
  · intro hstart
    exact hcorrect.gOneHead_of_target hm (htargetCanonical hstart)
      (htargetHead hstart) hinputH
  · rcases hinputH with ⟨head, tail, hhead⟩
    rcases hcorrect.2.2.2.2.2.2.2.1 head tail hhead hm with
      ⟨suffix, hsuffix⟩
    exact ⟨head, suffix, hsuffix⟩

def HenselArrayHOneHead (nodes : Array HenselNode) : Prop :=
  ∀ index (hindex : index < nodes.size), HasPhysicalOneHead nodes[index].h

theorem henselArrayHOneHead_set
    (nodes : Array HenselNode) (index : Nat) (value : HenselNode)
    (hindex : index < nodes.size) (hnodes : HenselArrayHOneHead nodes)
    (hvalue : HasPhysicalOneHead value.h) :
    HenselArrayHOneHead (nodes.set! index value) := by
  intro other hother
  have hotherBefore : other < nodes.size := by simpa using hother
  by_cases heq : other = index
  · subst other
    simpa [Array.getElem_set, hindex] using hvalue
  · simpa only [Array.set!_eq_setIfInBounds, Array.setIfInBounds_def,
      dif_pos hindex,
      Array.getElem_set_ne hindex hotherBefore (Ne.symm heq)] using
      hnodes other hotherBefore

theorem henselArrayCanonical_set
    (nodes : Array HenselNode) (index : Nat) (value : HenselNode)
    (hindex : index < nodes.size) (hnodes : HenselArrayCanonical nodes)
    (hvalue : HenselNodeCanonical value) :
    HenselArrayCanonical (nodes.set! index value) := by
  intro other hother
  have hotherBefore : other < nodes.size := by simpa using hother
  by_cases heq : other = index
  · subst other
    simpa [Array.getElem_set, hindex] using hvalue
  · simpa only [Array.set!_eq_setIfInBounds, Array.setIfInBounds_def,
      dif_pos hindex,
      Array.getElem_set_ne hindex hotherBefore (Ne.symm heq)] using
      hnodes other hotherBefore

theorem HenselNodeReduces.refl (m : Nat) (node : HenselNode) :
    HenselNodeReduces m node node := by
  simp [HenselNodeReduces]

theorem HenselNodeReduces.trans {m : Nat} {first second third : HenselNode}
    (hfirst : HenselNodeReduces m first second)
    (hsecond : HenselNodeReduces m second third) :
    HenselNodeReduces m first third := by
  simp only [HenselNodeReduces] at hfirst hsecond ⊢
  exact ⟨hsecond.1.trans hfirst.1,
    hsecond.2.1.trans hfirst.2.1,
    hsecond.2.2.1.trans hfirst.2.2.1,
    hsecond.2.2.2.trans hfirst.2.2.2⟩

theorem HenselArrayReduces.refl (m : Nat) (nodes : Array HenselNode) :
    HenselArrayReduces m nodes nodes := by
  exact ⟨rfl, fun _ _ _ => HenselNodeReduces.refl m _⟩

theorem HenselArrayReduces.trans {m : Nat}
    {first second third : Array HenselNode}
    (hfirst : HenselArrayReduces m first second)
    (hsecond : HenselArrayReduces m second third) :
    HenselArrayReduces m first third := by
  refine ⟨hfirst.1.trans hsecond.1, ?_⟩
  intro index hfirstIndex hthirdIndex
  have hsecondIndex : index < second.size := by simpa [← hfirst.1]
  exact (hfirst.2 index hfirstIndex hsecondIndex).trans
    (hsecond.2 index hsecondIndex hthirdIndex)

theorem HenselNodeReduces.of_dvd {smaller larger : Nat}
    (hdiv : smaller ∣ larger) {before after : HenselNode}
    (hreduce : HenselNodeReduces larger before after) :
    HenselNodeReduces smaller before after := by
  simp only [HenselNodeReduces] at hreduce ⊢
  have project (left right : SparsePolyZZ)
      (h : toPolyMod larger left = toPolyMod larger right) :
      toPolyMod smaller left = toPolyMod smaller right := by
    have hmapped := congrArg
      (Polynomial.map (ZMod.castHom hdiv (ZMod smaller))) h
    simpa only [map_toPolyMod_of_dvd hdiv] using hmapped
  exact ⟨project after.g before.g hreduce.1,
    project after.h before.h hreduce.2.1,
    project after.s before.s hreduce.2.2.1,
    project after.t before.t hreduce.2.2.2⟩

theorem HenselArrayReduces.of_dvd {smaller larger : Nat}
    (hdiv : smaller ∣ larger) {before after : Array HenselNode}
    (hreduce : HenselArrayReduces larger before after) :
    HenselArrayReduces smaller before after := by
  refine ⟨hreduce.1, ?_⟩
  intro index hbefore hafter
  exact (hreduce.2 index hbefore hafter).of_dvd hdiv

theorem henselArrayReduces_set
    (m : Nat) (nodes : Array HenselNode) (index : Nat) (value : HenselNode)
    (hindex : index < nodes.size)
    (hvalue : HenselNodeReduces m nodes[index]! value) :
    HenselArrayReduces m nodes (nodes.set! index value) := by
  refine ⟨by simp, ?_⟩
  intro other hbefore hafter
  by_cases heq : other = index
  · subst other
    simpa [Array.getElem_set, hindex] using hvalue
  · simpa only [Array.set!_eq_setIfInBounds, Array.setIfInBounds_def,
      dif_pos hindex, Array.getElem_set_ne hindex hbefore (Ne.symm heq)] using
      HenselNodeReduces.refl m nodes[other]

/-- Concrete array indices visited by a finite generated Hensel topology, in
preorder.  This contains no polynomial semantics; it is used to state exact
mutable-array frame properties of the real recursive execution. -/
def henselLiftTreeIndices : Generated.StrictHensel.HenselLiftTree → List Nat
  | .node index none none => [index]
  | .node index (some left) none => index :: henselLiftTreeIndices left
  | .node index none (some right) => index :: henselLiftTreeIndices right
  | .node index (some left) (some right) =>
      index :: henselLiftTreeIndices left ++ henselLiftTreeIndices right

/-- Prefix preservation relation used by the generated append-only tree
builder: every lookup that succeeded before has the identical result after. -/
def HenselTreePrefix (before after : Array HenselNode) : Prop :=
  before.size ≤ after.size ∧
  ∀ index (hindex : index < before.size), after[index]? = before[index]?

def HenselTreePreservesFrom (lower : Nat)
    (before after : Array HenselNode) : Prop :=
  before.size ≤ after.size ∧
  ∀ index, lower ≤ index → index < before.size →
    after[index]? = before[index]?

def HenselFactorArrayCanonical (factors : Array SparsePolyZZ) : Prop :=
  ∀ factor ∈ factors.toList,
    StrictPolynomialMod.SparsePolyZZCanonical factor

/-- Representation-level monicity of every concrete factor cell at or after
`lower`.  This positional form matches the source extraction order and makes
the distinguished first-factor normalization explicit. -/
def HenselFactorArrayOneHeadFrom (lower : Nat)
    (factors : Array SparsePolyZZ) : Prop :=
  ∀ index (hlower : lower ≤ index) (hindex : index < factors.size),
    HasPhysicalOneHead factors[index]

end Refinement.StrictHensel
