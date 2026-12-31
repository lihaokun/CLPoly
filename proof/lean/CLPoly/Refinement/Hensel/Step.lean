import CLPoly.Refinement.Hensel.ModularDivision

/-! Factor and Bézout corrections for one quadratic Hensel step. -/

set_option autoImplicit false

namespace Refinement.StrictHensel

/-- Under the source loop's exact-divisibility precondition, multiplying the
generated coefficient quotient back by `m` reconstructs the precise raw
difference polynomial coefficient-for-coefficient. -/
theorem scaleCoeffs_divideCoeffs (f : SparsePolyZZ) (m : Nat)
    (hdivisible : ∀ term ∈ f.toList, (m : Int) ∣ term.2) :
    Generated.StrictHensel.scaleCoeffs
        (Generated.StrictHensel.divideCoeffs f (m : Int)) (m : Int) = f := by
  apply Array.toList_inj.mp
  simp only [Generated.StrictHensel.scaleCoeffs,
    Generated.StrictHensel.divideCoeffs, Array.toList_map, List.map_map]
  have listLemma : ∀ xs : List (UMonomial × Int),
      (∀ term ∈ xs, (m : Int) ∣ term.2) →
      List.map ((fun term => (term.1, term.2 * (m : Int))) ∘
        fun term => (term.1, ZZ.fdiv_q term.2 term.2 (m : Int))) xs = xs := by
    intro xs hxs
    induction xs with
    | nil => rfl
    | cons term terms ih =>
        have hhead := hxs term (by simp)
        have htail : ∀ item ∈ terms, (m : Int) ∣ item.2 := by
          intro item hitem
          exact hxs item (by simp [hitem])
        simp only [List.map_cons]
        congr 1
        · apply Prod.ext
          · rfl
          · simp only [Function.comp_apply, ZZ.fdiv_q]
            rw [Int.fdiv_eq_ediv_of_nonneg _ (by omega), mul_comm,
              Int.mul_ediv_cancel' hhead]
        · exact ih htail
  exact listLemma f.toList hdivisible

/-- Decoding the generated coefficient-scaling loop is multiplication by the
constant polynomial `m`.  This is the first raw-loop bridge used by both
factor and Bézout updates in the C++ quadratic Hensel step. -/
theorem scaleCoeffs_toPoly (f : SparsePolyZZ) (m : ZZ) :
    SparsePolyZZ.toPoly (Generated.StrictHensel.scaleCoeffs f m) =
      Polynomial.C m * SparsePolyZZ.toPoly f := by
  simp only [Generated.StrictHensel.scaleCoeffs, SparsePolyZZ.toPoly,
    Array.toList_map, List.map_map]
  induction f.toList with
  | nil => simp
  | cons term terms ih =>
      simp only [List.map_cons, List.sum_cons] at ih ⊢
      rw [ih, mul_add]
      congr 1
      change Polynomial.monomial term.1.deg (term.2 * m) =
        Polynomial.C m * Polynomial.monomial term.1.deg term.2
      rw [mul_comm term.2 m]
      exact (Polynomial.C_mul_monomial (R := ℤ) (a := m)
        (b := term.2) (n := term.1.deg)).symm

/-- Modular decoding of the same generated coefficient-scaling loop.  The
target modulus is intentionally independent of the integer scale: the
quadratic step uses this once at `m` and once at `m²`. -/
theorem scaleCoeffs_toPolyMod (f : SparsePolyZZ) (scale : ZZ)
    (modulus : Nat) :
    toPolyMod modulus (Generated.StrictHensel.scaleCoeffs f scale) =
      Polynomial.C (scale : ZMod modulus) * toPolyMod modulus f := by
  unfold toPolyMod
  rw [scaleCoeffs_toPoly, Polynomial.map_mul, Polynomial.map_C]
  rfl

/-- Complete semantic certificate for the source error-coefficient loop: its
unreduced quotient reconstructs the input exactly, and the concrete compacted
output is that quotient modulo `m`. -/
theorem divideThenReduceCoeffs_certificate (f : SparsePolyZZ) (m : Nat)
    (hdivisible : ∀ term ∈ f.toList, (m : Int) ∣ term.2) :
    toPolyMod m (Generated.StrictHensel.divideThenReduceCoeffs f (m : Int)) =
        toPolyMod m (Generated.StrictHensel.divideCoeffs f (m : Int)) ∧
      Polynomial.C (m : Int) * SparsePolyZZ.toPoly
          (Generated.StrictHensel.divideCoeffs f (m : Int)) =
        SparsePolyZZ.toPoly f := by
  constructor
  · exact divideThenReduceCoeffs_toPolyMod f m
  · rw [← scaleCoeffs_toPoly,
      scaleCoeffs_divideCoeffs f m hdivisible]

/-- The exact source error quotient remains exact modulo `m²` after the C++
loop reduces and compacts the quotient coefficients modulo `m`.  This rules
out replacing the generated quotient by an independently chosen L2 witness. -/
theorem divideThenReduceCoeffs_scaled_toPolyMod_sq
    (f : SparsePolyZZ) (m : Nat) (hm : 0 < m)
    (hdivisible : ∀ term ∈ f.toList, (m : Int) ∣ term.2) :
    Polynomial.C (m : ZMod (m ^ 2)) *
        toPolyMod (m ^ 2)
          (Generated.StrictHensel.divideThenReduceCoeffs f (m : Int)) =
      toPolyMod (m ^ 2) f := by
  let quotient := Generated.StrictHensel.divideCoeffs f (m : Int)
  let reduced :=
    Generated.StrictHensel.divideThenReduceCoeffs f (m : Int)
  have hcertificate := divideThenReduceCoeffs_certificate f m hdivisible
  have hexact := congrArg
    (Polynomial.map (Int.castRingHom (ZMod (m ^ 2)))) hcertificate.2
  have hexact' :
      Polynomial.C (m : ZMod (m ^ 2)) * toPolyMod (m ^ 2) quotient =
        toPolyMod (m ^ 2) f := by
    simpa [toPolyMod, quotient, Polynomial.map_mul, Polynomial.map_C] using
      hexact
  let π := ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m)
  have hproject : Polynomial.map π
      (toPolyMod (m ^ 2) reduced - toPolyMod (m ^ 2) quotient) = 0 := by
    rw [Polynomial.map_sub,
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0))]
    exact sub_eq_zero.mpr hcertificate.1
  have hdiscarded : Polynomial.C (m : ZMod (m ^ 2)) *
      (toPolyMod (m ^ 2) reduced - toPolyMod (m ^ 2) quotient) = 0 := by
    exact C_scale_mul_eq_zero_of_map_eq_zero m hm _ hproject
  calc
    Polynomial.C (m : ZMod (m ^ 2)) * toPolyMod (m ^ 2) reduced =
        Polynomial.C (m : ZMod (m ^ 2)) * toPolyMod (m ^ 2) quotient +
          Polynomial.C (m : ZMod (m ^ 2)) *
            (toPolyMod (m ^ 2) reduced - toPolyMod (m ^ 2) quotient) := by
              ring
    _ = Polynomial.C (m : ZMod (m ^ 2)) *
        toPolyMod (m ^ 2) quotient := by rw [hdiscarded, add_zero]
    _ = toPolyMod (m ^ 2) f := hexact'

/-- Concrete error equation obtained by composing the generated heap
multiplication, generated sparse subtraction, and generated coefficient
division loops. -/
theorem factorError_from_raw_runs
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f gh difference : SparsePolyZZ)
    (m : Nat) (hm : 0 < m)
    (hgh : (strictHenselRawOps termination).mul node.g node.h = .ok gh)
    (hdifference :
      (strictHenselRawOps termination).sub f gh = .ok difference)
    (hdivisible : ∀ term ∈ difference.toList, (m : Int) ∣ term.2) :
    toPolyMod (m ^ 2) f =
      toPolyMod (m ^ 2) node.g * toPolyMod (m ^ 2) node.h +
        Polynomial.C (m : ZMod (m ^ 2)) *
          toPolyMod (m ^ 2)
            (Generated.StrictHensel.divideThenReduceCoeffs
              difference (m : Int)) := by
  have hghSemantic := strictHenselRawOps_mul_refines_of_run
    termination (m ^ 2) node.g node.h gh hgh
  have hdifferenceSemantic := strictHenselRawOps_sub_refines_of_run
    termination (m ^ 2) f gh difference hdifference
  have hscaled := divideThenReduceCoeffs_scaled_toPolyMod_sq
    difference m hm hdivisible
  rw [hdifferenceSemantic, hghSemantic] at hscaled
  rw [hscaled]
  ring

/-- Concrete Bezout-error equation obtained from the generated `s*g`, `t*h`,
two sparse subtractions, and the same exact coefficient quotient loop. -/
theorem bezoutError_from_raw_runs
    (termination : Generated.StrictHensel.DivmodTermination)
    (factorNode : HenselNode)
    (sg th oneMinusSg difference : SparsePolyZZ)
    (m : Nat) (hm : 0 < m)
    (hsg : (strictHenselRawOps termination).mul factorNode.s factorNode.g =
      .ok sg)
    (hth : (strictHenselRawOps termination).mul factorNode.t factorNode.h =
      .ok th)
    (honeMinus : (strictHenselRawOps termination).sub
      (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg = .ok oneMinusSg)
    (hdifference : (strictHenselRawOps termination).sub oneMinusSg th =
      .ok difference)
    (hdivisible : ∀ term ∈ difference.toList, (m : Int) ∣ term.2) :
    (1 : Polynomial (ZMod (m ^ 2))) =
      toPolyMod (m ^ 2) factorNode.s * toPolyMod (m ^ 2) factorNode.g +
        toPolyMod (m ^ 2) factorNode.t * toPolyMod (m ^ 2) factorNode.h +
        Polynomial.C (m : ZMod (m ^ 2)) *
          toPolyMod (m ^ 2)
            (Generated.StrictHensel.divideThenReduceCoeffs
              difference (m : Int)) := by
  have hsgSemantic := strictHenselRawOps_mul_refines_of_run termination
    (m ^ 2) factorNode.s factorNode.g sg hsg
  have hthSemantic := strictHenselRawOps_mul_refines_of_run termination
    (m ^ 2) factorNode.t factorNode.h th hth
  have honeMinusSemantic := strictHenselRawOps_sub_refines_of_run termination
    (m ^ 2) (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg oneMinusSg
    honeMinus
  have hone : toPolyMod (m ^ 2)
      (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) = 1 := by
    simp [toPolyMod, SparsePolyZZ.toPoly]
  rw [hone] at honeMinusSemantic
  have hdifferenceSemantic := strictHenselRawOps_sub_refines_of_run
    termination (m ^ 2) oneMinusSg th difference hdifference
  have hscaled := divideThenReduceCoeffs_scaled_toPolyMod_sq difference m hm
    hdivisible
  rw [hdifferenceSemantic, honeMinusSemantic, hsgSemantic, hthSemantic] at hscaled
  rw [hscaled]
  ring

/-- Full semantic composition of every concrete raw operation in the second
contiguous `__hensel_step` phase. -/
theorem henselBezoutCorrection_from_raw_runs
    (termination : Generated.StrictHensel.DivmodTermination)
    (factorNode : HenselNode) (m : Nat) (hm : 0 < m)
    (sg th oneMinusSg difference sep q r sRaw sNew tep qpg tauRaw tau
      tRaw tNew : SparsePolyZZ)
    (hsg : (strictHenselRawOps termination).mul factorNode.s factorNode.g =
      .ok sg)
    (hth : (strictHenselRawOps termination).mul factorNode.t factorNode.h =
      .ok th)
    (honeMinus : (strictHenselRawOps termination).sub
      (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg = .ok oneMinusSg)
    (hdifference : (strictHenselRawOps termination).sub oneMinusSg th =
      .ok difference)
    (hdivisible : ∀ term ∈ difference.toList, (m : Int) ∣ term.2)
    (hsep : (strictHenselRawOps termination).mul factorNode.s
      (Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)) =
        .ok sep)
    (hh : 0 < factorNode.h.size)
    (hhDegree : factorNode.h[0]!.1.deg < 2 ^ 63)
    (hhHead : HeadDominates factorNode.h) (hsepBound : DegreesBound sep)
    (hinvert : (ZZ.invert 0 factorNode.h[0]!.2 (m : Int)).1 = true)
    (hdivmod : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      sep factorNode.h (m : Int) = .ok (q, r))
    (hsRaw : (strictHenselRawOps termination).add factorNode.s
      (Generated.StrictHensel.scaleCoeffs r (m : Int)) = .ok sRaw)
    (hsNew : Generated.StrictHensel.__upoly_mod_coeff_raw_ir sRaw
      (m ^ 2 : Int) = .ok sNew)
    (htep : (strictHenselRawOps termination).mul factorNode.t
      (Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)) =
        .ok tep)
    (hqpg : (strictHenselRawOps termination).mul q factorNode.g = .ok qpg)
    (htauRaw : (strictHenselRawOps termination).add tep qpg = .ok tauRaw)
    (htau : Generated.StrictHensel.__upoly_mod_coeff_raw_ir tauRaw
      (m : Int) = .ok tau)
    (htRaw : (strictHenselRawOps termination).add factorNode.t
      (Generated.StrictHensel.scaleCoeffs tau (m : Int)) = .ok tRaw)
    (htNew : Generated.StrictHensel.__upoly_mod_coeff_raw_ir tRaw
      (m ^ 2 : Int) = .ok tNew)
    (hbezoutInput :
      toPolyMod m factorNode.s * toPolyMod m factorNode.g +
        toPolyMod m factorNode.t * toPolyMod m factorNode.h = 1) :
    toPolyMod (m ^ 2) sNew * toPolyMod (m ^ 2) factorNode.g +
        toPolyMod (m ^ 2) tNew * toPolyMod (m ^ 2) factorNode.h = 1 ∧
      toPolyMod m sNew = toPolyMod m factorNode.s ∧
      toPolyMod m tNew = toPolyMod m factorNode.t := by
  let ep := Generated.StrictHensel.divideThenReduceCoeffs
    difference (m : Int)
  have herror := bezoutError_from_raw_runs termination factorNode sg th
    oneMinusSg difference m hm hsg hth honeMinus hdifference hdivisible
  have hsepSemantic := strictHenselRawOps_mul_refines_of_run termination m
    factorNode.s ep sep hsep
  have hdivmodSemantic := __upoly_divmod_mod_raw_ir_refines_of_run termination
    sep factorNode.h q r m hh hhDegree hhHead hsepBound hinvert hdivmod
  rw [hsepSemantic] at hdivmodSemantic
  have htepSemantic := strictHenselRawOps_mul_refines_of_run termination m
    factorNode.t ep tep htep
  have hqpgSemantic := strictHenselRawOps_mul_refines_of_run termination m
    q factorNode.g qpg hqpg
  have htauRawSemantic := strictHenselRawOps_add_refines_of_run termination m
    tep qpg tauRaw htauRaw
  have htauReduce := __upoly_mod_coeff_raw_ir_refines_of_run tauRaw tau m htau
  have htauSemantic : toPolyMod m tau =
      toPolyMod m factorNode.t * toPolyMod m ep +
        toPolyMod m q * toPolyMod m factorNode.g := by
    rw [htauReduce, htauRawSemantic, htepSemantic, hqpgSemantic]
  let π := ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m)
  have hbezoutMap : Polynomial.map π
      (toPolyMod (m ^ 2) factorNode.s * toPolyMod (m ^ 2) factorNode.g +
        toPolyMod (m ^ 2) factorNode.t * toPolyMod (m ^ 2) factorNode.h) =
      1 := by
    simp only [Polynomial.map_add, Polynomial.map_mul]
    rw [map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0))]
    exact hbezoutInput
  have hdivmodMap : Polynomial.map π
      (toPolyMod (m ^ 2) r +
        toPolyMod (m ^ 2) q * toPolyMod (m ^ 2) factorNode.h) =
      Polynomial.map π
        (toPolyMod (m ^ 2) factorNode.s * toPolyMod (m ^ 2) ep) := by
    simp only [Polynomial.map_add, Polynomial.map_mul]
    rw [map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0))]
    exact hdivmodSemantic
  have htauMap : Polynomial.map π (toPolyMod (m ^ 2) tau) =
      Polynomial.map π
        (toPolyMod (m ^ 2) factorNode.t * toPolyMod (m ^ 2) ep +
          toPolyMod (m ^ 2) q * toPolyMod (m ^ 2) factorNode.g) := by
    simp only [Polynomial.map_add, Polynomial.map_mul]
    rw [map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0))]
    exact htauSemantic
  have halgebra := henselBezoutCorrection_algebra m hm
    (toPolyMod (m ^ 2) factorNode.g) (toPolyMod (m ^ 2) factorNode.h)
    (toPolyMod (m ^ 2) factorNode.s) (toPolyMod (m ^ 2) factorNode.t)
    (toPolyMod (m ^ 2) ep) (toPolyMod (m ^ 2) q)
    (toPolyMod (m ^ 2) r) (toPolyMod (m ^ 2) tau) herror hbezoutMap
    hdivmodMap htauMap
  have hsRawSemantic := strictHenselRawOps_add_refines_of_run termination
    (m ^ 2) factorNode.s
      (Generated.StrictHensel.scaleCoeffs r (m : Int)) sRaw hsRaw
  rw [scaleCoeffs_toPolyMod] at hsRawSemantic
  have hsNewSemantic := __upoly_mod_coeff_raw_ir_refines_of_run sRaw sNew
    (m ^ 2) hsNew
  have htRawSemantic := strictHenselRawOps_add_refines_of_run termination
    (m ^ 2) factorNode.t
      (Generated.StrictHensel.scaleCoeffs tau (m : Int)) tRaw htRaw
  rw [scaleCoeffs_toPolyMod] at htRawSemantic
  have htNewSemantic := __upoly_mod_coeff_raw_ir_refines_of_run tRaw tNew
    (m ^ 2) htNew
  constructor
  · rw [hsNewSemantic, htNewSemantic, hsRawSemantic, htRawSemantic]
    simpa using halgebra
  constructor
  · calc
      toPolyMod m sNew = toPolyMod m sRaw :=
        __upoly_mod_coeff_raw_ir_preserves_divisor_of_run
          (dvd_pow_self m (by omega : 2 ≠ 0)) sRaw sNew hsNew
      _ = toPolyMod m factorNode.s + toPolyMod m
          (Generated.StrictHensel.scaleCoeffs r (m : Int)) :=
        strictHenselRawOps_add_refines_of_run termination m factorNode.s _
          sRaw hsRaw
      _ = toPolyMod m factorNode.s := by rw [scaleCoeffs_toPolyMod]; simp
  · calc
      toPolyMod m tNew = toPolyMod m tRaw :=
        __upoly_mod_coeff_raw_ir_preserves_divisor_of_run
          (dvd_pow_self m (by omega : 2 ≠ 0)) tRaw tNew htNew
      _ = toPolyMod m factorNode.t + toPolyMod m
          (Generated.StrictHensel.scaleCoeffs tau (m : Int)) :=
        strictHenselRawOps_add_refines_of_run termination m factorNode.t _
          tRaw htRaw
      _ = toPolyMod m factorNode.t := by rw [scaleCoeffs_toPolyMod]; simp

/-- Full semantic composition of every concrete raw operation in the first
contiguous `__hensel_step` phase.  The named intermediates are not witnesses
chosen by the proof: every one is fixed by an accompanying generated raw-run
equation. -/
theorem henselFactorCorrection_from_raw_runs
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f : SparsePolyZZ) (m : Nat) (hm : 0 < m)
    (gh difference se q r te qg tauRaw tau gRaw gNew hRaw hNew :
      SparsePolyZZ)
    (hgh : (strictHenselRawOps termination).mul node.g node.h = .ok gh)
    (hdifference :
      (strictHenselRawOps termination).sub f gh = .ok difference)
    (hdivisible : ∀ term ∈ difference.toList, (m : Int) ∣ term.2)
    (hse : (strictHenselRawOps termination).mul node.s
      (Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)) =
        .ok se)
    (hh : 0 < node.h.size) (hhDegree : node.h[0]!.1.deg < 2 ^ 63)
    (hhHead : HeadDominates node.h) (hseBound : DegreesBound se)
    (hinvert : (ZZ.invert 0 node.h[0]!.2 (m : Int)).1 = true)
    (hdivmod : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      se node.h (m : Int) = .ok (q, r))
    (hte : (strictHenselRawOps termination).mul node.t
      (Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)) =
        .ok te)
    (hqg : (strictHenselRawOps termination).mul q node.g = .ok qg)
    (htauRaw : (strictHenselRawOps termination).add te qg = .ok tauRaw)
    (htau : Generated.StrictHensel.__upoly_mod_coeff_raw_ir tauRaw
      (m : Int) = .ok tau)
    (hgRaw : (strictHenselRawOps termination).add node.g
      (Generated.StrictHensel.scaleCoeffs tau (m : Int)) = .ok gRaw)
    (hgNew : Generated.StrictHensel.__upoly_mod_coeff_raw_ir gRaw
      (m ^ 2 : Int) = .ok gNew)
    (hhRaw : (strictHenselRawOps termination).add node.h
      (Generated.StrictHensel.scaleCoeffs r (m : Int)) = .ok hRaw)
    (hhNew : Generated.StrictHensel.__upoly_mod_coeff_raw_ir hRaw
      (m ^ 2 : Int) = .ok hNew)
    (hinvariant : HenselNodeInvariant f m node) :
    toPolyMod (m ^ 2) gNew * toPolyMod (m ^ 2) hNew =
        toPolyMod (m ^ 2) f ∧
      toPolyMod m gNew = toPolyMod m node.g ∧
      toPolyMod m hNew = toPolyMod m node.h := by
  let e := Generated.StrictHensel.divideThenReduceCoeffs
    difference (m : Int)
  have herror := factorError_from_raw_runs termination node f gh difference
    m hm hgh hdifference hdivisible
  have hseSemantic := strictHenselRawOps_mul_refines_of_run
    termination m node.s e se hse
  have hdivmodSemantic := __upoly_divmod_mod_raw_ir_refines_of_run
    termination se node.h q r m hh hhDegree hhHead hseBound hinvert hdivmod
  have hteSemantic := strictHenselRawOps_mul_refines_of_run
    termination m node.t e te hte
  have hqgSemantic := strictHenselRawOps_mul_refines_of_run
    termination m q node.g qg hqg
  have htauRawSemantic := strictHenselRawOps_add_refines_of_run
    termination m te qg tauRaw htauRaw
  have htauReduce := __upoly_mod_coeff_raw_ir_refines_of_run
    tauRaw tau m htau
  have htauSemantic : toPolyMod m tau =
      toPolyMod m node.t * toPolyMod m e +
        toPolyMod m q * toPolyMod m node.g := by
    rw [htauReduce, htauRawSemantic, hteSemantic, hqgSemantic]
  let π := ZMod.castHom (dvd_pow_self m (by omega : 2 ≠ 0)) (ZMod m)
  have hbezoutMap : Polynomial.map π
      (toPolyMod (m ^ 2) node.s * toPolyMod (m ^ 2) node.g +
        toPolyMod (m ^ 2) node.t * toPolyMod (m ^ 2) node.h) = 1 := by
    simp only [Polynomial.map_add, Polynomial.map_mul]
    rw [map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0))]
    exact hinvariant.2
  have hdivmodMap : Polynomial.map π
      (toPolyMod (m ^ 2) r +
        toPolyMod (m ^ 2) q * toPolyMod (m ^ 2) node.h) =
      Polynomial.map π
        (toPolyMod (m ^ 2) node.s * toPolyMod (m ^ 2) e) := by
    simp only [Polynomial.map_add, Polynomial.map_mul]
    rw [map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0))]
    rw [hseSemantic] at hdivmodSemantic
    exact hdivmodSemantic
  have htauMap : Polynomial.map π (toPolyMod (m ^ 2) tau) =
      Polynomial.map π
        (toPolyMod (m ^ 2) node.t * toPolyMod (m ^ 2) e +
          toPolyMod (m ^ 2) q * toPolyMod (m ^ 2) node.g) := by
    simp only [Polynomial.map_add, Polynomial.map_mul]
    rw [map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0)),
      map_toPolyMod_of_dvd (dvd_pow_self m (by omega : 2 ≠ 0))]
    exact htauSemantic
  have halgebra := henselFactorCorrection_algebra m hm
    (toPolyMod (m ^ 2) f) (toPolyMod (m ^ 2) node.g)
    (toPolyMod (m ^ 2) node.h) (toPolyMod (m ^ 2) node.s)
    (toPolyMod (m ^ 2) node.t) (toPolyMod (m ^ 2) e)
    (toPolyMod (m ^ 2) q) (toPolyMod (m ^ 2) r)
    (toPolyMod (m ^ 2) tau) herror hbezoutMap hdivmodMap htauMap
  have hgRawSemantic := strictHenselRawOps_add_refines_of_run
    termination (m ^ 2) node.g
      (Generated.StrictHensel.scaleCoeffs tau (m : Int)) gRaw hgRaw
  rw [scaleCoeffs_toPolyMod] at hgRawSemantic
  have hgNewSemantic := __upoly_mod_coeff_raw_ir_refines_of_run
    gRaw gNew (m ^ 2) hgNew
  have hhRawSemantic := strictHenselRawOps_add_refines_of_run
    termination (m ^ 2) node.h
      (Generated.StrictHensel.scaleCoeffs r (m : Int)) hRaw hhRaw
  rw [scaleCoeffs_toPolyMod] at hhRawSemantic
  have hhNewSemantic := __upoly_mod_coeff_raw_ir_refines_of_run
    hRaw hNew (m ^ 2) hhNew
  constructor
  · rw [hgNewSemantic, hhNewSemantic, hgRawSemantic, hhRawSemantic]
    simpa using halgebra
  constructor
  · calc
      toPolyMod m gNew = toPolyMod m gRaw :=
        __upoly_mod_coeff_raw_ir_preserves_divisor_of_run
          (dvd_pow_self m (by omega : 2 ≠ 0)) gRaw gNew hgNew
      _ = toPolyMod m node.g + toPolyMod m
          (Generated.StrictHensel.scaleCoeffs tau (m : Int)) :=
        strictHenselRawOps_add_refines_of_run termination m node.g _ gRaw hgRaw
      _ = toPolyMod m node.g := by rw [scaleCoeffs_toPolyMod]; simp
  · calc
      toPolyMod m hNew = toPolyMod m hRaw :=
        __upoly_mod_coeff_raw_ir_preserves_divisor_of_run
          (dvd_pow_self m (by omega : 2 ≠ 0)) hRaw hNew hhNew
      _ = toPolyMod m node.h + toPolyMod m
          (Generated.StrictHensel.scaleCoeffs r (m : Int)) :=
        strictHenselRawOps_add_refines_of_run termination m node.h _ hRaw hhRaw
      _ = toPolyMod m node.h := by rw [scaleCoeffs_toPolyMod]; simp

/-- The two factors produced by the first concrete Hensel phase remain strict
sparse representations.  Every intermediate below is fixed by a successful
generated raw operation; in particular the modular remainder is obtained from
the actual well-founded division trace. -/
theorem henselFactorCorrection_canonical_from_raw_runs
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f : SparsePolyZZ) (m : Nat) (hm : 0 < m)
    (gh difference se q r te qg tauRaw tau gRaw gNew hRaw hNew :
      SparsePolyZZ)
    (hfCanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hgCanonical : StrictPolynomialMod.SparsePolyZZCanonical node.g)
    (hhCanonical : StrictPolynomialMod.SparsePolyZZCanonical node.h)
    (hgh : (strictHenselRawOps termination).mul node.g node.h = .ok gh)
    (hdifference :
      (strictHenselRawOps termination).sub f gh = .ok difference)
    (hse : (strictHenselRawOps termination).mul node.s
      (Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)) =
        .ok se)
    (hdivmod : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      se node.h (m : Int) = .ok (q, r))
    (hte : (strictHenselRawOps termination).mul node.t
      (Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)) =
        .ok te)
    (hqg : (strictHenselRawOps termination).mul q node.g = .ok qg)
    (htauRaw : (strictHenselRawOps termination).add te qg = .ok tauRaw)
    (htau : Generated.StrictHensel.__upoly_mod_coeff_raw_ir tauRaw
      (m : Int) = .ok tau)
    (hgRaw : (strictHenselRawOps termination).add node.g
      (Generated.StrictHensel.scaleCoeffs tau (m : Int)) = .ok gRaw)
    (hgNew : Generated.StrictHensel.__upoly_mod_coeff_raw_ir gRaw
      (m ^ 2 : Int) = .ok gNew)
    (hhRaw : (strictHenselRawOps termination).add node.h
      (Generated.StrictHensel.scaleCoeffs r (m : Int)) = .ok hRaw)
    (hhNew : Generated.StrictHensel.__upoly_mod_coeff_raw_ir hRaw
      (m ^ 2 : Int) = .ok hNew) :
    StrictPolynomialMod.SparsePolyZZCanonical gNew ∧
      StrictPolynomialMod.SparsePolyZZCanonical hNew := by
  have hmInt : (m : Int) ≠ 0 := by omega
  have hghCanonical := strictHenselRawOps_mul_canonical_of_run
    termination node.g node.h gh hgh
  have hdifferenceCanonical := strictHenselRawOps_sub_canonical_of_run
    termination f gh difference hfCanonical hghCanonical hdifference
  have heCanonical := divideThenReduceCoeffs_canonical difference (m : Int)
    hdifferenceCanonical
  have hseCanonical := strictHenselRawOps_mul_canonical_of_run
    termination node.s _ se hse
  have hrCanonical := __upoly_divmod_mod_raw_ir_remainder_canonical_of_run
    termination se node.h q r (m : Int) hseCanonical hhCanonical hdivmod
  have hteCanonical := strictHenselRawOps_mul_canonical_of_run
    termination node.t _ te hte
  have hqgCanonical := strictHenselRawOps_mul_canonical_of_run
    termination q node.g qg hqg
  have htauRawCanonical := strictHenselRawOps_add_canonical_of_run
    termination te qg tauRaw hteCanonical hqgCanonical htauRaw
  have htauCanonical := modCoeffOutput_canonical_of_run tauRaw tau (m : Int)
    htauRawCanonical htau
  have hscaledTauCanonical := scaleCoeffs_canonical tau (m : Int)
    htauCanonical hmInt
  have hgRawCanonical := strictHenselRawOps_add_canonical_of_run
    termination node.g _ gRaw hgCanonical hscaledTauCanonical hgRaw
  have hgNewCanonical := modCoeffOutput_canonical_of_run gRaw gNew
    (m ^ 2 : Int) hgRawCanonical hgNew
  have hscaledRCanonical := scaleCoeffs_canonical r (m : Int)
    hrCanonical hmInt
  have hhRawCanonical := strictHenselRawOps_add_canonical_of_run
    termination node.h _ hRaw hhCanonical hscaledRCanonical hhRaw
  have hhNewCanonical := modCoeffOutput_canonical_of_run hRaw hNew
    (m ^ 2 : Int) hhRawCanonical hhNew
  exact ⟨hgNewCanonical, hhNewCanonical⟩

/-- The physical coefficient-one head of the right factor survives one
successful generated Hensel factor phase.  The proof follows the actual
modular division remainder and the actual scale/merge/reduce calls. -/
theorem henselFactorCorrection_preserves_h_one_head_from_raw_runs
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (m : Nat) (hm : 1 < m)
    (e se q r hRaw hNew : SparsePolyZZ) (head : UMonomial)
    (tail : List (UMonomial × Int))
    (hhList : node.h.toList = (head, 1) :: tail)
    (hhCanonical : StrictPolynomialMod.SparsePolyZZCanonical node.h)
    (hh : 0 < node.h.size) (hhDegree : node.h[0]!.1.deg < 2 ^ 63)
    (hhHead : HeadDominates node.h) (hseBound : DegreesBound se)
    (hseRun : (strictHenselRawOps termination).mul node.s
      e = .ok se)
    (hdivmod : Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
      se node.h (m : Int) = .ok (q, r))
    (hhRaw : (strictHenselRawOps termination).add node.h
      (Generated.StrictHensel.scaleCoeffs r (m : Int)) = .ok hRaw)
    (hhNew : Generated.StrictHensel.__upoly_mod_coeff_raw_ir hRaw
      (m ^ 2 : Int) = .ok hNew) :
    ∃ suffix, hNew.toList = (head, 1) :: suffix := by
  have hseCanonical := strictHenselRawOps_mul_canonical_of_run
    termination node.s e se hseRun
  have hrCanonical := __upoly_divmod_mod_raw_ir_remainder_canonical_of_run
    termination se node.h q r (m : Int) hseCanonical hhCanonical hdivmod
  have hrDegrees :=
    __upoly_divmod_mod_raw_ir_remainder_degreesBound_of_run termination
      se node.h q r m hh hhDegree hhHead hseBound hdivmod
  have hrBelow := __upoly_divmod_mod_raw_ir_remainder_terms_below_of_run
    termination se node.h q r (m : Int) hdivmod hh hhDegree hrCanonical
      hrDegrees
  have hhHeadEq : node.h[0]!.1.deg = head.deg := by
    have hhead := congrArg List.head? hhList
    have hget : node.h[0]? = some (head, 1) := by
      rw [List.head?_eq_getElem?, Array.getElem?_toList] at hhead
      exact hhead
    have hzero : node.h[0]! = (head, 1) := by
      rw [getElem!_pos node.h 0 hh]
      exact Option.some.inj ((Array.getElem?_eq_getElem hh).symm.trans hget)
    simpa [hzero]
  have hrBelowHead : ∀ term ∈ r.toList, term.1.deg < head.deg := by
    simpa [hhHeadEq] using hrBelow
  have hphysical := henselHCorrection_preserves_one_head node.h r m head tail
    hhList hrBelowHead hm
  have hhRawEq : hRaw = Generated.StrictHensel.pairVecAddLoop node.h
      (Generated.StrictHensel.scaleCoeffs r (m : Int)) 0 0 #[] := by
    simpa only [strictHenselRawOps,
      Generated.StrictHensel.__upoly_add_raw_ir] using
        (Except.ok.inj hhRaw).symm
  have hhNewEq : hNew = Generated.StrictHensel.modCoeffOutput hRaw
      (m ^ 2 : Int) := by
    simpa only [Generated.StrictHensel.__upoly_mod_coeff_raw_ir] using
      (Except.ok.inj hhNew).symm
  rw [hhNewEq, hhRawEq]
  exact hphysical

set_option maxHeartbeats 0 in
/-- The complete generated factor phase refines its L2 factor invariant.
All local values below are definitionally the outputs of the concrete
generated operations, including the result of the supplied well-founded
division trace. -/
theorem __hensel_step_factor_phase_raw_ir_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f : SparsePolyZZ) (m : Nat) (hm : 0 < m)
    (hfCanonical : StrictPolynomialMod.SparsePolyZZCanonical f)
    (hgCanonical : StrictPolynomialMod.SparsePolyZZCanonical node.g)
    (hhCanonical : StrictPolynomialMod.SparsePolyZZCanonical node.h)
    (hh : 0 < node.h.size) (hhDegree : node.h[0]!.1.deg < 2 ^ 63)
    (hhHead : HeadDominates node.h)
    (hinvert : (ZZ.invert 0 node.h[0]!.2 (m : Int)).1 = true)
    (hdivisible :
      let gh := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
      let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
      ∀ term ∈ difference.toList, (m : Int) ∣ term.2)
    (hseBound :
      let gh := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
      let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
      let e := Generated.StrictHensel.divideThenReduceCoeffs
        difference (m : Int)
      let se := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts node.s e) #[]
      DegreesBound se)
    (hdivmodValid :
      let gh := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
      let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
      let e := Generated.StrictHensel.divideThenReduceCoeffs
        difference (m : Int)
      let se := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts node.s e) #[]
      termination.inputValid node.h
        (Generated.StrictHensel.modCoeffOutput se (m : Int)))
    (hinvariant : HenselNodeInvariant f m node) :
    ∃ factorNode,
      Generated.StrictHensel.__hensel_step_factor_phase_raw_ir
          (strictHenselRawOps termination) node f (m : Int) = .ok factorNode ∧
      toPolyMod (m ^ 2) factorNode.g *
          toPolyMod (m ^ 2) factorNode.h = toPolyMod (m ^ 2) f ∧
      toPolyMod m factorNode.g = toPolyMod m node.g ∧
      toPolyMod m factorNode.h = toPolyMod m node.h ∧
      factorNode.s = node.s ∧ factorNode.t = node.t ∧
      StrictPolynomialMod.SparsePolyZZCanonical factorNode.g ∧
      StrictPolynomialMod.SparsePolyZZCanonical factorNode.h ∧
      (∀ head tail, node.h.toList = (head, 1) :: tail → 1 < m →
        ∃ suffix, factorNode.h.toList = (head, 1) :: suffix) ∧
      CoefficientsReduced (m ^ 2) factorNode.g := by
  let gh := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
  let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
  let e := Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)
  let se := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts node.s e) #[]
  let reduced := Generated.StrictHensel.modCoeffOutput se (m : Int)
  let trace := termination.trace se node.h reduced (m : Int) (by rfl)
    hdivmodValid
  let qr := Generated.StrictHensel.divmodLoop node.h
    (ZZ.invert 0 node.h[0]!.2 (m : Int)).2 (m : Int) trace
  let te := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts node.t e) #[]
  let qg := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts qr.1 node.g) #[]
  let tauRaw := Generated.StrictHensel.pairVecAddLoop te qg 0 0 #[]
  let tau := Generated.StrictHensel.modCoeffOutput tauRaw (m : Int)
  let gRaw := Generated.StrictHensel.pairVecAddLoop node.g
    (Generated.StrictHensel.scaleCoeffs tau (m : Int)) 0 0 #[]
  let gNew := Generated.StrictHensel.modCoeffOutput gRaw (m ^ 2 : Int)
  let hRaw := Generated.StrictHensel.pairVecAddLoop node.h
    (Generated.StrictHensel.scaleCoeffs qr.2 (m : Int)) 0 0 #[]
  let hNew := Generated.StrictHensel.modCoeffOutput hRaw (m ^ 2 : Int)
  let factorNode : HenselNode := { node with g := gNew, h := hNew }
  have hhFalse : node.h.isEmpty = false := by
    simpa [Array.isEmpty_iff] using (show node.h ≠ #[] by
      intro hempty
      have hsize : node.h.size = 0 := by rw [hempty]; rfl
      exact (Nat.ne_of_gt hh) hsize)
  have hghRun : (strictHenselRawOps termination).mul node.g node.h =
      .ok gh := rfl
  have hdifferenceRun : (strictHenselRawOps termination).sub f gh =
      .ok difference := rfl
  have hseRun : (strictHenselRawOps termination).mul node.s e = .ok se := rfl
  have hdivmodRun :
      Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
        se node.h (m : Int) = .ok qr := by
    simp [Generated.StrictHensel.__upoly_divmod_mod_raw_ir, hhFalse,
      hdivmodValid, hinvert, Generated.StrictHensel.__upoly_mod_coeff_raw_ir,
      reduced, trace, qr]
    rw [dif_pos hdivmodValid]
  have hteRun : (strictHenselRawOps termination).mul node.t e = .ok te := rfl
  have hqgRun : (strictHenselRawOps termination).mul qr.1 node.g = .ok qg := rfl
  have htauRawRun : (strictHenselRawOps termination).add te qg =
      .ok tauRaw := rfl
  have htauRun : Generated.StrictHensel.__upoly_mod_coeff_raw_ir tauRaw
      (m : Int) = .ok tau := rfl
  have hgRawRun : (strictHenselRawOps termination).add node.g
      (Generated.StrictHensel.scaleCoeffs tau (m : Int)) = .ok gRaw := rfl
  have hgNewRun : Generated.StrictHensel.__upoly_mod_coeff_raw_ir gRaw
      (m ^ 2 : Int) = .ok gNew := rfl
  have hhRawRun : (strictHenselRawOps termination).add node.h
      (Generated.StrictHensel.scaleCoeffs qr.2 (m : Int)) = .ok hRaw := rfl
  have hhNewRun : Generated.StrictHensel.__upoly_mod_coeff_raw_ir hRaw
      (m ^ 2 : Int) = .ok hNew := rfl
  have hsemantic := henselFactorCorrection_from_raw_runs termination node f m
    hm gh difference se qr.1 qr.2 te qg tauRaw tau gRaw gNew hRaw hNew
    hghRun hdifferenceRun (by simpa [gh, difference] using hdivisible)
    hseRun hh hhDegree hhHead (by
      simpa [gh, difference, e, se] using hseBound) hinvert hdivmodRun
    hteRun hqgRun htauRawRun htauRun hgRawRun hgNewRun hhRawRun hhNewRun
    hinvariant
  have hcanonical := henselFactorCorrection_canonical_from_raw_runs
    termination node f m hm gh difference se qr.1 qr.2 te qg tauRaw tau gRaw
    gNew hRaw hNew hfCanonical hgCanonical hhCanonical hghRun hdifferenceRun
    hseRun hdivmodRun hteRun hqgRun htauRawRun htauRun hgRawRun hgNewRun
    hhRawRun hhNewRun
  have hhPhysical : ∀ head tail,
      node.h.toList = (head, 1) :: tail → 1 < m →
      ∃ suffix, factorNode.h.toList = (head, 1) :: suffix := by
    intro head tail hhList hmOne
    exact henselFactorCorrection_preserves_h_one_head_from_raw_runs
      termination node m hmOne e se qr.1 qr.2 hRaw hNew head tail hhList
      hhCanonical hh hhDegree hhHead
      (by simpa [gh, difference, e, se] using hseBound) hseRun hdivmodRun
      hhRawRun hhNewRun
  refine ⟨factorNode, ?_, ?_⟩
  · have hm2 : (m : Int) * (m : Int) = (m ^ 2 : Int) := by
      norm_num [pow_two]
    rw [Generated.StrictHensel.__hensel_step_factor_phase_raw_ir]
    dsimp only [
      strictHenselRawOps, Generated.StrictHensel.__upoly_mul_raw_ir,
      Generated.StrictHensel.__upoly_add_raw_ir,
      Generated.StrictHensel.__upoly_sub_raw_ir]
    simp only [Bind.bind, Except.bind]
    rw [show Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
        (Generated.StrictHensel.pairVecMulHeapLoop
          (Generated.StrictHensel.pairVecMulProducts node.s
            (Generated.StrictHensel.divideThenReduceCoeffs
              (Generated.StrictHensel.pairVecSubLoop f
                (Generated.StrictHensel.pairVecMulHeapLoop
                  (Generated.StrictHensel.pairVecMulProducts node.g node.h)
                  #[]) 0 0 #[]) (m : Int))) #[])
        node.h (m : Int) = .ok qr by simpa [gh, difference, e, se] using
          hdivmodRun]
    simp only [Except.bind]
    rw [show Generated.StrictHensel.__upoly_mod_coeff_raw_ir
        (Generated.StrictHensel.pairVecAddLoop te qg 0 0 #[]) (m : Int) =
          .ok tau by simpa [tauRaw] using htauRun]
    simp only [Except.bind]
    rw [hm2]
    rw [show Generated.StrictHensel.__upoly_mod_coeff_raw_ir
        (Generated.StrictHensel.pairVecAddLoop node.g
          (Generated.StrictHensel.scaleCoeffs tau (m : Int)) 0 0 #[])
        (m ^ 2 : Int) = .ok gNew by simpa [gRaw] using hgNewRun]
    simp only [Except.bind]
    rw [show Generated.StrictHensel.__upoly_mod_coeff_raw_ir
        (Generated.StrictHensel.pairVecAddLoop node.h
          (Generated.StrictHensel.scaleCoeffs qr.2 (m : Int)) 0 0 #[])
        (m ^ 2 : Int) = .ok hNew by simpa [hRaw] using hhNewRun]
    rfl
  · have hgNewEq : gNew = Generated.StrictHensel.modCoeffOutput gRaw
        (m ^ 2 : Int) := by
      simpa only [Generated.StrictHensel.__upoly_mod_coeff_raw_ir] using
        (Except.ok.inj hgNewRun).symm
    have hgReduced : CoefficientsReduced (m ^ 2) gNew := by
      rw [hgNewEq]
      exact modCoeffOutput_coefficientsReduced gRaw (m ^ 2) (pow_pos hm 2)
    exact ⟨hsemantic.1, hsemantic.2.1, hsemantic.2.2, rfl, rfl,
      hcanonical.1, hcanonical.2, hhPhysical, hgReduced⟩

set_option maxHeartbeats 0 in
/-- The complete generated Bezout phase refines its L2 certificate invariant.
Every local is definitionally produced by the generated raw operations and
the supplied finite well-founded division trace. -/
theorem __hensel_step_bezout_phase_raw_ir_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (factorNode : HenselNode) (m : Nat) (hm : 0 < m)
    (hh : 0 < factorNode.h.size)
    (hhDegree : factorNode.h[0]!.1.deg < 2 ^ 63)
    (hhHead : HeadDominates factorNode.h)
    (hinvert : (ZZ.invert 0 factorNode.h[0]!.2 (m : Int)).1 = true)
    (hdivisible :
      let sg := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g)
        #[]
      let th := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h)
        #[]
      let oneMinusSg := Generated.StrictHensel.pairVecSubLoop
        (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
      let difference := Generated.StrictHensel.pairVecSubLoop
        oneMinusSg th 0 0 #[]
      ∀ term ∈ difference.toList, (m : Int) ∣ term.2)
    (hsepBound :
      let sg := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g)
        #[]
      let th := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h)
        #[]
      let oneMinusSg := Generated.StrictHensel.pairVecSubLoop
        (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
      let difference := Generated.StrictHensel.pairVecSubLoop
        oneMinusSg th 0 0 #[]
      let ep := Generated.StrictHensel.divideThenReduceCoeffs
        difference (m : Int)
      let sep := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.s ep) #[]
      DegreesBound sep)
    (hdivmodValid :
      let sg := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g)
        #[]
      let th := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h)
        #[]
      let oneMinusSg := Generated.StrictHensel.pairVecSubLoop
        (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
      let difference := Generated.StrictHensel.pairVecSubLoop
        oneMinusSg th 0 0 #[]
      let ep := Generated.StrictHensel.divideThenReduceCoeffs
        difference (m : Int)
      let sep := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.s ep) #[]
      termination.inputValid factorNode.h
        (Generated.StrictHensel.modCoeffOutput sep (m : Int)))
    (hbezoutInput :
      toPolyMod m factorNode.s * toPolyMod m factorNode.g +
        toPolyMod m factorNode.t * toPolyMod m factorNode.h = 1) :
    ∃ output,
      Generated.StrictHensel.__hensel_step_bezout_phase_raw_ir
          (strictHenselRawOps termination) factorNode (m : Int) = .ok output ∧
      toPolyMod (m ^ 2) output.s * toPolyMod (m ^ 2) output.g +
          toPolyMod (m ^ 2) output.t * toPolyMod (m ^ 2) output.h = 1 ∧
      toPolyMod m output.s = toPolyMod m factorNode.s ∧
      toPolyMod m output.t = toPolyMod m factorNode.t ∧
      output.g = factorNode.g ∧ output.h = factorNode.h := by
  let sg := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g) #[]
  let th := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h) #[]
  let one : SparsePolyZZ := #[(UMonomial.mk 0, 1)]
  let oneMinusSg := Generated.StrictHensel.pairVecSubLoop one sg 0 0 #[]
  let difference := Generated.StrictHensel.pairVecSubLoop oneMinusSg th 0 0 #[]
  let ep := Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)
  let sep := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts factorNode.s ep) #[]
  let reduced := Generated.StrictHensel.modCoeffOutput sep (m : Int)
  let trace := termination.trace sep factorNode.h reduced (m : Int) (by rfl)
    hdivmodValid
  let qr := Generated.StrictHensel.divmodLoop factorNode.h
    (ZZ.invert 0 factorNode.h[0]!.2 (m : Int)).2 (m : Int) trace
  let sRaw := Generated.StrictHensel.pairVecAddLoop factorNode.s
    (Generated.StrictHensel.scaleCoeffs qr.2 (m : Int)) 0 0 #[]
  let sNew := Generated.StrictHensel.modCoeffOutput sRaw (m ^ 2 : Int)
  let tep := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts factorNode.t ep) #[]
  let qpg := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts qr.1 factorNode.g) #[]
  let tauRaw := Generated.StrictHensel.pairVecAddLoop tep qpg 0 0 #[]
  let tau := Generated.StrictHensel.modCoeffOutput tauRaw (m : Int)
  let tRaw := Generated.StrictHensel.pairVecAddLoop factorNode.t
    (Generated.StrictHensel.scaleCoeffs tau (m : Int)) 0 0 #[]
  let tNew := Generated.StrictHensel.modCoeffOutput tRaw (m ^ 2 : Int)
  let output : HenselNode := { factorNode with s := sNew, t := tNew }
  have hhFalse : factorNode.h.isEmpty = false := by
    simpa [Array.isEmpty_iff] using (show factorNode.h ≠ #[] by
      intro hempty
      have hsize : factorNode.h.size = 0 := by rw [hempty]; rfl
      exact (Nat.ne_of_gt hh) hsize)
  have hsgRun : (strictHenselRawOps termination).mul factorNode.s
      factorNode.g = .ok sg := rfl
  have hthRun : (strictHenselRawOps termination).mul factorNode.t
      factorNode.h = .ok th := rfl
  have honeMinusRun : (strictHenselRawOps termination).sub one sg =
      .ok oneMinusSg := rfl
  have hdifferenceRun : (strictHenselRawOps termination).sub oneMinusSg th =
      .ok difference := rfl
  have hsepRun : (strictHenselRawOps termination).mul factorNode.s ep =
      .ok sep := rfl
  have hdivmodRun :
      Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination sep
        factorNode.h (m : Int) = .ok qr := by
    simp [Generated.StrictHensel.__upoly_divmod_mod_raw_ir, hhFalse,
      hdivmodValid, hinvert, Generated.StrictHensel.__upoly_mod_coeff_raw_ir,
      reduced, trace, qr]
    rw [dif_pos hdivmodValid]
  have hsRawRun : (strictHenselRawOps termination).add factorNode.s
      (Generated.StrictHensel.scaleCoeffs qr.2 (m : Int)) = .ok sRaw := rfl
  have hsNewRun : Generated.StrictHensel.__upoly_mod_coeff_raw_ir sRaw
      (m ^ 2 : Int) = .ok sNew := rfl
  have htepRun : (strictHenselRawOps termination).mul factorNode.t ep =
      .ok tep := rfl
  have hqpgRun : (strictHenselRawOps termination).mul qr.1 factorNode.g =
      .ok qpg := rfl
  have htauRawRun : (strictHenselRawOps termination).add tep qpg =
      .ok tauRaw := rfl
  have htauRun : Generated.StrictHensel.__upoly_mod_coeff_raw_ir tauRaw
      (m : Int) = .ok tau := rfl
  have htRawRun : (strictHenselRawOps termination).add factorNode.t
      (Generated.StrictHensel.scaleCoeffs tau (m : Int)) = .ok tRaw := rfl
  have htNewRun : Generated.StrictHensel.__upoly_mod_coeff_raw_ir tRaw
      (m ^ 2 : Int) = .ok tNew := rfl
  have hsemantic := henselBezoutCorrection_from_raw_runs termination factorNode
    m hm sg th oneMinusSg difference sep qr.1 qr.2 sRaw sNew tep qpg
    tauRaw tau tRaw tNew hsgRun hthRun (by simpa [one] using honeMinusRun)
    hdifferenceRun (by
      simpa [sg, th, one, oneMinusSg, difference] using hdivisible)
    hsepRun hh hhDegree hhHead (by
      simpa [sg, th, one, oneMinusSg, difference, ep, sep] using hsepBound)
    hinvert hdivmodRun hsRawRun hsNewRun htepRun hqpgRun htauRawRun htauRun
    htRawRun htNewRun hbezoutInput
  refine ⟨output, ?_, ?_⟩
  · have hm2 : (m : Int) * (m : Int) = (m ^ 2 : Int) := by
      norm_num [pow_two]
    rw [Generated.StrictHensel.__hensel_step_bezout_phase_raw_ir]
    dsimp only [strictHenselRawOps, Generated.StrictHensel.__upoly_mul_raw_ir,
      Generated.StrictHensel.__upoly_add_raw_ir,
      Generated.StrictHensel.__upoly_sub_raw_ir]
    simp only [Bind.bind, Except.bind]
    rw [show Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination
        (Generated.StrictHensel.pairVecMulHeapLoop
          (Generated.StrictHensel.pairVecMulProducts factorNode.s
            (Generated.StrictHensel.divideThenReduceCoeffs
              (Generated.StrictHensel.pairVecSubLoop
                (Generated.StrictHensel.pairVecSubLoop one sg 0 0 #[])
                th 0 0 #[]) (m : Int))) #[])
        factorNode.h (m : Int) = .ok qr by
          simpa [oneMinusSg, difference, ep, sep] using hdivmodRun]
    simp only [Except.bind]
    rw [hm2]
    rw [show Generated.StrictHensel.__upoly_mod_coeff_raw_ir
        (Generated.StrictHensel.pairVecAddLoop factorNode.s
          (Generated.StrictHensel.scaleCoeffs qr.2 (m : Int)) 0 0 #[])
        (m ^ 2 : Int) = .ok sNew by simpa [sRaw] using hsNewRun]
    simp only [Except.bind]
    rw [show Generated.StrictHensel.__upoly_mod_coeff_raw_ir
        (Generated.StrictHensel.pairVecAddLoop tep qpg 0 0 #[]) (m : Int) =
          .ok tau by simpa [tauRaw] using htauRun]
    simp only [Except.bind]
    rw [show Generated.StrictHensel.__upoly_mod_coeff_raw_ir
        (Generated.StrictHensel.pairVecAddLoop factorNode.t
          (Generated.StrictHensel.scaleCoeffs tau (m : Int)) 0 0 #[])
        (m ^ 2 : Int) = .ok tNew by simpa [tRaw] using htNewRun]
    rfl
  · exact ⟨hsemantic.1, hsemantic.2.1, hsemantic.2.2, rfl, rfl⟩

/-- Each raw contribution must fit *before* combining equal powers. A bound
on the final polynomial would miss cancellation, notably in s*g + t*h. -/
def ProductDegreesFit (a b : SparsePolyZZ) : Prop :=
  ∀ ta ∈ a.toList, ∀ tb ∈ b.toList, ta.1.deg + tb.1.deg < 2 ^ 63

theorem ProductDegreesFit.signed {a b : SparsePolyZZ} (h : ProductDegreesFit a b)
    (product : Generated.StrictHensel.MulProduct)
    (hp : product ∈ Generated.StrictHensel.pairVecMulProducts a b) :
    (Int64.ofNat product.degree).toInt = product.degree := by
  simp only [Generated.StrictHensel.pairVecMulProducts, List.mem_flatMap, List.mem_map] at hp
  obtain ⟨x, hx, y, hy, rfl⟩ := hp
  exact Int64.toInt_ofNat_of_lt (h x hx y hy)

/-- The three products shared by the two correction phases. The quotient is
the one returned by the actual modular division in this phase. -/
def CorrectionProductsFit (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (difference : SparsePolyZZ) (m : Nat) : Prop :=
  let err := Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)
  let dividend := Generated.StrictHensel.pairVecMulHeapLoop (Generated.StrictHensel.pairVecMulProducts node.s err) #[]
  ProductDegreesFit node.s err ∧ ProductDegreesFit node.t err ∧
    ∀ qr, Generated.StrictHensel.__upoly_divmod_mod_raw_ir termination dividend node.h (m : Int) = .ok qr →
      ProductDegreesFit qr.1 node.g

def FactorProductsFit (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f : SparsePolyZZ) (m : Nat) : Prop :=
  let gh := Generated.StrictHensel.pairVecMulHeapLoop (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
  ProductDegreesFit node.g node.h ∧
    CorrectionProductsFit termination node (Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]) m

def BezoutProductsFit (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (m : Nat) : Prop :=
  let sg := Generated.StrictHensel.pairVecMulHeapLoop (Generated.StrictHensel.pairVecMulProducts node.s node.g) #[]
  let th := Generated.StrictHensel.pairVecMulHeapLoop (Generated.StrictHensel.pairVecMulProducts node.t node.h) #[]
  let diff := Generated.StrictHensel.pairVecSubLoop (Generated.StrictHensel.pairVecSubLoop #[(⟨0⟩, 1)] sg 0 0 #[]) th 0 0 #[]
  ProductDegreesFit node.s node.g ∧ ProductDegreesFit node.t node.h ∧
    CorrectionProductsFit termination node diff m

/-- Safety and exact-divisibility facts required by the second source phase.
This structure contains no semantic output or correction witness. -/
structure BezoutPhasePreconditions
    (termination : Generated.StrictHensel.DivmodTermination)
    (factorNode : HenselNode) (m : Nat) : Prop where
  productsFit : BezoutProductsFit termination factorNode m
  hNonempty : 0 < factorNode.h.size
  hDegree : factorNode.h[0]!.1.deg < 2 ^ 63
  hHead : HeadDominates factorNode.h
  hInvertible : (ZZ.invert 0 factorNode.h[0]!.2 (m : Int)).1 = true
  differenceDivisible :
    let sg := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g) #[]
    let th := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h) #[]
    let oneMinusSg := Generated.StrictHensel.pairVecSubLoop
      (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
    let difference := Generated.StrictHensel.pairVecSubLoop oneMinusSg th 0 0 #[]
    ∀ term ∈ difference.toList, (m : Int) ∣ term.2
  sepBound :
    let sg := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g) #[]
    let th := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h) #[]
    let oneMinusSg := Generated.StrictHensel.pairVecSubLoop
      (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
    let difference := Generated.StrictHensel.pairVecSubLoop oneMinusSg th 0 0 #[]
    let ep := Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)
    let sep := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts factorNode.s ep) #[]
    DegreesBound sep
  divmodValid :
    let sg := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g) #[]
    let th := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h) #[]
    let oneMinusSg := Generated.StrictHensel.pairVecSubLoop
      (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
    let difference := Generated.StrictHensel.pairVecSubLoop oneMinusSg th 0 0 #[]
    let ep := Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)
    let sep := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts factorNode.s ep) #[]
    termination.inputValid factorNode.h
      (Generated.StrictHensel.modCoeffOutput sep (m : Int))

/-- Complete algorithm invariant for the generated quadratic Hensel step.
It records only source safety, representation bounds, exact divisibility, and
the input L2 invariant.  The intermediate factor node is universally tied to
the unique generated first-phase execution. -/
structure HenselStepRefinementInvariant
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f : SparsePolyZZ) (m : Nat) : Prop where
  positiveModulus : 0 < m
  productsFit : FactorProductsFit termination node f m
  inputInvariant : HenselNodeInvariant f m node
  targetCanonical : StrictPolynomialMod.SparsePolyZZCanonical f
  gCanonical : StrictPolynomialMod.SparsePolyZZCanonical node.g
  hCanonical : StrictPolynomialMod.SparsePolyZZCanonical node.h
  hNonempty : 0 < node.h.size
  hDegree : node.h[0]!.1.deg < 2 ^ 63
  hHead : HeadDominates node.h
  hInvertible : (ZZ.invert 0 node.h[0]!.2 (m : Int)).1 = true
  factorDifferenceDivisible :
    let gh := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
    let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
    ∀ term ∈ difference.toList, (m : Int) ∣ term.2
  factorSeBound :
    let gh := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
    let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
    let e := Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)
    let se := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts node.s e) #[]
    DegreesBound se
  factorDivmodValid :
    let gh := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
    let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
    let e := Generated.StrictHensel.divideThenReduceCoeffs difference (m : Int)
    let se := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts node.s e) #[]
    termination.inputValid node.h
      (Generated.StrictHensel.modCoeffOutput se (m : Int))
  bezoutReady : ∀ factorNode,
    Generated.StrictHensel.__hensel_step_factor_phase_raw_ir
        (strictHenselRawOps termination) node f (m : Int) = .ok factorNode →
    BezoutPhasePreconditions termination factorNode m

set_option maxHeartbeats 0 in
/-- Final strict refinement of the generated C++ `__hensel_step` entry.
The output is obtained solely by executing its two generated raw phases. -/
theorem __hensel_step_raw_ir_refines
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f : SparsePolyZZ) (m : Nat)
    (hinvariant : HenselStepRefinementInvariant termination node f m) :
    ∃ output,
      Generated.StrictHensel.__hensel_step_raw_ir
          (strictHenselRawOps termination) node f (m : Int) = .ok output ∧
      HenselStepCorrect f m node output := by
  rcases __hensel_step_factor_phase_raw_ir_refines termination node f m
      hinvariant.positiveModulus hinvariant.targetCanonical
      hinvariant.gCanonical hinvariant.hCanonical
      hinvariant.hNonempty hinvariant.hDegree
      hinvariant.hHead hinvariant.hInvertible
      hinvariant.factorDifferenceDivisible hinvariant.factorSeBound
      hinvariant.factorDivmodValid
      hinvariant.inputInvariant with
    ⟨factorNode, hfactorRun, hfactorProduct, hgPreserved, hhPreserved,
      hsUnchanged, htUnchanged, hgCanonical, hhCanonical, hhPhysical,
      hgReduced⟩
  have hready := hinvariant.bezoutReady factorNode hfactorRun
  have hfactorBezout :
      toPolyMod m factorNode.s * toPolyMod m factorNode.g +
        toPolyMod m factorNode.t * toPolyMod m factorNode.h = 1 := by
    rw [hsUnchanged, htUnchanged, hgPreserved, hhPreserved]
    exact hinvariant.inputInvariant.2
  rcases __hensel_step_bezout_phase_raw_ir_refines termination factorNode m
      hinvariant.positiveModulus hready.hNonempty hready.hDegree hready.hHead
      hready.hInvertible hready.differenceDivisible hready.sepBound
      hready.divmodValid
      hfactorBezout with
    ⟨output, hbezoutRun, hbezout, hsPreserved, htPreserved,
      hgUnchanged, hhUnchanged⟩
  refine ⟨output, ?_, ?_⟩
  · change (Generated.StrictHensel.__hensel_step_factor_phase_raw_ir
        (strictHenselRawOps termination) node f (m : Int) >>= fun factorNode =>
      Generated.StrictHensel.__hensel_step_bezout_phase_raw_ir
        (strictHenselRawOps termination) factorNode (m : Int)) = .ok output
    rw [hfactorRun]
    exact hbezoutRun
  · constructor
    · constructor
      · rw [hgUnchanged, hhUnchanged]
        exact hfactorProduct
      · exact hbezout
    constructor
    · rw [hgUnchanged]
      exact hgPreserved
    constructor
    · rw [hhUnchanged]
      exact hhPreserved
    constructor
    · calc
        toPolyMod m output.s = toPolyMod m factorNode.s := hsPreserved
        _ = toPolyMod m node.s := by rw [hsUnchanged]
    constructor
    · calc
        toPolyMod m output.t = toPolyMod m factorNode.t := htPreserved
        _ = toPolyMod m node.t := by rw [htUnchanged]
    constructor
    · rw [hgUnchanged]
      exact hgCanonical
    constructor
    · rw [hhUnchanged]
      exact hhCanonical
    · constructor
      · intro head tail hhList hmOne
        rw [hhUnchanged]
        exact hhPhysical head tail hhList hmOne
      · rw [hgUnchanged]
        exact hgReduced

/-- The first contiguous source phase has a genuine raw-to-safe execution
bridge.  Its only possible source assertion is the modular division by `h`;
all generated heap arithmetic and coefficient-reduction calls are total. -/
theorem __hensel_step_factor_phase_raw_ir_terminates
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f : SparsePolyZZ) (m : ZZ)
    (hh : node.h.isEmpty = false)
    (hvalid :
      let gh := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
      let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
      let e := Generated.StrictHensel.divideThenReduceCoeffs difference m
      let se := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts node.s e) #[]
      termination.inputValid node.h
        (Generated.StrictHensel.modCoeffOutput se m))
    (hinvert : (ZZ.invert 0 node.h[0]!.2 m).1 = true) :
    ∃ output,
      Generated.StrictHensel.__hensel_step_factor_phase_raw_ir
          (strictHenselRawOps termination) node f m = .ok output := by
  let gh := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
  let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
  let e := Generated.StrictHensel.divideThenReduceCoeffs difference m
  let se := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts node.s e) #[]
  rcases __upoly_divmod_mod_raw_ir_terminates termination se node.h m hh
      hvalid hinvert with ⟨q, r, hdivmod⟩
  unfold Generated.StrictHensel.__hensel_step_factor_phase_raw_ir
    strictHenselRawOps Generated.StrictHensel.__upoly_mul_raw_ir
    Generated.StrictHensel.__upoly_add_raw_ir
    Generated.StrictHensel.__upoly_sub_raw_ir
  simp only [Bind.bind, Except.bind]
  dsimp [se, e, difference, gh] at hdivmod
  rw [hdivmod]
  simp only [Bind.bind, Except.bind]
  exact ⟨_, rfl⟩

/-- Matching raw-to-safe bridge for the second contiguous source phase. -/
theorem __hensel_step_bezout_phase_raw_ir_terminates
    (termination : Generated.StrictHensel.DivmodTermination)
    (factorNode : HenselNode) (m : ZZ)
    (hh : factorNode.h.isEmpty = false)
    (hvalid :
      let sg := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g) #[]
      let th := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h) #[]
      let oneMinusSg := Generated.StrictHensel.pairVecSubLoop
        (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
      let difference := Generated.StrictHensel.pairVecSubLoop oneMinusSg th 0 0 #[]
      let ep := Generated.StrictHensel.divideThenReduceCoeffs difference m
      let sep := Generated.StrictHensel.pairVecMulHeapLoop
        (Generated.StrictHensel.pairVecMulProducts factorNode.s ep) #[]
      termination.inputValid factorNode.h
        (Generated.StrictHensel.modCoeffOutput sep m))
    (hinvert : (ZZ.invert 0 factorNode.h[0]!.2 m).1 = true) :
    ∃ output,
      Generated.StrictHensel.__hensel_step_bezout_phase_raw_ir
          (strictHenselRawOps termination) factorNode m = .ok output := by
  let sg := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g) #[]
  let th := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h) #[]
  let oneMinusSg := Generated.StrictHensel.pairVecSubLoop
    (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
  let difference := Generated.StrictHensel.pairVecSubLoop oneMinusSg th 0 0 #[]
  let ep := Generated.StrictHensel.divideThenReduceCoeffs difference m
  let sep := Generated.StrictHensel.pairVecMulHeapLoop
    (Generated.StrictHensel.pairVecMulProducts factorNode.s ep) #[]
  rcases __upoly_divmod_mod_raw_ir_terminates termination sep factorNode.h m
      hh hvalid hinvert with ⟨q, r, hdivmod⟩
  unfold Generated.StrictHensel.__hensel_step_bezout_phase_raw_ir
    strictHenselRawOps Generated.StrictHensel.__upoly_mul_raw_ir
    Generated.StrictHensel.__upoly_add_raw_ir
    Generated.StrictHensel.__upoly_sub_raw_ir
  simp only [Bind.bind, Except.bind]
  dsimp [sep, ep, difference, oneMinusSg, th, sg] at hdivmod
  rw [hdivmod]
  simp only [Bind.bind, Except.bind]
  exact ⟨_, rfl⟩

/-- Safety-only invariant at the proof-visible boundary between the two
contiguous statement ranges.  It contains no output specification and cannot
manufacture a result: both fields merely discharge the second concrete C++
division assertion for the uniquely produced factor-phase node. -/
structure HenselStepExecutionInvariant
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f : SparsePolyZZ) (m : ZZ) : Prop where
  inputHNonempty : node.h.isEmpty = false
  inputHInvertible : (ZZ.invert 0 node.h[0]!.2 m).1 = true
  factorDivmodValid :
    let gh := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts node.g node.h) #[]
    let difference := Generated.StrictHensel.pairVecSubLoop f gh 0 0 #[]
    let e := Generated.StrictHensel.divideThenReduceCoeffs difference m
    let se := Generated.StrictHensel.pairVecMulHeapLoop
      (Generated.StrictHensel.pairVecMulProducts node.s e) #[]
    termination.inputValid node.h
      (Generated.StrictHensel.modCoeffOutput se m)
  factorHReady : ∀ factorNode,
    Generated.StrictHensel.__hensel_step_factor_phase_raw_ir
        (strictHenselRawOps termination) node f m = .ok factorNode →
    factorNode.h.isEmpty = false ∧
      (ZZ.invert 0 factorNode.h[0]!.2 m).1 = true ∧
      (let sg := Generated.StrictHensel.pairVecMulHeapLoop
          (Generated.StrictHensel.pairVecMulProducts factorNode.s factorNode.g) #[]
       let th := Generated.StrictHensel.pairVecMulHeapLoop
          (Generated.StrictHensel.pairVecMulProducts factorNode.t factorNode.h) #[]
       let oneMinusSg := Generated.StrictHensel.pairVecSubLoop
          (#[(UMonomial.mk 0, 1)] : SparsePolyZZ) sg 0 0 #[]
       let difference := Generated.StrictHensel.pairVecSubLoop oneMinusSg th 0 0 #[]
       let ep := Generated.StrictHensel.divideThenReduceCoeffs difference m
       let sep := Generated.StrictHensel.pairVecMulHeapLoop
          (Generated.StrictHensel.pairVecMulProducts factorNode.s ep) #[]
       termination.inputValid factorNode.h
          (Generated.StrictHensel.modCoeffOutput sep m))

set_option maxHeartbeats 0 in
/-- Complete raw-to-safe bridge for the generated `__hensel_step` entry.
The witness is obtained only by executing the two exact raw source phases. -/
theorem __hensel_step_raw_ir_terminates
    (termination : Generated.StrictHensel.DivmodTermination)
    (node : HenselNode) (f : SparsePolyZZ) (m : ZZ)
    (hinvariant : HenselStepExecutionInvariant termination node f m) :
    ∃ output,
      Generated.StrictHensel.__hensel_step_raw_ir
          (strictHenselRawOps termination) node f m = .ok output := by
  rcases __hensel_step_factor_phase_raw_ir_terminates termination node f m
      hinvariant.inputHNonempty hinvariant.factorDivmodValid
      hinvariant.inputHInvertible with
    ⟨factorNode, hfactor⟩
  have hready := hinvariant.factorHReady factorNode hfactor
  rcases __hensel_step_bezout_phase_raw_ir_terminates termination factorNode m
      hready.1 hready.2.2 hready.2.1 with ⟨output, hbezout⟩
  refine ⟨output, ?_⟩
  change (Generated.StrictHensel.__hensel_step_factor_phase_raw_ir
      (strictHenselRawOps termination) node f m >>= fun factorNode =>
        Generated.StrictHensel.__hensel_step_bezout_phase_raw_ir
          (strictHenselRawOps termination) factorNode m) = .ok output
  rw [hfactor]
  exact hbezout

end Refinement.StrictHensel
