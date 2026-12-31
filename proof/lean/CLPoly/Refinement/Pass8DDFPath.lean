import CLPoly.Refinement.Pass8Requirements

/-! Path certificate for the five generated DDF requirements. The final
remainder is indexed by the actual generated loop result. Both recursive
edges require strict decrease, so the arithmetic fault has no certificate. -/
set_option autoImplicit false

namespace Refinement.Pass8Requirements

open CLPoly.Math
open Refinement.StrictDDF
open Generated.StrictDDF (_loop___ddf_Zp_0_ir ddfWellFoundedMeasure
  __upoly_make_monic_ir __upoly_powmod_ir __upoly_subtract_x_ir __upoly_mod_ir)

/-- Obligations up to and including the post-loop output branch. -/
def DDFPath (p d : UInt64) (f h : SparsePolyZp)
    (result : Array (SparsePolyZp × UInt64))
    (out : RawExec (Int64 × SparsePolyZp × Array (SparsePolyZp × UInt64))) : Prop :=
  Generated.StrictDDF.Requirements.twiceDegree d ∧
  if get_deg f < (2 * d).toInt64 then
    out = .ok (0, f, result) ∧
    ((!f.isEmpty && get_deg f > 0) = true →
      ∃ live : Generated.StrictDDF.Requirements.makeMonicHead f,
      Generated.StrictDDF.Requirements.outputDegree (__upoly_make_monic_ir f live).2)
  else
    ∃ live : Generated.StrictDDF.Requirements.powmodHead f,
    let power := __upoly_powmod_ir h (p.toNat : Int) f live
    let gd := polynomial_GCD (__upoly_subtract_x_ir power p) f
    if (!gd.isEmpty && get_deg gd > 0) then
      ∃ hlive : Generated.StrictDDF.Requirements.makeMonicHead gd,
      let factor := (__upoly_make_monic_ir gd hlive).2
      let q := (pair_vec_div SparsePolyZp.empty f factor (SparsePolyZp.comp f)).normalization
      if dec : ddfWellFoundedMeasure q (d+1) < ddfWellFoundedMeasure f d then
        DDFPath p (d+1) q (__upoly_mod_ir power q) (result.push (factor, d)) out
      else False
    else
      if dec : ddfWellFoundedMeasure f (d+1) < ddfWellFoundedMeasure f d then
        DDFPath p (d+1) f power result out
      else False
termination_by ddfWellFoundedMeasure f d
decreasing_by all_goals exact dec

theorem ddfLoopPath (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (original : Polynomial (ZMod this._p.toNat))
    (d : UInt64) (f h : SparsePolyZp) (result : Array (SparsePolyZp × UInt64))
    (inv : DDFLoopInvariant this original d f h result this._p) :
    DDFPath this._p d f h result (_loop___ddf_Zp_0_ir d f h result this._p) := by
  rw [DDFPath]
  refine ⟨twiceDegree inv, ?_⟩
  have hfit : (2 : UInt64) * d ≤ 9223372036854775807 := twiceDegree inv
  rw [_loop___ddf_Zp_0_ir]
  simp only [if_pos hfit]
  by_cases stop : get_deg f < (2 * d).toInt64
  · simp only [if_pos stop]
    refine ⟨trivial, fun active => ?_⟩
    have pos : 0 < get_deg f := by
      have parts : f.isEmpty = false ∧ get_deg f > 0 := by simpa using active
      exact parts.2
    have run := strictMakeMonicIR_eq_of_monic this f inv.fStar_canonical
      (powmodHead inv) inv.p3
    exact ⟨makeMonicHead f f run, outputDegree inv pos⟩
  · have head := powmodHead inv
    have nonempty : 0 < f.size := head
    obtain ⟨power, gd, powRun, gcdRun, pc, ps, gc, gs⟩ :=
      strictDDFRawPrefix this original d f h result this._p inv stop
    have hp : __upoly_powmod_ir h (this._p.toNat : Int) f nonempty = power := by
      simpa only [strictPowmodIR, dif_pos nonempty, Except.ok.injEq] using powRun
    have hg : polynomial_GCD (__upoly_subtract_x_ir power this._p) f = gd := by
      simpa only [strictDDFGCDIR, Except.ok.injEq] using gcdRun
    simp only [if_neg stop, dif_pos nonempty, hp, hg]
    refine ⟨head, ?_⟩
    by_cases split : (!gd.isEmpty && get_deg gd > 0) = true
    case neg =>
      obtain ⟨next, decrease⟩ := DDFLoopInvariant.noSplit this original d f h result
        this._p power gd inv stop pc ps gc gs (Bool.eq_false_iff.mpr split)
      simp only [if_neg split, dif_neg split, dif_pos decrease]
      exact ddfLoopPath this original (d+1) f power result next
    case pos =>
      obtain ⟨q, nextH, monicRun, divRun, normal, modRun, _, _, _, _, next, decrease⟩ :=
        strictDDFRawSplitSuffix this original d f h result this._p power gd
          inv stop pc ps gc gs split
      have safe := makeMonicHead gd gd monicRun
      have ne : 0 < gd.size := safe
      have monic : (__upoly_make_monic_ir gd ne).2 = gd := by
        simpa only [strictMakeMonicIR, dif_pos ne, Except.ok.injEq] using monicRun
      have div : pair_vec_div SparsePolyZp.empty f gd (SparsePolyZp.comp f) = q := by
        simpa only [strictExactDivIR, Except.ok.injEq] using divRun
      have reduce : __upoly_mod_ir power q = nextH := by
        simpa only [strictModIR, Except.ok.injEq, normal] using modRun
      simp only [if_pos split, dif_pos split]
      refine ⟨safe, ?_⟩
      simp only [monic, div, normal, reduce, id_eq, dif_pos decrease]
      exact ddfLoopPath this original (d+1) q nextH (result.push (gd, d)) next
termination_by ddfWellFoundedMeasure f d
decreasing_by all_goals exact decrease

def DDFEntryPath (f : SparsePolyZp) : Prop :=
  Generated.StrictDDF.Requirements.ddfHead f ∧
  let p := (SparsePolyZp.front! f).2.prime
  let x := #[(UMonomial.mk (1 : Int64), Generated.StrictDDF.__make_zp_ir (1 : Int64) p)]
  DDFPath p 1 f x #[] (_loop___ddf_Zp_0_ir 1 f x #[] p)

/-- Derive the prime match required by strictDDFEntryIR_refines_ddf from
canonicality, after establishing nonemptiness from monicity. -/
theorem ddfEntry (this : DenseUPolyZp) [Fact (Nat.Prime this._p.toNat)]
    (f : SparsePolyZp)
    (canonical : SparsePolyZp.Canonical this._p.toNat f)
    (degree : ∀ term ∈ f.toList, term.1.deg < 2 ^ 62)
    (monic : (SparsePolyZp.toPoly this._p.toNat f).Monic)
    (squarefree : Squarefree (SparsePolyZp.toPoly this._p.toNat f)) :
    DDFEntryPath f ∧ ∃ output,
      Generated.StrictDDF.__ddf_Zp_raw_ir f = .ok output ∧
      ddfResultToL2 this._p.toNat output = ddf (SparsePolyZp.toPoly this._p.toNat f) := by
  have ne := StrictSquarefreeZp.sparsePolyZp_size_pos_of_toPoly_ne_zero
    this._p.toNat f monic.ne_zero
  have hp : f[0]!.2.prime = this._p := by
    rw [getElem!_pos f 0 ne]
    exact UInt64.toNat_inj.mp (canonical.1 f[0] (by simp)).1
  obtain ⟨out, run, semantic, _⟩ :=
    strictDDFEntryIR_refines_ddf this f hp canonical degree monic squarefree
  refine ⟨⟨ddfHead f out run, ?_⟩, out, run, semantic⟩
  simp only [SparsePolyZp.front!, hp]
  exact ddfLoopPath this _ _ _ _ _
    (DDFLoopInvariant.initial this f this._p rfl canonical degree monic squarefree)

end Refinement.Pass8Requirements
