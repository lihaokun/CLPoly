import CLPoly.Refinement.Pass8Requirements
import CLPoly.Refinement.HenselPass8Divmod

/-! Instantiate the generated open bodies with propositions at each return
and back edge. The invariants quantify over all mutable loop arguments. -/

set_option autoImplicit false

namespace Refinement.Pass8Requirements

open Generated.Pass8HenselDivmod
open Generated.StrictHensel
open StrictHensel
open StrictHensel.Pass8Divmod

/-- Both modulo arms have the same denominator. Every generated back edge
forwards that exact modulus, independently of either iterator and accumulator. -/
def MergeCalls (m : ZZ) : Prop :=
  Requirements.divisorOnly m ∧ Requirements.divisorAhead m ∧
  ∀ (gi ri : Nat) (acc : SparsePolyZZ) (coeff : ZZ) (shift : Int64) (g r : SparsePolyZZ)
    (safe : MergeSafe r g m shift ri gi),
    mergeBody (fun _ => True) (fun _ _ _ _ _ _ nextM _ => nextM = m)
      gi ri acc coeff shift g m r safe

theorem mergeCalls (m : ZZ) (positive : 0 < m) : MergeCalls m := by
  refine ⟨divisorOnly m positive, divisorAhead m positive, ?_⟩
  intro gi ri acc coeff shift g r safe
  simp only [mergeBody]
  split_ifs

/-- A stop does not read the head. Both active branches require the current
head. The merge must keep the modulus and return to the same outer context. -/
def OuterCalls (g : SparsePolyZZ) (inverse m : ZZ) : Prop :=
  ∀ (r q : SparsePolyZZ) (hm : m ≠ 0) (hg : 0 ≤ (get_deg g).toInt),
    outerBody (fun _ _ => True)
      (fun _ _ degree nextG nextInverse nextM =>
        Requirements.remainderHead r ∧ degree = get_deg g ∧ nextG = g ∧
          nextInverse = inverse ∧ nextM = m)
      (fun _ _ _ _ _ divisor modulus remainder resume =>
        Requirements.remainderHead r ∧ divisor = g ∧ modulus = m ∧ remainder = r ∧
        MergeCalls modulus ∧ ∀ output, resume output)
      r q (get_deg g) g inverse m hm hg

theorem outerCalls (g : SparsePolyZZ) (inverse m : ZZ) (positive : 0 < m) :
    OuterCalls g inverse m := by
  intro r q hm hg
  unfold outerBody
  split
  next active =>
    have head := remainderHead r (get_deg g) active
    dsimp only
    split
    · exact ⟨head, rfl, rfl, rfl, rfl⟩
    · exact ⟨head, rfl, rfl, rfl, mergeCalls m positive,
        fun _ => ⟨head, rfl, rfl, rfl, rfl⟩⟩
  · trivial

def HenselCalls (initialQ initialR f g : SparsePolyZZ) (m : ZZ) : Prop :=
  ∃ (live : Requirements.divisorHead g) (hm : m ≠ 0) (hi : (ZZ.invert 0 g[0]!.2 m).1 = true),
  entryBody (fun _ => True)
    (fun _ _ degree divisor inverse modulus _ =>
      degree = get_deg g ∧ divisor = g ∧ modulus = m ∧ OuterCalls divisor inverse modulus)
    initialQ initialR f g m live hm hi

/-- Strict success has to take the successful invert branch. In particular
positivity of the modulus is derived, never imposed as a new hypothesis. -/
theorem henselCalls (term : DivmodTermination) (initialQ initialR f g : SparsePolyZZ)
    (m : ZZ) (result : SparsePolyZZ × SparsePolyZZ)
    (run : __upoly_divmod_mod_raw_ir term f g m = .ok result) :
    HenselCalls initialQ initialR f g m := by
  have head := divisorHead term f g m result run
  have positive : 0 < m := by
    by_contra hn
    have bad : m ≤ 1 := le_trans (le_of_not_gt hn) (by decide : (0 : Int) ≤ 1)
    simp only [__upoly_divmod_mod_raw_ir, __upoly_mod_coeff_raw_ir,
      ZZ.invert, ZZ.invertImpl, if_pos bad] at run
    split at run <;> try contradiction
    split at run <;> simp at run
  simp only [__upoly_divmod_mod_raw_ir, __upoly_mod_coeff_raw_ir] at run
  split at run <;> try contradiction
  split at run <;> try contradiction
  split at run <;> try contradiction
  exact ⟨head, ne_of_gt positive, by assumption, rfl, rfl, rfl, outerCalls _ _ _ positive⟩

/-- On the existing representable, canonical division domain, obtain both
the actual Pass 8 trace and the modular polynomial identity with the same
arrays. No additional guard or successful-execution premise is needed. -/
theorem henselEntry (term : DivmodTermination)
    (initialQ initialR f g : SparsePolyZZ) (m : Nat)
    (cf : StrictPolynomialMod.SparsePolyZZCanonical f)
    (cg : StrictPolynomialMod.SparsePolyZZCanonical g)
    (bf : DegreesBound f) (bg : DegreesBound g)
    (ne : 0 < g.size)
    (valid : term.inputValid g (modCoeffOutput f (m : Int)))
    (invertible : (ZZ.invert 0 g[0]!.2 (m : Int)).1 = true) :
    HenselCalls initialQ initialR f g (m : Int) ∧ ∃ q r,
      __upoly_divmod_mod_raw_ir term f g (m : Int) = .ok (q, r) ∧
      EntryRun initialQ initialR f g (m : Int) (q, r) ∧
      toPolyMod m r + toPolyMod m q * toPolyMod m g = toPolyMod m f := by
  have degree : g[0]!.1.deg < 2 ^ 63 := by
    rw [getElem!_pos g 0 ne]
    exact bg g[0] (by simp)
  obtain ⟨q, r, run, semantic⟩ := __upoly_divmod_mod_raw_ir_refines term f g m
    ne degree (canonical_headDominates g ne cg) bf valid invertible
  exact ⟨henselCalls term initialQ initialR f g m (q, r) run, q, r, run,
    pass8_modDivmod_of_strict_success term initialQ initialR f g m cf cg bf bg _ run,
    semantic⟩

end Refinement.Pass8Requirements
