"""Generate the well-founded C++ ``__select_prime`` control flow."""

from __future__ import annotations

import argparse
import json
import re
from textwrap import dedent, indent
from pathlib import Path

from build_pass8_corpus import AST_CACHE, verify_aggregate_sources, lower_to_mir
from build_strict_factor_zp import edit, lift_call, checked_range_loop
from pass8_codegen import emit_template
from ir_types import ArithmeticSite, BaseType, BinOp, Call, Lit, NamedType, RequireStmt, UnaryOp, Var
from pass5_operator_resolve import execution_nodes, verify_execution_sites


OUT = Path(__file__).resolve().parents[2] / "lean/CLPoly/Generated/StrictSelectPrime.lean"


def verify_selection(root):
    verify_execution_sites(root)
    i32, i64, boolean = BaseType.INT32, BaseType.INT64, BaseType.BOOL
    site = ArithmeticSite(root.lean_name, 0, "neg", i32)
    if list(execution_nodes(root)) != [UnaryOp("-", Lit(1, i32), i32, site)]:
        raise ValueError("unexpected select-prime negation")
    f = Var("f", 0, NamedType("SparsePolyZZ"))
    checks = [(i, s.cond) for i, s in enumerate(root.cfg.blocks[0].stmts)
              if isinstance(s, RequireStmt) and s.source == "assert"]
    guard = BinOp("&&", UnaryOp("!", Call("Array.isEmpty", [f], None), boolean),
                  BinOp(">=", Call("get_deg", [f], i64), Lit(2, i64), boolean), boolean)
    if checks != [(0, guard)]:
        raise ValueError("unexpected select-prime assertion")


def pass8_parts(ast):
    root = lower_to_mir(ast)
    verify_selection(root)
    parts = {f.base_name: emit_template(f) for f in (*root.aux_defs, root)}
    if set(parts) != {"__select_prime", "_lambda___select_prime_upoly_1",
                      "_loop___select_prime_upoly_0", "_loop___select_prime_upoly_1",
                      "_loop___select_prime_upoly_2"}:
        raise ValueError("unexpected Pass 8 select-prime call closure")
    return parts


def component_loop(source: str) -> str:
    _, body = source.split("\n", 1)
    body = edit(body, "((0 : Int64), __rangefor_cont_0_2, irr_factors_2, rng_4)",
                ".ok (irr_factors_2, rng_4)")
    body = edit(body, "let rng_5 : Rng", "let rng_5 : State")
    body = edit(body, "_loop___select_prime_upoly_1_ir __rangefor_idx_0_3 __rangefor_cont_0_3 irr_factors_3 rng_5",
                "factorComponentsLoop ops __rangefor_cont_0_3 __rangefor_idx_0_3 rng_5 irr_factors_3")
    body = lift_call(body, "__refret_1_1", "__edf_Zp_ir edf_out_1 gk_1 dk_1 rng_4",
                     "ops.edf edf_out_1 gk_1 dk_1 rng_4")
    return """def factorComponentsLoop {State : Type} (ops : CandidateRawOps State)
    (__rangefor_cont_0_2 : Array (SparsePolyZp × UInt64)) (__rangefor_idx_0_2 : Nat)
    (rng_4 : State) (irr_factors_2 : Array SparsePolyZp) :
    RawExec (Array SparsePolyZp × State) :=
""" + body + "\ndecreasing_by simp only [Array.size_set]; omega"


ADVANCE = "bb_3 p_2 deg_f_1 f lc_f_1 max_tries_1 next_p_1 tried_2 rng_2 best_count_2 best_4"


def split_search(source: str) -> tuple[str, str]:
    # Split the emitted CFG at the boundary where candidate factors have
    # been collected. A source continue before this boundary is a rejection.
    _, found, body = source.partition("  if (tried_2 < max_tries_1) then\n")
    if not found:
        raise ValueError("expected the Pass 8 attempt guard")
    candidate, found, search = body.partition("            let nfactors_1 : Nat :=")
    if not found:
        raise ValueError("expected the Pass 8 factor-count decision")
    return candidate, "            let nfactors_1 : Nat :=" + search


def candidate_body(source: str) -> str:
    body, _ = split_search(source)
    # The source increments tried after passing its filters; the enclosing
    # loop owns that counter. This cut returns exactly the source payload.
    body = edit(body, "            let tried_4 : Nat := (tried_2 + (1 : Nat))\n", "")
    body = edit(body, "    let lc_mod_1 : ZZ := ((0 : Int))\n", "")
    body = edit(body, "            let __rangefor_cont_0_2 : Array (SparsePolyZp × UInt64) := __loop_ret___select_prime_upoly_1_1.2.1\n", "")
    body = edit(body, "            let _ddf_2 : Array (SparsePolyZp × UInt64) := __rangefor_cont_0_2\n", "")
    body = edit(body, "__loop_ret___select_prime_upoly_1_1.2.2.1", "__loop_ret___select_prime_upoly_1_1.1")
    body = edit(body, "let rng_4 : Rng := __loop_ret___select_prime_upoly_1_1.2.2.2",
                "let rng_4 : State := __loop_ret___select_prime_upoly_1_1.2")
    if body.count(ADVANCE) != 4:
        raise ValueError("expected the four Pass 8 rejection edges")
    body = body.replace(ADVANCE, ".ok (.skip rng_2)")
    body += "            .ok (.factored fp_2 irr_factors_2 rng_4)"
    for binding, src, dst in (
        ("__loop_ret___select_prime_upoly_1_1",
         "_loop___select_prime_upoly_1_ir __rangefor_idx_0_1 __rangefor_cont_0_1 irr_factors_1 rng_2",
         "factorComponentsLoop ops __rangefor_cont_0_1 __rangefor_idx_0_1 rng_2 irr_factors_1"),
        ("ddf_1", "__ddf_Zp_ir fp_2", "ops.ddf fp_2"),
        ("__refret_0_1", "__upoly_make_monic_ir fp_1", "ops.makeMonic fp_1"),
        ("g_1", "polynomial_GCD fp_1 fp_deriv_1", "ops.gcd fp_1 fp_deriv_1"),
        ("fp_deriv_1", "derivative fp_1", "ops.derivative fp_1"),
        ("fp_1", "polynomial_mod f p_2", "ops.polynomialMod f p_2"),
        ("lc_mod_2", "ZZ.fdiv_r lc_mod_1 lc_f_1 ((p_2).toNat : Int)", "ops.lcMod lc_f_1 p_2"),
    ):
        body = lift_call(body, binding, src, dst)
    return """def tryCandidateRaw {State : Type} (ops : CandidateRawOps State)
    (f : SparsePolyZZ) (deg_f_1 : Int64) (lc_f_1 : ZZ) (p_2 : UInt64)
    (rng_2 : State) : RawExec (CandidateResult State) :=
""" + indent(dedent(body), "  ")


def checked_pattern(source: str, pattern: str, context: str):
    match = re.fullmatch(pattern, source)
    if match is None:
        raise ValueError(f"unexpected Pass 8 select-prime {context}")
    return match


def search_parts(loop: str, entry: str, step_prime: str):
    _, tail = split_search(loop)
    # Read the accept/update guards, both next states, and both loop exits
    # from the emitted CFG. Reject changes to the continue/return routing.
    tail = tail.splitlines()
    if tail[-1].startswith("termination_by "):
        tail.pop()
    (count, small, success, else_large, better, new_count, best_prime, best_factors,
     improve, else_keep, keep, else_done, done) = map(str.strip, tail)
    checked_pattern(count, r"let nfactors_1 : Nat := \(Array.size irr_factors_2\)", "factor count")
    small = checked_pattern(small, r"if \((.+)\) then", "early return guard")[1]
    better = checked_pattern(better, r"if \((.+)\) then", "strict improvement guard")[1]
    checked_pattern(new_count, r"let best_count_4 : Nat := nfactors_1", "best count")
    transition = "bb_38 p_2 deg_f_1 f lc_f_1 max_tries_1 next_p_1 tried_4 rng_4 "
    if ((success, else_large, improve, else_keep, keep, else_done, done) !=
            ("((1 : Int64), best_4, fp_2, irr_factors_2, p_2)", "else",
             transition + "best_count_4 best_12", "else",
             transition + "best_count_2 best_4", "else",
             "((0 : Int64), best_4, default, default, p_2)")):
        raise ValueError("unexpected Pass 8 select-prime control edge")
    prime_rhs = checked_pattern(best_prime,
        r"let best_11 : PrimeSelectionResult := (.+)", "best prime")[1]
    factors_rhs = checked_pattern(best_factors,
        r"let best_12 : PrimeSelectionResult := (.+)", "best factors")[1]
    best_update = ("let best_11 := " + prime_rhs.replace("best_4", "state.best").replace("p_2", "state.p")
                   + "\n          " + factors_rhs.replace("irr_factors_2", "factors"))
    expected_step = (
        "  if use_large_prime then\n"
        "    (prev_prime_64 cur)\n"
        "  else\n"
        "    (next_prime_64 cur)")
    if step_prime.split("\n", 1)[1] != expected_step:
        raise ValueError("unexpected prime enumeration direction")
    for line in (
        "let p_3 : UInt64 := (next_p_1 p_2)",
        "_loop___select_prime_upoly_2_ir tried_3 p_3 rng_3 best_count_3 best_5 deg_f_1 f lc_f_1 max_tries_1 next_p_1",
        "bb_3 p_2 deg_f_1 f lc_f_1 max_tries_1 next_p_1 tried_4 rng_4 best_count_5 best_13",
        "let tried_4 : Nat := (tried_2 + (1 : Nat))",
    ):
        if loop.count(line) != 1:
            raise ValueError(f"unexpected successor in Pass 8 select-prime: {line}")
    # Convert the tagged Pass 8 exit to the two result continuations that
    # the enclosing source entry actually observes.
    ret = entry.split("  if (__loop_ret___select_prime_upoly_2__kind_1 == (0 : Int64)) then\n", 1)[1]
    expected_ret = (
        "    let best_14 : PrimeSelectionResult := { best_4 with irreducible := false }\n"
        "    ((best_14 : PrimeSelectionResult))\n"
        "  else\n"
        "    let best_6 : PrimeSelectionResult := { best_4 with prime := p_2 }\n"
        "    let best_7 : PrimeSelectionResult := { best_6 with factors := (id irr_factors_2) }\n"
        "    if (Array.isEmpty best_7.factors) then\n"
        "      let best_8 : PrimeSelectionResult := { best_7 with factors := (Array.push best_7.factors (id fp_2)) }\n"
        "      bb_34 best_8\n"
        "    else\n"
        "      bb_34 best_7")
    if ret != expected_ret or entry.count("{ best_9 with irreducible := true }") != 1:
        raise ValueError("unexpected Pass 8 select-prime return continuation")
    return (small.replace("nfactors_1", "factors.size"),
            better.replace("nfactors_1", "factors.size").replace("best_count_2", "state.bestCount"),
            best_update)


def entry_body(source: str) -> str:
    # Retain the signed operation and the modular conversion as separate steps.
    _, found, body = source.partition("  @cpp2lean_assert ((! (Array.isEmpty f)) && ((get_deg f) >= (2 : Int64)))\n")
    if not found:
        raise ValueError("expected the select-prime input assertion")
    body = body.split("  let __loop_ret___select_prime_upoly_2_1", 1)[0].rstrip()
    body = edit(body, "  let next_p_1 : UInt64 → UInt64 := (_lambda___select_prime_upoly_1_ir use_large_prime)\n", "")
    body = edit(body, "let rng_1 : Rng := (Rng.mk (42 : Int32))", "let rng_1 : State := initialRng")
    body = edit(body, "((((- (1 : Int32))).toInt64.toUInt64) - (58 : UInt64))",
                "((CheckedInt.constant (CheckedInt.neg32 1) (by decide)).toInt64.toUInt64 - 58)")
    body = edit(body, "  @cpp2lean_require (h_nonempty): (! (Array.isEmpty f))\n", "")
    body = edit(body, "(SparsePolyZZ.front! f)", "(f[0]'live)")
    return """def __select_prime_raw_ir {State : Type} (ops : SelectPrimeRawOps State)
    (termination : PrimeEnumerationTermination ops) (initialRng : State)
    (use_large_prime : Bool) (f : SparsePolyZZ) : RawExec PrimeSelectionResult :=
  if invalid : f.isEmpty || get_deg f < 2 then .error .assertionFailure
  else
    have live : 0 < f.size := by
      by_contra h
      have he := Array.eq_empty_of_size_eq_zero (Nat.eq_zero_of_not_pos h)
      simp [he] at invalid
""" + indent(body, "  ") + """
    selectPrimeLoop ops termination f deg_f_1 lc_f_1 use_large_prime max_tries_1
      { tried := tried_1, p := p_1, rng := rng_1, bestCount := best_count_1, best := best_3 }
"""


def generate(parts: dict[str, str]) -> str:
    small, better, best_update = search_parts(parts["_loop___select_prime_upoly_2"],
        parts["__select_prime"], parts["_lambda___select_prime_upoly_1"])
    return r'''-- Auto-generated strict raw C++ control flow for `__select_prime`.
import CLPoly.Generated.StrictFactorZp
import CLPoly.CheckedInt

set_option autoImplicit false

namespace Generated.StrictSelectPrime

/-- Result of executing the concrete body for one candidate prime. -/
inductive CandidateResult (State : Type) where
  | skip (rng : State)
  | factored (fp : SparsePolyZp) (factors : Array SparsePolyZp) (rng : State)

/-- Concrete callees in one C++ candidate attempt. -/
structure CandidateRawOps (State : Type) where
  lcMod : ZZ → UInt64 → RawExec ZZ
  polynomialMod : SparsePolyZZ → UInt64 → RawExec SparsePolyZp
  derivative : SparsePolyZp → RawExec SparsePolyZp
  gcd : SparsePolyZp → SparsePolyZp → RawExec SparsePolyZp
  makeMonic : SparsePolyZp → RawExec (Zp × SparsePolyZp)
  ddf : SparsePolyZp → RawExec (Array (SparsePolyZp × UInt64))
  edf : Array SparsePolyZp → SparsePolyZp → UInt64 → State →
    RawExec (Array SparsePolyZp × State)

/-- Bind the source call to the generated make-monic entry. -/
def makeMonic (input : SparsePolyZp) : RawExec (Zp × SparsePolyZp) :=
  if live : 0 < input.size then .ok (Generated.StrictDDF.__upoly_make_monic_ir input live)
  else .error .assertionFailure

''' + checked_range_loop(parts["_loop___select_prime_upoly_0"], 1, "hi_1") + r'''

/-- The source range-for returns the buffer and the appended factors. -/
def appendFactorsLoop (source : Array SparsePolyZp) (index : Nat)
    (result : Array SparsePolyZp) : Array SparsePolyZp :=
  (_loop___select_prime_upoly_0_ir index source result).2.2

''' + checked_range_loop(component_loop(parts["_loop___select_prime_upoly_1"]), 0, "__decomp_2") + "\n\n" + candidate_body(
        parts["_loop___select_prime_upoly_2"]) + r'''

/-- Raw C++ boundaries used by prime enumeration.  `tryCandidate` is refined
separately through modular reduction, GCD, make-monic, strict DDF and strict
EDF; it is not permitted to return an L2 proposition or witness. -/
structure SelectPrimeRawOps (State : Type) where
  nextPrime : Bool → UInt64 → RawExec UInt64
  tryCandidate : SparsePolyZZ → Int64 → ZZ → UInt64 → State →
    RawExec (CandidateResult State)

/-- Termination certificate for the source prime iterator.  This is a
well-founded relation on successive machine primes, not a fuel counter. -/
structure PrimeEnumerationTermination {State : Type}
    (ops : SelectPrimeRawOps State) where
  rank : Bool → UInt64 → Nat
  next_decreases : ∀ useLargePrime p p',
    ops.nextPrime useLargePrime p = .ok p' →
      rank useLargePrime p' < rank useLargePrime p

/-- Concrete mutable variables carried by the generated prime-search loop.
This is public so the refinement proof can state its prime and best-candidate
invariants without replacing the generated control flow. -/
structure LoopState (State : Type) where
  tried : Nat
  p : UInt64
  rng : State
  bestCount : Nat
  best : PrimeSelectionResult

/-- Strict lowering of the C++ candidate loop.  The lexicographic measure
first decreases when a valid candidate is counted and otherwise follows the
well-founded machine-prime iterator. -/
def selectPrimeLoop {State : Type} (ops : SelectPrimeRawOps State)
    (termination : PrimeEnumerationTermination ops) (f : SparsePolyZZ)
    (degF : Int64) (lcF : ZZ) (useLargePrime : Bool) (maxTries : Nat)
    (state : LoopState State) : RawExec PrimeSelectionResult :=
  if hdone : maxTries ≤ state.tried then
    .ok { state.best with irreducible := false }
  else
    match ops.tryCandidate f degF lcF state.p state.rng with
    | .error fault => .error fault
    | .ok (.skip rng') =>
      match hnext : ops.nextPrime useLargePrime state.p with
      | .error fault => .error fault
      | .ok p' => selectPrimeLoop ops termination f degF lcF useLargePrime maxTries
          { state with p := p', rng := rng' }
    | .ok (.factored fp factors rng') =>
      if SOURCE_SMALL_GUARD then
        let factors' := if factors.isEmpty then factors.push fp else factors
        .ok { state.best with prime := state.p, factors := factors', irreducible := true }
      else
        let best := if SOURCE_BETTER_GUARD then
          SOURCE_BEST_UPDATE
        else state.best
        let bestCount := if SOURCE_BETTER_GUARD then factors.size else state.bestCount
        match hnext : ops.nextPrime useLargePrime state.p with
        | .error fault => .error fault
        | .ok p' => selectPrimeLoop ops termination f degF lcF useLargePrime maxTries
            { tried := state.tried + 1
              p := p'
              rng := rng'
              bestCount := bestCount
              best := best }
termination_by (maxTries - state.tried,
  termination.rank useLargePrime state.p)
decreasing_by
  · exact Prod.Lex.right _ (termination.next_decreases _ _ _ hnext)
  · exact Prod.Lex.left _ _ (by omega)

'''.replace("SOURCE_SMALL_GUARD", small).replace("SOURCE_BETTER_GUARD", better).replace(
        "SOURCE_BEST_UPDATE", best_update) + entry_body(
        parts["__select_prime"]) + r'''
end Generated.StrictSelectPrime
'''


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    parts = pass8_parts(json.loads((AST_CACHE / "__select_prime.json").read_text()))
    source = generate(parts)
    if args.check:
        if not OUT.exists() or OUT.read_text() != source:
            raise SystemExit(f"generated output is stale: {OUT}")
        verify_aggregate_sources(['__select_prime'])
        print("PASS: Strict and RawExec select_prime outputs are reproducible from the same ASTs")
    else:
        OUT.write_text(source)


if __name__ == "__main__":
    main()
