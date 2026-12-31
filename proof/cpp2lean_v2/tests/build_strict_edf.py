"""Generate strict well-founded raw control flow for C++ ``__edf_Zp``.

The source random retry loop has no unconditional termination argument.  The
generated state therefore consumes an exact finite trace of concrete RNG and
candidate executions.  This is conditional termination evidence for the real
source execution, not a fuel counter, invented rank, or L2 factor oracle.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from build_pass8_corpus import AST_CACHE, verify_aggregate_sources, emit_total_auxiliary_loop, lower_to_mir
from pass8_codegen import emit_template
from pass8_counters import verify_random
from pass9_refine_gen import LoopTermination


OUT = (
    Path(__file__).resolve().parents[2] / "lean" / "CLPoly" / "Generated" /
    "StrictEDF.lean"
)


def checked_edits(source: str, edits: tuple[tuple[str, str], ...]) -> str:
    for before, after in edits:
        if source.count(before) != 1:
            raise ValueError(f"expected one generated EDF fragment: {before!r}")
        source = source.replace(before, after, 1)
    return source


def expect_in_order(source: str, fragments: tuple[str, ...]) -> None:
    for fragment in fragments:
        _, found, source = source.partition(fragment)
        if not found:
            raise ValueError(f"unexpected order in generated EDF: {fragment!r}")


def expect_statement_count(source: str, count: int) -> None:
    statements = [line for line in source.splitlines()
                  if line.strip()]
    if len(statements) != count:
        raise ValueError("unexpected number of statements in generated EDF")


def lower_edf_source(name: str):
    return lower_to_mir(json.loads((AST_CACHE / f"{name}.json").read_text()))


def generate_random(root=None) -> str:
    if root is None:
        root = lower_edf_source("__upoly_random")
    loop, join = verify_random(root)
    loop_source = checked_edits(emit_template(loop), (
        ("partial def _loop___upoly_random_0_ir (rng_1 : Rng)",
         "def _loop___upoly_random_0_ir {State : Type} (engine : RandomEngine State) (rng_1 : State)"),
        (": (Int64 × SparsePolyZp × Rng) :=", ": (Int64 × SparsePolyZp × State) :="),
        ("fun d_2 rng_2 dist_1 p result_4 =>", "fun (hd : d_2 >= (0 : Int64)) rng_2 dist_1 p result_4 =>"),
        ("(d_2 - (1 : Int64))", "(CheckedInt.decrement64 d_2 hd).val"),
        ("_loop___upoly_random_0_ir rng_2 d_3", "_loop___upoly_random_0_ir engine rng_2 d_3"),
        ("if (d_2 >= (0 : Int64)) then", "if hmore : (d_2 >= (0 : Int64)) then"),
        ("(UInt64 × Rng) := (edfDrawBelow rng_1 dist_1)",
         "(UInt64 × State) := (engine.nextAdvance rng_1 dist_1)"),
        ("let rng_2 : Rng", "let rng_2 : State"),
        (f"{join} d_2 rng_2 dist_1 p result_3", f"{join} hmore rng_2 dist_1 p result_3"),
        (f"{join} d_2 rng_2 dist_1 p result_2", f"{join} hmore rng_2 dist_1 p result_2"),
    )) + "\ntermination_by (d_2.toInt + 1).toNat\ndecreasing_by exact int64_sub_one_measure_lt _ ‹_›"
    entry = checked_edits(emit_template(root), (
        ("partial def __upoly_random_ir", "def __upoly_random_raw_ir {State : Type} (engine : RandomEngine State)"),
        ("(rng : Rng) : (SparsePolyZp × Rng)", "(rng : State) : RawExec (SparsePolyZp × State)"),
        ("  @cpp2lean_require (h_draw_positive): (p > (0 : UInt64))\n", "  if 0 < p then\n"),
        ("if (max_deg <= (0 : Int64)) then", "if hstop : max_deg ≤ (0 : Int64) then"),
        ("(result_1, rng)", ".ok (result_1, rng)"),
        ("(max_deg - (1 : Int64))", "(CheckedInt.decrement64 max_deg (by rw [Int64.le_iff_toInt_le] at hstop ⊢; omega)).val"),
        ("(Int64 × SparsePolyZp × Rng)", "(Int64 × SparsePolyZp × State)"),
        ("_loop___upoly_random_0_ir rng d_1", "_loop___upoly_random_0_ir engine rng d_1"),
        ("let rng_1 : Rng", "let rng_1 : State"),
        ("(result_2, rng_1)", ".ok (result_2, rng_1)"),
    ))
    signature, guard, *body = entry.splitlines()
    if guard != "  if 0 < p then":
        raise ValueError("unexpected draw guard order")
    guarded = [signature, guard, *("  " + line for line in body),
               "  else", "    .error .arithmeticDomain"]
    return loop_source + "\n\n" + "\n".join(guarded)


def generate_trace_loop() -> str:
    return emit_total_auxiliary_loop(
        "__edf_Zp",
        "_loop___edf_Zp_0",
        LoopTermination(
            measure="d.toNat - i_2.toNat",
            decreasing="exact traceIndexDecreases hmore",
            guard="(i_2 < d)",
            guard_name="hmore",
        ),
    )


def generated_call(source: str, binding: str, callee: str, arity: int) -> list[str]:
    # These locals and calls come from Pass 8's SSA/CFG listing. Refuse to
    # strictify a changed layout rather than falling back to an EDF body.
    pattern = rf"^ +let {re.escape(binding)} : .+? := \({re.escape(callee)} (.+)\)$"
    matches = re.findall(pattern, source, re.MULTILINE)
    if len(matches) != 1:
        raise ValueError(f"expected generated call {binding} := {callee}/{arity}")
    args = re.findall(r"\([^()]+\)|[^ ()]+", matches[0])
    if len(args) != arity or " ".join(args) != matches[0]:
        raise ValueError(f"unexpected arguments for {binding} := {callee}/{arity}")
    return args


def generate_candidate(retry_source: str) -> str:
    # Separate the candidate CFG from the surrounding sample/continue/break
    # edges. The arithmetic and call arguments are read from that CFG.
    char2_test = "    if (p_1 == (2 : UInt64)) then\n"
    if retry_source.count(char2_test) != 1:
        raise ValueError("expected the Pass 8 characteristic branch")
    even, separator, odd = retry_source.split(char2_test)[1].partition("    else\n")
    if not separator or not even.endswith("      bb_18 f rng_2 d n_1 p_1 g_6\n"):
        raise ValueError("expected the generated even candidate exit")
    odd, sep, trailing = odd.partition("      bb_18 f rng_2 d n_1 p_1 g_7")
    if not sep or trailing.strip():
        raise ValueError("expected the generated odd candidate exit")
    even = checked_edits(even.removesuffix("      bb_18 f rng_2 d n_1 p_1 g_6\n"), (
        ("      let g_6 : SparsePolyZp := (polynomial_GCD g_3 f)\n", "      ops.gcd g_3 f\n"),
    ))
    odd = checked_edits(odd, (
        ("      let g_pow_1 : SparsePolyZp := (__upoly_powmod_ir r_1 exp_1 f)\n",
         "      match certifyRawExec (ops.powmod r_1 exp_1 f) with\n"
         "      | .error fault => .error fault\n"
         "      | .ok hpow =>\n"),
        ("      let g_pow_minus_1_1 : SparsePolyZp := (__upoly_subtract_one_ir g_pow_1 p_1)\n",
         "        match certifyRawExec (__upoly_subtract_one_raw_ir hpow.val p_1) with\n"
         "        | .error fault => .error fault\n"
         "        | .ok hminus =>\n"),
        ("      let g_7 : SparsePolyZp := (polynomial_GCD g_pow_minus_1_1 f)\n",
         "          ops.gcd hminus.val f\n"),
    ))
    # Normalize the source casts in the ZZ exponent. The literals are exact
    # in either width; the uint64 exponent converts to Nat without truncation.
    odd = checked_edits(odd, (
        ("HPow.hPow ((p_1).toNat : Int) d", "HPow.hPow ((p_1).toNat : Int) d.toNat"),
        ("      @cpp2lean_require (h_nonzero): (((2 : Int32)).toInt != 0)\n", ""),
        ("- ((1 : Int32)).toInt) / ((2 : Int32)).toInt)",
         "- (1 : Int)) / (⟨2, by decide⟩ : {d : Int // d ≠ 0}).val)"),
    ))
    body = re.sub(r"\bp_1\b", "(f[0]'live).2.prime", char2_test + even + "    else\n" + odd)
    body = re.sub(r"\br_1\b", "r", body)
    return """def candidateRun {State : Type} (ops : EDFRawOps State) (f : SparsePolyZp) (d : UInt64)
    (r : SparsePolyZp) (_hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size) :
    RawExec SparsePolyZp :=
  if live : 0 < f.size then
""" + body.rstrip() + "\n  else .error .assertionFailure"


def generate_retry_attempt(source: str) -> str:
    # Convert the Pass 8 self-tail calls into a continue decision. Pass 9
    # follows those edges via RetryTrace, whose finite length is evidence,
    # not a retry counter. The exit of `while true` is unreachable.
    expect_statement_count(source, 27)
    if source.count("      @cpp2lean_require (h_nonzero): (((2 : Int32)).toInt != 0)\n"
                    "      let exp_1 : ZZ :=") != 1:
        raise ValueError("unexpected retry divisor obligation")
    sample = generated_call(source, "__refret_1_1", "__upoly_random_ir", 3)
    if sample != ["n_1", "p_1", "rng_1"]:
        raise ValueError("unexpected source sample binding")
    guards = re.findall(r"^ +if (.+) then$", source, re.MULTILINE)
    proper, empty, _ = guards
    if source.count("_loop___edf_Zp_1_ir rng_2 d f n_1 p_1") != 2:
        raise ValueError("expected both source continue edges with the advanced state")
    if (source.count("((0 : Int64), g_8, rng_2)") != 1
            or source.count("let rng_2 : Rng := __refret_1_1.snd") != 1
            or source.count("let r_1 : SparsePolyZp := __refret_1_1.fst") != 1):
        raise ValueError("unexpected source retry outputs")
    proper = re.sub(r"\bg_8\b", "candidate", proper)
    empty = re.sub(r"\br_1\b", "r", empty)
    return f"""inductive RetryDecision (State : Type) where
  | empty (sample : SparsePolyZp) (rngNext : State)
  | failed (sample candidate : SparsePolyZp) (rngNext : State)
  | success (sample candidate : SparsePolyZp) (rngNext : State)

/-- One iteration of the Pass 8 retry body, without its recursive edge. -/
def retryAttempt {{State : Type}} (ops : EDFRawOps State) (f : SparsePolyZp)
    (d : UInt64) (rng : State) (hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size) :
    RawExec (RetryDecision State) :=
  if live : 0 < f.size then do
    let (r, rngNext) ← ops.random (get_deg f) (f[0]'live).2.prime rng
    if {empty} then
      return .empty r rngNext
    let candidate ← candidateRun ops f d r hbudget
    if {proper} then
      return .success r candidate rngNext
    return .failed r candidate rngNext
  else .error .assertionFailure"""


def generate_entry(entry_source: str) -> str:
    # Substitute the values carried by the successful source calls into the
    # state record. The recursive targets and arguments come from Pass 8.
    expect_statement_count(entry_source, 32)
    left = generated_call(entry_source, "__refret_4_1", "__edf_Zp_ir", 4)
    right = generated_call(entry_source, "__refret_5_1", "__edf_Zp_ir", 4)
    values = {"result": "state.result", "g_9": "hgMonic.val", "d": "state.d",
              "rng_2": "split.rng", "result_2": "leftRun.1", "h_part_4": "hhMonic.val",
              "rng_3": "leftRun.2"}
    leaf, nonpositive = re.findall(r"^ +if (\(.+\)) then$", entry_source, re.MULTILINE)[:2]
    fields = {"f_copy_2": "hmonic.val", "result": "state.result"}
    accumulator, item = generated_call(entry_source, "result_1", "Array.push", 2)
    copy = re.fullmatch(r"\(id (\w+)\)", item)
    if copy is None:
        raise ValueError("expected source accumulator push")
    push = f"{fields[accumulator]}.push {fields[copy[1]]}"
    # The proof-bearing adapters below project reference outputs and bind
    # operations to the checked Strict implementations. Check their source
    # arguments and order before inserting the corresponding proof contexts.
    expect_in_order(entry_source, (
        "  @cpp2lean_require (h_nonneg): ((get_deg f) >= (0 : Int64))\n"
        "  if ((((get_deg f)).toUInt64) == d) then\n"
        "    let f_copy_1 : SparsePolyZp := f\n",
        "let __refret_0_1 : (Zp × SparsePolyZp) := (__upoly_make_monic_ir f_copy_1)\n",
        "    let f_copy_2 : SparsePolyZp := __refret_0_1.snd\n",
        "    (result_1, rng)\n",
        "      (result, rng)\n",
        "      @cpp2lean_require (h_nonempty): (! (Array.isEmpty f))\n"
        "      let p_1 : UInt64 := (SparsePolyZp.front! f).snd.prime\n",
        "      let n_1 : Int64 := (get_deg f)\n",
        "(_loop___edf_Zp_1_ir rng d f n_1 p_1)\n",
        "      let g_8 : SparsePolyZp := __loop_ret___edf_Zp_1_1.2.1\n",
        "      let rng_2 : Rng := __loop_ret___edf_Zp_1_1.2.2\n",
        "      let h_part_1 : SparsePolyZp := (SparsePolyZp.empty)\n",
        "let h_part_2 : SparsePolyZp := (pair_vec_div h_part_1 f g_8 (SparsePolyZp.comp f))\n",
        "let h_part_3 : SparsePolyZp := (SparsePolyZp.normalization h_part_2)\n",
        "let __refret_2_1 : (Zp × SparsePolyZp) := (__upoly_make_monic_ir g_8)\n",
        "      let g_9 : SparsePolyZp := __refret_2_1.snd\n",
        "let __refret_3_1 : (Zp × SparsePolyZp) := (__upoly_make_monic_ir h_part_3)\n",
        "      let h_part_4 : SparsePolyZp := __refret_3_1.snd\n",
        "let __refret_4_1 :",
        "      let result_2 : Array SparsePolyZp := __refret_4_1.fst\n",
        "      let rng_3 : Rng := __refret_4_1.snd\n",
        "let __refret_5_1 :",
        "      let result_3 : Array SparsePolyZp := __refret_5_1.fst\n",
        "      let rng_4 : Rng := __refret_5_1.snd\n",
        "      (result_3, rng_4)",
    ))
    def state_guard(condition: str) -> str:
        return re.sub(r"\b[fd]\b", lambda m: "state." + m[0], condition)

    return f"""def __edf_Zp_raw_ir_state {{State : Type}} (ops : EDFRawOps State)
    (splitLaw : EDFSplitLaw ops)
    (termination : EDFTermination ops)
    (state : EDFState ops) :
    RawExec (Array SparsePolyZp × State) :=
  if hleaf : {state_guard(leaf)} then
    match certifyRawExec (ops.makeMonic state.f) with
    | .error fault => .error fault
    | .ok hmonic => .ok ({push}, state.rng)
  else if hsmall : {state_guard(nonpositive)} then
    .ok (state.result, state.rng)
  else
    match retryLoop ops state.f state.d state.rng
        (termination.retryTrace state.f state.d state.rng state.valid
          (Bool.eq_false_iff.mpr hleaf) (by
            rw [Int64.le_iff_toInt_le] at hsmall
            exact Int64.lt_iff_toInt_lt.mpr (by omega))) with
    | .error fault => .error fault
    | .ok split =>
      match certifyRawExec (ops.exactDiv state.f split.factor) with
      | .error fault => .error fault
      | .ok hhRaw =>
        let normalized := hhRaw.val.normalization
        match certifyRawExec (ops.makeMonic split.factor) with
        | .error fault => .error fault
        | .ok hgMonic =>
          match certifyRawExec (ops.makeMonic normalized) with
          | .error fault => .error fault
          | .ok hhMonic =>
            have hstep := splitLaw.splitStep state.f state.d split.rngBefore
              split.rng split.randomPoly split.factor hhRaw.val hgMonic.val
              hhMonic.val state.valid split.randomRun split.candidateRun split.proper
              hhRaw.property hgMonic.property hhMonic.property
            match __edf_Zp_raw_ir_state ops splitLaw termination
                ⟨{', '.join(values[arg] for arg in left)}, hstep.1⟩ with
            | .error fault => .error fault
            | .ok leftRun =>
              __edf_Zp_raw_ir_state ops splitLaw termination
                ⟨{', '.join(values[arg] for arg in right)}, hstep.2.1⟩
termination_by edfMeasure state.f
decreasing_by
  · exact hstep.2.2.1
  · exact hstep.2.2.2"""


def generate_strict_edf() -> str:
    root = lower_edf_source("__edf_Zp")
    entry_source = emit_template(root)
    (retry,) = (aux for aux in root.aux_defs if aux.base_name == "_loop___edf_Zp_1")
    retry_source = emit_template(retry)
    subtract_one = lower_to_mir(json.loads((AST_CACHE / "__upoly_subtract_one.json").read_text()))
    subtract_one_entry = emit_template(subtract_one)
    if not subtract_one_entry.startswith("partial def __upoly_subtract_one_ir "):
        raise ValueError("expected the Pass 8 subtract-one entry")
    subtract_one_loop = emit_total_auxiliary_loop("__upoly_subtract_one", "_loop___upoly_subtract_one_0")
    # The common blocks are called only with the current index, array and
    # prime. Capture these arguments and thread the existing bounds guard
    # through the let-bound continuation to justify its recursive edge.
    loop_edits = (
        ("__rangefor_cont_0_1[(__rangefor_idx_0_2)]!", "__rangefor_cont_0_1[__rangefor_idx_0_2]'hmore"),
        ("fun __rangefor_idx_0_2 __rangefor_cont_0_1 p found_4 result_6 =>",
         "fun (_ : __rangefor_idx_0_2 < Array.size __rangefor_cont_0_1) found_4 result_6 =>"),
        ("fun __rangefor_idx_0_2 __rangefor_cont_0_1 p result_4 =>",
         "fun (hmore : __rangefor_idx_0_2 < Array.size __rangefor_cont_0_1) result_4 =>"),
        ("bb_7 __rangefor_idx_0_2 __rangefor_cont_0_1 p found_3 result_4", "bb_7 hmore found_3 result_4"),
        ("if (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_1)) then",
         "if hmore : (__rangefor_idx_0_2 < (Array.size __rangefor_cont_0_1)) then"),
        ("bb_10 __rangefor_idx_0_2 __rangefor_cont_0_1 p result_3", "bb_10 hmore result_3"),
        ("bb_10 __rangefor_idx_0_2 __rangefor_cont_0_1 p result_2", "bb_10 hmore result_2"),
        ("bb_7 __rangefor_idx_0_2 __rangefor_cont_0_1 p found_2 result_5", "bb_7 hmore found_2 result_5"),
    )
    subtract_one_loop = checked_edits(subtract_one_loop, loop_edits)
    subtract_one_loop += "\ndecreasing_by omega"
    prefix = r'''-- Auto-generated strict raw C++ control flow for `__edf_Zp`.
import CLPoly.Generated.StrictDDF
import CLPoly.CheckedIndex

set_option autoImplicit false
set_option maxErrors 2000

namespace Generated.StrictEDF
open Generated.StrictDDF (__upoly_mod_ir)

/-- Source RNG boundary used by the generated EDF translation.  `State` is
the concrete C++ engine state; an implementation must provide the actual
uniform draw-and-advance operation and prove its `[0, upper)` range. -/
structure RandomEngine (State : Type) where
  nextAdvance : State → UInt64 → UInt64 × State
  nextLt : ∀ state upper, 0 < upper → (nextAdvance state upper).1 < upper

def edfMeasure (f : SparsePolyZp) : Nat :=
  if f.isEmpty then 0 else f[0]!.fst.deg + 1

def certifyRawExec {α : Type} (run : RawExec α) :
    RawExec { output : α // run = .ok output } :=
  match hrun : run with
  | .error fault => .error fault
  | .ok output => .ok ⟨output, by simpa using hrun⟩

def certifyBool (value : Bool) : { result : Bool // value = result } :=
  ⟨value, rfl⟩

def __make_zp_ir (val : Int64) (p : UInt64) : Zp :=
  Zp.ofInt val.toInt p

''' + subtract_one_loop + "\n\n" + subtract_one_entry.removeprefix("partial ") + r'''

/-- Pair projection of the Pass 8 range-for's result. -/
def _loop___upoly_subtract_one_0_raw_ir (idx : Nat) (found : Bool)
    (result input : SparsePolyZp) (p : UInt64) : Bool × SparsePolyZp :=
  (_loop___upoly_subtract_one_0_ir idx found result input p).2

/-- Exact generated `__upoly_subtract_one` control flow, now total. -/
def __upoly_subtract_one_raw_ir (h : SparsePolyZp) (p : UInt64) :
    RawExec SparsePolyZp :=
  .ok (__upoly_subtract_one_ir h p)

''' + generate_random() + r'''

structure EDFRawOps (State : Type) where
  random : Int64 → UInt64 → State → RawExec (SparsePolyZp × State)
  powmod : SparsePolyZp → Int → SparsePolyZp → RawExec SparsePolyZp
  gcd : SparsePolyZp → SparsePolyZp → RawExec SparsePolyZp
  exactDiv : SparsePolyZp → SparsePolyZp → RawExec SparsePolyZp
  makeMonic : SparsePolyZp → RawExec SparsePolyZp
  EntryInvariant : SparsePolyZp → UInt64 → Prop

theorem traceIndexDecreases {i d : UInt64} (h : i < d) :
    d.toNat - (i + 1).toNat < d.toNat - i.toNat := by
  have hi : i.toNat < d.toNat := by simpa using h
  have hnoWrap : i.toNat + 1 < UInt64.size :=
    Nat.lt_of_le_of_lt (Nat.succ_le_of_lt hi) d.toNat_lt
  simp [UInt64.toNat_add, Nat.mod_eq_of_lt hnoWrap]
  omega

'''
    return (prefix + generate_trace_loop() + "\n\n" + generate_candidate(retry_source)
            + "\n\n" + generate_retry_attempt(retry_source)) + r'''

/-- Proof layer for a successful concrete candidate execution and the raw
division/monic calls that create the two recursive inputs. -/
structure EDFSplitLaw {State : Type} (ops : EDFRawOps State) where
  splitStep : ∀ (f : SparsePolyZp) (d : UInt64)
      (rngBefore rngAfter : State) (r g hRaw gMonic hMonic : SparsePolyZp),
    ops.EntryInvariant f d →
    ops.random (get_deg f) f[0]!.2.prime rngBefore = .ok (r, rngAfter) →
    (∃ hbudget, candidateRun ops f d r hbudget = .ok g) →
    get_deg g > 0 ∧ get_deg g < get_deg f →
    ops.exactDiv f g = .ok hRaw →
    ops.makeMonic g = .ok gMonic →
    ops.makeMonic hRaw.normalization = .ok hMonic →
    ops.EntryInvariant gMonic d ∧ ops.EntryInvariant hMonic d ∧
      edfMeasure gMonic < edfMeasure f ∧
      edfMeasure hMonic < edfMeasure f

structure SplitState {State : Type} (ops : EDFRawOps State) (f : SparsePolyZp) (d : UInt64) where
  factor : SparsePolyZp
  rngBefore : State
  rng : State
  randomPoly : SparsePolyZp
  randomRun : ops.random (get_deg f) f[0]!.2.prime rngBefore = .ok (randomPoly, rng)
  candidateRun : ∃ hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size,
    Generated.StrictEDF.candidateRun ops f d randomPoly hbudget = .ok factor
  nonempty : factor.isEmpty = false
  proper : get_deg factor > 0 ∧ get_deg factor < get_deg f

/-- Finite, exact big-step evidence for one terminating execution of the C++
`while (true)` retry loop.  Every constructor stores the concrete random and
candidate executions.  Recursion is structural on this trace, not on a
bounded retry counter or
an externally invented rank. -/
inductive RetryTrace {State : Type} (ops : EDFRawOps State)
    (f : SparsePolyZp) (d : UInt64) : State → Type
  | empty (rng : State) (r : SparsePolyZp) (rngNext : State)
      (randomRun : ops.random (get_deg f) f[0]!.2.prime rng =
        .ok (r, rngNext))
      (isEmpty : r.isEmpty = true)
      (next : RetryTrace ops f d rngNext) : RetryTrace ops f d rng
  | failed (rng : State) (r : SparsePolyZp) (rngNext : State)
      (candidate : SparsePolyZp)
      (hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size)
      (randomRun : ops.random (get_deg f) f[0]!.2.prime rng =
        .ok (r, rngNext))
      (randomNonempty : r.isEmpty = false)
      (candidateExec : candidateRun ops f d r hbudget = .ok candidate)
      (notProper : ¬(get_deg candidate > 0 ∧
        get_deg candidate < get_deg f))
      (next : RetryTrace ops f d rngNext) : RetryTrace ops f d rng
  | success (rng : State) (r : SparsePolyZp) (rngNext : State)
      (candidate : SparsePolyZp)
      (hbudget : 0 < d.toNat ∧ d.toNat < UInt64.size)
      (randomRun : ops.random (get_deg f) f[0]!.2.prime rng =
        .ok (r, rngNext))
      (randomNonempty : r.isEmpty = false)
      (candidateExec : candidateRun ops f d r hbudget = .ok candidate)
      (candidateNonempty : candidate.isEmpty = false)
      (proper : get_deg candidate > 0 ∧ get_deg candidate < get_deg f) :
      RetryTrace ops f d rng

/-- Execute the retry loop by structurally consuming its exact C++ trace. -/
def retryLoop {State : Type} (ops : EDFRawOps State)
    (f : SparsePolyZp) (d : UInt64) (rng : State)
    (trace : RetryTrace ops f d rng) : RawExec (SplitState ops f d) :=
  match trace with
  | .empty _ _ rngNext _ _ next => retryLoop ops f d rngNext next
  | .failed _ _ rngNext _ _ _ _ _ _ next =>
      retryLoop ops f d rngNext next
  | .success rng r rngNext candidate hbudget randomRun _ candidateExec
      candidateNonempty proper =>
      .ok ⟨candidate, rng, rngNext, r, randomRun,
        ⟨hbudget, candidateExec⟩, candidateNonempty, proper⟩

structure EDFState {State : Type} (ops : EDFRawOps State) where
  result : Array SparsePolyZp
  f : SparsePolyZp
  d : UInt64
  rng : State
  valid : ops.EntryInvariant f d

/-- Only a positive-degree non-leaf calls the retry loop. Its
only payload is an exact finite source execution trace. -/
structure EDFTermination {State : Type} (ops : EDFRawOps State) where
  retryTrace : ∀ f d rng, ops.EntryInvariant f d →
    ((get_deg f).toUInt64 == d) = false → 0 < get_deg f → RetryTrace ops f d rng

''' + generate_entry(entry_source) + r'''

def __edf_Zp_raw_ir {State : Type} (ops : EDFRawOps State)
    (splitLaw : EDFSplitLaw ops)
    (termination : EDFTermination ops)
    (result : Array SparsePolyZp)
    (f : SparsePolyZp) (d : UInt64) (rng : State)
    (hinitial : ops.EntryInvariant f d) : RawExec (Array SparsePolyZp × State) :=
  __edf_Zp_raw_ir_state ops splitLaw termination
    ⟨result, f, d, rng, hinitial⟩

end Generated.StrictEDF
'''


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = generate_strict_edf()
    forbidden = ("sorry", "admit", "axiom", "partial def", "fuel", "edf ")
    if any(token in source for token in forbidden):
        raise RuntimeError("strict EDF output contains placeholder or L2 fallback")
    if args.check:
        if not args.output.exists() or args.output.read_text() != source:
            raise RuntimeError(f"{args.output} is not reproducible")
        verify_aggregate_sources(["__upoly_random", "__edf_Zp"])
        print("PASS: Strict and RawExec EDF outputs are reproducible from the same ASTs")
        return 0
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(source)
    print(f"generated {args.output} ({source.count(chr(10))} lines)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
