"""Pass 8 S4 续：跑全 corpus → 聚合到 CLPoly/Generated/Corpus.lean。

仅做生成，不跑 lake（避免 Python 命令行 PATH 问题）。
"""

from __future__ import annotations
import argparse
import sys
import json
from pathlib import Path

V2_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(V2_ROOT))
sys.path.insert(0, str(V2_ROOT / "passes"))
sys.path.insert(0, str(V2_ROOT / "tests"))

from scripts.survey_ast import source_digest
from class_map import CHECKED_COUNTERS, TRANSLATION_SCOPE
from pass1_parse import parse_pass
from pass2_ref_elim import ref_elim_pass
from pass2b_callsite_ref_elim import callsite_ref_elim_pass
from pass3_lambda_lift import lambda_lift_pass
from pass3b_lambda_ref_elim import lambda_ref_elim_pass
from pass4_iter_recognize import iter_recognize_pass
from pass5_operator_resolve import EDFRNG_DRAW, operator_resolve_pass, verify_arithmetic_sites, verify_counter_source, verify_execution_sites
from pass6_ssa_build import ssa_build_pass
from pass7_loop_lower import loop_lower_pass
from pass8_codegen import codegen_corpus, emit_template
from pass9_refine_gen import LoopTermination, refine_gen_pass, strictify_loop
from smoke_pass2_full import _get_factorize_instances

AST_CACHE = V2_ROOT / "tests" / "ast_cache"
OUT = V2_ROOT.parent / "lean" / "CLPoly" / "Generated" / "Corpus.lean"


def cached_ast(name: str, digest: str | None = None) -> dict:
    node = json.loads((AST_CACHE / f"{name}.json").read_text())
    if node.get("_source_digest") != (digest or source_digest()) or node.get("name") != name:
        raise ValueError(f"{name}: stale AST cache, run scripts/survey_ast.py --strict --refresh")
    return node


def lower_to_hir(ast: dict, *, checked: bool = False, inline_checks: bool = False):
    h = lambda_ref_elim_pass(lambda_lift_pass(callsite_ref_elim_pass(
        ref_elim_pass(parse_pass(ast)))))
    h3 = iter_recognize_pass(h)
    h4, _ = operator_resolve_pass(h3, checked=checked, inline_checks=inline_checks)
    if h4.base_name in CHECKED_COUNTERS:
        verify_counter_source(ast, h4)
    verify_arithmetic_sites(ast, h4)
    return h4


def lower_to_mir(ast: dict, *, checked: bool = False, inline_checks: bool = False):
    return hir_to_mir(lower_to_hir(ast, checked=checked, inline_checks=inline_checks))


def hir_to_mir(h4):
    # Pass 5 may introduce new ref-output RNG calls.
    h4 = callsite_ref_elim_pass(h4, callee_filter={"Rng.next_advance", EDFRNG_DRAW})
    ssa = ssa_build_pass(h4)
    verify_execution_sites(ssa)
    mir = loop_lower_pass(ssa)
    verify_execution_sites(mir)
    return mir


def emit_total_auxiliary_loop(
    source_name: str, loop_name: str, termination: LoopTermination | None = None
) -> str:
    root = lower_to_mir(cached_ast(source_name))
    (loop,) = (aux for aux in root.aux_defs if aux.base_name == loop_name)
    return strictify_loop(emit_template(loop), termination)


def generate_corpus() -> tuple[str, list[tuple[str, str]], list]:
    targets = sorted(TRANSLATION_SCOPE)
    digest = source_digest()
    mirs = []
    skipped = []
    for fn in targets:
        if fn == "factorize":
            instances = _get_factorize_instances()
            if sorted(suffix for suffix, _ in instances) != ["grlex", "lex", "upoly"]:
                skipped.append((fn, "expected exactly grlex, lex and upoly instances"))
                continue
            for suf, ast in instances:
                tag = f"factorize_{suf}"
                try:
                    mirs.append(lower_to_mir(ast, inline_checks=fn != "__upoly_powmod"))
                except Exception as e:
                    skipped.append((tag, type(e).__name__))
            continue
        cache = AST_CACHE / f"{fn}.json"
        if not cache.exists():
            skipped.append((fn, "no AST cache"))
            continue
        ast = cached_ast(fn, digest)
        try:
            mirs.append(lower_to_mir(ast, inline_checks=fn != "__upoly_powmod"))
        except Exception as e:
            skipped.append((fn, type(e).__name__))

    if skipped:
        return "", skipped, mirs
    prelude = Path(__file__).with_name("fixtures") / "corpus_prelude.lean.in"
    source = codegen_corpus(mirs, aggregate_header=prelude.read_text())
    for marker in ("sorry", "admit", "unhandled stmt", "unknown_func"):
        if marker in source:
            raise ValueError(f"unsupported output in Pass 8 corpus: {marker}")
    return source, skipped, mirs


def verify_aggregate_sources(names):
    """Strict and RawExec consume different forms of the same current ASTs."""
    source, skipped, roots = generate_corpus()
    if skipped or not set(names) <= {root.base_name for root in roots}:
        raise ValueError(f"incomplete Pass 8 coverage for {names}")
    if source.encode() != OUT.read_bytes():
        raise ValueError("committed RawExec aggregate differs from current lowering")


def main():
    parser = argparse.ArgumentParser(
        description="Generate the aggregate Pass 8 Lean corpus.")
    parser.add_argument(
        "--output", type=Path, default=OUT,
        help="output path (use a temporary path for reproducibility checks)")
    parser.add_argument(
        "--skip-refinement", action="store_true",
        help="do not update Pass 9 refinement skeletons")
    args = parser.parse_args()

    src, skipped, mirs = generate_corpus()
    if skipped:
        raise SystemExit(f"refusing incomplete Pass 8 corpus: {skipped}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(src)

    n_lines = len(src.splitlines())
    n_sorry = src.count("sorry")
    print(f"OK: {len(mirs)} top funcs aggregated", file=sys.stderr)
    print(f"  output: {args.output}", file=sys.stderr)
    print(f"  lines:  {n_lines}", file=sys.stderr)
    print(f"  sorry:  {n_sorry}", file=sys.stderr)
    # Pass 9: 生成精化定理骨架
    if not args.skip_refinement:
        try:
            refine_gen_pass(mirs)
            print(f"Refinement skeletons generated.", file=sys.stderr)
        except Exception as e:
            print(f"Refinement gen error: {type(e).__name__}: {e}", file=sys.stderr)


if __name__ == "__main__":
    main()
