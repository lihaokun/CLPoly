"""Pass 8 S4 续：跑全 corpus → 聚合到 Generated/Corpus.lean → 准备 lake build。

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

from class_map import TRANSLATION_SCOPE
from pass1_parse import parse_pass
from pass2_ref_elim import ref_elim_pass
from pass2b_callsite_ref_elim import callsite_ref_elim_pass
from pass3_lambda_lift import lambda_lift_pass
from pass3b_lambda_ref_elim import lambda_ref_elim_pass
from pass4_iter_recognize import iter_recognize_pass
from pass5_operator_resolve import EDFRNG_DRAW, operator_resolve_pass
from pass6_ssa_build import ssa_build_pass
from pass7_loop_lower import loop_lower_pass
from pass8_codegen import codegen_corpus, emit_mirfunc
from pass9_refine_gen import LoopTermination, refine_gen_pass, strictify_loop
from smoke_pass2_full import _get_factorize_instances

AST_CACHE = V2_ROOT / "tests" / "ast_cache"
OUT = V2_ROOT.parent / "lean" / "CLPoly" / "Generated" / "Corpus.lean"


def lower_to_mir(ast: dict):
    h = lambda_ref_elim_pass(lambda_lift_pass(callsite_ref_elim_pass(
        ref_elim_pass(parse_pass(ast)))))
    h3 = iter_recognize_pass(h)
    h4, _ = operator_resolve_pass(h3)
    # Pass 5 may introduce new ref-output RNG calls.
    h4 = callsite_ref_elim_pass(h4, callee_filter={"Rng.next_advance", EDFRNG_DRAW})
    return loop_lower_pass(ssa_build_pass(h4))


def emit_total_auxiliary_loop(
    source_name: str, loop_name: str, termination: LoopTermination | None = None
) -> str:
    root = lower_to_mir(json.loads((AST_CACHE / f"{source_name}.json").read_text()))
    (loop,) = (aux for aux in root.aux_defs if aux.base_name == loop_name)
    return strictify_loop(emit_mirfunc(loop), termination)


def generate_corpus() -> tuple[str, list[tuple[str, str]], list]:
    targets = sorted(TRANSLATION_SCOPE)
    mirs = []
    skipped = []
    for fn in targets:
        if fn == "factorize":
            for suf, ast in _get_factorize_instances():
                tag = f"factorize_{suf}"
                try:
                    mirs.append(lower_to_mir(ast))
                except Exception as e:
                    skipped.append((tag, type(e).__name__))
            continue
        cache = AST_CACHE / f"{fn}.json"
        if not cache.exists():
            skipped.append((fn, "no AST cache"))
            continue
        try:
            with open(cache) as f: ast = json.load(f)
            mirs.append(lower_to_mir(ast))
        except Exception as e:
            skipped.append((fn, type(e).__name__))

    return codegen_corpus(mirs), skipped, mirs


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
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(src)

    n_lines = src.count("\n") + 1
    n_sorry = src.count("sorry")
    print(f"OK: {len(mirs)} top funcs aggregated", file=sys.stderr)
    print(f"  output: {args.output}", file=sys.stderr)
    print(f"  lines:  {n_lines}", file=sys.stderr)
    print(f"  sorry:  {n_sorry}", file=sys.stderr)
    if skipped:
        print(f"  skipped: {len(skipped)}", file=sys.stderr)
        for s in skipped: print(f"    {s}", file=sys.stderr)

    # Pass 9: 生成精化定理骨架
    if not args.skip_refinement:
        try:
            refine_gen_pass(mirs)
            print(f"Refinement skeletons generated.", file=sys.stderr)
        except Exception as e:
            print(f"Refinement gen error: {type(e).__name__}: {e}", file=sys.stderr)


if __name__ == "__main__":
    main()
