"""Generate the strict DDF C++ L1 entry and its proved L1→L2 contract.

The entry and its arithmetic calls come from the same Pass 8 emission.
Proof arguments protect reads. Recursive failures propagate through RawExec.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

V2_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(V2_ROOT))
sys.path.insert(0, str(V2_ROOT / "passes"))
sys.path.insert(0, str(V2_ROOT / "tests"))

from build_pass8_corpus import cached_ast, generate_corpus, lower_to_mir
from pass8_codegen import codegen_corpus
from checked_ddf import checked_ddf, verify_heads


OUT = V2_ROOT.parent / "lean" / "CLPoly" / "Generated" / "StrictDDF.lean"
STRICT_DDF_ROOTS = {
    "__ddf_Zp",
    "__make_zp",
    "__upoly_make_monic",
    "__upoly_mod",
    "__upoly_powmod",
    "__upoly_subtract_x",
}


def _raw_ddf_adapter() -> str:
    return r'''
def __ddf_Zp_raw_ir (f : SparsePolyZp) : RawExec (Array (SparsePolyZp × UInt64)) :=
  if live : 0 < f.size then __ddf_Zp_ir f live
  else .error .assertionFailure
'''

def generate_strict_ddf() -> str:
    _, skipped, roots = generate_corpus()
    if skipped:
        details = ", ".join(f"{name}:{reason}" for name, reason in skipped)
        raise RuntimeError(f"full MIR generation skipped functions: {details}")
    selected = [lower_to_mir(cached_ast(f.base_name))
                for f in roots if f.base_name in STRICT_DDF_ROOTS]
    found = {f.base_name for f in selected}
    missing = STRICT_DDF_ROOTS - found
    if missing:
        raise RuntimeError(f"missing strict DDF roots: {sorted(missing)}")
    source = codegen_corpus(selected, namespace="Generated.StrictDDF", template=True)
    marker = "end Generated.StrictDDF"
    if not source.endswith(marker):
        raise RuntimeError("strict DDF namespace footer changed")
    verify_heads(selected)
    source = checked_ddf(source.removesuffix(marker)) + _raw_ddf_adapter() + "\n" + marker
    if "sorry" in source or "partial def" in source:
        raise RuntimeError("strict DDF output contains an opaque placeholder")
    check_dispatch(source)
    return source


def check_dispatch(source: str) -> None:
    """Bind each permitted call to its enclosing generated declaration."""
    from collections import Counter
    import re
    from check_strict_refinement_boundary import strip_lean_comments

    allowed = Counter([
        ("__upoly_mod_ir", "let __refret_0_1 : (SparsePolyZp × SparsePolyZp) := "
         "(pair_vec_div5 q_1 r_1 f g (SparsePolyZp.comp f))"),
        ("_loop___ddf_Zp_0_ir", "let gd_1 : SparsePolyZp := (polynomial_GCD h_minus_x_1 f_star_2)"),
        ("_loop___ddf_Zp_0_ir", "let f_new_2 : SparsePolyZp := "
         "(pair_vec_div f_new_1 f_star_2 gd_2 (SparsePolyZp.comp f_star_2))"),
    ])
    restricted = re.compile(
        r"\b(?:default|polynomial_GCD|pair_vec_div5?|HasPolyDivmod|HasPolyGCD|polyGCD|"
        r"SparsePolyZp\.divmod|sorry|admit|unsafe|axiom|opaque|partial)\b"
        r"|\b(?:get|set|front|back|panic|unreachable)!|\]\s*!"
    )
    actual = Counter()
    seen = set()
    owner = None
    code = strip_lean_comments(source)
    if '"' in code:
        raise RuntimeError("unexpected string in generated DDF")
    for line in code.splitlines():
        header = re.match(r"^(?:def|theorem)\s+(\w+)\b", line)
        if header:
            owner = header[1]
            if owner in seen:
                raise RuntimeError(f"duplicate DDF declaration: {owner}")
            seen.add(owner)
        elif line and not line[0].isspace():
            owner = None
        if restricted.search(line):
            actual[owner, line.strip()] += 1
    if actual != allowed:
        raise RuntimeError(f"unexpected DDF dispatch: {actual - allowed}, missing: {allowed - actual}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    source = generate_strict_ddf()
    if args.check:
        if not args.output.exists() or args.output.read_text() != source:
            print(f"FAIL: {args.output} is not reproducible", file=sys.stderr)
            return 1
        print(
            f"PASS: {args.output} is reproducible and placeholder-free; "
            "the public theorem is emitted centrally by Pass 9"
        )
        return 0
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(source)
    print(f"generated {args.output} ({source.count(chr(10)) + 1} lines)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
