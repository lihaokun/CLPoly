"""Generate the strict DDF C++ L1 entry and its proved L1→L2 contract.

The entry and its arithmetic calls come from the same Pass 8 emission.
The only adapter exposes the source nonempty requirement through RawExec.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

V2_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(V2_ROOT))
sys.path.insert(0, str(V2_ROOT / "passes"))
sys.path.insert(0, str(V2_ROOT / "tests"))

from build_pass8_corpus import generate_corpus
from pass8_codegen import codegen_corpus, emit_mirfunc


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
  if f.isEmpty then .error .assertionFailure
  else .ok (__ddf_Zp_ir f)
'''

def generate_strict_ddf() -> str:
    _, skipped, roots = generate_corpus()
    if skipped:
        details = ", ".join(f"{name}:{reason}" for name, reason in skipped)
        raise RuntimeError(f"full MIR generation skipped functions: {details}")
    selected = [f for f in roots if f.base_name in STRICT_DDF_ROOTS]
    found = {f.base_name for f in selected}
    missing = STRICT_DDF_ROOTS - found
    if missing:
        raise RuntimeError(f"missing strict DDF roots: {sorted(missing)}")
    source = codegen_corpus(selected, namespace="Generated.StrictDDF")
    marker = "end Generated.StrictDDF"
    if not source.endswith(marker):
        raise RuntimeError("strict DDF namespace footer changed")
    source = source.removesuffix(marker) + _raw_ddf_adapter() + "\n" + marker
    if "sorry" in source or "partial def" in source:
        raise RuntimeError("strict DDF output contains an opaque placeholder")
    forbidden_dispatch = (
        "      default", "polynomial_GCD", "pair_vec_div", "HasPolyDivmod", "SparsePolyZp.divmod",
        "Array.get!", "Array.set!", "front!", "back!",
    )
    # The sole default branch belongs to the exact Pass 8 DDF loop. The
    # refinement proves that its descent guard holds at every recursive call.
    remainder = source
    checked_entries = (
        mir
        for root in selected
        if root.base_name not in {"__make_zp", "__upoly_subtract_x"}
        for mir in (*root.aux_defs, root)
    )
    for mir in checked_entries:
        declaration = emit_mirfunc(mir)
        if not declaration.startswith("def ") or source.count(declaration) != 1:
            raise RuntimeError(f"expected one total Pass 8 declaration for {mir.base_name}")
        remainder = remainder.replace(declaration, "", 1)
    if any(token in remainder for token in forbidden_dispatch):
        raise RuntimeError("unexpected polynomial-division dispatch in strict DDF")
    return source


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
