"""Rebuild the entire checked-in Lean corpus and compare its bytes."""

import difflib
from itertools import islice
import sys

from build_pass8_corpus import OUT, generate_corpus


def main() -> int:
    source, skipped, roots = generate_corpus()
    if skipped:
        for name, reason in skipped:
            print(f"SKIPPED {name}: {reason}", file=sys.stderr)
        return 2
    checked_in = OUT.read_bytes()
    generated = source.encode("utf-8")
    if checked_in != generated:
        diff = difflib.diff_bytes(
            difflib.unified_diff, checked_in.splitlines(True), generated.splitlines(True),
            fromfile=str(OUT).encode(), tofile=b"regenerated")
        print("FAIL: Pass 8 Corpus.lean changed", file=sys.stderr)
        sys.stderr.buffer.writelines(islice(diff, 200))
        return 1
    print(f"PASS: Corpus.lean matches all {len(roots)} regenerated roots byte for byte")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
