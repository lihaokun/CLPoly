"""Run both C++ → Lean emitters against unbounded integer arithmetic."""
from itertools import product
from pathlib import Path
import random
import subprocess
import tempfile
from textwrap import indent

import test_checked_arithmetic as scalar
import test_raw_cfg as raw


EXPRESSIONS = ("a+b", "a-b", "a*b", "-a", "a/b", "a%b")


def oracle(expr, a, b, m):
    if expr in ("a/b", "a%b"):
        if b == 0:
            return "domain"
        if a == -m and b == -1:
            return "overflow"
        # Truncate toward zero. Python // on a negative quotient rounds down.
        q = abs(a) // abs(b)
        if (a < 0) != (b < 0):
            q = -q
        z = q if expr == "a/b" else a - q * b
    else:
        z = {"a+b": a + b, "a-b": a - b, "a*b": a * b, "-a": -a}[expr]
    return str(z) if -m <= z < m else "overflow"


def inputs(width):
    m = 1 << (width - 1)
    root = 1 << (width // 2)
    rng = random.Random(width)
    return [-m, -m+1, -m//2-1, -m//2, -root, -7, -2, -1, 0, 1, 2, 7,
            root-1, root, m//2-1, m//2, m-2, m-1] + [
                rng.randrange(-m, m) for _ in range(14)]


def probe():
    yield """import CLPoly.CheckedOps
set_option linter.unusedVariables false

def showResult {α : Type} (value : α → Int) (r : RawExec α) : String :=
  match r with
  | .ok x => toString (value x)
  | .error .arithmeticDomain => "domain"
  | .error .arithmeticOverflow => "overflow"
  | .error _ => "unexpected"
"""
    main = ["def main : IO Unit := do"]
    for width, ty in [(32, "int"), (64, "long long")]:
        domain = f"Int{width}"
        main.append(f"  let xs{width} : List {domain} := {inputs(width)}")
        for i, expr in enumerate(EXPRESSIONS):
            name = f"Probe{width}_{i}"
            src = f"return {expr};"
            yield f"namespace {name}"
            yield f"def scalar (a b : {domain}) : RawExec {domain} :="
            yield indent(scalar.emit(src, ty), "  ")
            yield raw.emit(raw.lower(src, ty))
            yield f"end {name}"
            main.append(f"  for a in xs{width} do\n    for b in xs{width} do")
            for fn in ("scalar", "probe_ir"):
                main.append(f"      IO.println (showResult {domain}.toInt ({name}.{fn} a b))")
    yield "\n".join(main)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        source = Path(tmp) / "Differential.lean"
        source.write_text("\n".join(probe()) + "\n")
        result = subprocess.run(["lake", "env", "lean", "--run", str(source)],
                                cwd=Path(__file__).resolve().parents[2] / "lean",
                                text=True, stdout=subprocess.PIPE)
        if result.returncode:
            raise SystemExit(result.stdout)
    rows = iter(result.stdout.splitlines())
    count = 0
    for width in (32, 64):
        for expr, a, b in product(EXPRESSIONS, inputs(width), inputs(width)):
            expected = oracle(expr, a, b, 1 << (width - 1))
            for route in ("scalar", "raw"):
                actual = next(rows, None)
                if actual != expected:
                    raise SystemExit(f"Int{width} {route} {expr} at {a}, {b}: "
                                     f"expected {expected}, got {actual!r}")
                count += 1
    if next(rows, None) is not None:
        raise SystemExit("unexpected additional output")
    print(f"PASS: {count} scalar and structured CFG results")


if __name__ == "__main__":
    main()
