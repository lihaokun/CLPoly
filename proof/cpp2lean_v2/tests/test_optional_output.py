"""Exercise the generated optional-output caller against the real callee."""
import json
import random
import subprocess
import sys
import unittest

from build_pass8_corpus import lower_to_mir
from ir_types import Call, Var
from pass8_codegen import emit_mirfunc, emit_call, EmitCtx


def caller(arg, *, capture=False, name="probe"):
    body = f"__lll_reduce(m, u, b{arg});"
    result = "QQ"
    if capture:
        result = "size_t"
        body = "auto rows = " + body + " return rows;"
    else:
        body += " return norms;"
    source = f"""
using size_t = unsigned long;
struct LLLMatrix {{}};
struct ZZ {{}};
struct QQ {{}};
namespace std {{ template<class T> struct vector {{}}; }}
std::vector<size_t> __lll_reduce(LLLMatrix&, LLLMatrix&, const ZZ&,
                                 std::vector<QQ>* = nullptr);
std::vector<{result}> {name}(LLLMatrix& m, LLLMatrix& u, const ZZ& b, std::vector<QQ> norms) {{
  {body}
}}
"""
    cmd = ["clang++", "-std=c++17", "-x", "c++", "-Xclang", "-ast-dump=json",
           "-Xclang", f"-ast-dump-filter={name}", "-fsyntax-only", "-"]
    data = subprocess.run(cmd, input=source, text=True, capture_output=True, check=True)
    root = lower_to_mir(json.loads(data.stdout), inline_checks=True)
    return emit_mirfunc(root, raw=True, aggregate=True, arities={"__lll_reduce_ir": 4})

class OutputTests(unittest.TestCase):
    def test_null(self):
        explicit = caller(", nullptr")
        self.assertEqual(explicit, caller(""))
        self.assertIn("__lll_reduce_ir m u b false", explicit)
        self.assertNotIn("Option.getD", explicit)

    def test_writeback(self):
        for capture in (True, False):
            source = caller(", &norms", capture=capture)
            self.assertIn("__lll_reduce_ir m u b true", source)
            self.assertIn("Option.getD __refret_0_1.snd norms", source)
            if capture:
                self.assertIn("__refret_0_1.fst.1", source)

    def test_complex_pointer(self):
        with self.assertRaisesRegex(ValueError, "output pointer"):
            caller(", true ? &norms : nullptr")


def lean_probe():
    print("""import CLPoly.Generated.Corpus
import CLPoly.Refinement.VanHoeijEntryExecution
import CLPoly.Refinement.VanHoeijPass8Support
import CLPoly.Refinement.Hensel.ModularDivision
open Generated

instance : CorpusRuntime :=
  ⟨Refinement.StrictRecombine.concreteVanHoeijEntryExecution
    Refinement.StrictHensel.concreteDivmodTermination⟩
""")
    for arg, capture, name in [(", &norms", False, "probeWrite"),
                               (", &norms", True, "probeRows"),
                               (", nullptr", False, "probeNull"),
                               ("", False, "probeDefault")]:
        print(caller(arg, capture=capture, name=name))
    comparator = Call("byOffset", [Var("a"), Var("b"), Var("cmp")])
    sort = emit_call(Call("Array.sort", [Var("xs"), comparator]), EmitCtx())
    rng = random.Random(20261223)
    samples = []
    for n in range(24):
        a, b, mod = rng.randrange(80), rng.randrange(80), rng.randrange(1, 31)
        xs = rng.sample(range(mod), min(n, mod))
        expected = sorted(xs, key=lambda x: (x+a+b) % mod)
        samples.append(f"  unless reorder #{xs} {a} {b} {mod} == #{expected} do")
        samples.append(f'    throw (IO.userError "comparator case {n}")')
    cases = "\n".join(samples)
    print(f"""
def byOffset (a b cmp x y : Nat) : Bool := decide ((x + a + b) % cmp < (y + a + b) % cmp)
def reorder (xs : Array Nat) (a b cmp : Nat) : Array Nat := {sort}

def main : IO Unit := do
  let m : LLLMatrix := #[#[2]]
  let initial : Array QQ := #[37]
  match probeWrite_ir m #[] 4 initial, probeRows_ir m #[] 4 initial,
      probeNull_ir m #[] 4 initial, probeDefault_ir m #[] 4 initial with
  | .ok (ns, m', u), .ok (rows, _, _), .ok (ns0, _, _), .ok (ns1, _, _) =>
    unless ns == #[4] && rows == #[0] && ns0 == initial && ns1 == initial &&
        m' == m && u == #[#[1]] do
      throw (IO.userError "optional output or reference writeback changed")
  | _, _, _, _ => throw (IO.userError "generated caller failed")
  unless reorder #[0, 1, 2, 3] 1 1 4 == #[2, 3, 0, 1] do
    throw (IO.userError "sort comparator lost a capture")
{cases}
  IO.println "PASS: optional output ABI and 25 captured comparator samples"
""")


if __name__ == "__main__":
    if sys.argv[1:] == ["--lean"]:
        lean_probe()
    else:
        unittest.main()
