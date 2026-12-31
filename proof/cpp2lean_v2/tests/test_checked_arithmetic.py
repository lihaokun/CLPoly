"""Fresh C++ → checked MIR → Lean, independent of the production guard."""
import json
import subprocess
import sys
import unittest
from unittest.mock import patch
from functools import lru_cache
from textwrap import indent

from build_pass8_corpus import lower_to_mir
from ir_types import BaseType, Lit, RequireStmt
from lower_hensel_pipeline import dump_ast_json
from pass5_operator_resolve import verify_arithmetic_sites
from pass8_checked import CheckedEmitter
from pass8_codegen import emit_mirfunc


@lru_cache(maxsize=None)
def ast(body, ty="int"):
    src = f"{ty} probe({ty} a, {ty} b) {{ {body} }}"
    cmd = ["clang++", "-std=c++17", "-x", "c++", "-Xclang", "-ast-dump=json",
           "-Xclang", "-ast-dump-filter=probe", "-fsyntax-only", "-"]
    result = subprocess.run(cmd, input=src, text=True, capture_output=True, check=True)
    return json.loads(result.stdout)


def lower(body, ty="int"):
    return lower_to_mir(ast(body, ty), checked=True)


def emit(body, ty="int"):
    return CheckedEmitter(lower(body, ty)).emit()


class CheckedTests(unittest.TestCase):
    def test_widths_and_ops(self):
        for ty, width in (("int", 32), ("long long", 64)):
            for expr, op in [("a+b", "add"), ("a-b", "sub"), ("a*b", "mul"),
                             ("-a", "neg"), ("a/b", "div"), ("a%b", "rem")]:
                with self.subTest(ty=ty, expr=expr):
                    self.assertIn(f"CheckedInt.{op}{width}", emit(f"return {expr};", ty))
        self.assertNotIn("CheckedInt", emit("return a+b;", "unsigned"))

    def test_nested_and_ssa(self):
        text = emit("a += b; ++a; return -(a * b);")
        self.assertEqual(text.count("CheckedInt.add32"), 2)
        self.assertIn("CheckedInt.mul32 a_2 b", text)
        self.assertIn("CheckedInt.neg32 __checked_2", text)

    def test_mutations(self):
        for case in ("operator", "width", "removed", "inventory", "duplicate", "condition"):
            with self.subTest(case=case), self.assertRaises(ValueError):
                m = lower("return a*b;")
                block = m.cfg.blocks[m.cfg.entry]
                expr = block.terminator.value
                if case == "operator":
                    expr.op = "+"
                elif case == "width":
                    expr.ty = BaseType.INT64
                elif case == "removed":
                    expr.site = None
                elif case == "inventory":
                    m.checked_sites = ()
                elif case == "duplicate":
                    m.checked_sites *= 2
                else:
                    block.stmts.append(RequireStmt(Lit(True, BaseType.BOOL), "test", "assert"))
                CheckedEmitter(m).emit()

    def test_inventory_independent_of_pass5(self):
        for source in ("return a+b;", "return b;", "return a*(a*b);"):
            with self.subTest(source=source), self.assertRaisesRegex(ValueError, "site mismatch"):
                verify_arithmetic_sites(ast(source), lower("return a*b;"))

    def test_incomplete_clang_output(self):
        complete = json.dumps(ast("return a*b;"))
        with patch("survey_ast.subprocess.run") as run:
            run.return_value = subprocess.CompletedProcess([], 1, complete, "failure")
            with self.assertRaisesRegex(ValueError, "Clang"):
                dump_ast_json("probe")
            run.return_value = subprocess.CompletedProcess([], 0, complete + "{", "")
            with self.assertRaisesRegex(ValueError, "incomplete"):
                dump_ast_json("probe")

    def test_registered_precision_cannot_be_downgraded(self):
        source = {**ast("return a*b;"), "name": "__vanhoeij_next_precision"}
        m = lower_to_mir(source)
        self.assertIn("CheckedInt.mul32", CheckedEmitter(m).emit())
        with self.assertRaisesRegex(ValueError, "checked emitter"):
            emit_mirfunc(m)

    def test_legacy_emitter_rejected(self):
        with self.assertRaisesRegex(ValueError, "checked emitter"):
            emit_mirfunc(lower("return a*b;"))

    def test_promotions(self):
        self.assertIn("CheckedInt.mul64 (2 : Int64)", emit("return 2 * a;", "long long"))
        with self.assertRaises(ValueError):
            emit("return a + (unsigned)b;")

    def test_missing_type_and_unsupported_flow(self):
        with self.assertRaises(ValueError):
            emit("while (a > 0) --a; return b;")
        with self.assertRaises(ValueError):
            emit("return a << b;")
        with self.assertRaises(ValueError):
            emit("return a + b;", "double")

    def test_lazy(self):
        for body in ("return b == 0 ? a : a / b;",
                     "if (b != 0 && a / b > 0) return a; return b;",
                     "if (b == 0 || a / b > 0) return a; return b;"):
            source = emit(body)
            self.assertLess(source.index("if "), source.index("CheckedInt.div32"))
            self.assertEqual(source.count("CheckedInt.div32"), 1)


def lean_checks():
    """Compile the real generated terms. An error or an unexpected value fails #guard."""
    print("import CLPoly.CheckedInt")
    print("set_option linter.unusedVariables false")
    for width, ty in [(32, "int"), (64, "long long")]:
        lo, hi = -(2**(width-1)), 2**(width-1)-1
        overflow, domain = ".error .arithmeticOverflow", ".error .arithmeticDomain"
        cases = [
            ("return a+b;", hi, 1, overflow),
            ("return a-b;", lo, 1, overflow),
            ("return -a;", lo, 0, overflow),
            ("return a*b;", lo//2 - 1, 2, overflow),
            ("return a*b;", lo//2, 2, f".ok ({lo})"),
            ("return a/b;", lo, -1, overflow),
            ("return a%b;", lo, -1, overflow),
            ("return a/b;", -7, 2, ".ok (-3)"),
            ("return a%b;", -7, 2, ".ok (-1)"),
            ("return a/b;", 1, 0, domain),
            ("return b == 0 ? a : a / b;", 5, 0, ".ok 5"),
            ("return b == 0 ? a : a / b;", lo, -1, overflow),
            ("a += b; ++a; return a;", hi-1, 1, overflow),
            ("return -(a*b);", lo, 1, overflow),
        ]
        if width == 32:
            cases += [
                ("if (b != 0 && a / b > 0) return a; return b;", 5, 0, ".ok 0"),
                ("if (b == 0 || a / b > 0) return a; return b;", 5, 0, ".ok 5"),
                ("return a == 0 ? b : -(-2147483647-1);", 0, 4, ".ok 4"),
            ]
        for index, (body, a, b, expected) in enumerate(cases):
            name = f"check{width}_{index}"
            print(f"def {name} (a b : Int{width}) : RawExec Int{width} :=")
            print(indent(emit(body, ty), "  "))
            print(f"#guard match {name} ({a}) ({b}) with")
            print(f"  | {expected} => true")
            print("  | _ => false")


if __name__ == "__main__":
    if sys.argv[1:] == ["--lean"]:
        lean_checks()
    else:
        unittest.main()
