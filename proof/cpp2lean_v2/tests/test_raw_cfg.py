"""Clang source mutations and execution probes for the structured RawExec route."""
from copy import deepcopy
import sys
import unittest

from build_pass8_corpus import lower_to_mir
from ir_types import BaseType, Lit, RequireStmt
from pass5_operator_resolve import verify_execution_sites
from pass8_codegen import emit_mirfunc
from pass8_raw import arity_table, verify_fragment
from test_checked_arithmetic import ast


def lower(body, ty="int"):
    return lower_to_mir(ast(body, ty), inline_checks=True)


def emit(f):
    funcs = [*f.aux_defs, f]
    arities = arity_table(funcs)
    verify_execution_sites(f)
    parts = []
    for func in funcs:
        text = emit_mirfunc(func, raw=True, partial=True, arities=arities)
        verify_fragment(func, text)
        parts.append(text)
    return "\n\n".join(parts)


class RawTests(unittest.TestCase):
    def test_unsupported_raw_operations(self):
        for source, ty, reason in (
            ("return 1u << 32;", "unsigned", "shift"),
            ("return a << -1;", "int", "shift"),
            ("return a >> b;", "int", "shift"),
            ("return (int)1e50;", "int", "conversion"),
            ('return (int)__builtin_nan("");', "int", "conversion"),
            ("return (int)(unsigned)a;", "int", "conversion"),
        ):
            with self.subTest(source=source), self.assertRaisesRegex(ValueError, reason):
                emit(lower(source, ty))

    def test_divisor_verification(self):
        from ir_types import NamedType
        f = lower("return a / b;", "unsigned")
        source = emit(f)
        self.assertIn("CheckedOps.nonzero", source)
        with self.assertRaisesRegex(ValueError, "checked accesses"):
            verify_fragment(f, source.replace("CheckedOps.nonzero", "pure"))
        f.cfg.blocks[f.cfg.entry].terminator.value.rhs.ty = NamedType("DependentType")
        with self.assertRaisesRegex(ValueError, "unresolved divisor"):
            emit(f)

    def test_lost_index_conversion(self):
        from ir_types import ArrayAccess, ArrayType, Var
        f = lower("return b;")
        term = f.cfg.blocks[f.cfg.entry].terminator
        i = BaseType.INT32
        term.value = ArrayAccess(Var("xs", 0, ArrayType(i)), term.value, i)
        source = emit(f)
        self.assertIn("CheckedOps.asNat", source)
        with self.assertRaisesRegex(ValueError, "checked accesses"):
            verify_fragment(f, source.replace("CheckedOps.asNat", "pure"))

    def test_default_tagging(self):
        f = lower_to_mir(ast("a *= b; a /= b; ++a; return -a;"))
        self.assertEqual([x.op for x in f.arithmetic_sites], ["*", "/", "+", "neg"])
        with self.assertRaisesRegex(ValueError, "pure emitter"):
            emit_mirfunc(f)
        with self.assertRaisesRegex(ValueError, "detached obligation"):
            emit(f)
        raw = emit(lower("a *= b; a /= b; ++a; return -a;"))
        self.assertIn("CheckedInt.neg32", raw)
        self.assertIn("CheckedInt.div32", raw)

    def test_no_pure_projection(self):
        root = lower("while (a < b) { ++a; } return a;")
        for f in [root, *root.aux_defs]:
            with self.assertRaisesRegex(ValueError, "pure emitter"):
                emit_mirfunc(f, template=True)

    def test_unsupported_side_effect(self):
        with self.assertRaises(ValueError):
            lower("return a++ + b;")

    def test_untagged_or_duplicate(self):
        for what in ("drop", "duplicate", "width", "operator", "inventory", "detached"):
            with self.subTest(what=what), self.assertRaises(ValueError):
                f = lower("return (a+b)*b;")
                block = f.cfg.blocks[f.cfg.entry]
                term = block.terminator.value
                if what == "drop":
                    term.lhs.site = None
                elif what == "duplicate":
                    term.rhs = deepcopy(term.lhs)
                elif what == "width":
                    term.ty = BaseType.INT64
                elif what == "operator":
                    term.op = "+"
                elif what == "inventory":
                    f.arithmetic_sites = ()
                else:
                    block.stmts.append(RequireStmt(Lit(True, BaseType.BOOL), "h", "unknown"))
                emit(f)

    def test_emitted_drift(self):
        f = lower("return a+b;")
        text = emit(f)
        for bad in (text.replace("add32", "sub32"), text + text, text + "\n-- require x",
                    text + " sorry", text + " @cpp2lean_require",
                    text + " Array.pop a", text + " UInt32.toInt32 a",
                    text + " Float.toInt32 a",
                    text.replace("CheckedInt.add32 a b", "pure (a+b)")):
            with self.assertRaises(ValueError):
                verify_fragment(f, bad)

    def test_lambda_body_once(self):
        source = ast("auto inc=[](int x){return x+1;}; return inc(a)+inc(b);")
        f = lower_to_mir(source, inline_checks=True)
        self.assertEqual(len(f.arithmetic_sites), 2)
        self.assertEqual(emit(f).count("CheckedInt.add32"), 2)

    def test_promotions(self):
        f = lower("return (long long)a * b;", "int")
        self.assertIn("CheckedInt.mul64", emit(f))
        self.assertIn("CheckedInt.narrow32", emit(f))
        self.assertNotIn("CheckedInt.", emit(lower("return a + b;", "unsigned")))


def lean_checks():
    print("import CLPoly.CheckedOps")
    print("set_option linter.unusedVariables false")
    lo, hi = -2147483648, 2147483647
    overflow, domain = ".error .arithmeticOverflow", ".error .arithmeticDomain"
    cases = [
        ("return a == 0 ? b : b / a;", [(0, 7, ".ok 7"), (-1, lo, overflow)]),
        ("return a && b/a > 0 ? b : a;", [(0, 7, ".ok 0"), (-1, lo, overflow)]),
        ("return a == 0 || b/a > 0 ? b : a;", [(0, 7, ".ok 7"), (-1, lo, overflow)]),
        ("if (a<b) a += 1; else a = b-1; return a*2;",
         [(3, 5, ".ok 8"), (1, lo, overflow), (hi-1, hi, overflow)]),
        ("while (1) { if (a == 0) break; return b; } return a;",
         [(0, 9, ".ok 0"), (1, 9, ".ok 9")]),
        ("for (;;) { break; } return b;", [(0, 4, ".ok 4")]),
        ("while (1) { while (b) { break; } return a; }",
         [(7, 0, ".ok 7"), (7, 1, ".ok 7")]),
        ("while (a+1 < b) { a+=2; } return a;",
         [(hi, 0, overflow), (hi-2, hi, overflow), (0, 6, ".ok 6")]),
        ("for (; a<b; a+=2) {} return a;",
         [(hi-1, hi, overflow), (1, 4, ".ok 5"), (hi, hi, f".ok {hi}")]),
        ("for (; a>b; a=a-2) {} return a;",
         [(lo+1, lo, overflow), (4, 1, ".ok 0"), (lo, lo, f".ok ({lo})")]),
        ("while (a<b) { a*=2; } return a;", [(hi-1, hi, overflow), (2, 7, ".ok 8")]),
        ("auto inc=[](int x){return x+1;}; return a ? inc(b) : 1;",
         [(0, hi, ".ok 1"), (1, hi, overflow), (1, 4, ".ok 5")]),
        ("a /= b; return a;", [(lo, -1, overflow), (3, 0, domain), (-9, 2, ".ok (-4)")]),
        ("return (long long)a * b;", [(hi, 2, overflow), (hi, 1, f".ok {hi}")]),
    ]
    for i, (body, checks) in enumerate(cases):
        print(f"namespace Raw{i}")
        print(emit(lower(body)))
        for a, b, expected in checks:
            print(f"#guard match probe_ir ({a}) ({b}) with")
            print(f"  | {expected} => true")
            print("  | _ => false")
        print(f"end Raw{i}")
    for term, expected in [
        ("CheckedOps.get #[3] 1", ".error (.outOfBounds 0 1)"),
        ("CheckedOps.last (#[] : Array Nat)", ".error (.outOfBounds 0 0)"),
        ("CheckedOps.asNat (-1 : Int32)", domain),
        ("CheckedOps.set #[3] 1 5", ".error (.outOfBounds 0 1)"),
        ("CheckedOps.sort #[3, 1] (fun _ _ => .error .arithmeticDomain)", domain),
    ]:
        print(f"#guard match {term} with\n  | {expected} => true\n  | _ => false")


if __name__ == "__main__":
    if sys.argv[1:] == ["--lean"]:
        lean_checks()
    else:
        unittest.main()
