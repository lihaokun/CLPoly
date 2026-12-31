"""Mutation checks for the translation UB inventory."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import check_ub_inventory as gate
from ir_types import BaseType, Call, Lit, RequireStmt, UnaryOp, Var
from pass5_operator_resolve import GapLog, _emit_cast_ub_require
from build_strict_select_prime import verify_selection
from mutate_header import mutated_ast
from scripts import survey_ast
from test_checked_arithmetic import ast


class InventoryTests(unittest.TestCase):
    def test_selection_guard(self):
        for before, after in [
            ("uint64_t(-1) - 58", "uint64_t(-2) - 58"),
            ("get_deg(f) >= 2", "get_deg(f) >= 1"),
        ]:
            with self.subTest(before=before):
                root = mutated_ast("polynomial_factorize_univar.hh", "__select_prime(",
                                   "__select_prime", before, after)
                with self.assertRaisesRegex(ValueError, "unexpected select-prime"):
                    verify_selection(gate.corpus.lower_to_mir(root))

    def test_cast_domain(self):
        u64, i64, i32 = BaseType.UINT64, BaseType.INT64, BaseType.INT32
        gap = GapLog()
        negative = UnaryOp("-", Lit(1, i32), i32)
        _emit_cast_ub_require(negative, "nonneg", i32, u64, gap)
        self.assertEqual(gap.pending_casts, [])
        _emit_cast_ub_require(negative, "nonneg", i32, BaseType.NAT, gap)
        self.assertEqual(gap.pending_casts.pop().cond.rhs, Lit(0, i32))
        for expr, ty in [(Var("x", 0, u64), u64),
                         (Call("Array.size", [], u64), BaseType.NAT)]:
            _emit_cast_ub_require(expr, "fits_int64", u64, i64, gap)
            pred = gap.pending_casts.pop().cond
            self.assertEqual((pred.op, pred.lhs, pred.rhs), ("<=", expr, Lit(2**63 - 1, ty)))
        _emit_cast_ub_require(Var("x", 0, i64), "fits_int32", i64, i32, gap)
        pred = gap.pending_casts.pop().cond
        self.assertEqual((pred.op, pred.lhs.rhs, pred.rhs.rhs),
                         ("&&", Lit(-2**31, i64), Lit(2**31 - 1, i64)))

    def test_divisor_zero_domain(self):
        from ir_types import NamedType
        from pass5_operator_resolve import _emit_div_require
        for ty in (BaseType.INT32, BaseType.UINT64, NamedType("ZZ"), NamedType("QQ")):
            x = Var("x", 0, ty)
            pred = _emit_div_require(x, ty).cond
            self.assertEqual((pred.lhs, pred.rhs), (x, Lit(0, ty)))

    def test_missing_lowering_before_fixture_comparison(self):
        src = ast("return a+b;")
        hir = gate.corpus.lower_to_hir(src)
        with self.assertRaisesRegex(ValueError, "missing signed lowering"):
            list(gate.inventory("unmapped", src, hir, gate.corpus.hir_to_mir(hir)))
        with self.assertRaisesRegex(ValueError, "no lowering"):
            gate.handler("strict/new")
        with patch.dict(gate.HANDLERS, {"strict/new": "StrictEDF.missing"}), \
                self.assertRaisesRegex(ValueError, "missing generated definition"):
            gate.handler("strict/new")

    def test_counter_proof_covers_only_its_site(self):
        site = gate.ArithmeticSite("loop", 0, "+", BaseType.INT32)
        steps = ((site, "++(a)"),)

        def check(src):
            return list(gate.arithmetic(ast(src), False, steps=steps, raw=True))

        loop = "while (a < b) ++a;"
        self.assertEqual(check(loop + "return b;"), ["clang proved-step Int32 + ++(a)"])
        for source in (loop + "return a + b;", "++a;" + loop + "return a;",
                       "++b; return a;", "a++; return a;", "return a;"):
            with self.subTest(source=source), self.assertRaisesRegex(ValueError, "proved step"):
                check(source)

    def test_loop_obligations_follow_condition_through_ssa(self):
        from ir_types import CondJumpTerm
        for loop in ("while (COND) { b = 1; }", "do { b = 1; } while (COND);",
                     "for (; COND; ++b) { b = 1; }"):
            for cond, name in (("a / b > 0", "h_nonzero"), ("(unsigned long)a < 2ul", "h_nonneg")):
                with self.subTest(loop=loop, cond=cond):
                    src = ast(loop.replace("COND", cond) + "return a;")
                    hir = gate.corpus.lower_to_hir(src)
                    req, = gate.obligations(hir, "hir")
                    self.assertIn("body[0].cond_requires[0]", req)
                    self.assertIn(name, req)
                    mir = gate.corpus.hir_to_mir(hir)
                    aux, = mir.aux_defs
                    bb, = (bb for bb in aux.cfg.blocks.values()
                           if any(isinstance(s, RequireStmt) for s in bb.stmts))
                    self.assertIsInstance(bb.terminator, CondJumpTerm)
                    self.assertEqual(bb.stmts[-1].name, name)
                    raw = gate.corpus.lower_to_hir(src, inline_checks=True)
                    self.assertFalse(list(gate.obligations(raw, "raw")))

    def test_condition_obligations_respect_short_circuit(self):
        for cond, guard in (("b != 0 && a / b > 0", "(! (b != (0 : Int32))) ||"),
                            ("b == 0 || (unsigned long)a > 0", "(b == (0 : Int32)) ||"),
                            ("b ? a / b : 0", "(! (b != 0)) ||")):
            with self.subTest(cond=cond):
                src = ast(f"while ({cond}) break; return b;")
                hir = gate.corpus.lower_to_hir(src)
                req, = gate.obligations(hir, "hir")
                self.assertIn(guard, req)

    def test_compound_divisor(self):
        for op in ("/=", "%="):
            hir = gate.corpus.lower_to_hir(ast(f"a {op} b; return a;"))
            req, = gate.obligations(hir, "hir")
            self.assertIn("h_nonzero (b != (0 : Int32))", req)

    def test_changed_calculation(self):
        def listing(source, ty="int"):
            return "\n".join(gate.arithmetic(ast(source, ty), checked=False))

        accepted = listing("return a+b;")
        self.assertIn("Int32 + +(a,b)", accepted)
        for body, ty in [("return a+b+b;", "int"), ("return b+a;", "int"),
                         ("return a-b;", "int"), ("return a+b;", "long long"),
                         ("return a+b;", "unsigned")]:
            with self.subTest(body=body, ty=ty), self.assertRaisesRegex(ValueError, "UB inventory"):
                gate.compare(accepted, listing(body, ty))
        self.assertIn("Int32 neg", listing("a *= b; return -a;"))
        self.assertIn("Int32 +", listing("++a; return a;"))
        self.assertIn("Int32 %", listing("return a % b;"))

    def test_unclassified_calculation(self):
        with self.assertRaisesRegex(ValueError, "unclassified"):
            list(gate.arithmetic({"kind": "BinaryOperator", "opcode": "*", "name": "f",
                                  "type": {"qualType": "opaque"}}, False))

    def test_checked_and_unchecked_are_distinct(self):
        src = ast("return a*b;")
        hir = gate.corpus.lower_to_hir(src, checked=True)
        mir = gate.corpus.hir_to_mir(hir)
        self.assertIn("clang checked Int32 * *(a,b)", list(gate.inventory("test", src, hir, mir)))
        mir.checked_sites = ()
        with self.assertRaisesRegex(ValueError, "sites lost"):
            list(gate.inventory("test", src, hir, mir))

    def test_new_moved_or_rewritten_obligation(self):
        req = RequireStmt(Lit(True, BaseType.BOOL), "h", "test")
        expected = "\n".join(gate.obligations([req], "body"))
        for items in [[], [req, req], [[], [req]],
                      [RequireStmt(Lit(False, BaseType.BOOL), "h", "test")]]:
            with self.subTest(items=items), self.assertRaisesRegex(ValueError, "UB inventory"):
                gate.compare(expected, "\n".join(gate.obligations(items, "body")))

    def test_comments_cannot_be_blessed_by_inventory_refresh(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            for name in ("StrictTest", "Pass8Test", "Corpus"):
                path = root / (name + ".lean")
                for token in ("-- require (h): false", "--require (h): true",
                              "-- assert side effect represented by RequireStmt",
                              "@cpp2lean_require", "@cpp2lean_assert"):
                    path.write_text(f"def f :=\n  {token}\n  1\n")
                    with self.subTest(name=name, token=token), self.assertRaisesRegex(
                            ValueError, "uncompiled condition"):
                        gate.validate_generated(root)
                path.write_text("def f := 1\n")
                gate.validate_generated(root)

    def test_defaulting_access_and_caller(self):
        with tempfile.TemporaryDirectory() as folder, patch.object(
                gate, "EVIDENCE", {"StrictTest.read": "caller", "StrictTest.caller": "guard"}):
            path = Path(folder) / "StrictTest.lean"
            body = "def read (xs : Array Nat) := xs[0]!\ndef caller xs := if xs.isEmpty then 0 else read xs"
            path.write_text(body)
            original = "\n".join(gate.access_sites(path.parent))
            for bad in (body.replace("0 else read xs", "read xs else 0"),
                        body.replace("[0]", "[1]")):
                path.write_text(bad)
                with self.assertRaisesRegex(ValueError, "inventory changed"):
                    gate.compare(original, "\n".join(gate.access_sites(path.parent)))
            path.write_text(body + "\ndef more xs := xs[0]!")
            with self.assertRaisesRegex(ValueError, "unreviewed access"):
                list(gate.access_sites(path.parent))

    def test_factorize_extraction_rejects_partial_json(self):
        with patch("subprocess.run") as run:
            run.return_value = subprocess.CompletedProcess([], 1, stdout="{}", stderr="failed")
            with self.assertRaises(subprocess.CalledProcessError):
                gate.corpus._get_factorize_instances()
            run.return_value = subprocess.CompletedProcess([], 0, stdout="{} {", stderr="")
            with self.assertRaisesRegex(ValueError, "incomplete Clang JSON"):
                gate.corpus._get_factorize_instances()

    def test_clang_ambiguous_overloads(self):
        import json
        def decl(label):
            return json.dumps(dict(kind="FunctionDecl", name="f", mangledName=label,
                                   inner=[dict(kind="CompoundStmt")]))

        with patch.object(survey_ast, "_system_includes", return_value=[]), patch("subprocess.run") as run:
            run.return_value = subprocess.CompletedProcess([], 0, decl("a") + decl("b"), "")
            with self.assertRaisesRegex(ValueError, "ambiguous"):
                survey_ast.dump_ast_json("f")
            self.assertEqual(survey_ast.dump_ast_json("f", overload=lambda n: n["mangledName"] == "a")
                             ["mangledName"], "a")
            for status, data in [(1, decl("a")), (0, decl("a") + "{")]:
                run.return_value = subprocess.CompletedProcess([], status, data, "")
                with self.assertRaises(ValueError):
                    survey_ast.dump_ast_json("f")

    def test_strict_missing_target(self):
        with tempfile.TemporaryDirectory() as folder, \
                patch.object(sys, "argv", ["survey_ast.py", "--strict", "--refresh"]), \
                patch.object(survey_ast, "TRANSLATION_SCOPE", {"missing"}), \
                patch.object(survey_ast, "SURVEY_DIR", Path(folder)), \
                patch.object(survey_ast, "get_ast", return_value=None), \
                self.assertRaisesRegex(SystemExit, "missing AST targets"):
            survey_ast.main()


if __name__ == "__main__":
    unittest.main()
