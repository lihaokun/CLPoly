"""Guard, unit step and back-edge checks for the proof-carrying counters."""
import json
import unittest
from unittest.mock import patch

from build_pass8_corpus import AST_CACHE, lower_to_mir
import build_pass8_vanhoeij_pipeline as vh
from build_strict_edf import generate_random
from pass8_binomial import verify_bound
from checked_division import verify_division
from pass8_counters import verify_tree
from lower_hensel_pipeline import current_ast
from ir_types import Lit, TailCallTerm
from mutate_header import mutated_ast
from pass8_codegen import emit_expr, EmitCtx, emit_mirfunc
from pass8_counters import DIAGONAL, emit_diagonal, emit_full, emit_hensel, HENSEL


def altered(name, old, new):
    ast = mutated_ast("polynomial_factorize_univar.hh", name + "(", name, old, new)
    root = lower_to_mir(ast)
    if name == "__hensel_lift":
        return emit_hensel(root.aux_defs[0])
    return emit_full(root, "sourceFull")


def back_edge(loop):
    block, = (b for b in loop.cfg.blocks.values() if isinstance(b.terminator, TailCallTerm))
    return block


class CounterTests(unittest.TestCase):
    def test_division_operands(self):
        name = "__upoly_divmod_mod"
        verify_division(lower_to_mir(current_ast(name)))
        for old, new in [
            ("assert(!g.empty())", "assert(!f.empty())"),
            ("assert(ok)", "assert(!ok)"),
            ("get_deg(r) - deg_g", "get_deg(g) - deg_g"),
            ("get_deg(r) - deg_g", "get_deg(r) - 1"),
            ("g_it->first.deg() + d;\n                    ZZ",
             "g_it->first.deg() + deg_g;\n                    ZZ"),
            ("g_it->first.deg() + d;\n                    if",
             "g_it->first.deg() + deg_g;\n                    if"),
        ]:
            with self.subTest(old=old):
                ast = mutated_ast("polynomial_factorize_univar.hh", name + "(", name, old, new)
                with self.assertRaisesRegex(ValueError, "unexpected signed division"):
                    verify_division(lower_to_mir(ast))

    def test_tree_operands(self):
        name = "__hensel_tree_build_recursive"
        root = lower_to_mir(current_ast(name))
        verify_tree(root)
        edge = back_edge(root.aux_defs[1])
        edge.terminator.args[1] = Lit(0)
        with self.assertRaisesRegex(ValueError, "tree successor"):
            verify_tree(root)
        for old, new in [
            ("end - start >= 2", "end - end >= 2"),
            ("start + 1", "start + 2"),
            ("mid + 1", "mid + 2"),
            ("i < mid", "i <= mid"),
            ("mid - start", "end - start"),
            ("end - mid", "end - start"),
            ("left = -1", "left = -2"),
        ]:
            with self.subTest(old=old):
                ast = mutated_ast("polynomial_factorize_univar.hh", name + "(", name, old, new)
                with self.assertRaisesRegex(ValueError, "unsupported signed counter"):
                    verify_tree(lower_to_mir(ast))

    def test_binomial_source(self):
        for name, old, new in [
            ("__binomial", "k > n)", "k >= n)"),
            ("__binomial", "k = n - k;", "k = n - 1;"),
            ("__binomial", "i < k;", "i <= k;"),
            ("__binomial", "ZZ(n - i)", "ZZ(n - k)"),
            ("__binomial", "ZZ(i + 1)", "ZZ(i + 0)"),
            ("__binomial", "++i", "i += 2"),
            ("__mignotte_bound", "n / 2", "n / 3"),
        ]:
            with self.subTest(old=old):
                ast = mutated_ast("polynomial_factorize_univar.hh", name + "(", name, old, new)
                with self.assertRaisesRegex(ValueError, "unsupported signed counter"):
                    verify_bound(lower_to_mir(ast))

    def test_random_source(self):
        name = "__upoly_random"
        for old, new in [
            ("max_deg <= 0", "max_deg < 0"),
            ("max_deg - 1", "max_deg - 2"),
            ("d >= 0", "d >= -1"),
            ("--d", "d -= 2"),
            ("if (max_deg <= 0) return result;", ""),
        ]:
            with self.subTest(old=old):
                ast = mutated_ast("polynomial_factorize_zp.hh", name + "(", name, old, new)
                with self.assertRaisesRegex(ValueError, "unsupported signed counter"):
                    generate_random(lower_to_mir(ast))

    def test_random_back_edge(self):
        root = lower_to_mir(json.loads((AST_CACHE / "__upoly_random.json").read_text()))
        body = generate_random(root)
        self.assertEqual(body.count("CheckedInt.decrement64 "), 2)
        self.assertNotIn("-- require", body)
        back_edge(root.aux_defs[0]).terminator.args[1] = Lit(0)
        with self.assertRaisesRegex(ValueError, "random back edge"):
            generate_random(root)

    def test_source_steps(self):
        for name, old, new, reason in [
            ("__hensel_lift", "++i", "i += 2", r"expected prefix \+\+i on Int32"),
            ("__vanhoeij_full_precision", "++exponent;", "++exponent; ++exponent;", "counter step"),
        ]:
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, reason):
                altered(name, old, new)

    def test_source_guards(self):
        with self.assertRaisesRegex(ValueError, "Hensel guard"):
            altered("__hensel_lift", "i < a_target", "i <= a_target")
        with self.assertRaisesRegex(ValueError, "overflow guard"):
            altered("__vanhoeij_full_precision", "exponent == INT_MAX", "exponent != INT_MAX")

    def test_column_target(self):
        name = "__vanhoeij_next_target"
        original = vh.emit(name)
        self.assertIn("CheckedInt.div32 width (2 : Int32)", original)
        self.assertIn("CheckedInt.mul32 (2 : Int32) target", original)
        for old, new in [("2 * target", "3 * target"), ("width / 2", "width / 3"),
                         ("target > width", "target >= width")]:
            ast = mutated_ast("polynomial_factorize_univar.hh", name + "(", name, old, new)
            self.assertNotEqual(vh.checked_target(ast), original)
            with self.assertRaisesRegex(ValueError, "checked emitter"):
                emit_mirfunc(lower_to_mir(ast))

    def test_diagonal(self):
        name = "__vanhoeij_try_recombine"
        for old, new in [("i < r; ++i", "i <= r; ++i"), ("matrix[i][i]", "matrix[i][0]"),
                         ("i < r; ++i", "i < r; i += 2")]:
            ast = mutated_ast("polynomial_factorize_univar.hh", name + "(", name, old, new)
            with self.subTest(change=new), self.assertRaises(ValueError):
                root = lower_to_mir(ast)
                emit_diagonal(next(f for f in root.aux_defs if f.base_name == DIAGONAL))
        root = lower_to_mir(vh.source_ast(name))
        loop, = (f for f in root.aux_defs if f.base_name == DIAGONAL)
        edge = back_edge(loop).terminator
        self.assertIn("CheckedInt.increment32", emit_diagonal(loop))
        edge.args[0] = edge.args[2]
        with self.assertRaisesRegex(ValueError, "back edge"):
            emit_diagonal(loop)

    def test_hensel_step(self):
        ast = json.loads((AST_CACHE / "__hensel_lift.json").read_text())
        loop, = (f for f in lower_to_mir(ast).aux_defs if f.base_name == HENSEL)
        self.assertIn("CheckedInt.notMax_of_lt", emit_mirfunc(loop, aggregate=True))
        latch = back_edge(loop)
        add = latch.stmts[0].value
        with self.assertRaisesRegex(ValueError, "pure emitter"):
            emit_expr(add, EmitCtx())
        for field, value in [("site", None), ("rhs", Lit(2)), ("lhs", latch.terminator.args[2])]:
            with patch.object(add, field, value), self.assertRaisesRegex(ValueError, "unit step"):
                emit_hensel(loop)
        with patch.object(latch.terminator, "args", [add.lhs, *latch.terminator.args[1:]]), \
                self.assertRaisesRegex(ValueError, "back edge"):
            emit_hensel(loop)

    def test_full_step(self):
        root = lower_to_mir(vh.source_ast("__vanhoeij_full_precision"))
        loop, = root.aux_defs
        latch = back_edge(loop)
        for f in (loop, root):
            with self.assertRaisesRegex(ValueError, "checked full precision emitter"):
                emit_mirfunc(f)
        self.assertIn("CheckedInt.increment32", emit_full(root, "sourceFull"))
        with patch.object(latch.stmts[1].value, "site", None), \
                self.assertRaisesRegex(ValueError, "unit step"):
            emit_full(root, "sourceFull")
        with patch.object(latch.terminator, "args", latch.terminator.args[::-1]), \
                self.assertRaisesRegex(ValueError, "back edge"):
            emit_full(root, "sourceFull")
        with patch.object(root.cfg.blocks[root.cfg.entry].stmts[1], "value", Lit(1)), \
                self.assertRaisesRegex(ValueError, "initial values"):
            emit_full(root, "sourceFull")


if __name__ == "__main__":
    unittest.main()
