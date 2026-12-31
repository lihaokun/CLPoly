"""The powmod termination proof must not hide changes to the source loop."""
import unittest
from unittest.mock import patch

from build_pass8_corpus import lower_to_mir
from ir_types import TailCallTerm
from mutate_header import mutated_ast
from pass8_codegen import emit_mirfunc


def from_source(old, new):
    ast = mutated_ast("polynomial_factorize_zp.hh", "inline upolynomial_<Zp> __upoly_powmod(",
                      "__upoly_powmod", old, new)
    loop, = lower_to_mir(ast).aux_defs
    return loop


class PowmodTests(unittest.TestCase):
    def test_changed_divisor(self):
        with self.assertRaisesRegex(ValueError, "/ by two"):
            emit_mirfunc(from_source("e / 2", "e / 3"))

    def test_changed_product(self):
        body = emit_mirfunc(from_source("result * b", "result * result"))
        self.assertIn("(result_2 * result_2)", body)
        self.assertNotIn("(result_2 * b_2)", body)

    def test_obligations_and_edges(self):
        loop = from_source("e / 2", "e / 2")
        body = emit_mirfunc(loop)
        self.assertEqual(body.count("{d : ZZ // d ≠ 0}"), 2)
        self.assertNotIn("-- require", body)
        blocks = loop.cfg.blocks
        step = blocks[blocks[loop.cfg.entry].terminator.then_bb]
        half = blocks[blocks[step.terminator.then_bb].terminator.target]
        tail, = (b.terminator for b in blocks.values() if isinstance(b.terminator, TailCallTerm))
        with patch.object(half.stmts[1].cond, "lhs", half.stmts[2].value.lhs), \
                self.assertRaisesRegex(ValueError, "nonzero obligation"):
            emit_mirfunc(loop)
        with patch.object(step, "stmts", []), self.assertRaisesRegex(ValueError, "block"):
            emit_mirfunc(loop)
        with patch.object(half.stmts[0], "sources", {}), self.assertRaisesRegex(ValueError, "phi"):
            emit_mirfunc(loop)
        with patch.object(tail, "args", [tail.args[1], *tail.args[1:]]), \
                self.assertRaisesRegex(ValueError, "recursive descent"):
            emit_mirfunc(loop)
        with patch.object(tail, "args", [tail.args[0], tail.args[2], tail.args[1], tail.args[3]]):
            self.assertNotEqual(body, emit_mirfunc(loop))


if __name__ == "__main__":
    unittest.main()
