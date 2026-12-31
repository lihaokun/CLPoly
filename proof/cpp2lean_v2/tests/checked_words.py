"""Compile scalar GCD assertions and divisor domains into Lean arguments."""
from ir_types import RequireStmt
from pass8_codegen import EmitCtx, emit_expr
from checked_ddf import edit


def verify_assertions(roots):
    expected = {
        "inv_prime": "((_p != (0 : UInt64)) && (_i != (0 : UInt64)))",
        "dense_upoly_zp___preinvert_limb": "((pn >>> (63 : UInt64)) != 0)",
        "dense_upoly_zp_nmod_mul": "(this._p != (0 : UInt64))",
    }
    seen = {}
    for root in roots:
        for bb, block in root.cfg.blocks.items():
            for i, stmt in enumerate(block.stmts):
                if isinstance(stmt, RequireStmt) and stmt.source == "assert":
                    if (bb, i) != (0, 0) or root.base_name in seen:
                        raise ValueError("unexpected word assertion order")
                    seen[root.base_name] = emit_expr(stmt.cond, EmitCtx(template=True))
    if seen != expected:
        raise ValueError(f"unexpected word assertions: {seen}")


def guard_words(source):
    assertion = "\n  @cpp2lean_assert "
    source = edit(source, "(pn : UInt64) : UInt64 :=" + assertion + "((pn >>> (63 : UInt64)) != 0)",
                  "(pn : UInt64)\n    (high : 2 ^ 63 ≤ pn.toNat) : UInt64 :=")
    source = edit(source, "  @cpp2lean_require (h_nonzero): ((uint128_of_uint64 pn) != (0 : UInt128))\n"
                  "  (uint128_lo (num_1 / (uint128_of_uint64 pn)))",
                  """  have hn : pn ≠ 0 := by
    intro hz
    subst pn
    exact absurd high (by decide)
  (uint128_lo (num_1 / (⟨uint128_of_uint64 pn, widened_ne_zero pn hn⟩ :
    {w : UInt128 // w ≠ 0}).val))""")
    source = edit(source, "namespace Generated.StrictGCD\n", """namespace Generated.StrictGCD

theorem widened_ne_zero (p : UInt64) (hp : p ≠ 0) : uint128_of_uint64 p ≠ 0 := by
  intro h
  have he := congrArg BitVec.toNat h
  have bound := p.toNat_lt
  simp only [uint128_of_uint64, BitVec.toNat_ofNat, BitVec.toNat_zero,
    Nat.mod_eq_of_lt (show p.toNat < 2 ^ 128 by omega)] at he
  exact hp (UInt64.toNat_inj.mp he)
""")
    source = edit(source, "(_p : UInt64) : (Int64 × UInt64) :=",
                  "(_p : UInt64)\n    (hp : _p ≠ 0) (hb : b_2 ≠ 0) : (Int64 × UInt64) :=")
    source = edit(source, "(_i : UInt64) (_p : UInt64) : UInt64 :=" + assertion + "((_p != (0 : UInt64)) && (_i != (0 : UInt64)))",
                  "(_i : UInt64) (_p : UInt64) (hp : _p ≠ 0) (hi : _i ≠ 0) : UInt64 :=")
    for arg, proof, expr in [("b_2", "hb", "a_2 / "), ("b_3", "hc", "a_3 % "), ("b_1", "hi", "a_1 % ")]:
        more = "    have hc : b_3 ≠ 0 := by simpa [b_3] using h_c_nonzero\n" if arg == "b_3" else ""
        pad = "  " if arg == "b_1" else "    "
        source = edit(source, pad + f"@cpp2lean_require (h_nonzero): ({arg} != (0 : UInt64))\n", more)
        source = edit(source, f"({expr}{arg})",
                      f"({expr}(⟨{arg}, {proof}⟩ : {{w : UInt64 // w ≠ 0}}).val)")
    source = edit(source, "    @cpp2lean_require (h_nonzero): ((uint128_of_uint64 _p) != (0 : UInt128))\n", "")
    source = edit(source, "% (uint128_of_uint64 _p)", "% (⟨uint128_of_uint64 _p, widened_ne_zero _p hp⟩ : {w : UInt128 // w ≠ 0}).val")
    source = edit(source, "c_4 b_3 a_3 _p\n", "c_4 b_3 a_3 _p hp hc\n")
    source = edit(source, "c_2 b_1 a_1 _p)", "c_2 b_1 a_1 _p hp hi)")
    source = edit(source, "(a : UInt64) : UInt64 :=\n  (inv_prime_ir a this._p)",
                  "(a : UInt64)\n    (hp : this._p ≠ 0) (ha : a ≠ 0) : UInt64 :=\n  (inv_prime_ir a this._p hp ha)")
    source = edit(source, "(this : DenseUPolyZp) (a : UInt64) (b : UInt64) : UInt64 :=",
                  "(this : DenseUPolyZp) (a : UInt64) (b : UInt64)\n    (_hp : this._p ≠ 0) : UInt64 :=")
    source = edit(source, assertion + "(this._p != (0 : UInt64))", "")
    for x, y in (("q0_2", "lo_1"), ("q0_4", "l_1"), ("q0_2", "m_shifted_1")):
        bit = f"(if ({x} < {y}) then (1 : Int32) else (0 : Int32))"
        pad = "  " if y == "lo_1" else "    "
        source = edit(source, f"{pad}@cpp2lean_require (h_nonneg): ({bit} >= (0 : Int32))\n", "")
        source = edit(source, f"({bit}).toInt64.toUInt64",
                      f"(⟨{bit}, by split <;> decide⟩ : {{w : Int32 // 0 ≤ w}}).val.toInt64.toUInt64")
    if "@cpp2lean_require" in source or "@cpp2lean_assert" in source:
        raise ValueError("unconsumed word conditions")
    return source
