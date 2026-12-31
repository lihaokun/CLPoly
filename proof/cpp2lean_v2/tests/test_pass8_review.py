"""Positive and mutation coverage for the checked Pass 8 lowering boundary."""
import json
import re
import unittest
from unittest.mock import patch

from build_pass8_corpus import AST_CACHE, lower_to_mir
import build_pass8_vanhoeij_pipeline as vh
import build_strict_ddf as ddf
import build_strict_edf as edf
import build_strict_factor_zp as factor
import build_strict_select_prime as prime
import build_strict_squarefree as sqf
from ir_types import BaseType, Call, Lit, Var, UnaryOp
from lower_hensel_pipeline import HEADERS, check_cfg, verify_source_assertions
from pass1_parse import parse_expr, parse_type
import build_pass8_corpus as corpus
from class_map import REFINEMENT_MAP
from pass9_refine_gen import LoopTermination, strictify_loop, _emit_verified_contracts_file
from scripts.survey_ast import _is_degraded
from pass2b_callsite_ref_elim import _call_outputs
from pass8_codegen import emit_mirfunc, emit_template, emit_call, EmitCtx


def cached(name):
    return json.loads((AST_CACHE / f"{name}.json").read_text())


class ReviewTests(unittest.TestCase):
    def test_obligation_only_drift(self):
        from checked_vanhoeij_sites import HELPERS
        base = vh.FIXTURE.parent
        main = ("hensel_pipeline", "vanhoeij_pipeline", "lift_recursive", "divmod")
        helpers = sorted((base / "recombine").glob("*.pass8"))
        self.assertEqual({p.stem for p in helpers}, set(HELPERS))
        helper_count = 0
        for path in [base / (s + ".pass8") for s in main] + helpers:
            stem, cfg = path.stem, path.read_text()
            lines = cfg.splitlines(keepends=True)
            guards = [i for i, line in enumerate(lines) if line.lstrip().startswith("@cpp2lean_")]
            if path in helpers:
                helper_count += len(guards)
            else:
                self.assertTrue(guards)
            for i in guards:
                guard = lines[i]
                for bad in ("", guard + guard, guard[:guard.rindex(" ") + 1] + "false\n",
                            guard.replace("@cpp2lean_", "-- ")):
                    with self.subTest(stem=stem, line=i, bad=bad), self.assertRaises(ValueError):
                        check_cfg("".join(lines[:i] + [bad] + lines[i+1:]), cfg, stem)
                moved = lines[:i] + lines[i+1:] + [guard]
                with self.subTest(stem=stem, line=i), self.assertRaises(ValueError):
                    check_cfg("".join(moved), cfg, stem)

        self.assertEqual(helper_count, 160)

    def test_template_conditions_before_fixture_comparison(self):
        from pass8_codegen import check_template_conditions
        root = edf.lower_edf_source("__edf_Zp")
        body = emit_template(root)
        ctx = EmitCtx(template=True)
        check_template_conditions(root.cfg, ctx, body)
        line = next(line for line in body.splitlines() if "@cpp2lean_require" in line)
        for bad in ("", line + "\n" + line, line + " true"):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "template conditions"):
                check_template_conditions(root.cfg, ctx, body.replace(line, bad, 1))

    def test_removed_site_and_ledger(self):
        from pass5_operator_resolve import execution_nodes, verify_execution_sites
        root = lower_to_mir(vh.source_ast("__vanhoeij_cld_width"))
        operation, = execution_nodes(root)
        operation.site = None
        root.arithmetic_sites = ()
        with self.assertRaisesRegex(ValueError, "untagged signed"):
            verify_execution_sites(root)
        loop, = root.aux_defs
        with self.assertRaisesRegex(ValueError, "untagged signed"):
            emit_template(loop)
        with self.assertRaisesRegex(ValueError, "requires RawExec"):
            emit_mirfunc(loop)

    def test_reject_detached_checks(self):
        from ir_types import CondExpr, LetStmt, RequireStmt
        from pass8_codegen import emit_stmt
        root = lower_to_mir(cached("__edf_Zp"))
        check = RequireStmt(Lit(False, BaseType.BOOL), "ha", "assert")
        root.requires = [check]
        for options in ({}, {"raw": True}, {"template": True}):
            with self.subTest(options=options), self.assertRaisesRegex(ValueError, "detached"):
                emit_mirfunc(root, **options)
        self.assertEqual(emit_stmt(check, EmitCtx(template=True)).strip(), "@cpp2lean_assert false")
        with self.assertRaises(ValueError):
            emit_stmt(check, EmitCtx())
        failure = Call("__assert_fail", [])
        dummy = LetStmt(Var("__sideeff_1"), BaseType.INT32,
                        CondExpr(check.cond, Lit(0, BaseType.INT32), failure))
        for ctx in (EmitCtx(), EmitCtx(raw=True), EmitCtx(template=True)):
            with self.assertRaises(ValueError):
                emit_stmt(dummy, ctx)
            with self.assertRaises(ValueError):
                emit_call(failure, ctx)

    def test_edf_retry_requires_both_branch_guards(self):
        source = " ".join(edf.generate_strict_edf().split())
        self.assertIn(
            "retryTrace : ∀ f d rng, ops.EntryInvariant f d → "
            "((get_deg f).toUInt64 == d) = false → 0 < get_deg f → RetryTrace ops f d rng",
            source,
        )
        self.assertEqual(source.count("termination.retryTrace"), 1)
        self.assertLess(source.index("if hleaf :"), source.index("else if hsmall :"))
        self.assertLess(source.index("else if hsmall :"), source.index("termination.retryTrace"))

    def test_edf_conditions(self):
        src = emit_template(edf.lower_edf_source("__edf_Zp"))
        edf.generate_entry(src)
        for marker in ("h_nonneg", "h_nonempty"):
            with self.subTest(marker=marker), self.assertRaises(ValueError):
                edf.generate_entry(src.replace(marker, "unrelated"))

    def test_recombine_helper_operand_drift(self):
        from checked_vanhoeij_sites import verify_helper
        from pass5_operator_resolve import execution_nodes

        for name in ("__vanhoeij_validate_partition", "__vanhoeij_cld_width",
                     "__build_cld_matrix", "__extract_candidates"):
            mir = lower_to_mir(vh.source_ast(name))
            verify_helper(mir)
            for expr in execution_nodes(mir):
                if not hasattr(expr, "rhs"):
                    continue
                old = expr.rhs
                expr.rhs = Lit(3, expr.ty)
                with self.subTest(name=name, site=expr.site.index), self.assertRaises(ValueError):
                    verify_helper(mir)
                expr.rhs = old

    def test_word_assertions_and_divisors(self):
        import build_strict_gcd as gcd
        from checked_words import verify_assertions, guard_words
        from ir_types import RequireStmt

        roots = [gcd.lower_method(name) for name in gcd.METHOD_ROOTS]
        verify_assertions(roots)
        for root in roots:
            for check in root.cfg.blocks[0].stmts:
                if not isinstance(check, RequireStmt) or check.source != "assert":
                    continue
                original = check.cond
                check.cond = Lit(True, BaseType.BOOL)
                with self.subTest(root=root.base_name), self.assertRaises(ValueError):
                    verify_assertions(roots)
                check.cond = original

        source = gcd.codegen_corpus(roots, namespace="Generated.StrictGCD", template=True)
        guard_words(source)
        for op in ("a_2 / b_2", "a_3 % b_3", "a_1 % b_1", "num_1 / (uint128_of_uint64 pn)"):
            self.assertIn(op, source)
            with self.subTest(op=op), self.assertRaises(ValueError):
                guard_words(source.replace(op, op + "_mutated"))

    def test_initializers_and_vanhoeij(self):
        values = [{"kind": "IntegerLiteral", "type": {"qualType": "int"},
                   "value": str(i)} for i in (1, 2)]
        init = {"kind": "InitListExpr", "inner": values}
        wrapped = {"kind": "CXXStdInitializerListExpr", "inner": [init]}
        self.assertEqual(parse_expr(wrapped), parse_expr(init))
        self.assertEqual([e.value for e in parse_expr(wrapped).elems], [1, 2])
        for name, model in (("__vanhoeij_result", "VanHoeijResult"),
                            ("__vanhoeij_parameters", "VanHoeijParameters")):
            node = {"kind": "CXXConstructExpr", "type": {"qualType": name}}
            self.assertEqual(parse_expr(node).callee, model + ".empty")
            node.update(ctorType={"qualType": f"void ({name} &&)"},
                        inner=[{"kind": "DeclRefExpr", "type": {"qualType": name},
                                "referencedDecl": {"name": "src"}}])
            self.assertEqual(parse_expr(node).name, "src")
            for foreign in ("void (Other &&)", "void (const Other &)", "void (int)"):
                node["ctorType"]["qualType"] = foreign
                with self.assertRaisesRegex(ValueError, "constructor"):
                    parse_expr(node)
            node["ctorType"]["qualType"] = f"void ({name} &&)"
            node["inner"][0]["type"]["qualType"] = "Other"
            with self.assertRaisesRegex(ValueError, "constructor"):
                parse_expr(node)

    def test_vector_ctor_variants(self):
        for name in ("std::vector<int>", "std::__1::vector<int>"):
            ref = {"kind": "DeclRefExpr", "type": {"qualType": name + " const"},
                   "referencedDecl": {"name": "src"}}
            node = {"kind": "CXXConstructExpr", "type": {"qualType": name}, "inner": [ref],
                    "ctorType": {"qualType": f"void ({name} const &)"}}
            self.assertEqual(parse_expr(node).name, "src")
            init = {"kind": "InitListExpr", "inner": []}
            wrapper = {"kind": "CXXStdInitializerListExpr", "inner": [init]}
            node["inner"] = [wrapper, {"kind": "CXXDefaultArgExpr"}]
            self.assertEqual(parse_expr(node), parse_expr(init))
            for extras in ([ref], [ref, ref], [{"kind": "CXXDefaultArgExpr"}] * 2):
                with self.assertRaisesRegex(ValueError, "initializer-list"):
                    parse_expr({**node, "inner": [wrapper, *extras]})
            with self.assertRaisesRegex(ValueError, "initializer-list"):
                parse_expr({**wrapper, "inner": [init, ref]})

    def test_nested_vector_return_spelling(self):
        from pass1_parse import _same_type_ctor, parse_stmt
        dst = "std::vector<std::pair<clpoly::basic_polynomial<clpoly::umonomial, clpoly::Zp, clpoly::uless>, unsigned long>>"
        param = "vector<pair<basic_polynomial<umonomial, Zp, uless>, unsigned long>>"
        operand = {"kind": "DeclRefExpr", "valueCategory": "xvalue",
                   "type": {"qualType": dst}, "referencedDecl": {"name": "result"}}
        node = {"kind": "CXXConstructExpr", "type": {"qualType": dst}, "inner": [operand]}
        for spelling in (param, dst, param.replace("pair<", "std::pair<")):
            node["ctorType"] = {"qualType": f"void ({spelling} &&) noexcept"}
            self.assertTrue(_same_type_ctor(node, move=True))
            ret = parse_stmt({"kind": "ReturnStmt", "inner": [node]})
            self.assertEqual(ret.value.name, "result")
        for other in (param.replace("pair<", "other::pair<"),
                      param.replace("unsigned long", "int"), param.replace("Zp", "ZZ")):
            node["ctorType"] = {"qualType": f"void ({other} &&)"}
            self.assertFalse(_same_type_ctor(node, move=True))
        node["ctorType"] = {"qualType": f"void ({param} &&)"}
        operand["type"] = {"qualType": dst.replace("Zp", "ZZ")}
        self.assertFalse(_same_type_ctor(node, move=True))

    def test_hensel_field_order(self):
        fields = ["g", "h", "s", "t", "left", "right", "leaf_start", "leaf_end"]
        node = {"kind": "InitListExpr", "type": {"qualType": "__hensel_node"},
                "inner": [{"kind": "DeclRefExpr", "referencedDecl": {"name": k}} for k in fields]}
        with self.assertRaisesRegex(ValueError, "metadata"):
            parse_expr(node)
        node["_record_fields"] = [[k, "int" if i >= 4 else "upolynomial_<ZZ>"]
                                  for i, k in enumerate(fields)]
        self.assertEqual([a.name for a in parse_expr(node).args],
                         ["left", "right", "g", "h", "s", "t", "leaf_start", "leaf_end"])
        for bad in (["left", "int"], ["leaf_end", "long long"]):
            node["_record_fields"][-1] = bad
            with self.assertRaisesRegex(ValueError, "aggregate"):
                parse_expr(node)

    def test_survey_rejects_degraded_instance(self):
        ast = cached("__squarefree_Zp")
        self.assertFalse(_is_degraded(ast)[0])
        self.assertTrue(_is_degraded({**ast, "mangledName": ""})[0])
        bodyless = [c for c in ast["inner"] if c["kind"] != "CompoundStmt"]
        self.assertTrue(_is_degraded({**ast, "inner": bodyless})[0])

    def test_termination_guard_drift(self):
        src = "partial def loop (n : Nat) := if n > 0 then loop (n-1) else 0"
        spec = LoopTermination("n", "omega", "n > 0", "hn")
        self.assertIn("if hn : n > 0 then loop (n-1) else 0", strictify_loop(src, spec))
        for changed in (src.replace("n > 0", "n > 1"), src + " if n > 0 then"):
            with self.assertRaisesRegex(ValueError, "one occurrence"):
                strictify_loop(changed, spec)

    def test_fill_allocator(self):
        node = {"kind": "CXXConstructExpr", "type": {"qualType": "LLLMatrix"},
                "ctorType": {"qualType": "void (size_type, const value_type &, const allocator_type &)"},
                "inner": [{"kind": "IntegerLiteral", "value": str(i),
                           "type": {"qualType": "int"}} for i in (7, 9)]}
        plain = parse_expr(node)
        self.assertEqual(plain.callee, "Array.replicate")
        node["inner"].append({"kind": "CXXDefaultArgExpr"})
        self.assertEqual(parse_expr(node), plain)
        node["inner"][-1] = {"kind": "DeclRefExpr"}
        with self.assertRaises(ValueError):
            parse_expr(node)

    def test_seed_and_comparator(self):
        for width in (BaseType.UINT32, BaseType.UINT64):
            seed = Call("__ctor__Rng.mk {a0}", [Lit(123, width)])
            self.assertEqual(emit_call(seed, EmitCtx()), "(Rng.mk (123 : Int32))")
        sort = Call("Array.sort", [Var("items"), Var("compare")])
        self.assertIn("let cmp := (compare); fun a b => !(cmp b a)", emit_call(sort, EmitCtx()))

    def test_device_seed_widening(self):
        from ir_types import Cast
        op = {"kind": "DeclRefExpr", "referencedDecl": {"name": "operator()"}}
        rd = {"kind": "DeclRefExpr", "type": {"qualType": "std::random_device"},
              "referencedDecl": {"name": "rd"}}
        draw = {"kind": "CXXOperatorCallExpr", "type": {"qualType": "unsigned int"},
                "inner": [op, rd]}
        widen = {"kind": "ImplicitCastExpr", "castKind": "IntegralCast",
                 "type": {"qualType": "unsigned long"}, "inner": [draw]}

        def seed(arg, engine="std::mt19937"):
            return parse_expr({"kind": "CXXConstructExpr", "type": {"qualType": engine},
                               "inner": [arg]}).args[0]

        self.assertEqual(seed(widen), seed(draw))
        self.assertEqual(seed(widen, "std::__1::mt19937"), seed(draw))
        self.assertIsInstance(seed(widen, "std::mt19937_64"), Cast)
        self.assertIsInstance(seed({**widen, "kind": "CXXStaticCastExpr"}), Cast)
        self.assertIsInstance(seed({**widen, "type": {"qualType": "int"}}), Cast)
        self.assertIsInstance(seed({**widen, "inner": [{**rd, "type": draw["type"]}]}), Cast)
        rd["type"] = {"qualType": "std::mt19937"}
        self.assertIsInstance(seed(widen), Cast)

    def test_seed_boundaries(self):
        def seed(value):
            return emit_call(Call("__ctor__Rng.mk {a0}", [value]), EmitCtx())

        import random
        rng = random.Random(20261223)
        for _ in range(128):
            x = rng.randrange(2**31)
            self.assertEqual(seed(Lit(x, BaseType.UINT32)), f"(Rng.mk ({x} : Int32))")
            with self.assertRaisesRegex(ValueError, "Rng.mk seed"):
                seed(Lit(x + 2**31, BaseType.UINT32))
        for x in [0, 2**31 - 1]:
            self.assertEqual(seed(Lit(x, BaseType.UINT64)), f"(Rng.mk ({x} : Int32))")
        for value in [Var("state", ty=BaseType.UINT64), Lit(-1), Lit(2**31, BaseType.UINT32),
                      Lit(2**64 - 1, BaseType.UINT64), Lit(True, BaseType.BOOL)]:
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "Rng.mk seed"):
                seed(value)

    def test_corpus_type_spellings(self):
        pair = "std::pair<const long, long>"
        self.assertEqual(parse_type(f"{pair} const &"), parse_type(f"const {pair} &"))
        self.assertTrue(parse_type(f"{pair} const &").is_const)
        self.assertFalse(parse_type(f"{pair} &").is_const)
        self.assertEqual(parse_type("polynomial_<clpoly::ZZ>"), parse_type("polynomial_<ZZ>"))

    def test_qualified_polynomial_copy(self):
        target = "clpoly::basic_polynomial<clpoly::umonomial, clpoly::ZZ, clpoly::uless>"
        arg = {"kind": "DeclRefExpr", "referencedDecl": {"name": "source"},
               "type": {"qualType": "const Poly", "desugaredQualType": "const " + target}}
        ctor = {"kind": "CXXConstructExpr", "inner": [arg],
                "type": {"qualType": "Poly", "desugaredQualType": target}}
        for spelling in (target, target.replace("clpoly::", "")):
            ctor["ctorType"] = {"qualType": f"void (const {spelling} &)"}
            self.assertEqual(parse_expr(ctor), parse_expr(arg))
        ctor["ctorType"] = {"qualType": "void (const Other &)"}
        self.assertNotEqual(parse_expr(ctor), parse_expr(arg))

    def test_cache_freshness(self):
        node = corpus.cached_ast("__ddf_Zp")
        self.assertEqual(node["name"], "__ddf_Zp")
        with patch.object(corpus, "source_digest", return_value="changed"):
            with self.assertRaisesRegex(ValueError, "stale AST cache"):
                ddf.cached_ast("__ddf_Zp")
            with self.assertRaisesRegex(ValueError, "stale AST cache"):
                corpus.generate_corpus()

    def test_typed_projection_and_widening(self):
        from cast_table import lookup_cast
        from ir_types import FieldAccess, NamedType
        from pass5_operator_resolve import _walk_expr, GapLog
        val = FieldAccess(Var("z", ty=NamedType("Zp")), "val")
        self.assertEqual(_walk_expr(val, {}, GapLog()).ty, BaseType.UINT64)
        val.ty = BaseType.INT32
        with self.assertRaisesRegex(ValueError, "Zp.val"):
            _walk_expr(val, {}, GapLog())
        self.assertEqual(lookup_cast(BaseType.UINT64, BaseType.NAT).template, "({x}).toNat")

    def test_incomplete_corpus(self):
        with patch.object(corpus, "TRANSLATION_SCOPE", {"factorize"}), \
                patch.object(corpus, "_get_factorize_instances", return_value=[]):
            source, skipped, _ = corpus.generate_corpus()
            self.assertEqual(source, "")
            self.assertEqual(skipped[0][0], "factorize")

    def test_corpus_optional_write_drift(self):
        root = lower_to_mir(cached("__lll_reduce"), inline_checks=True)
        self.assertIn("if final_gs_norms then some", emit_mirfunc(root, raw=True, aggregate=True))
        block, = (bb for bb in root.cfg.blocks.values()
                  if any(getattr(getattr(s, "value", None), "callee", None) == "__write__"
                         for s in bb.stmts))
        block.stmts.clear()
        with self.assertRaisesRegex(ValueError, "pointer output"):
            emit_mirfunc(root, raw=True, aggregate=True)

    def test_optional_control_flow(self):
        from ir_types import ReturnTerm, CondJumpTerm
        root = lower_to_mir(cached("__lll_reduce"), inline_checks=True)
        blocks = root.cfg.blocks
        test, = (b.terminator for b in blocks.values() if isinstance(b.terminator, CondJumpTerm))
        write = blocks[test.then_bb]
        join = blocks[write.terminator.target]
        for change in (patch.object(blocks[root.cfg.entry], "terminator", ReturnTerm(None)),
                       patch.object(write, "stmts", write.stmts * 2),
                       patch.object(join, "stmts", write.stmts + join.stmts),
                       patch.object(join, "terminator", ReturnTerm(test.cond.expr))):
            with change, self.assertRaisesRegex(ValueError, "pointer output"):
                emit_mirfunc(root, raw=True, aggregate=True)

    def test_optional_pointer_rejections(self):
        args = [Var(k) for k in ("m", "u", "bound")]
        for pointer in [Var("ptr"), Lit(0), UnaryOp("&", Lit(4)), UnaryOp("*", Var("p"))]:
            with self.subTest(pointer=pointer), self.assertRaises(ValueError):
                _call_outputs(Call("__lll_reduce", args + [pointer]))
        from pass2b_callsite_ref_elim import _ref_elim_call_at_stmt
        with self.assertRaisesRegex(ValueError, "aliased"):
            _ref_elim_call_at_stmt(Call("__lll_reduce", [args[0], *args[:1], args[2]]), [0])
        with self.assertRaisesRegex(ValueError, "unlowered"):
            emit_call(Call("__lll_reduce", args + [Var("norms")]), EmitCtx())

    def test_edf_draw_guard_drift(self):
        root = lower_to_mir(cached("__upoly_random"), inline_checks=True)
        self.assertIn("throw RawFault.arithmeticDomain", emit_mirfunc(root, raw=True, aggregate=True))
        def altered(func):
            return emit_template(func).replace("p > (0 : UInt64)", "p >= (0 : UInt64)")
        with patch.object(edf, "emit_template", side_effect=altered), self.assertRaises(ValueError):
            edf.generate_random()

    def test_pointer_output(self):
        args = [Var(k) for k in ("m", "u", "bound")]
        norms = Var("norms")
        call, outputs = _call_outputs(Call("__lll_reduce", args + [UnaryOp("&", norms)]))
        self.assertEqual((call.callee, call.args[-1], outputs), ("__lll_reduce", norms, [0, 1, 3]))
        self.assertEqual(_call_outputs(Call("__lll_reduce", args))[1], [0, 1])

    def test_unexpected_assertion(self):
        header = HEADERS / "polynomial_factorize_univar.hh"
        loc = {"file": str(header), "offset": header.read_bytes().index(b"assert(!f.empty());")}
        ast = {"referencedDecl": {"name": "__assert_fail"}, "range": {"begin": {"expansionLoc": loc}}}
        with self.assertRaisesRegex(ValueError, "origin"):
            verify_source_assertions("__lll_factorize", ast)
        loc["file"] = "other.hh"
        with self.assertRaisesRegex(ValueError, "origin"):
            verify_source_assertions("__lll_factorize", ast, ("!f.empty()",))

    def test_assertion_scope_and_lexing(self):
        from lower_hensel_pipeline import _assert_argument, current_ast, ast_nodes
        sample = b'assert(ok && check("a ); b", /* ) */ \')\'));'
        self.assertEqual(_assert_argument(sample, 0, len(sample)),
                         'ok&&check("a ); b",\')\')')
        with self.assertRaises(ValueError):
            _assert_argument(sample, 0, len(sample) - 2)
        root = current_ast("__hensel_lift")
        locs = [n["range"]["begin"]["expansionLoc"] for n in ast_nodes(root)
                if n.get("referencedDecl", {}).get("name") in
                ("__assert_fail", "__assert_rtn", "__assert")]
        header = HEADERS / "polynomial_factorize_univar.hh"
        outside = header.read_bytes().index(b"assert(!f.empty());")
        with patch.dict(locs[1], offset=outside), self.assertRaisesRegex(ValueError, "outside"):
            verify_source_assertions("__hensel_lift", root)
        with patch.dict(locs[1], offset=locs[0]["offset"]), self.assertRaisesRegex(ValueError, "repeated"):
            verify_source_assertions("__hensel_lift", root)

    def test_head_and_pth_root_assertions(self):
        from checked_ddf import verify_heads
        from checked_squarefree import verify_asserts
        for name in ("__ddf_Zp", "__upoly_make_monic", "__upoly_powmod", "__factor_Zp"):
            with self.subTest(name=name):
                root = lower_to_mir(cached(name))
                verify_heads([root])
                check = root.cfg.blocks[0].stmts[0]
                check.cond = Lit(True, BaseType.BOOL)
                with self.assertRaisesRegex(ValueError, "head assertion"):
                    verify_heads([root])
        root = lower_to_mir(cached("__extract_pth_root"))
        main = lower_to_mir(cached("__squarefree_Zp"))
        verify_asserts(root, main)
        for bb in root.aux_defs[0].cfg.blocks.values():
            for stmt in bb.stmts:
                if getattr(stmt, "source", None) == "assert":
                    stmt.cond.lhs.rhs = Lit(1, BaseType.UINT64)
        with self.assertRaisesRegex(ValueError, "pth-root assertion"):
            verify_asserts(root, main)

    def test_ddf_full_scan(self):
        src = ddf.OUT.read_text()
        ddf.check_dispatch(src)
        for bad in ("SparsePolyZp.divmod", "Array.get!", "HasPolyDivmod", "default"):
            with self.subTest(bad=bad), self.assertRaises(RuntimeError):
                ddf.check_dispatch(src.replace("polynomial_GCD", bad, 1))

    def test_ddf_dispatch_scope(self):
        source = ddf.OUT.read_text()
        call, = (line for line in source.splitlines() if "(polynomial_GCD " in line)
        for bad in ["-- " + call, "/- /- comment -/ " + call + " -/",
                    "def unrelated :=\n" + call,
                    *("      let x := " + x + "\n" + call for x in
                      ("xs[i]!", "HasPolyGCD.polyGCD", "panic! x", "admit")),
                    "      let polynomial_GCD := f\n" + call]:
            with self.subTest(bad=bad), self.assertRaises(RuntimeError):
                ddf.check_dispatch(source.replace(call, bad))

    def test_sqf_drift(self):
        src = emit_template(lower_to_mir(cached("__squarefree_Zp")))
        sqf.add_entry_evidence(src)
        with self.assertRaises(ValueError):
            sqf.add_entry_evidence(src.replace("Array.isEmpty f_deriv_1", "Array.isEmpty f"))

    def test_edf_state_drift(self):
        root = edf.lower_edf_source("__edf_Zp")
        retry = emit_template(next(a for a in root.aux_defs if a.base_name == "_loop___edf_Zp_1"))
        edf.generate_retry_attempt(retry)
        with self.assertRaises(ValueError):
            edf.generate_retry_attempt(retry.replace("rng_2 d f n_1 p_1", "rng_1 d f n_1 p_1"))

    def test_entry_seed_drift(self):
        for module, name, lower in ((prime, "__select_prime", prime.entry_body),
                                    (factor, "__factor_Zp", factor.lower_entry)):
            src = module.pass8_parts(cached(name))[name]
            lower(src)
            with self.subTest(name=name), self.assertRaises(ValueError):
                lower(src.replace("Rng.mk (42", "Rng.mk (41"))

    def test_public_dispatch(self):
        api = _emit_verified_contracts_file(list(REFINEMENT_MAP.values()))
        for obsolete in ("YunRawGCDWorkspaceProvider", "DDFRawProviders", "strictDDFCall",
                         "StrictSquarefreeZp.upolyMakeMonicIR"):
            self.assertNotIn(obsolete, api)
        for binding in ("Generated.StrictDDF.__ddf_Zp_raw_ir",
                        "makeMonic := Generated.StrictSelectPrime.makeMonic",
                        "Generated.Pass8HenselPipeline.treeRoot",
                        "Generated.Pass8HenselPipeline.liftBody"):
            self.assertIn(binding, api)

    def test_hensel_and_retry_drift(self):
        tree = (vh.FIXTURE.parent / "hensel_pipeline.pass8").read_text()
        with self.assertRaises(ValueError):
            check_cfg(tree.replace("CheckedInt.sub32 «end» start", "CheckedInt.add32 «end» start"), tree, "midpoint")
        cfgs = {k: v.strip() for k, v in re.findall(
            r"^=== (\w+) ===\n(.*?)(?=^=== |\Z)", vh.FIXTURE.read_text(), re.M | re.S)}
        generated = vh.generate(cfgs)
        self.assertEqual(generated, vh.OUT.read_text())
        self.assertEqual(generated.count("match hl : Pass8HenselPipeline.liftBody "), 1)
        self.assertEqual(generated.count("Pass8HenselPipeline.__mignotte_bound_upoly_ir f"), 1)
        for forbidden in ("__hensel_lift_upoly_raw_ir", "__mignotte_bound_upoly_raw_ir",
                          "theorem ", "import CLPoly.Refinement"):
            self.assertNotIn(forbidden, generated)
        for name, old, new in (("__lll_factorize", "modulus_2", "modulus_3"),
                               ("__vanhoeij_next_precision", "CheckedInt.mul32", "CheckedInt.add32"),
                               ("__vanhoeij_next_precision", "← CheckedInt.mul32", "← pure"),
                               ("__vanhoeij_next_precision", "if ((precision", "-- require x\nif ((precision"),
                               ("__vanhoeij_next_target", "CheckedInt.div32", "CheckedInt.sub32"),
                               ("__vanhoeij_try_recombine", "diagonalNext index", "diagonalNext stop"),
                               ("__vanhoeij_try_recombine", "norms_2", "norms_1"),
                               ("__factor_squarefree_primitive_ZZ", "#[f]", "#[]")):
            with self.subTest(name=name), self.assertRaises(ValueError):
                vh.generate({**cfgs, name: cfgs[name].replace(old, new)})


if __name__ == "__main__":
    unittest.main()
