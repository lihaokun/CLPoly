"""Lock the translated arithmetic and RequireStmt sites, not just their counts.

Print a candidate with --print. Review the unified diff before updating the
fixture. A recorded site is not a proof that evaluating it is safe.
"""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import fields, is_dataclass
from difflib import unified_diff
import json
from pathlib import Path
import re
import sys

import build_pass8_corpus as corpus
import build_pass8_vanhoeij_pipeline as vh
import build_strict_gcd as gcd
from build_strict_edf import generate_random
from build_strict_ddf import STRICT_DDF_ROOTS
import lower_hensel_pipeline as hensel
from ir_types import ArithmeticSite, BaseType, BinOp, UnaryOp, RequireStmt
from pass5_operator_resolve import clang_arithmetic, verify_counter_source, verify_execution_sites
from pass8_checked import CheckedEmitter
from pass8_binomial import verify_bound
from checked_division import verify_division
from checked_vanhoeij_sites import HELPERS, verify_helper
from build_strict_select_prime import verify_selection
from pass8_counters import verify_tree, DIAGONAL, FULL, HENSEL, emit_diagonal, emit_full, emit_hensel
from pass8_codegen import EmitCtx, emit_expr, emit_mirfunc


FIXTURE = Path(__file__).with_name("fixtures") / "ub-sites.txt"


def operands(node):
    """Avoid compiler IDs, mangled names, stdlib types and implicit wrappers."""
    ref = node.get("referencedDecl", {})
    tag = node.get("opcode") or ref.get("name") or node.get("name") or node.get("value")
    args = [x for c in node.get("inner", []) if (x := operands(c))]
    if tag is None:
        return ",".join(args)
    if node.get("isPostfix") and node.get("opcode") in ("++", "--"):
        tag = f"post{tag}"
    return f"{tag}({','.join(args)})" if args else str(tag)


def arithmetic(ast, checked, *, steps=(), raw=False, proved=False):
    # Consume the exact certified operations in order. No other signed
    # expression in a counter function inherits the step proof.
    index = 0
    for node, op, domain in clang_arithmetic(ast):
        if domain in (BaseType.NAT, BaseType.UINT32, BaseType.UINT64,
                      BaseType.UINT128, BaseType.FLOAT):
            continue
        if domain not in (BaseType.INT32, BaseType.INT64):
            raise ValueError(f"{ast['name']}: unclassified {op} on {domain}")
        args = operands(node)
        status = "proved" if proved else "checked" if checked else "raw" if raw else "pending"
        if steps:
            if index >= len(steps):
                raise ValueError("extra arithmetic outside proved step")
            site, expected = steps[index]
            if (site.index, site.op, site.ty, expected) != (index, op, domain, args):
                raise ValueError(f"changed proved step {site}: {args}")
            status = "proved-step"
            index += 1
        yield f"clang {status} {domain.value} {op} {args}"
    if index != len(steps):
        raise ValueError("missing proved step")


def obligations(obj, path):
    if isinstance(obj, RequireStmt):
        condition = emit_expr(obj.cond, EmitCtx(template=True))
        yield f"{path} {obj.source} {obj.name} {condition}"
    elif isinstance(obj, (list, tuple)):
        for i, item in enumerate(obj):
            yield from obligations(item, f"{path}[{i}]")
    elif isinstance(obj, dict):
        for key in sorted(obj):
            yield from obligations(obj[key], f"{path}[{key}]")
    elif is_dataclass(obj):
        for field in fields(obj):
            yield from obligations(getattr(obj, field.name), f"{path}.{field.name}")


def site_paths(obj, path):
    if isinstance(obj, RequireStmt) and obj.source != "assert":
        return
    if isinstance(obj, (BinOp, UnaryOp)) and obj.site:
        site = obj.site
        yield f"{path} #{site.index} {site.ty.value} {site.op} {emit_expr(obj, EmitCtx(template=True))}"
    if isinstance(obj, (list, tuple)):
        for i, value in enumerate(obj):
            yield from site_paths(value, f"{path}[{i}]")
    elif isinstance(obj, dict):
        for k in sorted(obj):
            yield from site_paths(obj[k], f"{path}[{k}]")
    elif is_dataclass(obj):
        for field in fields(obj):
            yield from site_paths(getattr(obj, field.name), f"{path}.{field.name}")


# Definitions where the representation-changing path consumes each root.
# Some roots spread checks across helpers. This table is a navigation index,
# never a replacement for compiling the definitions and refinement proofs.
HANDLERS = {
    "strict/__ddf_Zp": "StrictDDF.__ddf_Zp_raw_ir",
    "strict/__edf_Zp": "StrictEDF.__edf_Zp_raw_ir_state",
    "strict/__extract_pth_root": "StrictSquarefreeZp.__extract_pth_root_ir",
    "strict/__factor_Zp": "StrictFactorZp.__factor_Zp_raw_ir",
    "strict/__select_prime": "StrictSelectPrime.__select_prime_raw_ir",
    "strict/__squarefree_Zp": "StrictSquarefreeZp.__squarefree_Zp_raw_ir_state",
    "strict/__upoly_make_monic": "StrictDDF.__upoly_make_monic_ir",
    "strict/__upoly_powmod": "StrictDDF.__upoly_powmod_ir",
    "strict/__upoly_random": "StrictEDF.__upoly_random_raw_ir",
    "gcd/__preinvert_limb": "StrictGCD.dense_upoly_zp___preinvert_limb_ir",
    "gcd/_lll_mod_preinv": "StrictGCD.dense_upoly_zp__lll_mod_preinv_ir",
    "gcd/inv_prime": "StrictGCD.inv_prime_ir",
    "gcd/nmod_mul": "StrictGCD.dense_upoly_zp_nmod_mul_ir",
    "hensel/__binomial": "Pass8HenselPipeline.__binomial_ir",
    "hensel/__hensel_extract_factors": "StrictHensel.extractFactorsAt",
    "hensel/__hensel_factor_count_fits": "Pass8HenselPipeline.factorCountFits",
    "hensel/__hensel_lift": "Pass8HenselPipeline.liftBody",
    "hensel/__hensel_lift_recursive": "StrictHensel.liftRecursiveAt",
    "hensel/__hensel_tree_build": "Pass8HenselPipeline.treeRoot",
    "hensel/__hensel_tree_build_recursive": "Pass8HenselPipeline.treeBody",
    "hensel/__isqrt_ceil": "Pass8HenselPipeline.__isqrt_ceil_ir",
    "hensel/__mignotte_bound": "Pass8HenselPipeline.__mignotte_bound_upoly_ir",
    "hensel/__upoly_divmod_mod": "Pass8HenselDivmod.entryBody",
    "hensel/polynomial_GCD": "Pass8HenselPipeline.eeaBody",
    "recombine/__build_cld_matrix": "StrictVanHoeij.buildCldMatrix",
    "recombine/__cld_polys": "StrictRecombine.cldPolys",
    "recombine/__extract_candidates": "StrictRecombine.extractCandidates",
    "recombine/__lll_short_span_from_norms": "StrictVanHoeij.shortSpanFromNorms",
    "recombine/__lll_reduce": "StrictVanHoeij.lllReduceWithNorms",
    "recombine/__vanhoeij_choose_parameters": "StrictVanHoeijParameters.selectParameters",
    "recombine/__vanhoeij_cld_bound": "StrictVanHoeij.cldBound",
    "recombine/__vanhoeij_cld_width": "StrictVanHoeijParameters.cldWidth",
    "recombine/__vanhoeij_singleton_groups": "StrictVanHoeij.singletonGroups",
    "recombine/__vanhoeij_truncate_cld": "StrictVanHoeij.truncateCld",
    "recombine/__vanhoeij_validate_partition": "StrictVanHoeij.validatePartition",
    "vanhoeij/__factor_squarefree_primitive_ZZ": "StrictVanHoeijFactorZZ.factorSquarefree",
    "vanhoeij/__heuristic_starting_precision": "StrictVanHoeijHeuristic.startingPrecision",
    "vanhoeij/__lll_factorize": "StrictVanHoeijRetry.lllFactorize",
    "vanhoeij/__vanhoeij_full_precision": "StrictVanHoeijHeuristic.fullPrecision",
    "vanhoeij/__vanhoeij_try_recombine": "StrictVanHoeijEntry.tryRecombine",
}


def handler(label):
    if label.startswith("corpus/"):
        return "pre-inline"
    if label not in HANDLERS:
        raise ValueError(f"{label}: no lowering for this condition")
    target = HANDLERS[label]
    module, name = target.split(".")
    source = (corpus.OUT.parent / (module + ".lean")).read_text()
    if not re.search(rf"^(?:def|abbrev) {re.escape(name)}\b", source, re.M):
        raise ValueError(f"{label}: missing generated definition {target}")
    return target


def mir_sites(mir, label):
    if mir.requires:
        raise ValueError(f"{label}: detached conditions")
    status = None
    if mir.base_name == "_loop___upoly_powmod_0":
        # Only classify these after Pass 8 validates both adjacent operands.
        body = emit_mirfunc(mir)
        if body.count("{d : ZZ // d ≠ 0}") != 2 or "-- require" in body:
            raise ValueError("powmod lost a divisor proof")
        status = "proved-divisor"
    if mir.cfg is None:
        raise ValueError(f"{mir.lean_name}: missing CFG")
    for condition in obligations(mir.cfg.blocks, mir.lean_name + ".bb"):
        status = status or handler(label)
        yield f"mir {status} {condition}"
    for aux in mir.aux_defs:
        yield from mir_sites(aux, label)


def inventory(label, ast, hir, mir):
    yield f"[{label}]"
    checked = hir.checked_sites is not None
    if checked:
        if mir.checked_sites != hir.checked_sites:
            raise ValueError(f"{label}: checked sites lost in MIR")
        CheckedEmitter(mir, overflow_throw=mir.base_name == "__vanhoeij_next_precision").emit()
    counter = corpus.CHECKED_COUNTERS.get(hir.base_name)
    steps = ()
    if counter:
        var, name = counter
        verify_counter_source(ast, hir)
        steps = ((ArithmeticSite(name, 0, "+", BaseType.INT32), f"++({var})"),)
        if name == HENSEL:
            loop, = (aux for aux in mir.aux_defs if aux.base_name == name)
            body = emit_hensel(loop)
        elif name == DIAGONAL:
            loop, = (aux for aux in mir.aux_defs if aux.base_name == name)
            body = emit_diagonal(loop)
        elif name == FULL:
            body = emit_full(mir, "sourceFull")
        else:
            raise ValueError(f"{label}: unknown counter {name}")
        if body.count("CheckedInt.increment32 ") != 1:
            raise ValueError(f"{label}: missing or duplicated proved successor")
    raw = label.startswith("corpus/")
    verify_execution_sites(hir)
    verify_execution_sites(mir)
    if label == "strict/__upoly_random":
        if generate_random(mir).count("CheckedInt.decrement64 ") != 2:
            raise ValueError(f"{label}: missing or duplicated proved decrement")
        steps = tuple((ArithmeticSite("__upoly_random_ir", i, "-", BaseType.INT64), expr)
                      for i, expr in enumerate(("-(max_deg,1)", "--(d)")))
    if steps:
        expected = tuple(site for site, _ in steps)
        if hir.arithmetic_sites != expected or mir.arithmetic_sites != expected:
            raise ValueError(f"{label}: unexpected arithmetic outside proved steps")
    proved = label in {"hensel/__binomial", "hensel/__mignotte_bound"}
    if proved:
        verify_bound(mir)
    if label in {"hensel/__hensel_tree_build_recursive", "hensel/__hensel_extract_factors",
                  "hensel/__hensel_lift_recursive"}:
        verify_tree(mir)
        proved = True
    if label == "strict/__select_prime":
        verify_selection(mir)
        proved = True
    if label == "hensel/__upoly_divmod_mod":
        verify_division(mir)
        proved = True
    if label.startswith("recombine/"):
        verify_helper(mir)
        proved = True
    for line in arithmetic(ast, checked, steps=steps, raw=raw, proved=proved):
        if line.startswith("clang pending "):
            raise ValueError(f"{label}: missing signed lowering: {line}")
        yield line
    yield from site_paths(hir, "hir")
    yield from site_paths(mir, "ssa")
    if raw:
        # Preserve the independent inventory of the old derived conditions.
        # RawExec emits checks at operations, not detached statements.
        hir = corpus.lower_to_hir(ast)
        mir = corpus.hir_to_mir(hir)
    prefix = "reference " if raw else ""
    yield from obligations(hir, prefix + "pass5")
    for line in mir_sites(mir, label):
        yield prefix + line


def roots():
    for name in sorted(corpus.TRANSLATION_SCOPE):
        if name == "factorize":
            instances = sorted(corpus._get_factorize_instances(), key=lambda item: item[0])
            if [s for s, _ in instances] != ["grlex", "lex", "upoly"]:
                raise ValueError("incomplete factorize instances")
            for suffix, ast in instances:
                yield f"corpus/{name}_{suffix}", ast
        else:
            yield f"corpus/{name}", json.loads((corpus.AST_CACHE / f"{name}.json").read_text())

    # Strict generators reuse some Corpus ASTs with different emitters.
    # A checked diagnostic definition cannot discharge a Strict operation.
    strict_cached = STRICT_DDF_ROOTS | {
        "__factor_Zp", "__select_prime", "__upoly_random", "__edf_Zp",
        "__upoly_subtract_one", "__extract_pth_root", "__squarefree_Zp",
    }
    for name in sorted(strict_cached):
        yield f"strict/{name}", json.loads((corpus.AST_CACHE / f"{name}.json").read_text())

    # Account for the additional current-source routes even where a function
    # also occurs under another pipeline or template instantiation.
    with ThreadPoolExecutor(max_workers=4) as pool:
        names = (*hensel.SOURCE_NAMES, "__hensel_step", "__upoly_mod_coeff",
                 "__upoly_divmod_mod", "__hensel_extract_factors", "__hensel_lift_recursive")
        for name, ast in zip(names, pool.map(hensel.current_ast, names)):
            yield f"hensel/{name}", ast
        for name, ast in zip(vh.NAMES, pool.map(vh.source_ast, vh.NAMES)):
            yield f"vanhoeij/{name}", ast
        for name, ast in zip(HELPERS, pool.map(vh.source_ast, HELPERS)):
            yield f"recombine/{name}", ast


def validate_generated(directory):
    """No fixture update may authorize a pending condition in Lean output."""
    for path in sorted(directory.rglob("*.lean")):
        for number, line in enumerate(path.read_text().splitlines(), 1):
            if re.search(r"--\s*(?:require\b|assert\s+side\s+effect\b)|@cpp2lean_", line):
                raise ValueError(f"{path.name}:{number}: uncompiled condition: {line.strip()}")


# Port of the strict_accesses.tsv review at 20843469. Lock the callers as
# well as the remaining defaulting expressions, including proof statements.
ACCESS = re.compile(r"\]!|(?:front|back|set|get|pop)!(?!\w)")
DECL = re.compile(r"(?m)^(?:(?:private|noncomputable|partial|unsafe|protected) )*"
                  r"(?:def|abbrev|theorem|structure|inductive|instance) ([\w'.]+)")
EVIDENCE = {
    "Pass8HenselDivmod.MergeSafe": "specification: live iterator hypotheses",
    "Pass8HenselDivmod.entryBody": "invert hypothesis only, liveHead reads with hg",
    "Pass8HenselDivmod.liveHead_eq": "proof: positive length",
    "Pass8HenselDivmod.safeRead_eq": "proof: in-bounds iterator",
    "StrictEDF.EDFSplitLaw": "specification: EDF entry invariant",
    "StrictEDF.RetryTrace": "specification: EDF entry invariant",
    "StrictEDF.SplitState": "specification: EDF entry invariant",
    "StrictEDF.candidateRun": "checked head on candidate branch",
    "StrictEDF.retryAttempt": "checked head before retry",
    "StrictEDF.edfMeasure": "nonempty arm",
    "StrictHensel.DivmodTermination": "specification: nonempty divisor at entry",
    "StrictHensel.DivmodTrace": "active constructor requires nonempty remainder",
    "StrictHensel.__hensel_adjust_first_factor_raw_ir": "successful lookup before update",
    "StrictHensel.__hensel_normalize_result_raw_ir": "successful lookup before update",
    "StrictHensel.__upoly_divmod_mod_raw_ir": "empty divisor rejected",
    "StrictHensel._loop___hensel_lift_upoly_1_ir": "range guard on current array",
    "StrictHensel._loop___hensel_lift_upoly_3_ir": "range guard on current array",
    "StrictHensel.divmodCoefficient": "active DivmodTrace, nonempty remainder",
    "StrictHensel.divmodMergeLoop": "live cursor in each merge arm",
    "StrictHensel.henselTreeSetNodeRawIR": "successful lookup before update",
    "StrictHensel.liftRecursiveAt": "successful lookup before update",
    "StrictHensel.pairVecAddLoop": "live cursor in each merge arm",
    "StrictHensel.pairVecSubLoop": "live cursor in each merge arm",
    "StrictRecombine.cldSpiralWidthLoop": "nonempty arm",
    "StrictRecombine.lllStep": "both norm indices validated before swap",
    "StrictRecombine.normsAfterLovaszSwap": "lllStep guards, first write preserves size",
    "StrictRecombine.sortFactorsByDegree": "validatePartitionLoop appends only nonempty factors",
    "StrictSquarefreeZp.squarefreeMeasure": "nonempty arm",
    "StrictVanHoeij.cldBound": "empty input rejected",
    "StrictVanHoeij.iotaLoop": "iotaLoop_spec preserves replicated length",
    "StrictVanHoeij.shortSpanFromNorms": "allocates exactly retained elements",
    "StrictVanHoeij.validatePartition": "initially empty factor list",
    "StrictVanHoeij.validatePartitionLoop": "reject empty factor, size one before final read",
    "StrictVanHoeijParameters.cldWidthLoop": "empty polynomial skipped",
}


def access_sites(directory):
    from hashlib import sha256
    from check_strict_refinement_boundary import strip_lean_comments

    seen = set()
    for path in sorted(directory.glob("*.lean")):
        if not path.stem.startswith(("Strict", "Pass8")):
            continue
        source = strip_lean_comments(path.read_text())
        decls = list(DECL.finditer(source))
        if ACCESS.search(source[:decls[0].start()] if decls else source):
            raise ValueError(f"{path.stem}: unowned access")
        for i, decl in enumerate(decls):
            key = path.stem + "." + decl[1]
            stop = decls[i + 1].start() if i + 1 < len(decls) else len(source)
            body = source[decl.start():stop].strip()
            count = len(ACCESS.findall(body))
            if key not in EVIDENCE:
                if count:
                    raise ValueError(f"{key}: unreviewed access")
                continue
            if key in seen:
                raise ValueError(f"{key}: duplicate declaration")
            seen.add(key)
            yield f"{key} {count} {sha256(body.encode()).hexdigest()} {EVIDENCE[key]}"
    if EVIDENCE.keys() - seen:
        raise ValueError(f"missing access review targets: {sorted(EVIDENCE.keys() - seen)}")


def collect():
    corpus.verify_aggregate_sources(corpus.TRANSLATION_SCOPE)
    for label, ast in roots():
        inline = label.startswith("corpus/") and ast["name"] != "__upoly_powmod"
        hir = corpus.lower_to_hir(ast, inline_checks=inline)
        yield from inventory(label, ast, hir, corpus.hir_to_mir(hir))
    for name in gcd.METHOD_ROOTS:
        yield from inventory(f"gcd/{name}", *gcd.method_stages(name))
    yield "[generated]"
    validate_generated(corpus.OUT.parent)
    yield from access_sites(corpus.OUT.parent)


def compare(expected, actual):
    if actual != expected:
        diff = unified_diff(expected.splitlines(), actual.splitlines(),
                            "reviewed", "current", lineterm="")
        raise ValueError("UB inventory changed, review the affected sites\n" + "\n".join(diff))


if __name__ == "__main__":
    current = "\n".join(collect()) + "\n"
    if sys.argv[1:] == ["--print"]:
        print(current, end="")
    elif not sys.argv[1:]:
        compare(FIXTURE.read_text(), current)
        print("PASS: arithmetic, Pass 5, MIR and generated obligations match the reviewed inventory")
    else:
        raise SystemExit("usage: check_ub_inventory.py [--print]")
