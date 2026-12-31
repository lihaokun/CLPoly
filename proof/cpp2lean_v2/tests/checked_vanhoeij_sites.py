"""Check the MIR bindings used by the source-specific recombination helpers."""
from collections import Counter

from ir_types import BaseType
from pass5_operator_resolve import execution_nodes, verify_execution_sites
from pass8_codegen import EmitCtx, emit_expr


# One row per evaluated operation (including repeated occurrences), after SSA.
# The aggregate uses a separate raw lowering even for shared Clang definitions.
SPIRAL = (
    "((((SparsePolyZZ.front! c_1).fst.deg).toInt32) + (1 : Int32))",
    "(i_2 + (1 : Int32))", "(k_2 % (2 : Int32))", "(k_2 / (2 : Int32))",
    "((N_2 - (1 : Int32)) - ((k_2 - (1 : Int32)) / (2 : Int32)))",
    "(N_2 - (1 : Int32))", "((k_2 - (1 : Int32)) / (2 : Int32))",
    "(k_2 - (1 : Int32))", "(k_2 + (1 : Int32))", "(J_new_2 + (1 : Int32))",
)
GROUPS = (
    "(- (1 : Int32))", "(j_2 + (1 : Int32))",
    "(- (1 : Int32))", "(j2_2 + (1 : Int32))",
    "(- (1 : Int32))", "(j_5 + (1 : Int32))", "(j_5 + (1 : Int32))",
    "(num_classes_2 + (1 : Int32))", "(j_8 + (1 : Int32))",
)
HELPERS = {
    "__vanhoeij_cld_bound": ("(n_1 - (1 : Int32))",),
    "__vanhoeij_cld_width": ("((((get_deg poly_1)).toInt32) + (1 : Int32))",),
    "__vanhoeij_singleton_groups": ("(i_2 + (1 : Int32))",),
    "__vanhoeij_validate_partition": (
        "(degree_2 + (get_deg (lifted[((index_1).toInt64.toUInt64).toNat]!)))",),
    "__build_cld_matrix": SPIRAL,
    "__extract_candidates": GROUPS,
    "__vanhoeij_choose_parameters": (),
    "__vanhoeij_truncate_cld": (),
    "__cld_polys": (),
    "__lll_reduce": (),
    "__lll_short_span_from_norms": (),
    "__upoly_norm_l1": (),
}


def verify_helper(mir):
    verify_execution_sites(mir)
    name = mir.base_name
    expected = HELPERS[name]
    domain = BaseType.INT64 if name == "__vanhoeij_validate_partition" else BaseType.INT32
    actual = Counter((op.ty, emit_expr(op, EmitCtx(template=True))) for op in execution_nodes(mir))
    if actual != Counter((domain, expr) for expr in expected):
        raise ValueError(f"{name}: source-specific arithmetic changed: {actual}")


def helper_cfg(mir):
    from pass8_codegen import _topo_collect_funcs, emit_template

    verify_helper(mir)
    # Lambda bodies can themselves contain loops. Include their auxiliary
    # definitions and lower the optional norms output as in the aggregate.
    body = "\n\n".join(emit_template(f, aggregate=True).strip()
                       for f in _topo_collect_funcs([mir]))
    if "sorry" in body or "unmapped" in body:
        raise ValueError(f"{mir.base_name}: incomplete helper CFG")
    return body


def validate_helpers():
    from concurrent.futures import ThreadPoolExecutor
    from pathlib import Path
    from build_pass8_vanhoeij_pipeline import lower_to_mir, source_ast
    from lower_hensel_pipeline import check_cfg

    def validate(name):
        root = lower_to_mir(source_ast(name))
        expected = Path(__file__).parent / "fixtures" / "recombine" / (name + ".pass8")
        check_cfg(helper_cfg(root), expected.read_text().rstrip(), name)

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(validate, HELPERS))
