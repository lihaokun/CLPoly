"""Complete the scoped Pass 8 Hensel call graph with its termination witnesses."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
from functools import lru_cache
import sys
from textwrap import indent

from build_pass8_corpus import V2_ROOT, lower_to_mir
from pass8_codegen import emit_template
from pass8_binomial import verify_bound
from pass8_checked import CheckedEmitter
from pass8_counters import verify_tree

sys.path.insert(0, str(V2_ROOT / "scripts"))
from survey_ast import dump_ast_json

FIXTURES = Path(__file__).resolve().parent / "fixtures"
HEADERS = V2_ROOT.parents[1] / "clpoly"
NODE_INIT = "@TREE_NODE_INIT@"
SOURCE_NAMES = (
    "polynomial_GCD", "__hensel_midpoint", "__hensel_tree_build_recursive", "__hensel_tree_build",
    "__hensel_lift", "__hensel_factor_count_fits", "__mignotte_bound",
    "__binomial", "__isqrt_ceil", "__upoly_norm_l2_sq",
)
INSTANCES = {
    name: {"upoly"} for name in (
        "__hensel_lift_recursive", "__hensel_extract_factors",
        "__mignotte_bound", "__upoly_norm_l2_sq", "__upoly_mod_coeff",
    )
}
ZP_EEA_TYPE = (
    "upolynomial_<Zp>(constupolynomial_<Zp>&,constupolynomial_<Zp>&,"
    "upolynomial_<Zp>&,upolynomial_<Zp>&)"
)
SOURCE_ASSERTIONS = {
    "polynomial_GCD": ("!F.empty()&&!G.empty()", "!r0.empty()"),
    "__hensel_tree_build": ("factors.size()>=2",),
    "__hensel_tree_build_recursive": ("0<=start&&start<=end&&end-start>=2",),
    "__hensel_lift": ("factors.size()>=2", "!f.empty()", "ok"),
    "__mignotte_bound": ("!f.empty()",),
    "__upoly_divmod_mod": ("!g.empty()", "ok"),
}


def sparse_zp_eea(node: dict) -> bool:
    return "".join(node["type"]["qualType"].split()) == ZP_EEA_TYPE


def ast_nodes(node: dict):
    yield node
    for child in node.get("inner", []):
        yield from ast_nodes(child)


def _assert_argument(source: bytes, offset: int, end: int) -> str:
    """Read one bounded macro invocation. Never scan into the next function."""
    match = re.compile(rb"assert\s*\(").match(source, offset, end)
    if match is None:
        raise ValueError(f"unrecognized source assertion at offset {offset}")
    i, depth = match.end(), 1
    result = bytearray()
    while i < end:
        token = source[i:i+1]
        if source.startswith(b"//", i):
            i = source.find(b"\n", i + 2, end)
            if i < 0:
                break
        elif source.startswith(b"/*", i):
            i = source.find(b"*/", i + 2, end)
            if i < 0:
                break
            i += 2
        elif source.startswith(b'R"', i):
            raise ValueError("unsupported raw string in assertion")
        elif token in (b'"', b"'"):
            start = i
            i += 1
            while i < end and source[i:i+1] != token:
                i += 2 if source[i:i+1] == b"\\" else 1
            i += 1
            result.extend(source[start:i])
        else:
            i += 1
            if token == b"(":
                depth += 1
            elif token == b")":
                depth -= 1
                if not depth:
                    if re.match(rb"\s*;", source[i:end]):
                        return result.decode()
                    break
            if not token.isspace():
                result.extend(token)
    raise ValueError(f"incomplete source assertion at offset {offset}")


def verify_source_assertions(
    name: str, ast: dict, expected: tuple[str, ...] | None = None,
) -> None:
    # Pass 8 comments are not executable and differ between libc headers.
    # Read the assert macro invocation at each Clang expansion to ensure that
    # the checked raw assertions still correspond to the C++ preconditions.
    header = ("polynomial_gcd.hh" if name == "polynomial_GCD"
              else "polynomial_factorize_univar.hh")
    source = (HEADERS / header).read_bytes()
    offsets = set()
    for node in ast_nodes(ast):
        if node.get("referencedDecl", {}).get("name") not in (
            "__assert_fail", "__assert_rtn", "__assert"
        ):
            continue
        loc = node.get("range", {}).get("begin", {}).get("expansionLoc", {})
        if Path(loc.get("file", "")).resolve() != (HEADERS / header).resolve():
            raise ValueError(f"{name}: unexpected assertion origin: {loc}")
        offset = loc.get("offset")
        if not isinstance(offset, int) or offset in offsets:
            raise ValueError(f"{name}: invalid or repeated assertion offset")
        offsets.add(offset)
    assertions = []
    if offsets:
        path = (HEADERS / header).resolve()
        loc = ast.get("loc", {})
        bodies = [c for c in ast.get("inner", []) if c.get("kind") == "CompoundStmt"]
        if (ast.get("name") != name or Path(loc.get("file", "")).resolve() != path
                or len(bodies) != 1):
            raise ValueError(f"{name}: invalid assertion origin or function body")
        span = bodies[0].get("range", {})
        lo = span.get("begin", {}).get("offset")
        hi = span.get("end", {}).get("offset")
        if (not isinstance(lo, int) or not isinstance(hi, int)
                or not 0 <= lo < hi < len(source)
                or source[lo:lo+1] != b"{" or source[hi:hi+1] != b"}"):
            raise ValueError(f"{name}: invalid function body range")
        for offset in sorted(offsets):
            if not lo < offset < hi:
                raise ValueError(f"{name}: assertion outside selected function")
            assertions.append(_assert_argument(source, offset, hi))
    if tuple(assertions) != (SOURCE_ASSERTIONS.get(name, ()) if expected is None else expected):
        raise ValueError(f"{name}: changed source assertions: {assertions}")


@lru_cache(maxsize=None)
def current_ast(name: str) -> dict:
    """Do not use the AST cache: the verification boundary is the current C++."""
    ast = dump_ast_json(name, overload=sparse_zp_eea) if name == "polynomial_GCD" else dump_ast_json(name)
    if ast is None:
        raise ValueError(f"could not extract the current C++ definition of {name}")
    verify_source_assertions(name, ast)
    return ast


def emit_source(name: str) -> str:
    ast = current_ast(name)
    if name == "__hensel_tree_build_recursive":
        gcd = [node["referencedDecl"] for node in ast_nodes(ast)
               if node.get("referencedDecl", {}).get("name") == "polynomial_GCD"]
        if len(gcd) != 1 or not sparse_zp_eea(gcd[0]):
            raise ValueError("the source tree no longer calls the extracted Zp EEA overload")
    if name in ("__hensel_tree_build", "__hensel_lift"):
        throws = [node.get("inner", []) for node in ast_nodes(ast)
                  if node.get("kind") == "CXXThrowExpr"]
        if (len(throws) != 1 or len(throws[0]) != 1 or
                throws[0][0]["type"]["qualType"] != "std::overflow_error"):
            raise ValueError(f"{name}: unexpected source exception")
    root = lower_to_mir(ast)
    if name == "__hensel_midpoint":
        return CheckedEmitter(root).emit()
    if name == "__hensel_tree_build_recursive":
        verify_tree(root)
    if name in ("__binomial", "__mignotte_bound"):
        verify_bound(root)
    return "\n\n".join(emit_template(fn, func_instances=INSTANCES).strip()
                       for fn in (*root.aux_defs, root))


def source_cfgs() -> dict[str, str]:
    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(zip(SOURCE_NAMES, pool.map(emit_source, SOURCE_NAMES)))


def check_cfg(source: str, expected: str, name: str) -> str:
    """Match the entire annotated CFG before changing representations."""
    if source != expected:
        raise ValueError(f"{name}: Pass 8 control flow or conditions changed; recheck the Strict lowering")
    return "\n".join(line for line in source.splitlines()
                     if not line.lstrip().startswith(("@cpp2lean_assert ", "@cpp2lean_require ")))


def source_eea_update(source: str) -> str:
    """Inline the source EEA SSA moves into the six well-founded state fields."""
    loop, = [part for part in source.split("\n\n")
             if re.match(r"(?:partial )?def _loop_polynomial_GCD_0_ir\b", part)]
    match = re.fullmatch(
        r"partial def (?P<loop>\w+) \(r2_2 : SparsePolyZp\) \(q_2 : SparsePolyZp\) "
        r"\(t1_2 : SparsePolyZp\) \(t0_2 : SparsePolyZp\) \(s1_2 : SparsePolyZp\) "
        r"\(s0_2 : SparsePolyZp\) \(r1_2 : SparsePolyZp\) \(r0_2 : SparsePolyZp\) "
        r": \(Int64 × SparsePolyZp × SparsePolyZp × SparsePolyZp\) :=\n"
        r"  if \(! \(Array.isEmpty r1_2\)\) then\n"
        r"    let (?P<div>\w+) : \(SparsePolyZp × SparsePolyZp\) := "
        r"\(pair_vec_div5 q_2 r2_2 r0_2 r1_2 \(SparsePolyZp.comp r0_2\)\)\n"
        r"(?P<step>(?:    let .+\n)+)"
        r"    (?P=loop) (?P<backedge>[^\n]+)\n"
        r"  else\n    \(\(0 : Int64\), r0_2, s0_2, t0_2\)",
        loop,
    )
    if match is None:
        raise ValueError("unexpected sparse Zp EEA loop")
    env = {f"{field}_2": f"state.{field}" for field in ("r0", "r1", "s0", "s1", "t0", "t1")}
    env.update({f"{match['div']}.fst": "quotient", f"{match['div']}.snd": "remainder"})

    def read(token: str) -> str:
        if token not in env:
            raise ValueError(f"unresolved EEA SSA value: {token}")
        return env[token]

    for line in match["step"].splitlines():
        assignment = re.fullmatch(r"    let (\w+) : SparsePolyZp := (.+)", line)
        if assignment is None:
            raise ValueError(f"unexpected EEA assignment: {line}")
        dest, expr = assignment.groups()
        if update := re.fullmatch(r"\((\w+) ([*-]) (\w+)\)", expr):
            op = {"*": "mulImpl", "-": "subImpl"}[update[2]]
            left, right = read(update[1]), read(update[3])
            separator = "\n      " if right.startswith("(") else " "
            env[dest] = f"(SparsePolyZp.{op} {left}{separator}{right})"
        elif call := re.fullmatch(r"\((id|SparsePolyZp.normalization) (\w+)\)", expr):
            operand = read(call[2])
            env[dest] = operand if call[1] == "id" else f"SparsePolyZp.normalization\n    {operand}"
        else:
            env[dest] = read(expr)

    r_out, q_out, t1, t0, s1, s0, r1, r0 = match["backedge"].split()
    if read(r_out) != "remainder" or read(q_out) != "quotient":
        raise ValueError("EEA output buffers no longer overwritten at the back edge")
    return f"""def henselEEANextState (state : HenselEEAState)
    (quotient remainder : SparsePolyZp) : HenselEEAState :=
  let s2 := {read(s1)}
  let t2 := {read(t1)}
  {{ r0 := {read(r0)}, r1 := {read(r1)}
    s0 := {read(s0)}, s1 := s2
    t0 := {read(t0)}, t1 := t2 }}"""


def source_product_loops(tree: str) -> str:
    """Lower both emitted product loops with the same checked lookup binding."""
    loops = []
    for block in tree.split("\n\n")[:2]:
        guard = re.search(r"^  if \((\w+) < (\S+)\) then$", block, re.M)
        step = re.search(
            r"^    let \w+ : SparsePolyZp := \((\w+) \* "
            r"\(factors\[\(\((\w+)\).toInt64.toUInt64\).toNat\]!\)\)$", block, re.M)
        increment = re.search(
            r"^    let \w+ : Int32 := \((\w+) \+ \((\d+) : Int32\)\)$", block, re.M)
        if not guard or not step or not increment or not (guard[1] == step[2] == increment[1]):
            raise ValueError("unexpected Pass 8 product loop")
        if increment[2] != "1":
            raise ValueError("expected unit product step")
        loops.append(increment[2])
    declarations = []
    for side, increment in zip(("left", "right"), loops):
        declarations.append(f"""def {side}ProductWordBody
    (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp)
    (again : Int32 → SparsePolyZp → RawExec SparsePolyZp)
    (stop index : Int32) (product : SparsePolyZp) : RawExec SparsePolyZp :=
  if hlt : index < stop then
    let offset := index.toInt64.toUInt64.toNat
    match factors[offset]? with
    | none => .error (.outOfBounds 1 offset)
    | some factor => do
        let next ← ops.mul product factor
        again (CheckedInt.increment32 index (CheckedInt.notMax_of_lt index stop hlt)).val next
  else .ok product

def {side}ProductLoop (ops : HenselTreeBuildRawOps)
    (factors : Array SparsePolyZp) (stop index : Nat)
    (product : SparsePolyZp) : RawExec SparsePolyZp :=
  if index < stop then
    match factors[index]? with
    | none => .error (.outOfBounds 1 index)
    | some factor => do
        let next ← ops.mul product factor
        {side}ProductLoop ops factors stop (index + {increment}) next
  else .ok product
termination_by stop - index
decreasing_by omega""")
    return "\n\n".join(declarations)


def source_mignotte_helpers(cfgs: dict[str, str]) -> str:
    binomial_loop, binomial_entry = cfgs["__binomial"].split("\n\n")
    def bind(text, old, new):
        if text.count(old) != 1:
            raise ValueError(f"unexpected binomial CFG at {old!r}")
        return text.replace(old, new)

    for old, new in [
        ("partial def ", "def "),
        ("(n : Int64) :", "(n : Int64)\n    (hi : 0 ≤ i_2.toInt) (hk : k_2.toInt ≤ n.toInt) :"),
        ("if (i_2 < k_2) then", "if hmore : (i_2 < k_2) then\n"
         "    have hle : i_2.toInt ≤ n.toInt := Int.le_trans "
         "(Int.le_of_lt (Int64.lt_iff_toInt_lt.mp hmore)) hk"),
        ("((n - i_2)).toInt", "(CheckedInt.difference64 n i_2 hi hle).val.toInt"),
        ("(result_3 / ((i_2 + (1 : Int64))).toInt)",
         "CheckedInt.positiveDiv result_3 (CheckedInt.increment64 i_2 k_2 hi hmore).val.toInt\n"
         "      (CheckedInt.increment64 i_2 k_2 hi hmore).property.2"),
        ("(i_2 + (1 : Int64))", "(CheckedInt.increment64 i_2 k_2 hi hmore).val"),
        ("i_3 result_4 k_2 n", "i_3 result_4 k_2 n\n"
         "      (Int.le_of_lt (CheckedInt.increment64 i_2 k_2 hi hmore).property.2) hk"),
    ]:
        binomial_loop = bind(binomial_loop, old, new)
    binomial_loop += """
termination_by (k_2.toInt - i_2.toInt).toNat
decreasing_by
  have hlt := Int64.lt_iff_toInt_lt.mp hmore
  have hnext := (CheckedInt.increment64 i_2 k_2 hi hmore).property.1
  omega"""
    for old, new in [
        ("partial def ", "def "),
        ("fun n k_2 =>", "fun (k_2 : Int64) (hk : k_2.toInt ≤ n.toInt) =>"),
        ("i_1 result_1 k_2 n)", "i_1 result_1 k_2 n (by decide) hk)"),
        ("if ((k < (0 : Int64)) || (k > n)) then", "if hbad : k < 0 ∨ k > n then"),
        ("if (k > (n - k)) then", "have h := CheckedInt.binomialBounds n k hbad\n"
         "      if k > (CheckedInt.difference64 n k h.1 h.2).val then"),
        ("(n - k)", "(CheckedInt.difference64 n k h.1 h.2).val"),
        ("bb_11 n k_1", "bb_11 k_1 (by\n"
         "          have hd := (CheckedInt.difference64 n k h.1 h.2).property\n"
         "          dsimp only [k_1]\n          omega)"),
        ("bb_11 n k", "bb_11 k h.2"),
    ]:
        binomial_entry = bind(binomial_entry, old, new)
    norm = cfgs["__upoly_norm_l2_sq"].replace("partial def ", "def ", 1)
    norm = bind(norm, "if (__rangefor_idx_0_2 <", "if live : (__rangefor_idx_0_2 <")
    norm = bind(norm, "__rangefor_cont_0_1[(__rangefor_idx_0_2)]!",
                "__rangefor_cont_0_1[__rangefor_idx_0_2]'live")
    sqrt_loop, sqrt_entry = cfgs["__isqrt_ceil"].split("\n\n")
    sqrt_step = re.search(r"^  let x1_1 : ZZ := (.+)$", sqrt_loop, re.M)
    if not sqrt_step:
        raise ValueError("missing Pass 8 Newton update")
    # The positive state is preserved by the exact source update.
    update = bind(sqrt_step[1], " / ((2 : Int32)).toInt",
                  " / (⟨2, by decide⟩ : {d : Int // d ≠ 0}).val")
    sqrt_loop = """theorem sourceNewton_positive (n : Int) (hn : 0 < n) (x : Nat) (hx : 0 < x) :
    0 < (((x : Int) + n / x) / 2).toNat := by
  by_cases h : x = 1
  · subst x
    change 0 < (((1 : Int) + n / (1 : Int)) / 2).toNat
    rw [Int.ediv_one]
    omega
  · have := Int.ediv_nonneg (Int.le_of_lt hn) (Int.natCast_nonneg x)
    omega

def sourceNewton (n : ZZ) (hn : 0 < n) (x : Nat) (hx : 0 < x) : ZZ :=
  let x_3 : ZZ := x
  let x1_1 : ZZ := """ + update + """
  if hstop : x1_1 >= x_3 then
    x_3
  else
    sourceNewton n hn x1_1.toNat (sourceNewton_positive n hn x hx)
termination_by x
decreasing_by
  have hlt : x1_1 < (x : Int) := Int.lt_of_not_ge hstop
  have pos : 0 < x1_1.toNat := sourceNewton_positive n hn x hx
  exact (Int.toNat_lt (by omega : (0 : Int) ≤ x1_1)).mpr hlt"""
    # The emitted bits local is Nat; explicitly select the Nat view of
    # sizeinbase and pass the nonnegative Newton state across the back edge.
    sqrt_entry = (sqrt_entry.replace("partial def ", "def ", 1)
                  .replace("if (n <= ((0 : Int32)).toInt) then", "if hzero : n ≤ 0 then")
                  .replace("(ZZ.sizeinbase n (2 : Int32))", "(ZZ.sizeinbase_nat n 2)")
                  .replace(
                      "let __loop_ret___isqrt_ceil_0_1 : (Int64 × ZZ) := (_loop___isqrt_ceil_0_ir x_2 n)\n"
                      "    let x_3 : ZZ := __loop_ret___isqrt_ceil_0_1.snd",
                      "have hx : 0 < x_2.toNat := by\n"
                      "      simp only [x_2, x_1, Int.shiftLeft_eq\x27, Int32.toInt_one, one_mul, Int.toNat_natCast]\n"
                      "      exact Nat.pow_pos (by decide)\n"
                      "    let x_3 := sourceNewton n (Int.lt_of_not_ge hzero) x_2.toNat hx",
                  ))
    sqrt_entry = bind(sqrt_entry, "/ (2 : Nat)", "/ (⟨2, by decide⟩ : {d : Nat // d ≠ 0}).val")
    if "_loop___isqrt_ceil" in sqrt_entry:
        raise ValueError("unexpected Newton return continuation")
    source = cfgs["__mignotte_bound"]
    signature, body = source.split("\n", 1)
    signature = bind(signature, "partial def ", "def ")
    signature = bind(signature, " : ZZ :=", " : RawExec ZZ :=")
    body = bind(body, "(n_1 / (2 : Int64))", "(CheckedInt.half64 n_1).val")
    body = bind(body, "(binom_1 * norm_1)", ".ok (binom_1 * norm_1)")
    bound = (signature + "\n  match f[0]? with\n  | none => .error .assertionFailure\n"
             "  | some leading =>\n    if leading.1.deg < 2 ^ 63 then\n"
             + indent(body, "    ") + "\n    else .error .arithmeticOverflow")
    return "\n\n".join((binomial_loop, binomial_entry.replace("partial def ", "def ", 1),
                         norm, sqrt_loop, sqrt_entry, bound))


def generate_pipeline_cfg(cfgs: dict[str, str], tree_entry: str,
                          tree_children: str, tree_root: str, lift_entry: str) -> str:
    source = cfgs["polynomial_GCD"]
    loop, = [part for part in source.split("\n\n")
             if part.startswith("partial def _loop_polynomial_GCD_0_ir ")]
    # The original quotient/remainder out-parameters are overwritten by the
    # chosen five-argument kernel. Leave the SSA continuation itself intact.
    lines = loop.splitlines()
    back = lines[-3].split()
    if len(back) != 9 or back[0] != "_loop_polynomial_GCD_0_ir":
        raise ValueError("unexpected Pass 8 EEA back edge")
    _, _, _, t1, t0, s1, s0, r1, r0 = back
    step = "\n".join(lines[3:-3])
    step = step.replace("__refret_0_1.fst", "qr.fst").replace("__refret_0_1.snd", "qr.snd")
    _, entry = source.split("\ndef polynomial_GCD_ir ", 1)
    initialization = re.search(
        r"^  let p_1 : UInt64 := \(SparsePolyZp.front! F\).snd.prime\n"
        r"(?P<build>(?:  let .+\n)+?)  let q_1 : SparsePolyZp", entry, re.M,
    )
    normalization = re.findall(
        r"^  let __rangefor_cont_\d_1 : SparsePolyZp := ([rst]0_2)$", entry, re.M,
    )
    if initialization is None or normalization != ["r0_2", "s0_2", "t0_2"]:
        raise ValueError("unexpected sparse Zp EEA entry or terminal normalization")
    terminal = "\n".join(
        f"  let {label} ← ops.scaleNormalize inverse {variable}"
        for label, variable in zip(("gcd", "s", "t"), normalization)
    )
    midpoint = re.search(
        r"^  let mid_1 : Int32 := (.+)$", cfgs["__hensel_tree_build_recursive"], re.M,
    )
    count = cfgs["__hensel_factor_count_fits"].splitlines()
    if midpoint is None or len(count) != 2:
        raise ValueError("unexpected Hensel index primitives")
    comparison, square = source_precision_loop(cfgs["__hensel_lift"])
    tree_body = "\n".join((tree_entry, tree_children)).replace(
        "__hensel_tree_build_recursive_raw_ir ops factors", "again",
    )
    root_body = (tree_root.replace("__hensel_tree_build_recursive_raw_ir ops factors", "again")
                 .replace("__hensel_factor_count_fits_ir", "factorCountFits"))
    for side in ("left", "right"):
        poly = "g" if side == "left" else "h"
        tree_body = tree_body.replace(
            f"let {poly} ← henselTreeProductRangeRawIR",
            f"let {poly} ← productRange {side}ProductLoop",
        )
    source_tree_run = tree_body.replace("again nodes", "treeRun ops factors nodes")
    source_lift = (lift_entry.replace("__hensel_lift_target_raw_ir", "liftTarget")
                   .replace("__hensel_tree_build_raw_ir treeOps adjusted p",
                            "treeRoot adjusted (treeRun treeOps adjusted)"))
    return f"""-- Auto-generated from the scoped Pass 8 Hensel CFG.
import CLPoly.Generated.StrictHensel

set_option autoImplicit false
set_option linter.unusedVariables false

namespace Generated.Pass8HenselPipeline

open StrictHensel

/-- The source chooses the prime from the nonempty left input. -/
def eeaInitial (F G : SparsePolyZp) : RawExec HenselEEAState := do
  let some leading := F[0]? | .error .assertionFailure
  if G.isEmpty then throw .assertionFailure
  let p_1 := leading.2.prime
{initialization['build'].rstrip()}
  return {{ r0 := r0_1, r1 := r1_1, s0 := s0_1, s1 := s1_1, t0 := t0_1, t1 := t1_1 }}

/-- The terminal continuation, retaining all three source scale calls. -/
def eeaFinish (ops : HenselEEARawOps) (r0_2 s0_2 t0_2 : SparsePolyZp) :
    RawExec (SparsePolyZp × SparsePolyZp × SparsePolyZp) := do
  let some leading := r0_2[0]? | .error .assertionFailure
  let inverse ← ops.inverse leading.2
{terminal}
  return (gcd, s, t)

/-- The Pass 8 loop with its back edge and terminal continuation exposed.
The raw bindings are explicit; the generic EEA dispatcher is not called. -/
def eeaBody {{α : Type}} (ops : HenselEEARawOps)
    (again : HenselEEAState → RawExec α)
    (done : SparsePolyZp → SparsePolyZp → SparsePolyZp → RawExec α)
    (state : HenselEEAState) : RawExec α :=
  let r0_2 := state.r0
  let r1_2 := state.r1
  let s0_2 := state.s0
  let s1_2 := state.s1
  let t0_2 := state.t0
  let t1_2 := state.t1
{lines[1]}
    do
      let qr ← ops.divmod r0_2 r1_2
{indent(step, '  ')}
      again {{ r0 := {r0}, r1 := {r1}, s0 := {s0}, s1 := {s1}, t0 := {t0}, t1 := {t1} }}
  else
    done r0_2 s0_2 t0_2

abbrev treeMidpoint := StrictHensel.treeMidpointRun

def factorCountFits (factor_count : Nat) : Bool :=
{count[1]}

{source_product_loops(cfgs["__hensel_tree_build_recursive"])}

def productRange
    (loop : HenselTreeBuildRawOps → Array SparsePolyZp → Nat → Nat →
      SparsePolyZp → RawExec SparsePolyZp)
    (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp) (start stop : Nat) :
    RawExec SparsePolyZp :=
  if start < stop then
    match factors[start]? with
    | none => .error (.outOfBounds 1 start)
    | some first => loop ops factors stop (start + 1) first
  else .error .assertionFailure

/-- Open the child calls after lowering the tree's machine indices to Nat. -/
def treeBody (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp)
    (again : Array HenselNode → Nat → Nat → Nat → RawExec (Array HenselNode))
    (nodes : Array HenselNode) (start stop parent : Nat) : RawExec (Array HenselNode) :=
      if hlength : 2 ≤ stop - start then
        if hfit : stop < 2 ^ 31 then do
{indent(tree_body, "  ")}
        else .error .arithmeticOverflow
      else .error .assertionFailure

/-- Terminate the source tree block by the width of the active interval. -/
def treeRun (ops : HenselTreeBuildRawOps) (factors : Array SparsePolyZp)
    (nodes : Array HenselNode) (start stop parent : Nat) : RawExec (Array HenselNode) :=
      if hlength : 2 ≤ stop - start then
        if hfit : stop < 2 ^ 31 then do
{indent(source_tree_run, "  ")}
        else .error .arithmeticOverflow
      else .error .assertionFailure
termination_by stop - start
decreasing_by
  all_goals
    have := (treeMiddle start stop hlength hfit).property.inside
    omega

/-- The source root allocation and explicit overflow exit. -/
def treeRoot (factors : Array SparsePolyZp)
    (again : Array HenselNode → Nat → Nat → Nat → RawExec (Array HenselNode)) :
    RawExec (Array HenselNode) :=
{root_body}

/-- The quadratic precision loop with its lift request and back edge open. -/
def precisionBody {{α : Type}}
    (lift : Array HenselNode → SparsePolyZZ → ZZ → RawExec (Array HenselNode))
    (again : ZZ → Array HenselNode → RawExec α)
    (done : ZZ → Array HenselNode → RawExec α)
    (m : ZZ) (nodes : Array HenselNode) (f : SparsePolyZZ) (target : ZZ) :
    RawExec α :=
  if m {comparison} target then do
    let nodes ← lift nodes f m
    again ({square}) nodes
  else
    done m nodes

{source_mignotte_helpers(cfgs)}

/-- The source exponent loop starts at zero, even for negative exponents. -/
def liftTarget (f : SparsePolyZZ) (p : UInt64) (aTarget : Int32) : RawExec ZZ :=
  if aTarget = 0 then do
    match f[0]? with
    | none => .error .assertionFailure
    | some leading => do
      let bound ← __mignotte_bound_upoly_ir f
      .ok (2 * Int.natAbs leading.2 * bound)
  else
    .ok ((_loop___hensel_lift_upoly_0_ir 0 1 aTarget p).2 - 1)

/-- The complete lifting continuation, with its three verified call boundaries. -/
def liftBody (stepOps : HenselStepRawOps) (treeOps : HenselTreeBuildRawOps)
    (f : SparsePolyZZ) (factors : Array SparsePolyZp) (p : UInt64)
    (aTarget : Int32) (hp : 2 ≤ p.toNat) : RawExec (Array SparsePolyZZ × ZZ) := do
  if 2 ≤ factors.size then pure () else .error .assertionFailure
  if f.isEmpty then throw .assertionFailure
  if factorCountFits factors.size then pure ()
  else .error .arithmeticOverflow
  let tree := henselTreeBuildTopologyRawIR 0 factors.size 0
{source_lift}
  else .error .assertionFailure

end Generated.Pass8HenselPipeline
"""


def source_precision_loop(source: str) -> tuple[str, str]:
    """Resolve the recursive request and the squared modulus from the CFG."""
    loop, = [part for part in source.split("\n\n")
             if part.startswith("partial def _loop___hensel_lift_upoly_2_ir ")]
    match = re.fullmatch(
        r"partial def (?P<loop>\w+) \(m_2 : ZZ\) \(nodes_2 : Array HenselNode\) "
        r"\(f : SparsePolyZZ\) \(target_7 : ZZ\) : \(Int64 × ZZ × Array HenselNode\) :=\n"
        r"  if \(m_2 (?P<comparison><=) target_7\) then\n"
        r"    let (?P<nodes>\w+) : Array HenselNode := "
        r"\(__hensel_lift_recursive_upoly_ir nodes_2 \(0 : Int32\) f m_2\)\n"
        r"    let (?P<next>\w+) : ZZ := \((?P<product>m_2 \* m_2)\)\n"
        r"    (?P=loop) (?P=next) (?P=nodes) f target_7\n"
        r"  else\n    \(\(0 : Int64\), m_2, nodes_2\)",
        loop,
    )
    if match is None:
        raise ValueError("unexpected quadratic Hensel loop")
    return match["comparison"].replace("<=", "≤"), match["product"].replace("m_2", "m")


def source_tree_writes(source: str) -> str:
    writes = re.findall(
        r"^  let (nodes_\d+) .* with (\w+) := (.*) \}\)\)$", source, re.M,
    )
    values = {"g_zp_2": "g", "h_zp_2": "h", "s_zp_2": "s", "t_zp_2": "t"}
    indices = {"start": "start", "«end»": "stop"}
    lowered = []
    for i, (dest, field, expression) in enumerate(writes, 1):
        if dest != f"nodes_{i}":
            raise ValueError("unexpected chained Hensel node writes")
        if conversion := re.fullmatch(r"\(poly_convert (\w+) .+\.(\w+)\)", expression):
            if conversion[2] != field:
                raise ValueError("unexpected Hensel node conversion target")
            value = f"henselTreeZpToZZIR {values[conversion[1]]}"
        else:
            value = f"{indices[expression]}.toUInt32.toInt32"
        bind = "let nodes ← " if i < len(writes) else ""
        lowered.append(f"  {bind}henselTreeSetNodeRawIR nodes index fun node =>\n"
                       f"    {{ node with {field} := {value} }}")
    if len(lowered) != 6:
        raise ValueError("expected six Hensel tree writes")
    return "\n".join(lowered)


def source_tree_children(source: str) -> str:
    # The CFG stores the right continuation above the left predecessor.
    # Match both blocks completely, then emit in execution order.
    children = re.findall(
        r"^ +if \(\((\S+) - (\S+)\) >= \(2 : Int32\)\) then\n"
        r" +let (\w+)_idx_1 : Int32 := .*\n"
        r" +let \w+ : Array HenselNode := \(Array.push .*\n"
        r" +let (\w+) : Array HenselNode := .* with \3 := \3_idx_1 .*\n"
        r" +let (\w+) : Array HenselNode := "
        r"\(__hensel_tree_build_recursive_ir \4 factors p \2 \1 \3_idx_1\)\n"
        r" +(?:bb_\d+) .*\5\n +else\n"
        r" +let \w+ : Array HenselNode := .* with \3 := \(- \(1 : Int32\)\) .*",
        source, re.M,
    )
    if [child[2] for child in children] != ["right", "left"]:
        raise ValueError("unexpected Hensel tree child continuations")
    indices = {"start": "start", "mid_1": "mid", "«end»": "stop"}
    branches = []
    for end, begin, field, _, _ in reversed(children):
        begin, end = indices[begin], indices[end]
        branches.append(f"""if h{field} : 2 ≤ {end} - {begin} then do
  let child := nodes.size
  let childIndex ← treeChildIndex child
  let nodes := nodes.push henselTreeZeroNode
  let nodes ← henselTreeSetNodeRawIR nodes parent fun node =>
    {{ node with {field} := childIndex }}
  __hensel_tree_build_recursive_raw_ir ops factors nodes {begin} {end} child
else
  henselTreeSetNodeRawIR nodes parent fun node =>
    {{ node with {field} := CheckedInt.constant (CheckedInt.neg32 1) (by decide) }}""")
    left, right = branches
    left = left.replace("start mid child", "start mid\n    child")
    return "        let nodes ←\n" + indent(left, " " * 10) + "\n" + indent(right, " " * 8)


def source_tree_entry(source: str) -> str:
    _, entry = source.split("\npartial def __hensel_tree_build_recursive_ir ", 1)
    if not re.search(r"^  let mid_1 : Int32 := \(__hensel_midpoint start «end»\)$",
                     entry, re.M):
        raise ValueError("unexpected signed Hensel midpoint")
    halves = re.findall(
        r"^  let ([gh])_zp_1 : SparsePolyZp := \(factors\[\(\((\w+)\).toInt64.toUInt64\).toNat\]!\)\n"
        r"  let (\w+) : Int32 := \(\2 \+ \(1 : Int32\)\)\n"
        r"  let (\w+) : \(Int64 × SparsePolyZp\) := \(_loop___hensel_tree_build_recursive_\d_ir (.*)\)\n"
        r"  let \1_zp_2 : SparsePolyZp := \4.snd$",
        entry, re.M,
    )
    if [half[0] for half in halves] != ["g", "h"]:
        raise ValueError("unexpected Hensel tree products")
    indices = {"start": "start", "mid_1": "mid", "«end»": "stop"}
    products = "\n".join(
        f"        let {poly} ← henselTreeProductRangeRawIR ops factors {indices[start]} "
        f"{indices[next(arg for arg in args.split() if arg in indices)]}"
        for poly, start, _, _, args in halves
    )
    if "(polynomial_GCD_eea g_zp_2 h_zp_2 s_zp_1 t_zp_1)" not in entry:
        raise ValueError("unexpected sparse Zp EEA tree callee")
    return f"""        let mid := (treeMiddle start stop hlength hfit).val
{products}
        let eea ← ops.eea g h
        let nodes ← henselTreeStoreNodeRawIR nodes parent g h eea.2.1
          eea.2.2 start stop"""


def source_tree_root(source: str) -> str:
    if not re.search(
        r"^    let nodes_3 : Array HenselNode := \(__hensel_tree_build_recursive_ir "
        r"nodes_2 factors p \(0 : Int32\) \(\(\(Array.size factors\)\).toUInt32.toInt32\) "
        r"\(0 : Int32\)\)$", source, re.M,
    ):
        raise ValueError("unexpected Hensel root allocation")
    return """  if 2 ≤ factors.size then
    if __hensel_factor_count_fits_ir factors.size then
      __hensel_tree_build_recursive_raw_ir ops factors #[henselTreeZeroNode] 0
        factors.size 0
    else .error .arithmeticOverflow
  else .error .assertionFailure"""


def source_lift_entry(source: str) -> str:
    # The top entry's target and normalization continuations bracket this
    # straight-line chain; the full CFG check verifies their branch joins.
    _, entry = source.split("\npartial def __hensel_lift_upoly_ir ", 1)
    calls = re.findall(
        r"^    let \w+ : (?:Array HenselNode|\(Int64 × ZZ × Array HenselNode\)|"
        r"Array SparsePolyZZ) := \((\w+) .+\)$", entry, re.M,
    )
    if calls != ["__hensel_tree_build_ir", "_loop___hensel_lift_upoly_2_ir",
                 "__hensel_extract_factors_upoly_ir"]:
        raise ValueError("unexpected calls in the main Hensel lifting continuation")
    bindings = {
        "__hensel_tree_build_ir": "let nodes ← __hensel_tree_build_raw_ir treeOps adjusted p",
        "_loop___hensel_lift_upoly_2_ir":
            "let lifted ← __hensel_lift_loop_raw_ir stepOps tree f\n"
            "      targetZZ.toNat p.toNat hp nodes",
        "__hensel_extract_factors_upoly_ir":
            "let extracted ← extractFactorsAt tree lifted.1 0 #[]",
    }
    steps = "\n".join("    " + bindings[call] for call in calls)
    return f"""  let targetZZ ← __hensel_lift_target_raw_ir f p aTarget
  if htarget : 0 ≤ targetZZ then
    let adjusted ← __hensel_adjust_first_factor_raw_ir f factors p
{steps}
    let normalized ← __hensel_normalize_result_raw_ir extracted lifted.2
    .ok (normalized, lifted.2)"""


def source_bound_arithmetic(cfgs: dict[str, str]) -> dict[str, str]:
    """Recover the checked Mignotte recurrences in their nonnegative view."""
    norm = re.search(r"^    let s_3 : ZZ := \((s_2 .+)\)$",
                     cfgs["__upoly_norm_l2_sq"], re.M)
    binomial = re.search(
        r"^    let result_3 : ZZ := \(result_2 \* \(\(n - i_2\)\).toInt\)\n"
        r"(?:    -- .*\n)*"
        r"    let result_4 : ZZ := \(result_3 / \(\(i_2 \+ \(1 : Int64\)\)\).toInt\)$",
        cfgs["__binomial"], re.M,
    )
    sqrt = re.search(r"^  let x1_1 : ZZ := \((.*) / \(\(2 : Int32\)\).toInt\)$",
                     cfgs["__isqrt_ceil"], re.M)
    if norm is None or binomial is None or sqrt is None:
        raise ValueError("unexpected Mignotte helper recurrence")
    summand = norm[1].replace("s_2", "sum").replace("term_1.snd", "term.2")
    summand = summand.replace("(term.2 * term.2)", "term.2 * term.2")
    newton = sqrt[1].replace("x_3", "current").replace("(n / current)", "n / current")
    return {
        "@NORM_FOLD@": f"f.foldl (fun sum term => {summand}) 0",
        "@BINOMIAL_STEP@": "(CheckedInt.positiveDiv (result * ((n : ZZ) - i)) ((i : Int) + 1) (by exact Int.add_pos_of_nonneg_of_pos (Int.ofNat_nonneg i) (by decide)))",
        "@SQRT_STEP@": f"{newton} / 2",
    }


def generate_pipeline_extension() -> tuple[str, str]:
    cfgs = source_cfgs()
    # These adapters change the representation (e.g. signed interval indices
    # to Nat). Reject every non-accounted-for executable change to their CFG.
    fixtures = (FIXTURES / "hensel_pipeline.pass8").read_text()
    expected = dict(re.findall(r"^=== (\w+) ===\n(.*?)(?=^=== |\Z)", fixtures, re.M | re.S))
    if set(cfgs) != set(expected):
        raise ValueError("incomplete Hensel CFG set")
    cfgs = {name: check_cfg(source, expected[name].strip(), name)
            for name, source in cfgs.items()}

    extension = (FIXTURES / "hensel_termination.lean.in").read_text()
    extension = extension.replace("@MIDPOINT_RUN@", indent(cfgs["__hensel_midpoint"], "  "))
    for token, arithmetic in source_bound_arithmetic(cfgs).items():
        extension = extension.replace(token, arithmetic)
    comparison, square = source_precision_loop(cfgs["__hensel_lift"])
    tree = cfgs["__hensel_tree_build_recursive"]
    tree_entry = source_tree_entry(tree)
    tree_children = source_tree_children(tree)
    tree_root_source = cfgs["__hensel_tree_build"]
    tree_root = source_tree_root(tree_root_source)
    constructors = re.findall(r"\(Array.push \w+ \((HenselNode.mk .*)\)\)$",
                              "\n".join((tree, tree_root_source)), re.M)
    if len(constructors) != 3 or len(set(constructors)) != 1:
        raise ValueError("the root and child nodes must use the same source initializer")
    lift_entry = source_lift_entry(cfgs["__hensel_lift"])
    strict = (extension.replace("@EEA_NEXT@", source_eea_update(cfgs["polynomial_GCD"]))
            .replace("@PRECISION_GUARD@", f"m {comparison} target")
            .replace("@PRECISION_UPDATE@", f"({square})")
            .replace("@TREE_NODE_WRITES@", source_tree_writes(tree))
            .replace("@TREE_ENTRY_BODY@", indent(tree_entry, "  "))
            .replace(NODE_INIT, constructors[0])
            .replace("@TREE_CHILDREN@", indent(tree_children, "  "))
            .replace("@TREE_ROOT_BODY@", tree_root)
            .replace("@LIFT_ENTRY_BODY@", lift_entry))
    return strict, generate_pipeline_cfg(cfgs, tree_entry, tree_children, tree_root, lift_entry)
