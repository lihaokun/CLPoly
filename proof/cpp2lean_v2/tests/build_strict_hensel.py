"""Generate the Strict Hensel pipeline and its opened Pass 8 CFGs."""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from textwrap import indent

from build_pass8_corpus import lower_to_mir
from lower_hensel_pipeline import FIXTURES, check_cfg, current_ast, generate_pipeline_extension
from pass8_codegen import emit_template
from pass9_refine_gen import strictify_loop
from pass8_counters import verify_tree
from checked_division import checked_bodies, verify_division


OUT = (
    Path(__file__).resolve().parents[2] / "lean" / "CLPoly" / "Generated" /
    "StrictHensel.lean"
)
DIVMOD_CFG_OUT = OUT.with_name("Pass8HenselDivmod.lean")
PIPELINE_CFG_OUT = OUT.with_name("Pass8HenselPipeline.lean")
ROOT = Path(__file__).resolve().parents[3]
HENSEL_SOURCE = ROOT / "clpoly" / "polynomial_factorize_univar.hh"
POLY_SOURCE = ROOT / "clpoly" / "basic.hh"
EXTRACT_START = "-- BEGIN Pass 8 Hensel factor extraction"
EXTRACT_END = "-- END Pass 8 Hensel factor extraction"
LIFT_START = "-- BEGIN Pass 8 recursive Hensel lifting"
LIFT_END = "-- END Pass 8 recursive Hensel lifting"


def validate_cpp_source() -> None:
    """Refuse to generate if the source control-flow anchors have changed."""
    hensel = HENSEL_SOURCE.read_text()
    polynomial = POLY_SOURCE.read_text()
    for fragment in (
        "inline void __hensel_step(",
        "inline bool __hensel_factor_count_fits(size_t factor_count)",
        "if (!__hensel_factor_count_fits(factors.size()))",
        'throw std::overflow_error("Hensel factor count exceeds int range")',
        "upolynomial_<ZZ> gh = node.g * node.h;",
        "__upoly_divmod_mod(q_se, r_se, se, node.h, m);",
        "__upoly_divmod_mod(q_sep, r_sep, sep, node.h, m);",
    ):
        if fragment not in hensel:
            raise SystemExit(f"strict Hensel source anchor missing: {fragment}")
    for fragment in (
        "void pair_vec_multiplies",
        "while (heap_size!=0)",
        "addmul(k,heap[0]->v1_ptr->second,heap[0]->v2_ptr->second);",
        "while (heap_size>0 && heap[0]->mono==m)",
        "if (!zore_check<T2>()(k))",
    ):
        if fragment not in polynomial:
            raise SystemExit(f"strict multiplication source anchor missing: {fragment}")


def emit_total_auxiliary_loop(name, loop_name, termination=None):
    root = lower_to_mir(current_ast(name))
    (loop,) = (aux for aux in root.aux_defs if aux.base_name == loop_name)
    return strictify_loop(emit_template(loop), termination)


def emit_hensel_parts(name: str) -> dict[str, str]:
    root = lower_to_mir(current_ast(name))
    if name == "__upoly_divmod_mod":
        verify_division(root)
    callees = {"__upoly_mod_coeff": {"upoly"}, "__upoly_divmod_mod": {"upoly"}}
    return {fn.base_name: emit_template(fn, func_instances=callees).strip()
            for fn in (*root.aux_defs, root)}


def coefficient_assignments(source: str) -> list[str]:
    # Consume only the single-index, in-place range loop shape: each step reads
    # the indexed pair, updates its second field, writes it back, then advances.
    lines = source.splitlines()
    header = re.fullmatch(
        r"(?:partial )?def (\w+) \((\w+) : Nat\) \((\w+) : SparsePolyZZ\) "
        r"\(m : ZZ\) : \(Int64 × SparsePolyZZ\) :=", lines[0],
    )
    if header is None:
        raise ValueError("unexpected Pass 8 coefficient loop signature")
    loop, idx, array = header.groups()
    if lines[-1] == f"termination_by Array.size {array} - {idx}":
        lines.pop()
    guard = f"  if ({idx} < (Array.size {array})) then"
    read = re.fullmatch(
        rf"    let (\w+) : \(UMonomial × ZZ\) /- ref residual -/ := "
        rf"\({array}\[\({idx}\)\]!\)", lines[2],
    )
    if lines[1] != guard or read is None:
        raise ValueError("unexpected Pass 8 coefficient loop lookup")
    current = read[1]
    assignments = []
    for line in lines[3:-5]:
        update = re.fullmatch(
            rf"    let (\w+) : \(UMonomial × ZZ\) := \{{ {current} with snd := (\(.+\)) \}}",
            line,
        )
        if update is None:
            raise ValueError("unexpected Pass 8 coefficient update")
        assignments.append(update[2].replace(f"{current}.snd", "value"))
        current = update[1]
    tail = re.fullmatch(
        rf"    let (\w+) : SparsePolyZZ := \(Array.set! {array} {idx} {current}\)\n"
        rf"    let (\w+) : Nat := \({idx} \+ \(1 : Nat\)\)\n"
        rf"    {loop} \2 \1 m\n  else\n    \(\(0 : Int64\), {array}\)",
        "\n".join(lines[-5:]),
    )
    if not tail or not assignments:
        raise ValueError("unexpected Pass 8 coefficient loop continuation")
    return assignments


def generate_step_coefficients() -> str:
    parts = emit_hensel_parts("__hensel_step")
    assignments = [coefficient_assignments(parts[f"_loop___hensel_step_upoly_{i}"])
                   for i in range(6)]
    quotient, remainder = assignments[0]
    scale, = assignments[1]
    if (assignments != [[quotient, remainder], [scale], [scale],
                        [quotient, remainder], [scale], [scale]]):
        raise ValueError("Hensel coefficient loops no longer share the same transformations")
    for i in (1, 2):
        if not parts[f"_lambda___hensel_step_upoly_filt{i}"].endswith(
            "(__x : (UMonomial × ZZ)) : Bool :=\n  (ZZ.toBool __x.snd)"
        ):
            raise ValueError("unexpected Pass 8 Hensel coefficient filter")

    mod = emit_hensel_parts("__upoly_mod_coeff")
    if not mod["__upoly_mod_coeff"].endswith(
        "  let f_1 : SparsePolyZZ := (Array.filterMap' f (_lambda___upoly_mod_coeff_upoly_filt1_ir m))\n  f_1"
    ):
        raise ValueError("unexpected Pass 8 coefficient reduction entry")
    callback = re.fullmatch(
        r"partial def _lambda___upoly_mod_coeff_upoly_filt1_ir \(m : ZZ\) "
        r"\(__x : \(UMonomial × ZZ\)\) : Option \(UMonomial × ZZ\) :=\n"
        r"  let (\w+) := \((.+)\)\n"
        r"  let (\w+) : \(UMonomial × ZZ\) := \(__x.fst, \1\)\n"
        r"  \(if \(\1 != 0\) then \(Option.some \3\) else Option.none\)",
        mod["_lambda___upoly_mod_coeff_upoly_filt1"],
    )
    if not callback:
        raise ValueError("unexpected Pass 8 coefficient reduction callback")

    divide = quotient[1:-1].replace("value", "term.snd")
    reduce = remainder[1:-1].replace("value", "quotient")
    scale_by = scale[1:-1].replace("value", "term.snd")
    modulo = callback[2].replace("__x.snd", "term.snd")
    return f"""/-- Exact lowering of the source coefficient loop implementing
`coefficient := fdiv_q(coefficient,m); coefficient := fdiv_r(coefficient,m)`
followed by the in-place zero compaction. -/
def divideCoeffs (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.map fun term => (term.fst, {divide})

def divideThenReduceCoeffs (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.filterMap fun term =>
    let quotient := {divide}
    let coefficient := {reduce}
    if coefficient != 0 then some (term.fst, coefficient) else none

/-- Exact total lowering shared by the four source range-for loops which
multiply every coefficient by `m`. -/
def scaleCoeffs (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.map fun term => (term.fst, {scale_by})

/-- Exact total lowering of C++ `__upoly_mod_coeff`: floor remainder on every
coefficient followed by removal of zero terms. -/
def modCoeffOutput (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.filterMap fun term =>
    let coefficient := {modulo}
    if coefficient != 0 then some (term.fst, coefficient) else none

def __upoly_mod_coeff_raw_ir (f : SparsePolyZZ) (m : ZZ) :
    RawExec SparsePolyZZ :=
  .ok (modCoeffOutput f m)"""


def generate_hensel_step() -> str:
    emitted = emit_hensel_parts("__hensel_step")["__hensel_step"].splitlines()
    if emitted[0] != (
        "partial def __hensel_step_upoly_ir (node : HenselNode) "
        "(f : SparsePolyZZ) (m : ZZ) : HenselNode :="
    ) or emitted[-1].strip() != "node_8":
        raise ValueError("unexpected Pass 8 Hensel step signature")
    bindings = []
    for line in emitted[1:-1]:
        binding = re.fullmatch(r"  let (\w+) : (.+?) := (.+)", line)
        if not binding:
            raise ValueError(f"unexpected Pass 8 Hensel step binding: {line}")
        bindings.append((binding[1], binding[3]))
    split = [name for name, _ in bindings].index("node_4") + 1

    names = {
        "gh_1": "gh", "e_1": "difference", "e_3": "e", "se_1": "se",
        "__refret_0_1": "qr", "te_1": "te", "qg_1": "qg", "tau_1": "tauRaw",
        "tau_2": "tau", "node_1": "gRaw", "node_2": "gNew", "node_3": "hRaw",
        "node_4": "hNew", "sg_1": "sg", "th_1": "th", "one_2": "one",
        "ep_1": "bezoutDifference", "ep_3": "ep", "sep_1": "sep",
        "__refret_1_1": "qrBezout", "node_5": "sRaw", "node_6": "sNew",
        "tep_1": "tep", "qpg_1": "qpg", "tau2_1": "tau2Raw", "tau2_2": "tau2",
        "node_7": "tRaw", "node_8": "tNew", "m2_1": "m2",
    }

    def lower_phase(block: list[tuple[str, str]], source: str, base: str,
                    output: str, fields: set[str]) -> str:
        values = {"f": "f", "m": "m", "m2_1": "m2"}
        records: dict[str, dict[str, str]] = {source: {}}
        divisions: dict[str, str] = {}
        lines = [] if source == "node" else ["  let m2 := m * m"]

        def resolve(argument: str) -> str:
            head, dot, field = argument.partition(".")
            if head in records and dot:
                return records[head].get(field, f"{base}.{field}")
            return values[argument]

        def assign(name: str, expression: str, effectful: bool = True) -> str:
            result = names[name]
            arrow = "←" if effectful else ":="
            declaration = f"{result} : SparsePolyZZ" if result == "one" else result
            lines.append(f"  let {declaration} {arrow} {expression}")
            return result

        operators = {"*": "mul", "+": "add", "-": "sub"}

        def operation(name: str, rhs: str) -> str:
            mod = re.fullmatch(r"\(__upoly_mod_coeff_upoly_ir (\S+) (\w+)\)", rhs)
            if mod:
                return assign(name, f"__upoly_mod_coeff_raw_ir {resolve(mod[1])} {resolve(mod[2])}")
            subtraction = re.fullmatch(r"\(\((\S+) - (\S+)\) - (\S+)\)", rhs)
            if subtraction:
                a, b, c = (resolve(term) for term in subtraction.groups())
                lines.append(f"  let oneMinusSg ← ops.sub {a} {b}")
                return assign(name, f"ops.sub oneMinusSg {c}")
            binary = re.fullmatch(r"\((\S+) ([*+-]) (\S+)\)", rhs)
            if binary:
                a, op, b = binary.groups()
                return assign(name, f"ops.{operators[op]} {resolve(a)} {resolve(b)}")
            raise ValueError(f"unexpected Pass 8 Hensel operation: {rhs}")

        for name, rhs in block:
            record = re.fullmatch(r"\{ (\w+) with ([ghst]) := (.+) \}", rhs)
            loop = re.fullmatch(r"\(_loop___hensel_step_upoly_([0-5])_ir (\w+) (\w+) m\)", rhs)
            filt = re.fullmatch(r"\(Array.filter' (\w+) _lambda___hensel_step_upoly_filt[12]_ir\)", rhs)
            divmod = re.fullmatch(r"\(__upoly_divmod_mod_upoly_ir (\w+) (\w+) (\w+) (\S+) m\)", rhs)
            if record:
                previous, field, rhs = record.groups()
                records[name] = {**records[previous], field: operation(name, rhs)}
            elif loop and resolve(loop[2]) == "0":
                kind = int(loop[1])
                argument = resolve(loop[3])
                if kind in (0, 3):
                    divisions[name + ".snd"] = argument
                else:
                    values[name + ".snd"] = f"(scaleCoeffs {argument} m)"
            elif filt:
                values[name] = assign(name, f"divideThenReduceCoeffs {divisions.pop(filt[1])} m", False)
            elif divmod and resolve(divmod[1]) == resolve(divmod[2]) == "#[]":
                gap = "\n    " if name == "__refret_1_1" else " "
                result = assign(name, "__upoly_divmod_mod_raw_ir ops.divmodTermination" + gap +
                                f"{resolve(divmod[3])} {resolve(divmod[4])} m")
                values[name + ".fst"] = result + ".1"
                values[name + ".snd"] = result + ".2"
            elif rhs in divisions:
                divisions[name] = divisions.pop(rhs)
            elif rhs in values or re.fullmatch(r"\w+(?:\.\w+)?", rhs):
                values[name] = resolve(rhs)
            elif rhs == "(m * m)":
                values[name] = assign(name, rhs[1:-1], False)
            elif rhs in ("(0 : Nat)", "(SparsePolyZZ.empty)"):
                values[name] = "0" if rhs == "(0 : Nat)" else "#[]"
            elif re.fullmatch(
                r"\(Array.push one_1 \(Prod.mk \(UMonomial.mk \(0 : Int(?:32|64)\)\) "
                r"\(\(\(1 : Int32\)\)\.toInt\)\)\)", rhs,
            ):
                if resolve("one_1") != "#[]":
                    raise ValueError("unexpected Pass 8 initial one polynomial")
                values[name] = assign(name, "#[(UMonomial.mk 0, 1)]", False)
            else:
                values[name] = operation(name, rhs)
        if divisions or set(records[output]) != fields:
            raise ValueError("unexpected Pass 8 Hensel phase result")
        updates = ", ".join(f"{field} := {value}" for field, value in records[output].items())
        return "\n".join(lines + [f"  return {{ {base} with {updates} }}"])

    factor = lower_phase(bindings[:split], "node", "node", "node_4", {"g", "h"})
    bezout = lower_phase(bindings[split:], "node_4", "factorNode", "node_8", {"s", "t"})
    return f"""/-- First contiguous source phase of `__hensel_step`: correct `g` and `h`
from the factorization error, while leaving the Bezout coefficients intact. -/
def __hensel_step_factor_phase_raw_ir (ops : HenselStepRawOps)
    (node : HenselNode)
    (f : SparsePolyZZ) (m : ZZ) : RawExec HenselNode := do
{factor}

/-- Second contiguous source phase of `__hensel_step`: correct `s` and `t`
for the already-updated factor node. -/
def __hensel_step_bezout_phase_raw_ir (ops : HenselStepRawOps)
    (factorNode : HenselNode) (m : ZZ) : RawExec HenselNode := do
{bezout}

/-- Strict sequential translation of C++ `__hensel_step`.  It neither calls
the L2 Hensel model nor manufactures an output when a raw operation fails.
The two binds above are only proof-visible boundaries between contiguous
source statement ranges; they preserve the exact source operation order. -/
def __hensel_step_raw_ir (ops : HenselStepRawOps) (node : HenselNode)
    (f : SparsePolyZZ) (m : ZZ) : RawExec HenselNode := do
  let factorNode ← __hensel_step_factor_phase_raw_ir ops node f m
  __hensel_step_bezout_phase_raw_ir ops factorNode m"""



def divmod_driver_parts() -> dict[str, str]:
    parts = emit_hensel_parts("__upoly_divmod_mod")
    source = "\n\n".join(parts.values())
    checked = check_cfg(source, (FIXTURES / "divmod.pass8").read_text().strip(), "__upoly_divmod_mod")
    return dict(zip(parts, checked.split("\n\n"), strict=True))


def generate_divmod_merge() -> str:
    source = divmod_driver_parts()["_loop___upoly_divmod_mod_upoly_0"]
    lines = iter(line.strip() for line in source.splitlines())

    def take(expected: str) -> None:
        actual = next(lines, None)
        if actual != expected:
            raise ValueError(f"unexpected Pass 8 modular merge: {actual}; expected {expected}")

    r_index = "__iter_idx_r_it_3"
    g_index = "__iter_idx_g_it_3"
    take(f"partial def _loop___upoly_divmod_mod_upoly_0_ir ({g_index} : Int64) "
         f"({r_index} : Int64) (new_r_2 : SparsePolyZZ) (coeff_2 : ZZ) (d_1 : Int64) "
         "(g : SparsePolyZZ) (m : ZZ) (r_3 : SparsePolyZZ) : (Int64 × SparsePolyZZ) :=")
    payload = "coeff_2 d_1 g m r_3"
    # Inline the jump targets. These checks tie each arm to the actual
    # emitted iterator increments, including the arm which advances both.
    take(f"let bb_13 := fun {payload} __iter_idx_g_it_10 __iter_idx_r_it_10 new_r_16 =>")
    take(f"_loop___upoly_divmod_mod_upoly_0_ir __iter_idx_g_it_10 __iter_idx_r_it_10 new_r_16 {payload}")
    take(f"let bb_16 := fun {r_index} {payload} {g_index} new_r_4 =>")
    take(f"let __iter_idx_r_it_4 : Int64 := ({r_index} + (1 : Int64))")
    take(f"bb_13 {payload} {g_index} __iter_idx_r_it_4 new_r_4")
    take(f"let bb_19 := fun {payload} __iter_idx_g_it_9 __iter_idx_r_it_9 new_r_15 =>")
    take(f"bb_13 {payload} __iter_idx_g_it_9 __iter_idx_r_it_9 new_r_15")
    take(f"let bb_22 := fun {g_index} {payload} {r_index} new_r_6 =>")
    take(f"let __iter_idx_g_it_4 : Int64 := ({g_index} + (1 : Int64))")
    take(f"bb_19 {payload} __iter_idx_g_it_4 {r_index} new_r_6")
    take(f"let bb_25 := fun {payload} __iter_idx_g_it_8 __iter_idx_r_it_8 new_r_14 =>")
    take(f"bb_19 {payload} __iter_idx_g_it_8 __iter_idx_r_it_8 new_r_14")
    take(f"let bb_28 := fun {r_index} {payload} {g_index} new_r_8 =>")
    take(f"let __iter_idx_r_it_5 : Int64 := ({r_index} + (1 : Int64))")
    take(f"bb_25 {payload} {g_index} __iter_idx_r_it_5 new_r_8")
    take(f"let bb_31 := fun {payload} __iter_idx_g_it_7 __iter_idx_r_it_7 new_r_13 =>")
    take(f"bb_25 {payload} __iter_idx_g_it_7 __iter_idx_r_it_7 new_r_13")
    take(f"let bb_34 := fun {g_index} {payload} {r_index} new_r_10 =>")
    take(f"let __iter_idx_g_it_5 : Int64 := ({g_index} + (1 : Int64))")
    take(f"bb_31 {payload} __iter_idx_g_it_5 {r_index} new_r_10")
    take(f"let bb_37 := fun {r_index} {g_index} {payload} new_r_12 =>")
    take(f"let __iter_idx_r_it_6 : Int64 := ({r_index} + (1 : Int64))")
    take(f"let __iter_idx_g_it_6 : Int64 := ({g_index} + (1 : Int64))")
    take(f"bb_31 {payload} __iter_idx_g_it_6 __iter_idx_r_it_6 new_r_12")

    r = f"(r_3[({r_index}).toNatClampNeg]!)"
    g = f"(g[({g_index}).toNatClampNeg]!)"
    degree = f"({g}.fst.deg + d_1)"
    omitted = f"(m - (((coeff_2 * {g}.snd) % m) % m))"
    overlap = f"({r}.snd - (coeff_2 * {g}.snd))"

    def arm(i: int, coefficient: str, key: str, continuation: str) -> str:
        take(f"let c_{i} : ZZ := {coefficient}")
        reduced = f"c_{i+1}"
        take(f"let {reduced} : ZZ := (ZZ.fdiv_r c_{i} c_{i} m)")
        take(f"if (ZZ.toBool {reduced}) then")
        result = f"new_r_{i+2}"
        take(f"let {result} : SparsePolyZZ := (Array.push new_r_2 (Prod.mk {key} (id {reduced})))")
        take(f"{continuation} {result}")
        take("else")
        take(f"{continuation} new_r_2")
        narrowed = coefficient.replace(r, "r[rIndex]!").replace(g, "g[gIndex]!")
        narrowed = narrowed.replace(".snd", ".2")
        return narrowed.replace("coeff_2", "coefficient")

    take(f"if (({r_index} < (Array.size r_3)) || ({g_index} < (Array.size g))) then")
    take(f"if ({g_index} >= (Array.size g)) then")
    r_only = arm(1, f"{r}.snd", f"{r}.fst", f"bb_16 {r_index} {payload} {g_index}")
    take("else")
    take(f"if ({r_index} >= (Array.size r_3)) then")
    take(f"let deg_term_1 : Int64 := {degree}")
    g_only = arm(3, omitted, "(UMonomial.mk deg_term_1)", f"bb_22 {g_index} {payload} {r_index}")
    take("else")
    take(f"let deg_r_1 : Int64 := {r}.fst.deg")
    take(f"let deg_term_2 : Int64 := {degree}")
    take("if (deg_r_1 > deg_term_2) then")
    r_ahead = arm(5, f"{r}.snd", f"{r}.fst", f"bb_28 {r_index} {payload} {g_index}")
    take("else")
    take("if (deg_r_1 < deg_term_2) then")
    g_ahead = arm(7, omitted, "(UMonomial.mk deg_term_2)", f"bb_34 {g_index} {payload} {r_index}")
    take("else")
    both = arm(9, overlap, f"{r}.fst", f"bb_37 {r_index} {g_index} {payload}")
    take("else")
    take("((0 : Int64), new_r_2)")
    if next(lines, None) is not None:
        raise ValueError("unexpected Pass 8 modular merge tail")

    def g_remainder(expr: str) -> str:
        product = "coefficient * g[gIndex]!.2"
        return expr[1:-1].replace(f"((({product}) % m) % m)", f"(({product} % m) % m)")

    g_only, g_ahead = g_remainder(g_only), g_remainder(g_ahead)
    both = both[1:-1].replace("(coefficient * g[gIndex]!.2)", "coefficient * g[gIndex]!.2")

    return f"""/-- The inner ordered merge implementing
`r -= coefficient * x^degreeShift * g`.  Each branch advances at least one
source iterator, so termination is structural on the two remaining suffixes. -/
def divmodMergeLoop (r g : SparsePolyZZ) (coefficient m : ZZ)
    (degreeShift rIndex gIndex : Nat) (result : SparsePolyZZ) :
    SparsePolyZZ :=
  if hmore : rIndex < r.size ∨ gIndex < g.size then
    if hgDone : gIndex ≥ g.size then
      let c := ZZ.fdiv_r {r_only} {r_only} m
      divmodMergeLoop r g coefficient m degreeShift (rIndex + 1) gIndex
        (pushNonzero result r[rIndex]!.1.deg c)
    else if hrDone : rIndex ≥ r.size then
      let degree := g[gIndex]!.1.deg + degreeShift
      let cRaw := {g_only}
      let c := ZZ.fdiv_r cRaw cRaw m
      divmodMergeLoop r g coefficient m degreeShift rIndex (gIndex + 1)
        (pushNonzero result degree c)
    else
      let rDegree := r[rIndex]!.1.deg
      let gDegree := g[gIndex]!.1.deg + degreeShift
      if rDegree > gDegree then
        let c := ZZ.fdiv_r {r_ahead} {r_ahead} m
        divmodMergeLoop r g coefficient m degreeShift (rIndex + 1) gIndex
          (pushNonzero result rDegree c)
      else if rDegree < gDegree then
        let cRaw := {g_ahead}
        let c := ZZ.fdiv_r cRaw cRaw m
        divmodMergeLoop r g coefficient m degreeShift rIndex (gIndex + 1)
          (pushNonzero result gDegree c)
      else
        let cRaw := {both}
        let c := ZZ.fdiv_r cRaw cRaw m
        divmodMergeLoop r g coefficient m degreeShift (rIndex + 1)
          (gIndex + 1) (pushNonzero result rDegree c)
  else result
termination_by (r.size - rIndex) + (g.size - gIndex)
decreasing_by all_goals simp_wf; omega"""


def generate_divmod_driver() -> str:
    parts = divmod_driver_parts()
    outer = parts["_loop___upoly_divmod_mod_upoly_1"]
    # The merge is normalized separately. Retain both source continuations
    # of the outer loop and their payloads.
    lines = outer.splitlines()
    function, *cfg = lines
    if function != (
        "partial def _loop___upoly_divmod_mod_upoly_1_ir "
        "(r_3 : SparsePolyZZ) (q_2 : SparsePolyZZ) (deg_g_1 : Int64) "
        "(g : SparsePolyZZ) (lc_inv_2 : ZZ) (m : ZZ) : (Int64 × SparsePolyZZ × SparsePolyZZ) :="
    ):
        raise ValueError("unexpected Pass 8 modular division loop signature")
    branch = re.fullmatch(
        r"  if \(\(! \(Array.isEmpty r_3\)\) && \(\(get_deg r_3\) >= deg_g_1\)\) then\n"
        r"    let d_1 : Int64 := \(\(get_deg r_3\) - deg_g_1\)\n"
        r"    let coeff_1 : ZZ := \((.+)\)\n"
        r"    let coeff_2 : ZZ := \(ZZ.fdiv_r coeff_1 coeff_1 m\)\n"
        r"    if \(! \(ZZ.toBool coeff_2\)\) then\n"
        r"      let r_4 : SparsePolyZZ := \(Array.eraseAny r_3 \(0 : Int64\)\)\n"
        r"      _loop___upoly_divmod_mod_upoly_1_ir r_4 q_2 deg_g_1 g lc_inv_2 m\n"
        r"    else\n"
        r"      let q_3 : SparsePolyZZ := \(Array.push q_2 \(Prod.mk \(UMonomial.mk d_1\) coeff_2\)\)\n"
        r"      let new_r_1 : SparsePolyZZ := \(SparsePolyZZ.empty\)\n"
        r"      let __iter_idx_r_it_1 : Int64 := \(0 : Int64\)\n"
        r"      let __iter_idx_g_it_1 : Int64 := \(0 : Int64\)\n"
        r"      let __iter_idx_r_it_2 : Int64 := \(__iter_idx_r_it_1 \+ \((\d+) : Int64\)\)\n"
        r"      let __iter_idx_g_it_2 : Int64 := \(__iter_idx_g_it_1 \+ \((\d+) : Int64\)\)\n"
        r"      let __loop_ret___upoly_divmod_mod_upoly_0_1 : \(Int64 × SparsePolyZZ\) := "
        r"\(_loop___upoly_divmod_mod_upoly_0_ir __iter_idx_g_it_2 __iter_idx_r_it_2 new_r_1 coeff_2 d_1 g m r_3\)\n"
        r"      let new_r_2 : SparsePolyZZ := __loop_ret___upoly_divmod_mod_upoly_0_1.snd\n"
        r"      let r_5 : SparsePolyZZ := \(id new_r_2\)\n"
        r"      _loop___upoly_divmod_mod_upoly_1_ir r_5 q_3 deg_g_1 g lc_inv_2 m\n"
        r"  else\n    \(\(0 : Int64\), q_2, r_3\)",
        "\n".join(cfg),
    )
    if not branch or not re.fullmatch(r"\(SparsePolyZZ.front! r_3\)\.snd \* lc_inv_2", branch[1]):
        raise ValueError("unexpected Pass 8 modular division continuation")
    coefficient = branch[1].replace("(SparsePolyZZ.front! r_3).snd", "r[0]!.2")
    coefficient = coefficient.replace("lc_inv_2", "inverse")

    entry = [
        line.strip() for line in parts["__upoly_divmod_mod"].splitlines()[1:]
    ]
    if entry != [
        "let q_1 : SparsePolyZZ := (Array.clearVec q)",
        "let r_1 : SparsePolyZZ := f",
        "let r_2 : SparsePolyZZ := (__upoly_mod_coeff_upoly_ir r_1 m)",
        "let lc_inv_1 : ZZ := ((0 : Int))",
        "let __refret_0_1 : (Bool × ZZ) := (ZZ.invert lc_inv_1 ((SparsePolyZZ.front! g).snd) m)",
        "let lc_inv_2 : ZZ := __refret_0_1.snd",
        "let ok_1 : Bool := __refret_0_1.fst",
        "let deg_g_1 : Int64 := (get_deg g)",
        "let __loop_ret___upoly_divmod_mod_upoly_1_1 : (Int64 × SparsePolyZZ × SparsePolyZZ) := "
        "(_loop___upoly_divmod_mod_upoly_1_ir r_2 q_1 deg_g_1 g lc_inv_2 m)",
        "let q_2 : SparsePolyZZ := __loop_ret___upoly_divmod_mod_upoly_1_1.2.1",
        "let r_3 : SparsePolyZZ := __loop_ret___upoly_divmod_mod_upoly_1_1.2.2",
        "(q_2, r_3)",
    ]:
        raise ValueError("unexpected Pass 8 modular division entry")
    return f"""def divmodCoefficient (r : SparsePolyZZ) (inverse m : ZZ) : ZZ :=
  ZZ.fdiv_r ({coefficient}) ({coefficient}) m

def divmodRemainder (r g : SparsePolyZZ) (coefficient m : ZZ)
    (degreeShift : Nat) : SparsePolyZZ :=
  divmodMergeLoop r g coefficient m degreeShift {branch[2]} {branch[3]} #[]

/-- Exact finite source trace for the deterministic modular long-division
while-loop.  Each constructor records one concrete source branch. -/
inductive DivmodTrace (g : SparsePolyZZ) (inverse m : ZZ) :
    SparsePolyZZ → SparsePolyZZ → Type
  | done (r q) (inactive : ¬(!r.isEmpty && get_deg r ≥ get_deg g)) :
      DivmodTrace g inverse m r q
  | vanished (r q) (active : !r.isEmpty && get_deg r ≥ get_deg g)
      (zero : divmodCoefficient r inverse m = 0)
      (next : DivmodTrace g inverse m (r.eraseIdxIfInBounds 0) q) :
      DivmodTrace g inverse m r q
  | subtract (r q) (active : !r.isEmpty && get_deg r ≥ get_deg g)
      (nonzero : divmodCoefficient r inverse m ≠ 0)
      (next : DivmodTrace g inverse m
        (divmodRemainder r g (divmodCoefficient r inverse m) m
          (get_deg r - get_deg g).toNatClampNeg)
        (q.push (UMonomial.mk (get_deg r - get_deg g).toNatClampNeg,
          divmodCoefficient r inverse m))) :
      DivmodTrace g inverse m r q

def divmodLoop (g : SparsePolyZZ) (inverse m : ZZ) {{r q : SparsePolyZZ}}
    (trace : DivmodTrace g inverse m r q) : SparsePolyZZ × SparsePolyZZ :=
  match trace with
  | .done r q _ => (q, r)
  | .vanished _ _ _ _ next => divmodLoop g inverse m next
  | .subtract _ _ _ _ next => divmodLoop g inverse m next

structure DivmodTermination where
  inputValid : SparsePolyZZ → SparsePolyZZ → Prop
  inputValidDecidable : ∀ g r, Decidable (inputValid g r)
  trace : ∀ (f g reduced : SparsePolyZZ) (m : ZZ),
    __upoly_mod_coeff_raw_ir f m = .ok reduced →
    inputValid g reduced →
    let inverse := (ZZ.invert 0 g[0]!.2 m).2
    DivmodTrace g inverse m reduced #[]

/-- Strict generated C++ `__upoly_divmod_mod` entry.  Failed source asserts
remain explicit; a successful path consumes only its exact finite trace. -/
def __upoly_divmod_mod_raw_ir (termination : DivmodTermination)
    (f g : SparsePolyZZ) (m : ZZ) : RawExec (SparsePolyZZ × SparsePolyZZ) :=
  if g.isEmpty then .error .assertionFailure
  else
    match hreduce : __upoly_mod_coeff_raw_ir f m with
    | .error fault => .error fault
    | .ok reduced =>
      letI := termination.inputValidDecidable g reduced
      if hvalid : termination.inputValid g reduced then
        let inverseRun := ZZ.invert 0 g[0]!.2 m
        if inverseRun.1 then
          .ok (divmodLoop g inverseRun.2 m
            (termination.trace f g reduced m hreduce hvalid))
        else .error .assertionFailure
      else .error .arithmeticDomain"""



def generate_strict_hensel() -> str:
    prefix = r'''-- Auto-generated strict raw C++ control flow for `__hensel_step`.
import CLPoly.CheckedBinomial

set_option autoImplicit false
set_option maxHeartbeats 1600000

namespace Generated.StrictHensel

theorem explicitTargetIndexStep (index limit : Int32) (hlt : index < limit) :
    (index + 1).toInt = index.toInt + 1 := by
  exact CheckedInt.increment32_exact index (CheckedInt.notMax_of_lt index limit hlt)

'''
    target_loop = emit_total_auxiliary_loop("__hensel_lift", "_loop___hensel_lift_upoly_0")
    range_loops = (
        emit_total_auxiliary_loop("__hensel_lift", f"_loop___hensel_lift_upoly_{index}")
        for index in (1, 3)
    )
    return prefix + "\n\n".join((target_loop, *range_loops)) + r'''

def certifyRawExec {α : Type} (run : RawExec α) :
    RawExec { output : α // run = .ok output } :=
  match hrun : run with
  | .error fault => .error fault
  | .ok output => .ok ⟨output, by simpa using hrun⟩

''' + generate_step_coefficients() + r'''

def pushNonzero (result : SparsePolyZZ) (degree : Nat)
    (coefficient : ZZ) : SparsePolyZZ :=
  if coefficient != 0 then result.push (UMonomial.mk degree, coefficient)
  else result

/-- Exact lowering of `pair_vec_add` for the canonical univariate vectors
used by `basic_polynomial::operator+`.  The two source iterator positions are
explicit and every recursive branch advances at least one iterator. -/
def pairVecAddLoop (a b : SparsePolyZZ) (aIndex bIndex : Nat)
    (result : SparsePolyZZ) : SparsePolyZZ :=
  if hmore : aIndex < a.size ∨ bIndex < b.size then
    if haDone : aIndex ≥ a.size then
      pairVecAddLoop a b aIndex (bIndex + 1) (result.push b[bIndex]!)
    else if hbDone : bIndex ≥ b.size then
      pairVecAddLoop a b (aIndex + 1) bIndex (result.push a[aIndex]!)
    else if hdegree : b[bIndex]!.1.deg > a[aIndex]!.1.deg then
      pairVecAddLoop a b aIndex (bIndex + 1) (result.push b[bIndex]!)
    else if hequal : b[bIndex]!.1.deg = a[aIndex]!.1.deg then
      pairVecAddLoop a b (aIndex + 1) (bIndex + 1)
        (pushNonzero result a[aIndex]!.1.deg
          (b[bIndex]!.2 + a[aIndex]!.2))
    else
      pairVecAddLoop a b (aIndex + 1) bIndex (result.push a[aIndex]!)
  else result
termination_by (a.size - aIndex) + (b.size - bIndex)
decreasing_by all_goals simp_wf; omega

def __upoly_add_raw_ir (a b : SparsePolyZZ) : RawExec SparsePolyZZ :=
  .ok (pairVecAddLoop a b 0 0 #[])

/-- Exact lowering of `pair_vec_sub`.  Terms consumed only from the right
source are negated, matching the C++ implementation. -/
def pairVecSubLoop (a b : SparsePolyZZ) (aIndex bIndex : Nat)
    (result : SparsePolyZZ) : SparsePolyZZ :=
  if hmore : aIndex < a.size ∨ bIndex < b.size then
    if haDone : aIndex ≥ a.size then
      pairVecSubLoop a b aIndex (bIndex + 1)
        (result.push (b[bIndex]!.1, -b[bIndex]!.2))
    else if hbDone : bIndex ≥ b.size then
      pairVecSubLoop a b (aIndex + 1) bIndex (result.push a[aIndex]!)
    else if hdegree : b[bIndex]!.1.deg > a[aIndex]!.1.deg then
      pairVecSubLoop a b aIndex (bIndex + 1)
        (result.push (b[bIndex]!.1, -b[bIndex]!.2))
    else if hequal : b[bIndex]!.1.deg = a[aIndex]!.1.deg then
      pairVecSubLoop a b (aIndex + 1) (bIndex + 1)
        (pushNonzero result a[aIndex]!.1.deg
          (a[aIndex]!.2 - b[bIndex]!.2))
    else
      pairVecSubLoop a b (aIndex + 1) bIndex (result.push a[aIndex]!)
  else result
termination_by (a.size - aIndex) + (b.size - bIndex)
decreasing_by all_goals simp_wf; omega

def __upoly_sub_raw_ir (a b : SparsePolyZZ) : RawExec SparsePolyZZ :=
  .ok (pairVecSubLoop a b 0 0 #[])

/-- One pending `addmul` contribution in the C++ multiplication heap. -/
structure MulProduct where
  degree : Nat
  coefficient : ZZ
deriving DecidableEq

def pairVecMulProducts (a b : SparsePolyZZ) : List MulProduct :=
  a.toList.flatMap fun ta =>
    b.toList.map fun tb =>
      ⟨ta.1.deg + tb.1.deg, ta.2 * tb.2⟩

def mulMaxDegree (products : List MulProduct) : Nat :=
  (products.map (fun product => product.degree)).max?.getD 0

def mulDegreeCoefficient (degree : Nat) : List MulProduct → ZZ
  | [] => 0
  | product :: products =>
      if product.degree = degree then
        product.coefficient + mulDegreeCoefficient degree products
      else mulDegreeCoefficient degree products

/-- Semantic lowering of the observable C++ multiplication heap loop.  A
step extracts the maximum monomial, performs every `addmul` attached to that
heap key, conditionally appends the coefficient, and leaves the other heap
frontier entries for the next extraction. -/
def pairVecMulHeapLoop (products : List MulProduct)
    (result : SparsePolyZZ) : SparsePolyZZ :=
  if hempty : products = [] then result
  else
    let degree := mulMaxDegree products
    let coefficient := mulDegreeCoefficient degree products
    let remaining := products.filter fun product => product.degree != degree
    pairVecMulHeapLoop remaining (pushNonzero result degree coefficient)
termination_by products.length
decreasing_by
  simp_wf
  have hsome :
      (products.map (fun product => product.degree)).max? =
        some (mulMaxDegree products) := by
    unfold mulMaxDegree
    cases hmax : (products.map (fun product => product.degree)).max? with
    | none =>
        have := List.max?_eq_none_iff.mp hmax
        simp at this
        contradiction
    | some maximum => simp [hmax]
  have hdegreeMem : mulMaxDegree products ∈
      products.map (fun product => product.degree) :=
    List.max?_mem hsome
  have hexists : ∃ product ∈ products,
      product.degree = mulMaxDegree products := by
    exact List.mem_map.mp hdegreeMem
  exact hexists

def __upoly_mul_raw_ir (a b : SparsePolyZZ) : RawExec SparsePolyZZ :=
  .ok (pairVecMulHeapLoop (pairVecMulProducts a b) #[])

''' + generate_divmod_merge() + r'''

''' + generate_divmod_driver() + r'''

structure HenselStepRawOps where
  mul : SparsePolyZZ → SparsePolyZZ → RawExec SparsePolyZZ
  add : SparsePolyZZ → SparsePolyZZ → RawExec SparsePolyZZ
  sub : SparsePolyZZ → SparsePolyZZ → RawExec SparsePolyZZ
  divmodTermination : DivmodTermination

''' + generate_hensel_step() + r'''

end Generated.StrictHensel
'''


def checked_sentinels(emitted):
    sentinel = "(- (1 : Int32))"
    if emitted.count(sentinel) != 2:
        raise ValueError("expected two signed Hensel leaf sentinels")
    return emitted.replace(sentinel, "(CheckedInt.constant (CheckedInt.neg32 1) (by decide))")


def generate_extract_factors() -> str:
    name = "__hensel_extract_factors"
    root = lower_to_mir(current_ast(name))
    verify_tree(root)
    if root.aux_defs:
        raise ValueError("unexpected Pass 8 auxiliaries for Hensel extraction")
    entry = emit_template(root, func_instances={name: {root.instance_suffix}})
    entry = checked_sentinels(entry)
    # Inline the two emitted CFG continuations in their execution order.
    flow = re.fullmatch(
        rf"partial def {name}_upoly_ir \(nodes : Array HenselNode\) "
        r"\(idx : Int32\) \(factors : Array SparsePolyZZ\) : Array SparsePolyZZ :=\n"
        r"  let bb_6 := fun factors_6 =>\n    factors_6\n"
        r"  let bb_3 := fun node_1 nodes factors_3 =>\n(?P<right>.*?)"
        r"  @cpp2lean_require \(h_nonneg\): \(idx >= \(0 : Int32\)\)\n"
        r"  @cpp2lean_require \(h_in_bounds\): \(\(\(idx\).toInt64.toUInt64\) < \(Array.size nodes\)\)\n"
        r"  let node_1 : ValueType /- ref residual -/ := "
        r"\(nodes\[(?P<index>\(\(idx\).toInt64.toUInt64\).toNat)\]!\)\n(?P<left>.*)",
        entry.strip(), re.S,
    )
    if flow is None:
        raise ValueError("unexpected Pass 8 Hensel extraction CFG")

    def lower_branch(source, continuation, witness):
        branch = re.fullmatch(
            r" *if (?P<guard>[^\n]+) then\n"
            r" *let (?P<pushed>\w+) : Array SparsePolyZZ := (?P<push>[^\n]+)\n"
            rf" *{continuation} (?P=pushed)\n"
            r" *else\n *let (?P<result>\w+) : Array SparsePolyZZ := "
            rf"\({name}_upoly_ir nodes (?P<child>\S+) (?P<factors>\w+)\)\n"
            rf" *{continuation} (?P=result)",
            source.strip(),
        )
        if branch is None:
            raise ValueError(f"unexpected Pass 8 Hensel extraction {witness} branch")
        child_index = flow["index"].replace("(idx)", f"({branch['child']})")
        return f"""if {branch['guard']} then
  match {witness} with
  | none => .ok {branch['push']}
  | some _ => .error .assertionFailure
else
  match {witness} with
  | none => .error .assertionFailure
  | some child => extractFactorsAt child nodes ({child_index}) {branch['factors']}"""

    left = lower_branch(flow["left"], "bb_3 node_1 nodes", "left")
    right = lower_branch(flow["right"], "bb_6", "right")
    return f"""{EXTRACT_START}
/-- The completed Pass 8 body. The array index and sentinel tests drive the
walk; the finite tree only provides a smaller witness for a taken self-call. -/
def extractFactorsAt (tree : HenselLiftTree) (nodes : Array HenselNode)
    (index : Nat) (factors : Array SparsePolyZZ) : RawExec (Array SparsePolyZZ) :=
  match tree with
  | .node _ left right => do
    let some node_1 := nodes[index]? | .error (.outOfBounds 0 index)
    let leftResult : RawExec (Array SparsePolyZZ) :=
{indent(left, "      ")}
    let factors_3 ← leftResult
{indent(right, "    ")}
termination_by tree.nodeCount
decreasing_by
  all_goals first
    | exact HenselLiftTree.left_nodeCount_lt _ _ _
    | exact HenselLiftTree.right_nodeCount_lt _ _ _

/-- Start extraction at the public topology witness's root index. -/
def {name}_raw_ir (tree : HenselLiftTree) (nodes : Array HenselNode)
    (factors : Array SparsePolyZZ) : RawExec (Array SparsePolyZZ) :=
  extractFactorsAt tree nodes tree.rootIndex factors
{EXTRACT_END}"""


def generate_recursive_lift() -> str:
    name = "__hensel_lift_recursive"
    root = lower_to_mir(current_ast(name))
    verify_tree(root)
    if root.aux_defs:
        raise ValueError("unexpected Pass 8 auxiliaries for recursive Hensel lifting")
    emitted = emit_template(
        root, func_instances={name: {root.instance_suffix}, "__hensel_step": {"upoly"}},
    )
    statements = check_cfg(emitted.strip(), (FIXTURES / "lift_recursive.pass8").read_text().strip(), name)
    statements = checked_sentinels(statements)
    index = "((idx).toInt64.toUInt64).toNat"

    def read(array: str) -> str:
        return f"({array}[{index}]!)"

    # Collapse repeated, immutable reads at each program point to one checked
    # read. Verify the step call and store before reordering the CFG blocks.
    header = (
        f"partial def {name}_upoly_ir (nodes : Array HenselNode) (idx : Int32) "
        "(target : SparsePolyZZ) (m : ZZ) : Array HenselNode :=\n"
        "  let bb_6 := fun nodes_5 =>\n    nodes_5\n"
        "  let bb_3 := fun idx m nodes_3 =>\n"
    )
    store = (
        "\n  let nodes_1 : Array HenselNode := "
        f"(Array.set! nodes (((idx).toInt64.toUInt64)).toNat "
        f"(__hensel_step_upoly_ir {read('nodes')} target m))\n"
    )
    prefix, separator, left_code = statements.partition(store)
    if not separator or not prefix.startswith(header):
        raise ValueError("unexpected Pass 8 recursive Hensel lifting CFG")

    def lower_branch(source: str, array: str, node: str, side: str,
                     result: str, continuation: str) -> str:
        lookup = re.escape(read(array))
        branch = re.fullmatch(
            rf" *if \((?P<field>{lookup}\.\w+) != (?P<sentinel>[^\n]+)\) then\n"
            rf" *let {result} : Array HenselNode := \({name}_upoly_ir {array} "
            rf"(?P=field) (?P<target>{lookup}\.\w+) m\)\n"
            rf" *{continuation} {result}\n *else\n *{continuation} {array}",
            source,
        )
        if branch is None:
            raise ValueError(f"unexpected Pass 8 recursive Hensel lifting {side} branch")
        field = branch["field"].replace(read(array), node)
        target = branch["target"].replace(read(array), node)
        child_index = index.replace("(idx)", f"({field})")
        return f"""if {field} != {branch['sentinel']} then
  match {side} with
  | none => .error .assertionFailure
  | some child => liftRecursiveAt ops child {array} ({child_index}) {target} m
else
  match {side} with
  | none => .ok {array}
  | some _ => .error .assertionFailure"""

    left = lower_branch(left_code, "nodes_1", "lifted", "left", "nodes_2", "bb_3 idx m")
    right = lower_branch(prefix[len(header):], "nodes_3", "parent", "right", "nodes_4", "bb_6")
    return f"""{LIFT_START}
/-- Pass 8 recursive lifting with checked lookups and a finite termination
witness. The updated array determines both recursive calls. -/
def liftRecursiveAt (ops : HenselStepRawOps) (tree : HenselLiftTree)
    (nodes : Array HenselNode) (index : Nat) (target : SparsePolyZZ) (m : ZZ) :
    RawExec (Array HenselNode) :=
  match tree with
  | .node _ left right => do
    let some node := nodes[index]? | .error (.outOfBounds 0 index)
    let liftedNode ← __hensel_step_raw_ir ops node target m
    let nodes_1 := nodes.set! index liftedNode
    let some lifted := nodes_1[index]? | .error (.outOfBounds 0 index)
    let leftResult : RawExec (Array HenselNode) :=
{indent(left, "      ")}
    let nodes_3 ← leftResult
    let some parent := nodes_3[index]? | .error (.outOfBounds 0 index)
{indent(right, "    ")}
termination_by tree.nodeCount
decreasing_by
  all_goals first
    | exact HenselLiftTree.left_nodeCount_lt _ _ _
    | exact HenselLiftTree.right_nodeCount_lt _ _ _

def {name}_raw_ir (ops : HenselStepRawOps) (tree : HenselLiftTree)
    (nodes : Array HenselNode) (target : SparsePolyZZ) (m : ZZ) :
    RawExec (Array HenselNode) :=
  liftRecursiveAt ops tree nodes tree.rootIndex target m
{LIFT_END}"""


def generate_divmod_cfg() -> str:
    """Open the Pass 8 back edges, then require safety proofs for each visit."""
    parts = emit_hensel_parts("__upoly_divmod_mod")
    merge_name = "_loop___upoly_divmod_mod_upoly_0_ir"
    outer_name = "_loop___upoly_divmod_mod_upoly_1_ir"

    def open_loop(name: str, signature: str, exit_expr: str, result: str) -> str:
        header, _, body = parts[name.removesuffix("_ir")].partition("\n")
        expected_calls = 1 if name == merge_name else 2
        if (not header.startswith(f"partial def {name} ") or
                body.count(name + " ") != expected_calls or body.count(exit_expr) != 1):
            raise ValueError(f"unexpected Pass 8 division back edges: {name}")
        return signature + "\n" + body.replace(name + " ", "again ").replace(exit_expr, result)

    merge = open_loop(
        merge_name,
        """def mergeBody {α : Type}
    (done : SparsePolyZZ → α) (again : Nat → Nat → SparsePolyZZ → ZZ →
      Int64 → SparsePolyZZ → ZZ → SparsePolyZZ → α)
    (__iter_idx_g_it_3 __iter_idx_r_it_3 : Nat) (new_r_2 : SparsePolyZZ)
    (coeff_2 : ZZ) (d_1 : Int64) (g : SparsePolyZZ) (m : ZZ) (r_3 : SparsePolyZZ) : α :=""",
        "((0 : Int64), new_r_2)", "done new_r_2",
    )
    outer = open_loop(
        outer_name,
        """def outerBody {α : Type}
    (done : SparsePolyZZ → SparsePolyZZ → α)
    (again : SparsePolyZZ → SparsePolyZZ → Int64 → SparsePolyZZ → ZZ → ZZ → α)
    (merge : Nat → Nat → SparsePolyZZ → ZZ → Int64 → SparsePolyZZ → ZZ →
      SparsePolyZZ → ((Int64 × SparsePolyZZ) → α) → α)
    (r_3 q_2 : SparsePolyZZ) (deg_g_1 : Int64) (g : SparsePolyZZ)
    (lc_inv_2 m : ZZ) : α :=""",
        "((0 : Int64), q_2, r_3)", "done q_2 r_3",
    )
    # Expose the nested merge call as a request plus its source continuation.
    # This lets the finite-run proof establish the actual merge result rather
    # than treating it as a parameter that could invent a remainder.
    merge_call = re.compile(
        rf"      let (\w+) : \(Int64 × SparsePolyZZ\) := \({merge_name} ([^\n]+)\)\n"
        r"(?P<continuation>(?:      [^\n]+\n)+)(?=  else\n)",
    )
    matched = list(merge_call.finditer(outer))
    if len(matched) != 1 or outer.count(merge_name + " ") != 1:
        raise ValueError("unexpected Pass 8 modular division merge call")
    call, = matched
    outer = (
        outer[:call.start()] + f"      merge {call[2]} (fun {call[1]} =>\n"
        + indent(call["continuation"].rstrip(), "  ") + ")\n" + outer[call.end():]
    )
    coefficient_reduction = "\n\n".join(
        body.replace("partial def ", "def ", 1)
        for body in emit_hensel_parts("__upoly_mod_coeff").values()
    )
    _, _, entry = parts["__upoly_divmod_mod"].partition("\n")
    entry_call = re.search(
        rf"  let (\w+) : \(Int64 × SparsePolyZZ × SparsePolyZZ\) := \({outer_name} ([^\n]+)\)\n",
        entry,
    )
    if not entry_call or entry.count(outer_name + " ") != 1 or not entry.endswith("  (q_2, r_3)"):
        raise ValueError("unexpected Pass 8 division entry continuation")
    continuation = entry[entry_call.end():].removesuffix("  (q_2, r_3)") + "  done (q_2, r_3)"
    entry = (
        """def entryBody {α : Type}
    (done : SparsePolyZZ × SparsePolyZZ → α)
    (outer : SparsePolyZZ → SparsePolyZZ → Int64 → SparsePolyZZ → ZZ → ZZ →
      ((Int64 × SparsePolyZZ × SparsePolyZZ) → α) → α)
    (q _r : SparsePolyZZ) (f g : SparsePolyZZ) (m : ZZ) : α :=
"""
        + entry[:entry_call.start()] + f"  outer {entry_call[2]} (fun {entry_call[1]} =>\n"
        + indent(continuation, "  ") + ")"
    )
    guards, merge, outer, entry, coefficient_reduction = checked_bodies(
        merge, outer, entry, coefficient_reduction)
    return f"""-- Auto-generated by opening the Pass 8 modular-division back edges.
import CLPoly.CheckedBinomial

set_option autoImplicit false

namespace Generated.Pass8HenselDivmod

{guards}

{merge}

{outer}

{coefficient_reduction}

{entry}

end Generated.Pass8HenselDivmod
"""


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    validate_cpp_source()
    generated_core = generate_strict_hensel()
    namespace_end = "\nend Generated.StrictHensel\n"
    if not generated_core.endswith(namespace_end):
        raise SystemExit("strict Hensel generator lost its namespace terminator")

    extension, pipeline_cfg = generate_pipeline_extension()
    extension = (extension.replace("@RECURSIVE_HENSEL_LIFTING@", generate_recursive_lift())
                 .replace("@HENSEL_FACTOR_EXTRACTION@", generate_extract_factors()))
    if remaining := re.search(r"@[A-Z_]+@", extension):
        raise SystemExit(f"unexpanded Hensel lowering: {remaining[0]}")
    generated = generated_core.removesuffix(namespace_end) + extension + namespace_end
    division_cfg = generate_divmod_cfg()
    if args.check:
        if not OUT.exists() or OUT.read_text() != generated:
            raise SystemExit(f"stale generated file: {OUT}")
        if not DIVMOD_CFG_OUT.exists() or DIVMOD_CFG_OUT.read_text() != division_cfg:
            raise SystemExit(f"stale generated file: {DIVMOD_CFG_OUT}")
        if not PIPELINE_CFG_OUT.exists() or PIPELINE_CFG_OUT.read_text() != pipeline_cfg:
            raise SystemExit(f"stale generated file: {PIPELINE_CFG_OUT}")
        return
    for path, contents in ((OUT, generated), (DIVMOD_CFG_OUT, division_cfg),
                           (PIPELINE_CFG_OUT, pipeline_cfg)):
        if not path.exists() or path.read_text() != contents:
            path.write_text(contents)


if __name__ == "__main__":
    main()
