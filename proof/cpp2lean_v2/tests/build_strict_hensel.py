"""Generate strict Hensel step, recursive traversal, and extraction."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from textwrap import indent

from build_pass8_corpus import AST_CACHE, emit_total_auxiliary_loop, lower_to_mir
from pass8_codegen import emit_mirfunc
from pass9_refine_gen import LoopTermination


OUT = (
    Path(__file__).resolve().parents[2] / "lean" / "CLPoly" / "Generated" /
    "StrictHensel.lean"
)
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


def generate_strict_hensel() -> str:
    prefix = r'''-- Auto-generated strict raw C++ control flow for `__hensel_step`.
import CLPoly.Model

set_option autoImplicit false
set_option maxHeartbeats 1600000

namespace Generated.StrictHensel

theorem explicitTargetIndexStep (index limit : Int32) (hlt : index < limit) :
    (index + 1).toInt = index.toInt + 1 := by
  rw [Int32.toInt_add]
  change (index.toInt + 1).bmod (2 ^ 32) = index.toInt + 1
  have hi := Int32.le_toInt index
  have hl := Int32.lt_iff_toInt_lt.mp hlt
  have hlimit := Int32.toInt_lt limit
  apply Int.bmod_eq_of_le <;> omega

'''
    target_loop = emit_total_auxiliary_loop(
        "__hensel_lift", "_loop___hensel_lift_upoly_0",
        LoopTermination(
            measure="(a_target.toInt - i_2.toInt).toNat",
            decreasing=(
                "\n  simp only [i_3, explicitTargetIndexStep i_2 a_target hmore]"
                "\n  have hlt := Int32.lt_iff_toInt_lt.mp hmore"
                "\n  omega"
            ),
            guard="(i_2 < a_target)",
            guard_name="hmore",
        ),
    )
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

/-- Exact lowering of the source coefficient loop implementing
`coefficient := fdiv_q(coefficient,m); coefficient := fdiv_r(coefficient,m)`
followed by the in-place zero compaction. -/
def divideCoeffs (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.map fun term => (term.fst, ZZ.fdiv_q term.snd term.snd m)

def divideThenReduceCoeffs (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.filterMap fun term =>
    let quotient := ZZ.fdiv_q term.snd term.snd m
    let coefficient := ZZ.fdiv_r quotient quotient m
    if coefficient != 0 then some (term.fst, coefficient) else none

/-- Exact total lowering shared by the four source range-for loops which
multiply every coefficient by `m`. -/
def scaleCoeffs (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.map fun term => (term.fst, term.snd * m)

/-- Exact total lowering of C++ `__upoly_mod_coeff`: floor remainder on every
coefficient followed by removal of zero terms. -/
def modCoeffOutput (f : SparsePolyZZ) (m : ZZ) : SparsePolyZZ :=
  f.filterMap fun term =>
    let coefficient := ZZ.fdiv_r term.snd term.snd m
    if coefficient != 0 then some (term.fst, coefficient) else none

def __upoly_mod_coeff_raw_ir (f : SparsePolyZZ) (m : ZZ) :
    RawExec SparsePolyZZ :=
  .ok (modCoeffOutput f m)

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

/-- The inner ordered merge implementing
`r -= coefficient * x^degreeShift * g`.  Each branch advances at least one
source iterator, so termination is structural on the two remaining suffixes. -/
def divmodMergeLoop (r g : SparsePolyZZ) (coefficient m : ZZ)
    (degreeShift rIndex gIndex : Nat) (result : SparsePolyZZ) :
    SparsePolyZZ :=
  if hmore : rIndex < r.size ∨ gIndex < g.size then
    if hgDone : gIndex ≥ g.size then
      let c := ZZ.fdiv_r r[rIndex]!.2 r[rIndex]!.2 m
      divmodMergeLoop r g coefficient m degreeShift (rIndex + 1) gIndex
        (pushNonzero result r[rIndex]!.1.deg c)
    else if hrDone : rIndex ≥ r.size then
      let degree := g[gIndex]!.1.deg + degreeShift
      let cRaw := m - ((coefficient * g[gIndex]!.2 % m) % m)
      let c := ZZ.fdiv_r cRaw cRaw m
      divmodMergeLoop r g coefficient m degreeShift rIndex (gIndex + 1)
        (pushNonzero result degree c)
    else
      let rDegree := r[rIndex]!.1.deg
      let gDegree := g[gIndex]!.1.deg + degreeShift
      if rDegree > gDegree then
        let c := ZZ.fdiv_r r[rIndex]!.2 r[rIndex]!.2 m
        divmodMergeLoop r g coefficient m degreeShift (rIndex + 1) gIndex
          (pushNonzero result rDegree c)
      else if rDegree < gDegree then
        let cRaw := m - ((coefficient * g[gIndex]!.2 % m) % m)
        let c := ZZ.fdiv_r cRaw cRaw m
        divmodMergeLoop r g coefficient m degreeShift rIndex (gIndex + 1)
          (pushNonzero result gDegree c)
      else
        let cRaw := r[rIndex]!.2 - coefficient * g[gIndex]!.2
        let c := ZZ.fdiv_r cRaw cRaw m
        divmodMergeLoop r g coefficient m degreeShift (rIndex + 1)
          (gIndex + 1) (pushNonzero result rDegree c)
  else result
termination_by (r.size - rIndex) + (g.size - gIndex)
decreasing_by all_goals simp_wf; omega

def divmodCoefficient (r : SparsePolyZZ) (inverse m : ZZ) : ZZ :=
  ZZ.fdiv_r (r[0]!.2 * inverse) (r[0]!.2 * inverse) m

def divmodRemainder (r g : SparsePolyZZ) (coefficient m : ZZ)
    (degreeShift : Nat) : SparsePolyZZ :=
  divmodMergeLoop r g coefficient m degreeShift 1 1 #[]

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

def divmodLoop (g : SparsePolyZZ) (inverse m : ZZ) {r q : SparsePolyZZ}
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
      else .error .arithmeticDomain

structure HenselStepRawOps where
  mul : SparsePolyZZ → SparsePolyZZ → RawExec SparsePolyZZ
  add : SparsePolyZZ → SparsePolyZZ → RawExec SparsePolyZZ
  sub : SparsePolyZZ → SparsePolyZZ → RawExec SparsePolyZZ
  divmodTermination : DivmodTermination

/-- First contiguous source phase of `__hensel_step`: correct `g` and `h`
from the factorization error, while leaving the Bezout coefficients intact. -/
def __hensel_step_factor_phase_raw_ir (ops : HenselStepRawOps)
    (node : HenselNode)
    (f : SparsePolyZZ) (m : ZZ) : RawExec HenselNode := do
  let m2 := m * m
  let gh ← ops.mul node.g node.h
  let difference ← ops.sub f gh
  let e := divideThenReduceCoeffs difference m
  let se ← ops.mul node.s e
  let qr ← __upoly_divmod_mod_raw_ir ops.divmodTermination se node.h m
  let te ← ops.mul node.t e
  let qg ← ops.mul qr.1 node.g
  let tauRaw ← ops.add te qg
  let tau ← __upoly_mod_coeff_raw_ir tauRaw m
  let gRaw ← ops.add node.g (scaleCoeffs tau m)
  let gNew ← __upoly_mod_coeff_raw_ir gRaw m2
  let hRaw ← ops.add node.h (scaleCoeffs qr.2 m)
  let hNew ← __upoly_mod_coeff_raw_ir hRaw m2
  return { node with g := gNew, h := hNew }

/-- Second contiguous source phase of `__hensel_step`: correct `s` and `t`
for the already-updated factor node. -/
def __hensel_step_bezout_phase_raw_ir (ops : HenselStepRawOps)
    (factorNode : HenselNode) (m : ZZ) : RawExec HenselNode := do
  let m2 := m * m
  let sg ← ops.mul factorNode.s factorNode.g
  let th ← ops.mul factorNode.t factorNode.h
  let one : SparsePolyZZ := #[(UMonomial.mk 0, 1)]
  let oneMinusSg ← ops.sub one sg
  let bezoutDifference ← ops.sub oneMinusSg th
  let ep := divideThenReduceCoeffs bezoutDifference m
  let sep ← ops.mul factorNode.s ep
  let qrBezout ← __upoly_divmod_mod_raw_ir ops.divmodTermination
    sep factorNode.h m
  let sRaw ← ops.add factorNode.s (scaleCoeffs qrBezout.2 m)
  let sNew ← __upoly_mod_coeff_raw_ir sRaw m2
  let tep ← ops.mul factorNode.t ep
  let qpg ← ops.mul qrBezout.1 factorNode.g
  let tau2Raw ← ops.add tep qpg
  let tau2 ← __upoly_mod_coeff_raw_ir tau2Raw m
  let tRaw ← ops.add factorNode.t (scaleCoeffs tau2 m)
  let tNew ← __upoly_mod_coeff_raw_ir tRaw m2
  return { factorNode with s := sNew, t := tNew }

/-- Strict sequential translation of C++ `__hensel_step`.  It neither calls
the L2 Hensel model nor manufactures an output when a raw operation fails.
The two binds above are only proof-visible boundaries between contiguous
source statement ranges; they preserve the exact source operation order. -/
def __hensel_step_raw_ir (ops : HenselStepRawOps) (node : HenselNode)
    (f : SparsePolyZZ) (m : ZZ) : RawExec HenselNode := do
  let factorNode ← __hensel_step_factor_phase_raw_ir ops node f m
  __hensel_step_bezout_phase_raw_ir ops factorNode m

end Generated.StrictHensel
'''


def generate_extract_factors() -> str:
    name = "__hensel_extract_factors"
    root = lower_to_mir(json.loads((AST_CACHE / f"{name}.json").read_text()))
    if root.aux_defs:
        raise ValueError("unexpected Pass 8 auxiliaries for Hensel extraction")
    entry = emit_mirfunc(root, func_instances={name: {root.instance_suffix}})
    # Inline the two emitted CFG continuations in their execution order.
    flow = re.fullmatch(
        rf"partial def {name}_upoly_ir \(nodes : Array HenselNode\) "
        r"\(idx : Int32\) \(factors : Array SparsePolyZZ\) : Array SparsePolyZZ :=\n"
        r"  let bb_6 := fun factors_6 =>\n    factors_6\n"
        r"  let bb_3 := fun node_1 nodes factors_3 =>\n(?P<right>.*?)"
        r"  -- require \(h_nonneg\): \(idx >= \(0 : Int32\)\)\n"
        r"  -- require \(h_in_bounds\): \(\(\(idx\).toInt64.toUInt64\) < \(Array.size nodes\)\)\n"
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
    root = lower_to_mir(json.loads((AST_CACHE / f"{name}.json").read_text()))
    if root.aux_defs:
        raise ValueError("unexpected Pass 8 auxiliaries for recursive Hensel lifting")
    emitted = emit_mirfunc(
        root, func_instances={name: {root.instance_suffix}, "__hensel_step": {"upoly"}},
    )
    statements = "\n".join(
        line for line in emitted.splitlines() if not line.lstrip().startswith("-- ")
    )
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


def replace_generated_block(source: str, start: str, end: str, body: str) -> str:
    before, begin_marker, rest = source.partition(start)
    _, end_marker, after = rest.partition(end)
    if not (begin_marker and end_marker):
        raise SystemExit(f"missing strict Hensel section: {start}")
    return before + body + after


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    validate_cpp_source()
    generated_core = generate_strict_hensel()
    namespace_end = "\nend Generated.StrictHensel\n"
    extension_marker = "\n/-- Finite topology certificate for the source Hensel tree traversal."
    if not generated_core.endswith(namespace_end):
        raise SystemExit("strict Hensel generator lost its namespace terminator")

    # Other Hensel entries still live in a legacy extension.
    existing = OUT.read_text()
    _, marker, extension = existing.partition(extension_marker)
    if not (marker and extension.endswith(namespace_end)):
        raise SystemExit(f"malformed strict Hensel extension: {OUT}")
    extension = replace_generated_block(
        extension, LIFT_START, LIFT_END, generate_recursive_lift(),
    )
    extension = replace_generated_block(
        extension, EXTRACT_START, EXTRACT_END, generate_extract_factors(),
    )
    generated = generated_core.removesuffix(namespace_end) + marker + extension
    if args.check:
        if existing != generated:
            raise SystemExit(f"stale generated file: {OUT}")
        return
    OUT.write_text(generated)


if __name__ == "__main__":
    main()
