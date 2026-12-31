#!/usr/bin/env python3
"""检查 `#print axioms` 审计输出只依赖 Lean/Mathlib 的标准公理。

用法：check_axiom_audit.py AUDIT.lean OUTPUT.txt

AUDIT.lean 中每条 `#print axioms NAME` 都必须在 OUTPUT.txt（`lake env lean AUDIT.lean`
的输出）里有对应报告，且依赖的公理只能是 propext / Classical.choice / Quot.sound。
出现 sorryAx、Lean.ofReduceBool（native_decide）等其他公理、缺少报告或有 error 时失败。
"""
import re
from pathlib import Path
import sys

ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

PRINT_RE = re.compile(r"^\s*#print\s+axioms\s+(\S+)", re.MULTILINE)
DEPENDS_RE = re.compile(r"^'([^'\n]+)' depends on axioms: \[([^\[\]]*)\][ \t]*$", re.MULTILINE)
NONE_RE = re.compile(r"^'([^'\n]+)' does not depend on any axioms[ \t]*$", re.MULTILINE)
# Lean 的错误消息格式："<file>:<line>:<col>: error: ..." 或行首 "error: ..."
ERROR_RE = re.compile(r"(^|:\s?)error:", re.MULTILINE)


# Keep critical bridges independently of both the audit file and its log.
REQUIRED = {
    "Refinement.Pass8Requirements." + theorem for theorem in (
        "packingShiftBounds", "ddfEntry", "factorEntry", "selectionCandidates",
        "henselEntry", "factorZZEntry", "gcdPathEntry",
    )
} | {
    "Refinement.Pass8Dispatch." + theorem for theorem in (
        "gcd_eq_dense", "gcd_eq_yun", "gcdEarly_refines", "publicGCD_eq",
        "gcd_zero_left", "gcd_eq_dense_public", "gcd_eq_yun_public",
        "quotient_eq_pairVecDivIR",
    )
} | {
    "Refinement.StrictDDF.sparseMod_refines_modByMonic",
    "Refinement.StrictDDF.strictModIR_matches_sparseMod",
    "Refinement.VanHoeijPass8Pipeline.concrete_lllFactorize_succeeds",
    "Refinement.VanHoeijPass8Pipeline.concreteFactorSquarefree_outcome",
    "Refinement.VanHoeijPass8Pipeline.concreteFactorSquarefree_correct_or_exit",
    "Refinement.StrictSelectPrime.loop_error_origin",
    "Refinement.StrictSelectPrime.selected_count_le",
    "Refinement.StrictSelectPrime.integerEntry_nonempty",
    "Refinement.StrictHensel.hensel_ready_witness",
    "Refinement.StrictEDF.fair_retry_nonempty",
    "Refinement.StrictEDF.edfTermination_nonempty",
    "Refinement.StrictDDF.rawMulWorkspaceProvider_nonempty",
    "Refinement.StrictDDF.strictMulIR_product_overflow",
    "Refinement.StrictDDF.oversized_singleton",
    "Refinement.StrictDDF.product_at_limit",
    "Refinement.StrictDDF.constructor_at_limit",
    "Refinement.StrictSelectPrime.candidateRuntimeProvider_nonempty",
    "Refinement.GCDWitness.nonzero_gcd_witness",
    "Refinement.GCDWitness.asymmetric_public_gcd_witness",
    "Refinement.GCDWitness.hgcd_base_witness",
    "Refinement.StrictHensel.ProductDegreesFit.signed",
    "Refinement.StrictHensel.Pass8Divmod.Visit.invariant",
    "Refinement.StrictHensel.Pass8Divmod.entryCalls",
    "Refinement.StrictHensel.Pass8Divmod.stepCalls",
} | {
    f"CheckedInt.{op}{width}_spec"
    for op in ("narrow", "add", "sub", "mul", "neg", "div", "rem")
    for width in (32, 64)
}


def lean_code(text: str) -> str:
    """Mask nested comments and strings. Preserve lines and token boundaries."""
    result = list(text)
    depth = 0
    i = 0
    while i < len(text):
        start = i
        if text.startswith("/-", i):
            depth += 1
            i += 2
        elif depth and text.startswith("-/", i):
            depth -= 1
            i += 2
        elif depth:
            i += 1
        elif text.startswith("--", i):
            i = text.find("\n", i)
            if i < 0:
                i = len(text)
        elif text[i] == '"':
            i += 1
            while i < len(text) and text[i] != '"':
                i += 2 if text[i] == "\\" else 1
            if i >= len(text):
                raise ValueError("unterminated string in Lean source")
            i += 1
        else:
            i += 1
            continue
        for k in range(start, i):
            if text[k] != "\n":
                result[k] = " "
    if depth:
        raise ValueError("unterminated Lean comment")
    return "".join(result)


def normalize(name: str) -> str:
    return name.replace("«", "").replace("»", "")


def main() -> int:
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    audit_path, output_path = sys.argv[1], sys.argv[2]
    with open(audit_path, encoding="utf-8") as f:
        audited = [normalize(n) for n in PRINT_RE.findall(lean_code(f.read()))]
    with open(output_path, encoding="utf-8") as f:
        output = f.read()

    problems = []
    if len(audited) != len(set(audited)):
        problems.append("重复的 #print axioms 声明")
    if Path(audit_path).name == "FinalAxiomAudit.lean":
        public_file = Path(audit_path).with_name("Generated.lean")
        for missing_name in sorted(REQUIRED - set(audited)):
            problems.append(f"漏审关键精化定理 {missing_name}")
        public = re.findall(r"\b(?:theorem|lemma)\s+([^\s({:\[]+)", lean_code(public_file.read_text()))
        if not public:
            problems.append(f"未找到公开精化定理 {public_file}")
        for theorem in public:
            name = "Refinement." + normalize(theorem)
            if name not in audited:
                problems.append(f"漏审公开精化定理 {name}")
    error_lines = [line for line in output.splitlines() if ERROR_RE.search(line)]
    if error_lines:
        problems.append("输出中有 error：\n" + "\n".join(error_lines)[:4000])

    reports = {}
    records = DEPENDS_RE.findall(output) + [(n, "") for n in NONE_RE.findall(output)]
    remaining = NONE_RE.sub("", DEPENDS_RE.sub("", output))
    if "depends on axioms" in remaining or "does not depend on any axioms" in remaining:
        problems.append("公理报告格式错误")
    for raw_name, axioms in records:
        name = normalize(raw_name)
        if name in reports:
            problems.append(f"重复的公理报告 {name}")
        reports.setdefault(name, set()).update(a.strip() for a in axioms.split(",") if a.strip())

    missing = [n for n in audited if n not in reports]
    if missing:
        problems.append(f"{len(missing)} 条 #print axioms 没有对应报告，例如：" + ", ".join(missing[:5]))
    for name in sorted(set(reports) - set(audited)):
        problems.append(f"未列入审计的公理报告 {name}")
    for name in reports:
        extra = reports.get(name, set()) - ALLOWED
        if extra:
            problems.append(f"{name} 依赖非标准公理：{', '.join(sorted(extra))}")

    if not audited:
        problems.append(f"{audit_path} 里没有 #print axioms")

    if problems:
        print(f"FAIL {audit_path}")
        for p in problems:
            print("  - " + p)
        return 1
    print(f"OK   {audit_path}: {len(audited)} 个定理，只依赖 {', '.join(sorted(ALLOWED))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
