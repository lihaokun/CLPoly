"""Exercise Lean's type pin and the axiom allowlist on isolated mutations."""
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "CLPoly/Refinement"
CHECKER = ROOT / "scripts/check_axiom_audit.py"


def sources():
    return [REF / "Pass8Requirements.lean", REF / "Pass8Packing.lean",
            *sorted(REF.glob("Pass8*Path.lean"))]


def path_inventory():
    """Flag edits for review. The type ascriptions and axiom reports are checked separately."""
    result = {}
    for path in sources():
        # The path modules use top-level def for predicates and theorem for proofs.
        # Keep definition bodies, including termination measures, independent of proof edits.
        blocks = re.split(r"(?m)(?=^(?:def|theorem|private theorem|end|namespace) |^/--)", path.read_text())
        definitions = "\n".join(b.rstrip() for b in blocks if b.startswith("def "))
        if definitions:
            result[path.stem] = sha256(definitions.encode()).hexdigest()
    for name in (
        "StrictDDF", "StrictSquarefreeZp", "StrictEDF", "StrictFactorZp",
        "StrictSelectPrime", "StrictVanHoeijEntry", "StrictVanHoeijRetry",
        "StrictHensel", "Pass8HenselDivmod", "Pass8HenselPipeline",
        "StrictGCD", "StrictGCDHGCD", "StrictHGCD", "StrictHGCDChecked",
        "StrictDivrem", "StrictEuclidGCD",
    ):
        path = ROOT / "CLPoly/Generated" / (name + ".lean")
        result[name] = sha256(path.read_bytes()).hexdigest()
    return result


class InventoryTests(unittest.TestCase):
    def test_path_inventory(self):
        reviewed = dict(line.split() for line in (ROOT / "scripts/pass8_paths.sha256").read_text().splitlines())
        self.maxDiff = None
        self.assertEqual(reviewed, path_inventory(), "Review affected paths and their generated drivers")

    def test_all_public_contracts(self):
        declared = [name for path in sources()
                    for name in re.findall(r"(?m)^theorem (\w+)", path.read_text())]
        pins = (REF / "Pass8RequirementTypes.lean").read_text()
        audit = (REF / "FinalAxiomAudit.lean").read_text()
        self.assertCountEqual(declared, re.findall(r"(?m)^  @(\w+)$", pins))
        self.assertCountEqual(declared, re.findall(
            r"(?m)^#print axioms Refinement\.Pass8Requirements\.(\w+)$", audit))


class AuditTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.probe = Path(tmp.name) / "Probe.lean"
        source = (REF / "Pass8Requirements.lean").read_text()
        types = (REF / "Pass8RequirementTypes.lean").read_text()
        self.prefix, rest = source.split("theorem makeMonicHead ", 1)
        self.decl = "theorem makeMonicHead " + rest.split(" := by", 1)[0]
        end = types.index("\n  @makeMonicHead") + len("\n  @makeMonicHead")
        self.pin = types[types.rindex("example :", 0, end):end]

    def compile_probe(self, extra, proof):
        self.probe.write_text(
            f"{self.prefix}\n{extra}\n{self.decl} := by exact {proof}\n"
            f"{self.pin}\n#print axioms Refinement.Pass8Requirements.makeMonicHead\n"
            "end Refinement.Pass8Requirements\n"
        )
        return subprocess.run(["lake", "env", "lean", str(self.probe)], cwd=ROOT,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    def test_section_hypothesis(self):
        result = self.compile_probe("variable (hidden : False)\ninclude hidden in", "hidden.elim")
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("Type mismatch", result.stdout)
        self.assertIn("False →", result.stdout)
        self.assertIn("makeMonicHead", result.stdout)

    def test_new_axiom(self):
        result = self.compile_probe("axiom unsafeAssumption : False", "unsafeAssumption.elim")
        self.assertEqual(result.returncode, 0, result.stdout)
        log = self.probe.with_suffix(".log")
        log.write_text(result.stdout)
        audit = subprocess.run([sys.executable, str(CHECKER), str(self.probe), str(log)],
                               cwd=ROOT, capture_output=True, text=True)
        self.assertEqual(audit.returncode, 1, audit.stdout + audit.stderr)
        self.assertIn("依赖非标准公理", audit.stdout)
        self.assertIn("unsafeAssumption", audit.stdout)


if __name__ == "__main__":
    unittest.main()
