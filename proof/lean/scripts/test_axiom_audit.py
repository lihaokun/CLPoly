"""Exercise the real audit entry point against small mutated reports."""
import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import check_axiom_audit as audit


class AuditTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.source = self.root / "FinalAxiomAudit.lean"
        self.output = self.root / "reports.txt"
        self.public = self.root / "Generated.lean"
        self.public.write_text("""namespace Refinement
/- theorem absent /- theorem inner -/ -/
-- theorem absent
@[simp] public theorem example1 : True := trivial
end Refinement
""")
        names = sorted(audit.REQUIRED | {"Refinement.example1"})
        self.source.write_text("".join(f"#print axioms {n}\n" for n in names))
        self.output.write_text("".join(f"'{n}' depends on axioms: [propext]\n" for n in names))

    def check(self, expected):
        log = io.StringIO()
        with patch.object(sys, "argv", ["audit", str(self.source), str(self.output)]), redirect_stdout(log):
            self.assertEqual(audit.main(), expected, log.getvalue())
        return log.getvalue()

    def test_modifiers(self):
        self.check(0)
        self.public.write_text(self.public.read_text() + "\n@[simp]\nprotected theorem extra : True := trivial\n")
        self.assertIn("Refinement.extra", self.check(1))

    def test_missing_bridge(self):
        original = self.source.read_text()
        for name in audit.REQUIRED:
            cmd = f"#print axioms {name}\n"
            self.source.write_text(original.replace(cmd, f"/-\n{cmd}-/\n"))
            self.assertIn(name, self.check(1))

    def test_report_boundaries(self):
        original = self.output.read_text()
        for body in ("depends on axioms: [propext]", "does not depend on any axioms"):
            line = f"'Refinement.example1' {body}"
            for mutation in ("prefix " + line, line + " suffix", line + " " + line):
                self.output.write_text(original + mutation + "\n")
                self.assertIn("格式", self.check(1))
            self.output.write_text(original + f"'Unlisted' {body}\n")
            self.assertIn("未列入", self.check(1))

    def test_multiline(self):
        self.output.write_text(self.output.read_text().replace(
            "[propext]", "[propext,\n Classical.choice,\n Quot.sound]"))
        self.check(0)

    def test_duplicate(self):
        original = self.output.read_text()
        self.output.write_text("'Refinement.example1' depends on axioms: [sorryAx]\n" + original)
        self.assertIn("sorryAx", self.check(1))
        self.output.write_text(original + "'Refinement.example1' does not depend on any axioms\n")
        self.assertIn("重复", self.check(1))


if __name__ == "__main__":
    unittest.main()
