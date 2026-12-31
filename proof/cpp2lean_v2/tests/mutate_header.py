"""Recompile the project translation unit against one modified C++ definition."""
from pathlib import Path
import tempfile
from unittest.mock import patch

from lower_hensel_pipeline import HEADERS
import survey_ast


def mutated_ast(filename, signature, name, old, new):
    source = (HEADERS / filename).read_text()
    start = source.index(signature)
    end = source.index("\n    }", start) + len("\n    }")
    body = source[start:end]
    if body.count(old) != 1:
        raise ValueError(f"{name}: mutation anchor changed")
    with tempfile.TemporaryDirectory() as tmp:
        # Supply the same translation unit with one overridden header.
        header = Path(tmp) / "clpoly" / filename
        header.parent.mkdir()
        header.write_text(source[:start] + body.replace(old, new) + source[end:])
        with patch.object(survey_ast, "PROJECT_ROOT", Path(tmp)), patch.object(
            survey_ast, "SYS_INCLUDES",
            [f"-I{HEADERS.parent}", *survey_ast.SYS_INCLUDES],
        ):
            ast = survey_ast.dump_ast_json(name, overload=lambda _: True)
        if Path(ast["loc"]["file"]).resolve() != header.resolve():
            raise ValueError("test did not compile the modified header")
        return ast
