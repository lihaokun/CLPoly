"""Compare mutable structured bindings with the same loop executed by C++."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from test_raw_cfg import emit, lower_to_mir

CMD = ["clang++", "-std=c++17", "-x", "c++", "-"]
CASES = [
    "v = 7; continue;",
    "v = 7; break;",
    "v = 7; if (k == 1) continue; if (k == 2) break; v = 9;",
    "if (k == 1) { v = 3; break; } v = 8;",
    "v = 6; while (k == 1) { v = 4; break; } if (k == 2) continue; v = 5;",
]


def loop(body):
    return "#include <map>\nvoid probe(std::map<int,int>& m) { for(auto& [k,v] : m) {" + body + "} }"


def parse(src):
    result = subprocess.run(CMD + ["-Xclang", "-ast-dump=json", "-Xclang",
                            "-ast-dump-filter=probe", "-fsyntax-only"],
                            input=src, text=True, capture_output=True, check=True)
    return json.loads(result.stdout)


def translate(src):
    return emit(lower_to_mir(parse(src), inline_checks=True))


def check_compound_index():
    from check_ub_inventory import obligations
    src = "#include <vector>\nvoid probe(std::vector<int>& a, unsigned long i) { a[i] += 1; }"
    checks = list(obligations(lower_to_mir(parse(src)), "mir"))
    if len(checks) != 1 or "h_in_bounds" not in checks[0]:
        raise AssertionError(checks)


def check_rejected():
    cases = [(loop(body), "mutable range-for writeback") for body in (
        "v = 7; if (k == 1) return;",
        "while (k == 1) { v = 7; return; }",
    )]
    for stmt in ("x.front() = 1;", "x.back() += 2;", "++x.front();", "x.pop_back();"):
        src = "#include <vector>\nvoid probe(std::vector<int>& x) {" + stmt + "}"
        cases.append((src, "pop_back" if "pop" in stmt else "front/back writeback"))
    cases.append(("#include <vector>\nvoid probe(std::vector<std::vector<int>>& x) "
                  "{ x.front().push_back(1); }", "front/back writeback"))
    cases.append(("#include <vector>\nvoid probe(std::vector<std::pair<int,int>>& x) "
                  "{ x.back().second = 1; }", "front/back writeback"))
    for src, reason in cases:
        try:
            code = translate(src)
        except ValueError as err:
            if reason not in str(err):
                raise
        else:
            raise AssertionError(f"accepted {src}: {code}")


def check(body, index, lean):
    src = loop(body)
    code = translate(src)
    if "DependentType" in code or "List.set" not in code:
        raise AssertionError(code)
    if not lean:
        return
    src += """
#include <cstdio>
int main() {
  for (int n=0; n<=5; ++n) {
    std::map<int,int> m;
    for (int k=0; k<n; ++k) m[k]=k;
    probe(m);
    for (auto [k,v] : m) std::printf("%d %d ", k, v);
    std::puts("");
  }
}
"""
    with tempfile.TemporaryDirectory() as d:
        exe = str(Path(d) / "probe")
        subprocess.run(CMD + ["-o", exe], input=src, text=True, check=True)
        rows = subprocess.check_output([exe], text=True).splitlines()
    if len(rows) != 6:
        raise AssertionError(rows)
    print(f"namespace Writeback{index}")
    print(code)
    for n, row in enumerate(rows):
        data = list(map(int, row.split()))
        expected = list(zip(data[::2], data[1::2]))
        print(f"#guard match probe_ir {[(k, k) for k in range(n)]} with")
        print(f"  | .ok m => m == {expected}")
        print("  | _ => false")
    print(f"end Writeback{index}")


if __name__ == "__main__":
    lean = sys.argv[1:] == ["--lean"]
    if lean:
        print("import CLPoly.Model\nimport CLPoly.CheckedOps\nset_option linter.unusedVariables false")
    check_rejected()
    check_compound_index()
    for i, case in enumerate(CASES):
        check(case, i, lean)
