# van Hoeij: Pass 8 to the existing Strict integer pipeline

Proof plan: expose the actual loop back edges from current Clang/Pass 8,
correct missing result and reference-output operations before interpreting
the CFG, use the existing width and precision measures, and compare the
resulting complete runs by induction. Leaf operations have the existing
raw arithmetic bindings. Compose the outer call with the existing integer
factorization theorem; do not change the L2 predicates.

The live source emission exposed missing ref-return handling for partition
validation, parameter selection, CLD truncation, and the non-null LLL norms
pointer. Those updates are now threaded through SSA; the initializer-list
constructor is also distinguished from the vector count constructor.
The two typed precision throws are lowered as overflow faults. The scoped
generator checks the current Clang/Pass 8 output against its accepted CFGs
before emitting the checked raw bodies; it does not read back the old
generated Strict programs.

The independent run includes diagonal initialization, the column loop,
heuristic/full precision computation, the Hensel retry loop and the
integer caller. Existing Hensel, CLD, LLL and partition arithmetic
bindings are reused. The public integer theorem now accepts this
source-derived run, with the same hypotheses and L2 conclusion.

Both Pass 8 regeneration checks passed. The changed translator passes
passed 13 parser and 8 call-site tests. Native C++, the scoped Pass 8
caller, and the existing Strict caller agreed on four inputs, including
an irreducible quartic and a product of two quadratics.
The generator reproduced its Lean output in an empty directory and
rejected mutations to the retry modulus, the returned LLL norms, and
the singleton return. The public Lean refinement and L1 pipeline built
against the new source-derived entry.
The full kernel axiom audit checked 366 theorems and found only the
standard Lean/Mathlib axioms.

On a fresh checkout, Apple Clang represented the singleton vector return
as an explicit polynomial copy into a `const value_type` element.
Pass 1 now recognizes that copy from the desugared AST types and the
constructor signature; other constructors still use the existing path.
The polynomial's terms and comparator are unchanged by the C++ copy,
and the accepted Pass 8 snapshot and Lean proof are unchanged.

## 度量

送审提交的最终审计覆盖 366 条定理。2026-12-16 补录 4 条公开定理、12 条 Hensel 辅助定理和 3 条 EDF 与选素数定理，共 385 条。
