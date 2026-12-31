# Hensel: Pass 8 → Strict → L2

## Proof plan

* For the four-argument sparse Zp EEA, select the overload by its Clang
  parameter types. Expose the Pass 8 loop continuation and division request,
  rather than using the generic `SparsePolyZp.extGcd` implementation.
  Check that the quotient and remainder reach the six state assignments
  in source order. Each successful division decreases the existing EEA
  remainder measure; the terminal continuation uses the same inverse and
  three normalized scales as the existing EEA refinement.
* For tree construction, preserve the two product loops, the selected Zp EEA
  call, all six writes, and the order of the two child calls. Relate the
  signed midpoint calculation to the natural-number interval splitter: the
  subtraction is nonnegative, the division truncates as natural division,
  and the final sum is at most the right endpoint. Each child interval
  is smaller than its parent. The existing tree proof establishes the
  topology and the Bézout/root invariants from the actual returned array.
* For the lifting entry, preserve target selection, adjustment of the first
  factor, construction of the root, quadratic lifting, extraction, and final
  modular normalization. The precision loop uses the existing
  `target + 1 - m` measure; `m ≥ 2` gives strict growth on each square.
  The existing entry refinement composes the returned intermediate arrays
  and modulus, not external witnesses for those values.
* The refinement domain has nonnegative target exponents. C++ happens to
  run zero iterations in the explicit target loop for a negative exponent;
  the scoped Pass 8 entry retains that behavior. The Strict entry rejects
  negative inputs as outside its contract, not as a source assertion.

## Implementation boundary

The [scoped lowering](../../proof/cpp2lean_v2/tests/lower_hensel_pipeline.py)
extracts current Clang ASTs, runs the existing passes, and fails on an
unexpected change to those executable CFGs. It selects the four-argument
Zp overload from the tree call's referenced declaration. Division,
normalization, checked lookups, signed indices and errors are interpreted
at explicit raw boundaries, with the existing termination evidence. The
legacy pure Corpus loses the overflow exception and dispatches the EEA
generically; neither is used by the published Hensel contract.

The [source/Strict equations](../../proof/lean/CLPoly/Refinement/HenselPass8Pipeline.lean)
cover EEA initialization, step and finite run, tree recursion and root,
the signed midpoint and factor-count check, and quadratic lifting and its
entry. The [public contracts](../../proof/lean/CLPoly/Refinement/Generated.lean)
compose these with the existing L2 GCD/Bézout, tree, and lift invariants.
The generated Strict tree now starts each node with the C++ zero aggregate;
it writes the leaf sentinel only along the source leaf branches.

The C++ midpoint uses `start + (end - start) / 2` to avoid signed overflow
for representable endpoints. The count check still uses the platform's
`INT_MAX` (as a Clang integer literal), without an unbound
`numeric_limits<int>::max()` call in the scoped CFG.

## Verification

The three generated Lean files reproduced byte-for-byte into an empty
output directory. Changing the midpoint or replacing precision squaring by
doubling was rejected by the scoped CFG check. The native Hensel suite
passed 45/45 cases. A five-factor C++/Lean comparison matched node indices
and ranges, all stored polynomials and Bézout coefficients, and the final
factor arrays and modulus at exponents `0, 1, 3, 5`. The scoped source
model also matched the native result at exponent `-3` (outside the L2
contract) and the factor-count comparison at `INT_MAX` and `INT_MAX + 1`.
The public refinement and L1 pipeline built successfully; the final audit
checked 357 theorems with only the standard Lean/Mathlib axioms.

## Follow-up: independent product and bound runs

Proof plan: retain the emitted guards, updates and recursive arguments.
Measure product and binomial loops by their remaining distance; incrementing
a signed index below its signed stop cannot overflow. Compare the resulting
runs by induction on that distance. For Newton iteration, compare the
integer and natural updates on nonnegative inputs and induct on the current
estimate, strictly decreasing on the source back edge. For the squared norm,
identify the indexed accumulation with the array fold, then compose the
three equalities at the actual target call. No L2 model changes.

The generated Pass 8 entry now invokes its own terminating tree, which
executes both generated product loops. The word-body equations fix the
signed guard, index read and increment on representable intervals. The
default precision branch likewise calls its own binomial, squared-norm
and integer Newton code. The [helper proofs](../../proof/lean/CLPoly/Refinement/HenselPass8Helpers.lean)
identify those results with the existing Strict arrays and bound; the
original Strict code and L2 models are unchanged by this follow-up.
The Newton seed proof also records when the Nat bit count agrees with
the source `size_t` addition and division.

The five-factor native comparison was repeated with the independent
source tree and source target calculation, including the default
Mignotte branch. The tree fields, factor arrays and final modulus still
match byte-for-byte.

## 度量

送审提交中，Hensel 回归通过 45 项。2026-12-16 新增 7 项运行时边界检查和 3 条编译期中点断言。
