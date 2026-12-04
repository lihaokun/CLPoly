# Strict C++ L1 → Lean L2 factorization refinement

This directory contains the kernel-checked refinement layer for CLPoly's two
public univariate factorization entries.  The shortest route to the final
result is:

| C++ entry | Generated strict L1 | Public final theorem | L2 conclusion |
|---|---|---|---|
| `__factor_Zp` | [`Generated/StrictFactorZp.lean`](../Generated/StrictFactorZp.lean) | [`__factor_Zp_raw_ir_refines_FactorZpCorrect`](Generated.lean) | `FactorZpCorrect` |
| `__factor_squarefree_primitive_ZZ` | [`Generated/StrictVanHoeijFactorZZ.lean`](../Generated/StrictVanHoeijFactorZZ.lean) | [`__factor_squarefree_primitive_ZZ_raw_ir_refines_FactorZZCorrect`](Generated.lean) | `FactorZZCorrect` |

Both public theorems are generated into [`Generated.lean`](Generated.lean).
[`Pipeline/L1.lean`](../Pipeline/L1.lean) re-exports the same strict programs;
it does not reconstruct the result from an L2 existence theorem.

## Executed stages

The `Zp` entry executes make-monic, squarefree factorization, DDF, EDF,
multiplicity attachment, RNG threading, and the final degree sort.

The `ZZ` entry executes prime enumeration and candidate validation, the full
`Zp` factorization path, multifactor Hensel lifting, and certificate-only
van Hoeij retry with a checked heuristic precision prefix. Recursive source loops are represented with structural or
well-founded recursion.  No fuel counter, `partial def`, semantic factor
oracle, or L2 fallback is part of the strict proof boundary.

The main implementation files are organized by responsibility:

- [`SquarefreeZp.lean`](SquarefreeZp.lean): verified raw SQF primitives;
- [`SquarefreeZpEntry.lean`](SquarefreeZpEntry.lean): equality with `sqfZp` for
  the Pass 8 entry and Yun bodies, with independently proved recursion evidence;
- [`DDF.lean`](DDF.lean) and [`EDF.lean`](EDF.lean): modular factor stages;
- [`Pass8SparseDivision.lean`](Pass8SparseDivision.lean): on canonical inputs
  with a monic divisor the Pass 8 sparse division binding takes its long-division
  branch, returns the mathematical quotient and remainder, and preserves the
  canonical quotient and remainder. DDF and EDF share that binding for their
  split quotients and execute the generated `__upoly_powmod` and `__upoly_mod`
  on their respective paths. DDF executes the complete Pass 8 entry. Its
  refinement proves that the generated fallback cannot be reached on valid
  states and identifies the result with the existing L2 `ddf`.
- [`DDFMod.lean`](DDFMod.lean): Hensel's five-argument VHC model and the
  Pass 8 reduction used by DDF return the same canonical remainder on that domain.
- The EDF entry refines the stateful [`EDFRun`](../Algorithm/EDF.lean), which
  follows both characteristic branches, rejected samples and the left-to-right
  RNG transition. Strict lowering starts from the Pass 8 EDF bodies, binds
  coefficient draws to the supplied `RandomEngine`, and adds loop and recursive
  descent evidence. `retryLoop_refines_source` checks that finite retry replay
  takes the generated attempt's continue/break edges and returns its exact
  advanced state. Finite retry evidence is an input to the strict entry.
  Verification of MT19937 and its probability distribution is explicitly out
  of scope: the verification boundary is the abstract bounded draw and its
  state transition, not termination for every stream.
- [`SelectPrime.lean`](SelectPrime.lean): the Pass 8 candidate filters, nested
  factor collection, and search transitions refine the existing selection
  contract. The search descends by remaining accepted trials and the prime
  enumeration rank. The Strict enumerator agrees with Pass 8 on successful
  calls and preserves the C++ exceptions that the legacy pure binding erases;
- [`Hensel.lean`](Hensel.lean): tree construction and quadratic lifting.
  [`HenselPass8Pipeline.lean`](HenselPass8Pipeline.lean) links the scoped
  Pass 8 EEA loop, tree entry and lifting entry to the Strict equations.
  [`HenselPass8Helpers.lean`](HenselPass8Helpers.lean) proves correspondence
  for both generated product loops and the full Mignotte bound calculation.
  The EEA uses the selected five-argument VHC binding, not the generic
  Corpus EEA fallback. The lifting contract requires a nonnegative precision
  exponent; the C++ and Strict behaviors for negative exponents differ and
  are outside it;
- [`Recombine.lean`](Recombine.lean): shared arithmetic, LLL, and legacy recombination contracts;
- [`VanHoeijEntryTotal.lean`](VanHoeijEntryTotal.lean) and [`VanHoeijRetryTotal.lean`](VanHoeijRetryTotal.lean): actual certified entry and retry success;
- [`FactorZp.lean`](FactorZp.lean): finite-field composition through the Pass 8
  entry and its three loops, including the constant branch. The source
  comparison lambda is used for a checked sorted permutation; the runtime
  caller cannot substitute an arbitrary sorter. Equal-degree tie order and
  the concrete RNG implementation are outside the contract;
- [`VanHoeijFactorZZ.lean`](VanHoeijFactorZZ.lean): integer composition proof.
  [`VanHoeijPass8Pipeline.lean`](VanHoeijPass8Pipeline.lean) connects the
  scoped Pass 8 outer, precision, retry, and recombination runs to the
  existing Strict theorem. The scoped CFG treats the verified arithmetic
  and LLL operations as explicit primitive call bindings.

## Trust and acceptance gates

The formal boundary is checked by:

```text
python3 proof/cpp2lean_v2/tests/check_verified_refinements.py
python3 proof/cpp2lean_v2/tests/check_strict_refinement_boundary.py
python3 proof/cpp2lean_v2/tests/check_b2b_strict_runtime_isolation.py
python3 proof/cpp2lean_v2/tests/build_strict_edf.py --check
python3 proof/cpp2lean_v2/tests/build_strict_factor_zp.py --check
python3 proof/cpp2lean_v2/tests/build_strict_select_prime.py --check
cd proof/lean && lake build
cd proof/lean && lake env lean CLPoly/Refinement/FinalAxiomAudit.lean
python3 proof/b2b/runner/runner.py proof/b2b/vectors
```

The axiom report for both final theorems contains only Lean/Mathlib's standard
`propext`, `Classical.choice`, and `Quot.sound`.  Executable B2B support lives
under `proof/lean/B2B`; an isolation check prevents its test-only erased proof
fields from entering `Generated`, `Refinement`, or `Pipeline`.

## C++ implementation issues exposed by refinement

The formalization was not merely a proof of an unchanged model.  Following
source-level obligations through the strict L1 semantics exposed the following
production C++ defects, all of which were corrected in C++, mirrored in the
generated Lean program, and covered by native or C++/Lean B2B regression tests:

- **Large-prime signed narrowing in DDF/EDF.**  Constructing `-1 mod p` as
  `(int64_t)(p - 1)` overflowed for primes above `2^63` and could make EDF fail
  to terminate.  The implementation now constructs the residue through the
  unsigned `Zp(p - 1, p)` path; large-prime factorization cases exercise the
  corrected branch.
- **Insufficient Karatsuba scratch storage.**  The unequal-length dense
  multiplication path allocated `6*n` words for a recursive routine whose
  verified workspace bound is `7*n`.  The production allocation and its HGCD
  caller accounting were increased to the proved bound.
- **Van-Hoeij lattice and completion certificate (2026-10-16).** The new
  controller uses modulus rows, safely retains the short-vector space, and
  accepts a complete validated partition regardless of its factor count.
  [Retry correctness](VanHoeijRetryCorrectness.lean) connects actual Hensel,
  lattice, and validation executions to product recovery and irreducibility,
  with source and recursive execution-readiness conditions explicit. The
  previous cardinality safety helper and its B2B fixture have been retired.
  Legacy `StrictFactorZZ` controller theorems remain historical dependencies
  of shared mathematical helpers; they are not evidence for the new path.
  [Actual retry totality](VanHoeijRetryTotal.lean) now constructs the checked
  prefix and pure retry success under explicit input precision bounds and the
  existing Hensel readiness contract. [Index width](VanHoeijIndexWidth.lean)
  connects the actual matrix dimension to the widened C++ container indices.
  Final B2B passed 3107/3107, native regression passed all 27 files and 406
  profiling assertions, and the proof audits passed. Three-version performance
  measurements retain baseline timeouts, small-input regressions, and host-load
  limitations; see the [acceptance record](../../../../docs/test-reports/vanhoeij-final-acceptance.md)
  and [source correspondence record](../../../../docs/test-reports/vanhoeij-source-correspondence.md).
- **Unchecked Hensel factor-count narrowing.**  A `size_t` factor count was
  converted to the signed indices used by the Hensel tree without first proving
  it was at most `INT_MAX`.  Both production entry points now reject an
  out-of-range count before conversion.  Boundary tests cover `INT_MAX`,
  `INT_MAX + 1`, and `UINT64_MAX`, and the Lean refinement derives the bound
  from successful execution rather than assuming it at prime selection.

The detailed records are in
[`formal-proof-ddf-edf.md`](../../../../docs/design/factorization/formal-proof-ddf-edf.md),
[`2026-08-08-strict-mul-lowering.md`](../../../../docs/devlog/2026-08-08-strict-mul-lowering.md),
[`2026-08-17-vanhoeij-coordinate-and-safety-fix-plan.md`](../../../../docs/devlog/2026-08-17-vanhoeij-coordinate-and-safety-fix-plan.md),
and
[`2026-08-17-hensel-factor-count-guard.md`](../../../docs/devlog/2026-08-17-hensel-factor-count-guard.md).
