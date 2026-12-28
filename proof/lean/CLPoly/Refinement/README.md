# Strict C++ L1 → Lean L2 factorization refinement

This directory contains the kernel-checked refinement layer for CLPoly's two
public univariate factorization entries.  The shortest route to the final
result is:

| C++ entry | Generated strict L1 | Public final theorem | L2 conclusion |
|---|---|---|---|
| `__factor_Zp` | [`Generated/StrictFactorZp.lean`](../Generated/StrictFactorZp.lean) | [`__factor_Zp_raw_ir_refines_FactorZpCorrect`](Generated.lean) | `FactorZpCorrect` |
| `__factor_squarefree_primitive_ZZ` | [`Pass8VanHoeijPipeline.lean`](../Generated/Pass8VanHoeijPipeline.lean) | [`__factor_squarefree_primitive_ZZ_raw_ir_refines_FactorZZCorrect`](Generated.lean) | `FactorZZCorrect` |

Both public theorems are generated into [`Generated.lean`](Generated.lean).
[`Pipeline/L1.lean`](../Pipeline/L1.lean) re-exports the same strict programs;
it does not reconstruct the result from an L2 existence theorem.

## Arithmetic coverage and open entry assumptions

[CheckedInt](../CheckedInt.lean) checks mathematical results before conversion
to signed machine words. [All-input specifications](CheckedArithmetic.lean)
cover Int32 and Int64 narrowing, addition, subtraction, multiplication,
negation, division and remainder. Every successful result has the exact
mathematical value. Division truncates toward zero. Both division and
remainder reject a zero divisor and the minimum word paired with negative
one. The scalar and general CFG emitters share these definitions.

For `__vanhoeij_next_precision`, the [Pass 8 specification](VanHoeijPass8Support.lean)
(`precisionStep_spec`) covers every pair of Int32 arguments, independently of
RNG termination and workspace assumptions. For precision below -1073741824 or
equal to 2147483647 it reports overflow. Otherwise it returns the exact maximum
or the saturated upper bound. [Retry success](VanHoeijRetryTotal.lean) uses
positive precision and the completeness test to exclude both errors.

The [powmod loop](../Generated/StrictDDF.lean) now uses the MIR branches,
phi inputs and recursive arguments. Both remainder and division use the value
of a Lean subtype with a proof of nonzero divisor. The positive guard supplies
the hypothesis for `int_natAbs_ediv_two_lt`. [DDF](DDF.lean) uses this loop
directly, and [EDF](EDF.lean) selects it via `strictPowmodIR`. This covers
two constant divisors, independently of the modulus and array obligations.

The explicit-target loop in [StrictHensel](../Generated/StrictHensel.lean)
and the full-precision loop in both [Strict](../Generated/StrictVanHoeijHeuristic.lean)
and [Pass 8](../Generated/Pass8VanHoeijPipeline.lean) carry a proof at each
signed increment. `CheckedInt.increment32` takes evidence that the counter
is below its maximum and returns a successor with an exact integer equation.
The Hensel loop uses the strict upper bound on the current index. Full precision
tests the current power first and reports overflow only when another iteration
is needed at the maximum. The previous feasibility requirement for success
still applies. The two full-precision definitions share a MIR lowering,
so equality alone cannot establish faithfulness to the C++ source.

Pass 5 tags signed arithmetic before SSA and verifies the operation inventory
against Clang. The [RawExec emitter](../../../cpp2lean_v2/passes/pass8_raw.py)
binds the results of these operations, calls and lifted lambdas in the
diagnostic aggregate. Short-circuit operands have their own binding scopes.
[CheckedOps](../CheckedOps.lean) checks array reads, updates and nonempty
accesses at evaluation time. An update returns a proof of unchanged length.
The diagnostic fault offset is the array index. Region zero is a diagnostic
identifier and does not describe the physical heap.

The [inventory](../../../cpp2lean_v2/tests/fixtures/ub-sites.txt) records each
translation route separately. The same source can therefore appear under
both `corpus` and `strict`. The 167 signed operations in Corpus include 166
runtime checks and a proved successor. The separate generators check
`__vanhoeij_next_target` using the controller's positive target and width
bound. The diagonal loop of `__vanhoeij_try_recombine` uses the source
count's Int32 bound to justify each successor. In the EDF sampler,
nonpositive degrees skip the loop without advancing the random engine.
[CheckedIndex](../CheckedIndex.lean) requires nonnegativity at both Int64
subtractions and proves their exact values. The Mignotte routine rejects
an empty polynomial. Its [binomial arithmetic](../CheckedBinomial.lean)
checks the symmetry difference, both successor uses, the multiplier and
division by two. The integer divisor requires a proof of positivity.
The [Newton iteration](HenselPass8Helpers.lean) takes proofs that the
input and current estimate are positive. When the estimate is one, the
quotient is at least one. Otherwise the estimate alone is at least two.
In either case halving their sum preserves positivity on the back edge.
The historical two-pass [controller](../Generated/StrictFactorZZ.lean)
also rejects out-of-range exponents and lengths before conversion. The
integer entry uses the retry controller below.
The [tree builder](Hensel/TreeBuild.lean) carries interval bounds and a
node budget through each child. The midpoint uses three checked Int32
operations. [Modular division](HenselPass8Divmod.lean) requires nonzero
moduli, live cursors and signed degree bounds on the actual open CFG steps.
[Prime selection](SelectPrime.lean) checks the negation before conversion to
UInt64 and uses dependent array reads and writes.
The twelve separate recombination helpers contribute 23 further signed
operations. [Column arithmetic](VanHoeijArithmetic.lean) bounds spiral
indices and group counters. The validation loop checks each addition to
the sum of degrees, including partial sums on rejected partitions.
The retained row count uses size_t throughout C++ and Nat in Lean.
The inventory now has 228 signed operation records. The inventory gate
rejects condition comments in generated Lean, even on a fixture refresh.
DDF, EDF and pth-root extraction propagate failed checks through RawExec.
[Word arithmetic](../Impl/StrictWordArithmetic.lean) requires nonzero moduli
and divisors. [Long division](../Impl/StrictDivremRefinement.lean) checks the
actual leading word, after the short-copy branch. The `reference` lines record previously detached conditions
for comparison. Their multiplicity can differ from the checks at operations.
[CI](../../../cpp2lean_v2/tests/check_ub_inventory.py) verifies the listing,
including the HIR and post-SSA operands. Clang extraction, type mapping and
translation remain trusted.

The Strict generators consume intermediate templates independently. These
carry non-executable condition markers. Whole-CFG adapters compare them,
including their operands and location, before any representation change.
Other adapters consume the markers at the relevant expression. The final
generated modules reject any leftover marker.
The inventory separates 68 diagnostic roots from 55 independent routes.
Of those 55, 40 contribute 303 MIR conditions including the two powmod
divisors. Each has a lowering index. For the twelve recombination helpers,
the [complete templates](../../../cpp2lean_v2/tests/fixtures/recombine)
include the nested lambda loops. The final section of the inventory tracks
74 remaining defaulting access tokens, including proof terms, along with
the declarations guarding the calls. For example, `lllStep` checks both
norm indices before the swap and `validatePartitionLoop` rejects empty
factors before the degree sort. These records detect changes. The kernel
checks the resulting programs and theorems. It does not check the Clang
frontend, template matching, or the correspondence of arbitrary C++ and
Lean control flow.

### Entry guarantees

The finite-field entry produces an actual successful run under the public
hypotheses. Its DDF and EDF calls use the generated operations directly.
[Candidate execution](SelectPrime.lean) now proves a successful skip or
factorization for **every** prime and RNG state on its domain, without
assuming a successful candidate or selection. The modular division theorem
represents the source iterators by natural
positions, with evidence at every access and increment. It needs no Int64
array length assumption. [Step calls](HenselPass8Calls.lean) and
[visits](HenselPass8Visits.lean) give both finite division runs at every node
reached from the Hensel entry, under its existing runtime readiness
hypothesis. This is the hypothesis supplied at each target by the integer
entry. Establishing that hypothesis from algebraic input alone is separate.

The public integer correctness statement assumes a successful return.
The separate [integer outcome theorem](IntegerEntrySafety.lean)
`concreteFactorSquarefree_outcome` does not. It requires a positive
leading coefficient and the existing retry success conditions for eligible
selections, including precision feasibility and Hensel runtime readiness.
It derives the factor count bound from the input degree. Either the actual
Pass 8 program succeeds, or a finite trace from the initial prime and RNG
ends at an explicit C++ prime iterator exception. The trace records a
successful candidate at every step, including the last. This distinguishes
an iterator exception from a translated check with the same fault code.

The combined `concreteFactorSquarefree_correct_or_exit` theorem gives
`FactorZZCorrect` on success and the iterator trace on failure. The main
integer theorem requests Hensel readiness only for a prime selection
returned by the same engine, provider, input, mode and initial RNG state.
That selection must satisfy `SelectionCorrect`, `SelectionPhysical` and
have at least two factors. The combined theorem also requires retry
feasibility for such selections.

### Provider non-vacuity

Only positive-degree non-leaves request an EDF retry trace.
[ProviderWitness](ProviderWitness.lean) constructs a single inhabited
natural-number state space and engine satisfying the real strict EDF
termination contract at every machine prime. For each non-leaf,
[EDFSplitExistence](EDFSplitExistence.lean) proves that a nonzero draw
of sufficiently small degree yields a proper factor, including in
characteristic two. [EDFFairEngine](EDFFairEngine.lean) proves that
the generated sampler reaches such a draw on a retry boundary from
any cursor if no earlier attempt succeeds. This deterministic stream
witnesses existence only. MT19937 termination and distribution remain open.

[DDF](DDF.lean) constructs four disjoint regions of the abstract heap.
For nonempty multiplication the two dense input lengths and the product
length $m+n-1$ must be strictly below $2^{63}$. The product and longer
operand are checked before allocation. Failure returns `.arithmeticOverflow`.
The standalone Hensel tree contract requires `TreeProductFits`, and the
lift invariant requires it after adjusting the first factor. Every partial
product divides the full product. At the integer entry the adjusted product
is the input reduced modulo the selected prime, so its degree bound follows
from the existing input bound. No new hypothesis is needed at either
factorization entry.

Together these constructions give a `CandidateRuntimeProvider` for the
same engine across primes. They establish consistency of the two reviewed
provider assumptions. They do not establish physical memory availability
or discharge the independent Hensel readiness and retry conditions above.
See the [proof outline](../../../../docs/fixes/cpp2lean-fix-provider-nonvacuity.md).

[IntegerEntryWitness](IntegerEntryWitness.lean) applies the public integer
theorem to $X^2+X+1$ using the fair engine and the first prime 2. It proves
the actual singleton result. Separately, `hensel_ready_witness` establishes
runtime readiness for $X^2+X$ with factors $X$ and $X+1$ modulo 7. At
exponent one the initial modulus exceeds the target 6, so this instance
covers tree construction and extraction without a squaring step.

[ProviderWitness](ProviderWitness.lean) constructs both GCD workspaces when
both lengths are at most 340 and the smaller length is below the Euclid
cutoff of 340. Only the selected order needs a ready workspace. The two
public dispatch theorems apply to $X^{339}$ and $X$ modulo 7. A separate
witness runs the checked HGCD base case with lengths $(340,2)$.

Recursive HGCD workspaces are indexed by the parent's split and middle
division. The base case requires no descendants. The general recursive
allocation and decrease hypotheses have no general construction here.
The legacy `YunRawGCDWorkspaceProvider` quantifies over all pairs, so
`strictSquarefreeZpIR_refines_sqfZp` may be vacuous. Neither is used to
justify the audited factorization entries. See the [scope and regression
cases](../../../../docs/fixes/cpp2lean-fix-round4.md).

The sparse-to-dense SQF entry and Hensel tree product lengths must be
strictly below $2^{63}$. [Hensel step](Hensel/Step.lean) requires a bound on the sum
of degrees as a precondition for each pair of terms in the intermediate products, including
the correction and Bézout phases, before collecting or cancelling terms.
The native constructors reject an unrepresentable length or product
degree with `std::overflow_error`.

The arithmetic scope covers the supported promoted Int32 and
Int64 built-ins. General shift semantics, overloaded arithmetic, arbitrary
pointer operations, and all native heap accesses remain outside this
claim. See the [review and reproducer](../../../../docs/fixes/cpp2lean-fix-ub-compensation.md).

The RawExec translator rejects built-in shifts, `pop_back`, unsupported
Float/UInt32 conversions to Int32, mutable range loops with early returns,
and assignment through `front()` or `back()`. The unbounded ZZ left shift
by a Nat has separate semantics. In the diagnostic path, loop condition
obligations belong to the condition block, including on back edges.
Short-circuit operators guard the obligations of unevaluated branches.

### Follow-up work outside the verified univariate path

- Extend checked operations to the remaining Wang/MTSHL uses of
  `Array.drop`, `take`, `eraseIdx'` and `ZZ.fdiv_*`.
- Migrate the seven remaining template generators to `CheckedEmitter`.
  Normalize or retire the five legacy absolute-path source checks for
  divrem, GCD, HGCD, multiplication and polynomial addition/subtraction.
- Track versioned coverage across translation stages in issue #1.
- Derive general `HenselLiftRuntimeReadiness` from algebraic preconditions.

## Executed stages

The `Zp` entry executes make-monic, squarefree factorization, DDF, EDF,
multiplicity attachment, RNG threading, and the final degree sort.

The `ZZ` entry executes prime enumeration and candidate validation,
make-monic, DDF and EDF on accepted candidates (skipping SQF), multifactor Hensel lifting, and certificate-only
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
- [`Pass8Dispatch.lean`](Pass8Dispatch.lean) proves equality of the actual sparse
  arrays returned by `polynomial_GCD` and the checked dense and Yun calls.
  [Pass8GCD.lean](Pass8GCD.lean) extends both equalities to canonical
  inputs including zero on either side. The public wrapper handles empty
  inputs before obtaining a workspace. A nonempty survivor executes the
  generated inverse and the sparse monic loop. Two nonempty operands
  require valid workspaces and dense lengths strictly below $2^{63}$.
  The zero-left theorem applies directly to the DDF and EDF binding.
  The factorization proofs still use the sparse binding at individual
  call sites and do not construct the dense workspaces there. For a nonempty
  monic divisor of the dividend, the generated four-argument quotient equals
  `pairVecDivIR` under the preinverse configuration. These are conditional
  execution equalities. The public SQF, EDF and FactorZp contracts do not
  request an allocator for every possible input pair.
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
- [`Hensel.lean`](Hensel.lean) re-exports the full `Refinement.StrictHensel`
  interface. For a narrower import, choose a module from the
  [Hensel proof dependencies](#hensel-proof-dependencies).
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
  existing Strict theorem. [`VanHoeijPass8Support.lean`](VanHoeijPass8Support.lean)
  proves the erased `Evidence` instance for the generated program. It supplies
  the matrix identity, count conversion, initial precision, lift count and
  decreasing retry measure. [`VanHoeijPass8Total.lean`](VanHoeijPass8Total.lean)
  proves that the generated `lllFactorize` succeeds and returns correct factors
  under the same representability, selection and runtime readiness hypotheses
  as the concrete Strict retry theorem.

## Hensel proof dependencies

Existing callers can keep `import CLPoly.Refinement.Hensel`. The two main
branches meet when the proof relates the builder's certificates to the
lifted factors. Each row lists only dependencies inside the Hensel directory.

| Module | Depends on | Proofs |
|---|---|---|
| [Basic](Hensel/Basic.lean) | — | Modular decoding, shared node, array and tree invariants |
| [ModularDivision](Hensel/ModularDivision.lean) | Basic | Integer arithmetic, reduction and modular long division |
| [Step](Hensel/Step.lean) | ModularDivision | Factor and Bézout corrections for a quadratic step |
| [Lift](Hensel/Lift.lean) | Step | Recursive lifting, precision loop and extraction |
| [Normalize](Hensel/Normalize.lean) | Step | First-factor adjustment, target precision and final normalization |
| [DivmodVHC](Hensel/DivmodVHC.lean) | — | Five-argument sparse division over the prime field, also used by [DDFMod](DDFMod.lean) |
| [EEA](Hensel/EEA.lean) | DivmodVHC | Extended Euclidean algorithm and monic gcd |
| [Tree](Hensel/Tree.lean) | Basic, EEA | Topology, node operations and build certificates |
| [TreeBuild](Hensel/TreeBuild.lean) | Tree, Lift | Certificate preservation and recursive construction |
| [Entry](Hensel/Entry.lean) | TreeBuild, Normalize | Contract of the complete lifting entry |

Build an individual module from `proof/lean` with, for example,
`lake build CLPoly.Refinement.Hensel.Lift`. To check the public import, run
`lake build CLPoly.Refinement.Hensel`.

## Trust and acceptance gates

### Verification scope

| Kernel-checked statements | Trusted or open source bindings | Explicit exclusions |
|---|---|---|
| SQF, DDF and EDF, including the dense GCD, Yun GCD output and exact four-argument monic quotient equalities | The sparse bindings in Model.lean are related to physical calls on the domains listed above. | No unconditional heap allocation or allocator proof |
| Word arithmetic and modular multiplication | `DensePreinvConfigured` identifies the reciprocal, and `RawMulWorkspaceProvider` supplies multiplication storage. | C++ memory management |
| Candidate prime selection over squarefree inputs | `CandidateRuntimeProvider` supplies the per-prime executions of make-monic, DDF and EDF. | No additional SQF call at this entry |
| Modular exponentiation | Pass 8 emits the actual MIR loop with a proof of decrease. Its arithmetic calls use the sparse model. | No independent verification of the translator |
| Stateful EDF with a finite retry trace and a bounded sample contract | Trusted Boundary: bounded draws and state transitions | MT19937 implementation, distribution and termination for arbitrary streams |
| Canonical arithmetic and the monic remainder bridge in DDFMod | Open / Trusted Boundary: sparse pair_vec_multiplies in basic_polynomial.hh and the five-argument pair_vec_div in basic.hh | Native heap traversal and the non-monic internal division path |
| Hensel tree, lift and open Pass8Divmod | Under HenselLiftRuntimeReadiness, entryCalls proves agreement for both divisions at every reachable node. | The step theorem uses StrictHensel and the same runtime assumptions. |
| Pass 8 van Hoeij retry, Hensel lift, Mignotte bound and conditional success | CLD, LLL and partition validation use the StrictVanHoeij templates. | The translator and the C++ standard library as a whole |

The extended GCD entry requires both input arrays to be nonempty. The
right input hypothesis follows the same assertion as the left input in
[polynomial_gcd.hh](../../../../clpoly/polynomial_gcd.hh#L719).

[Corpus.lean](../Generated/Corpus.lean) is the diagnostic aggregate for all
68 translation roots. CI checks byte-for-byte regeneration. Lean compiles
it separately. The [prelude](../../../cpp2lean_v2/tests/fixtures/corpus_prelude.lean.in)
connects it to the Hensel and van Hoeij runtime interfaces. The aggregate
contains partial recursion and propagates translated failures through `RawExec`.
Its compilation does not establish termination or C++ equivalence. The
checked Strict modules have separate regeneration checks and do not import it.
The Strict EDF entry rejects a zero distribution bound with
`RawFault.arithmeticDomain` before it can advance the engine.

The formal boundary is checked by the following commands from the repository root.

```text
python3 proof/cpp2lean_v2/scripts/survey_ast.py --strict --refresh
python3 proof/cpp2lean_v2/tests/check_corpus_reproducible.py
(cd proof/lean && lake build CLPoly.Generated.Corpus)
python3 proof/cpp2lean_v2/tests/test_pass8_emit_basics.py
python3 proof/cpp2lean_v2/tests/test_pass8_cfg.py
python3 proof/cpp2lean_v2/tests/test_pass8_review.py
python3 proof/cpp2lean_v2/tests/build_strict_squarefree.py --check
python3 proof/cpp2lean_v2/tests/build_strict_ddf.py --check
python3 proof/cpp2lean_v2/tests/build_strict_hensel.py --check
python3 proof/cpp2lean_v2/tests/build_pass8_vanhoeij_pipeline.py --check
python3 proof/cpp2lean_v2/tests/check_ub_inventory.py
python3 proof/cpp2lean_v2/tests/check_verified_refinements.py
python3 proof/cpp2lean_v2/tests/check_strict_refinement_boundary.py
python3 proof/cpp2lean_v2/tests/check_b2b_strict_runtime_isolation.py
python3 proof/cpp2lean_v2/tests/build_strict_edf.py --check
python3 proof/cpp2lean_v2/tests/build_strict_factor_zp.py --check
python3 proof/cpp2lean_v2/tests/build_strict_select_prime.py --check
(
  set -e
  cd proof/lean
  lake build
  lake build CLPoly.Refinement.FinalAxiomAudit CLPoly.Refinement.VanHoeijRetryAudit \
    CLPoly.Refinement.VanHoeijSeparationAudit B2B.Driver
  python3 scripts/test_axiom_audit.py
  report=$(mktemp)
  for audit in FinalAxiomAudit VanHoeijRetryAudit VanHoeijSeparationAudit; do
    file="CLPoly/Refinement/$audit.lean"
    lake env lean "$file" > "$report"
    python3 scripts/check_axiom_audit.py "$file" "$report"
  done
)
make -C proof/b2b cpp_driver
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
  Final B2B passed 3310/3310, native regression passed all 27 files and 406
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
