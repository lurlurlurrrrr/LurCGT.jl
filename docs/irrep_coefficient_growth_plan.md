# Apply the get_mwstate approach to get_irep_frommw

Status: implemented. Highest-weight extraction now follows `get_mwstate`'s
whole-multiplet projection and integer-factor cancellation. Completed preceding
irreps are also normalized and saved for reuse. Validation results are below.

## Implementation

The old extractor projected standard-basis candidates against a list of
orthogonal vectors. After constructing each component, it orthogonalized every
embedded descendant column and added those auxiliary vectors to the list.
This introduced unnecessary integer growth and required dense ambient metrics.

[`get_irep_frommw`](../src/irep.jl) now keeps the original embedded component
blocks returned by `_irep_component`. Its `_irep_mwstate` helper follows
[`get_mwstate`](../src/clebsch.jl):

| `get_mwstate` mechanism | Irrep extraction implementation |
| --- | --- |
| Previously accepted multiplet columns | Per-weight lists of original embedded basis matrices `B` |
| Normalized inverse Gram matrix and its factor | `rep.inv_innerprod[w]` from each completed component |
| Per-copy highest-weight norm | The original embedding's squared norm `h`, computed with `BigInt` |
| Product metric column for the candidate | Shared `apply_metric` logic, with an overload accepting factor metric dictionaries |
| Reduced inverse-metric/overlap product | The existing `prodNcfac`, unchanged, including its numerator-one assertions |
| Integer residual with a shared denominator | Cancellation of the gcd shared by the residual numerator and denominator after each block subtraction |
| Primitive accepted highest-weight state | Final `divcfac`, preserving the extractor's existing sign and candidate order |

For an embedded block `B`, product metric `M`, normalized component metric `G`,
and highest-weight squared norm `h`,

```text
B' * M * B = h * G
P_B(e) = B * (G^-1 / h) * (B' * M * e)
v = e - sum(P_B(e))
```

All overlaps use the original standard-basis candidate `e`. Distinct accepted
multiplets are mutually metric-orthogonal; columns within a multiplet need not
be. The inverse Gram matrix handles their internal overlaps. The accumulated
residual keeps its denominator until projection finishes, so cancelling a factor
never changes its scale relative to later projection terms.

Only dominant weights can start a new irrep. The search therefore skips
non-dominant weights, and the existing dominant-weight inverse metrics suffice.
No all-weight inverse-metric extension is needed. Accepted dimensions are
counted by block-column counts, and embedded blocks are released once their
weight has been processed. All containers have concrete element types; no new
structs or public keywords were introduced.

## Canonical construction and caching

`_irep_component` remains unchanged. It constructs descendants in the fixed
Demazure divided-power basis, determines lowering coordinates, divides every
Gram block by the highest-weight squared norm, and constructs inverse metrics.
The normalized highest-weight metric is therefore one.

Each component preceding the requested highest weight is saved only after this
construction completes. `_save_incidental_irep` preserves an existing cache entry
and requires exact agreement with it through `same_irep_fields`. Missing entries
are saved through the existing SQLite/memory-cache API. The requested component
continues to be saved by its caller, as before. Embedding matrices and norms
remain local to extraction: different copies can share the same canonical irrep
while having different embedding data.

`validate_fundamental_ireps` now independently reconstructs each collected
nonfundamental candidate as the maximal component of its canonical split. It
bypasses the candidate's target cache lookup, so saving incidental components
cannot turn validation into a comparison with the cached candidate itself.

The maximal-component fast path, copy selection, optional collections, basis
ordering, and normalization conventions are preserved. The cache namespace is
unchanged because the canonical mathematical fields and embeddings agree with
the previous construction in the comparisons below.

## Scope

This removes auxiliary descendant orthogonalization; it does not change the
canonical basis or independently rescale descendant columns. Ordinary
nonfundamental `getNsave_irep` requests use a maximal-component fast path, so
they benefit through dependencies or newly available incidental cache entries,
not through a different maximal-component algorithm.

`get_multiplet`/`get_wspace!` cannot construct an unknown irrep because they need
its lowering matrices in advance. They are not substituted for `_irep_component`.
The existing `prodNcfac` assumptions are retained as requested. Smaller temporary
integers are not a guarantee against fixed-width overflow elsewhere.

The candidate scan remains sequential. Independent weight blocks are stored
separately, leaving room for parallel block work without shared column counters;
parallel execution is outside this change.

## Validation

The existing [recipe tests](../test/cases/test_crystal_recipes.jl) cover repeated
SU(3) adjoint copies, fundamental bootstrap for Sp(4), Sp(6), and SO(8), E6/E7
construction, exact division, invalid targets/copies, and canonical persistence.
The cold SO(8) adjoint case now additionally verifies that its preceding
35-dimensional component is saved, has unit highest-weight norm, matches an
independent maximal-component construction, is reused without replacement, and
survives memory-cache eviction and SQLite reload. These 52 assertions pass.

A temporary comparison harness retains the previous extractor and compares
serialized highest-weight vectors and every embedded basis block, as well as
all canonical `Irep` fields and repeated copies. It also measures pre-gcd
residual bit lengths and warmed allocations using isolated temporary databases.
No profiling state or duplicate reference extractor was added to the library.

All 35 comparison assertions pass: SU(3) adjoint-square extraction to the
adjoint (both copies), singlet, and maximal component; Sp(4)/Sp(6) vector-square
extraction; SO(8) vector-square adjoint extraction; SU(2) `(6,) × (4,) → (2,)`;
and SU(3) repeated-adjoint extraction with Int128. Final embedded, metric, and
lowering coefficient bit lengths agree. `@inferred` and `@code_warntype` confirm
that `_irep_mwstate` returns `Vector{BigInt}` with concrete numerical locals.

Representative warmed measurements (decimal MB; one sample per case):

| Extraction | Peak pre-gcd residual bits, old → new | Allocated MB, old → new | Elapsed ms, old → new |
| --- | --- | --- | --- |
| SU(3) adjoint square → adjoint copies | 11 → 6 | 5.90 → 2.63 | 6.21 → 2.99 |
| SU(3) adjoint square → singlet | 14 → 9 | 6.40 → 2.77 | 5.41 → 3.13 |
| Sp(6) vector square → `(0,1,0)` | 3 → 1 | 1.94 → 1.51 | 2.62 → 1.84 |
| SO(8) vector square → adjoint | 6 → 1 | 4.14 → 3.13 | 3.94 → 2.94 |
| SU(2) `(6,) × (4,) → (2,)` | 22 → 11 | 1.73 → 0.96 | 2.38 → 1.54 |

The maximal-component control remains effectively unchanged (1.107 MB in both
implementations). Measurements include incidental-cache lookups in the new
extractor after warmup, but exclude first-time SQLite writes. Timing is indicative,
not a statistical benchmark; peak process memory and large exceptional-product
performance were not measured.

The direct SU(3) adjoint-square decomposition check passes 284 assertions for
`B' M B = h G`, unit highest-weight metrics, orthogonality between distinct
copies/components, and every product-to-component lowering relation. CGT
generation for SU(2) and SU(3), with lowering-vanishing checks enabled, also
passes using the shared metric-column helper.

The required command `julia --project=Telum Telum/test/dmrg_runtests.jl` passes
all six assertions with isolated writable depot/cache directories. Final energies:

- Nkeep=20: `-82.37493703992078` (reference `-82.37493703992092`).
- Nkeep=50: `-82.39703156828028` (reference `-82.39703156828021`).

`git diff --check` passes. No documentation build was run.
