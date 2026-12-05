# Reusing exact left inverses for weight-space coefficients

## Proposed method

For each weight `w`, let `B_w` be the matrix whose columns are the constructed
basis vectors in `weight_basis_dict[w]`. If it has shape `m × n`, its columns
are independent and `m ≥ n`. Compute an exact left inverse `L_w` of shape
`n × m` once, satisfying

```math
L_w B_w = I_n.
```

Every new vector `v` in this weight space has the form `v = B_w c`. Its
coefficients are then obtained directly by

```math
c = L_w v.
```

This is a good fit for the lowering-operator construction, which repeatedly
expresses new vectors in the same target weight-space basis. It moves the
elimination work into a single preparation step per weight. The expected
benefit depends on the number of vectors using each basis and must be measured.

## Construct the left inverse exactly

Use Nemo/FLINT exact arithmetic. One construction is to solve the matrix
equation `B_w' * L_w' = I_n` over the rationals. This produces a left inverse
when the basis has full column rank. Reject a rank-deficient basis rather
than continuing with ambiguous coordinates.

A compact construction selects `n` independent rows of `B_w`. Let `P_w` be
the row-selection operator and let `C_w = P_w * B_w` be the resulting
invertible `n × n` matrix. Then

```math
L_w = C_w^{-1} P_w, \qquad c = C_w^{-1} v[\mathrm{rows}_w].
```

Store the selected row indices and the exact inverse of `C_w`. This represents
the left inverse without allocating its zero columns. Select independent rows
once per weight using exact rank-revealing elimination. Keep basis columns in
their original order so the resulting coefficients retain the established
basis ordering.

Prefer this compact representation when the ambient dimension `m` is large.
The measured basis sparsity of 0.75–0.9 does not guarantee a sparse inverse,
so measure inverse density and storage as well as basis sparsity.

## Integer numerator and denominator storage

For integer bases, represent the inverse of `C_w` by an integer matrix `N_w`
and a positive common denominator `d_w`, satisfying

```math
N_w C_w = d_w I_n.
```

For each input, compute `numerators = N_w * v[rows_w]`, verify exact
entrywise divisibility by `d_w`, and divide to obtain the coefficients.
Convert back to the original scalar type with checked conversion. Use
arbitrary-precision integer arithmetic for intermediate values to avoid
fixed-width overflow.

This retains the integral-coefficient requirement while amortizing rational
inverse construction over all inputs using the basis. Ordinary vectors,
matrices, and concrete tuples are sufficient for storage.

## Integration and lifetime

Prepare the inverse data after all columns of each `weight_basis_dict[w]`
have been filled and before constructing the lowering-operator matrices.
Keep the data local to this irrep construction and reuse it for every
`v_new` whose `lowered_w` is `w`.

Pass the prepared data into the coefficient calculation instead of solving
against `nweight_basis` on every call. Retain the zero-vector shortcut and
preserve the input vector and basis. Release the prepared data with the local
weight bases when construction finishes.

Each solve uses read-only inverse data and independent output storage. This
allows later parallel execution across input vectors without shared mutable
coefficient buffers.

## Exactness and validation

A left inverse recovers coordinates correctly for vectors in the column span
of the basis. For an arbitrary vector outside that span, multiplication still
returns a coefficient vector. Exact divisibility alone cannot establish span
membership.

Validate the prepared inverse identity exactly. During validation, also check
`B_w * coeffs == v_new` for the lowering-generated inputs. If the coefficient
API must reject arbitrary out-of-span inputs, retain this exact reconstruction
check in that API. Document the span precondition for any internal path that
omits it based on the lowering-operator invariant.

Check reconstruction, integral coefficients, original column ordering, and
preservation of inputs. Inspect return-type stability and follow the
repository's applicable test policy when implementing the change.

## Performance evaluation

Compare the current direct Nemo solve against preparation plus repeated
left-inverse multiplication on actual weight spaces. Include preparation and
conversion costs in total timings. Record matrix dimensions, number of input
vectors per basis, allocations, inverse storage, and intermediate integer bit
lengths.

The inverse may become dense and have large numerators or denominators.
Weights used only a few times may not amortize its construction. Use these
measurements to assess the method before adding further caching or dispatch
choices. This document is a plan; performance gains have not been measured.
