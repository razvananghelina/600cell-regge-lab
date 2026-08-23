# Preregistered correction: finite-height product roundoff enclosure

Date: 2026-08-23

Status: **PREREGISTERED AFTER THE BLIND FAILURE AND BEFORE CONSTRUCTING A
CORRECTED PRODUCT ARCHIVE.**

The blind current-branch Jacobi run is preserved at commit `ae63101`.  Its
outcome was `CURRENT_JACOBI_VARIATIONAL_IDENTITY_FAILED`.  The failure was
exhaustively localized:

- the principal-function identities passed in all cells;
- the implicit and solved seam identities passed in all cells;
- the centered and normalized identities passed in all cells;
- all `168` twist, `84` seam and `84` centered-mass determinants excluded
  zero;
- all `126` schedule comparisons were `SCHEDULE_ROBUST`;
- only direct Flint product versus the previously committed binary64 product
  archive failed, in all `84` cells.

The old product routine formed a binary64 midpoint with `left @ right` and
propagated the input ball radii, but it did not add a bound for the rounding
performed by the binary64 matrix multiplication itself.  The stored product
radii are of order `1e-130`; after literal half-ULP re-enclosure, the observed
product discrepancies are of order `1e-10`.  Therefore the old product
archive is not a valid interval enclosure of its advertised mathematical
product.  This is a numerical-certificate defect, not evidence that a Regge
seam identity is false.

The standard `gamma_n = n*u/(1-n*u)` forward-error notation and
componentwise matrix-product bounds are described in Nicholas J. Higham,
*Accuracy and Stability of Numerical Algorithms*, second edition,
[DOI 10.1137/1.9780898718027](https://doi.org/10.1137/1.9780898718027).

## Frozen inputs

The correction consumes exactly the inputs frozen by the Jacobi protocol:

```text
gravity_600cell_finite_height_full_boundary_tangent.npz
  0c34f179821f9d0b74de4906051bbcb7149b4e79881410ea662241adc0aa19bf

gravity_600cell_finite_height_second_full_boundary_tangent.npz
  c80a1af93deddc9526c362a8a76eec5dfc4b8360440a1a69f73ca61a419aac9a
```

It uses the same four schedule pairs, seven sectors and three Richardson
levels: exactly `84` products.  It may not load a spatial operator or any
physical target.

## Frozen correction

For a product `C = L R` whose inner dimension is `k`, let `u=2^-53` and

```text
gamma = (64*k*u)/(1-64*k*u).
```

The factor `64` is fixed here before the correction archive is constructed.
It is a deliberately conservative operation-count allowance for conventional
IEEE-754 complex multiply-accumulate evaluation.  The complete hypothesis is:
finite normal binary64 inputs and outputs, round-to-nearest arithmetic, no
overflow or underflow, and at most `64*k` sequential real rounding operations
contributing to one complex output entry.  These conditions must be checked
or stated explicitly; this is not a BLAS-independent theorem without them.

With input midpoint/radius pairs `(L,rL)` and `(R,rR)`, retain the already
committed binary midpoint and define the corrected component radius

```text
rC = |L| rR + rL |R| + rL rR + gamma |L| |R|.
```

No observed residual enters this formula.  There is no tunable multiplier and
no second inflation if it fails.

## Independent reconciliation

For every cell:

1. re-enclose both input matrices as 80-decimal Flint complex balls, including
   their stored radii and a half-ULP in each binary component;
2. multiply those balls directly;
3. independently re-enclose the old binary product midpoint with `rC` plus a
   half-ULP;
4. require the difference to contain zero entrywise.

Record the minimum/maximum correction radii, the ratio to the old stored
radii and whether the uncorrected enclosure fails.  Store exactly

```text
4 pairs * 7 sectors * 3 levels * 2 fields = 168 arrays
```

in a deterministic correction NPZ.

Hostile controls:

- deleting the `gamma |L||R|` term must be detected by at least one resolved
  nonzero product residual;
- changing one committed product midpoint entry by `1e-3` under the unchanged
  corrected radius must be resolved nonzero.

## Frozen outcomes

- `PRODUCT_ROUNDOFF_CORRECTION_CONTROL_FAILED` for provenance, schema,
  arithmetic-hypothesis, output-cardinality or hostile-control failure;
- `PRODUCT_ROUNDOFF_CORRECTION_OPEN` if any corrected product does not overlap
  the direct Flint product;
- `PRODUCT_ROUNDOFF_CORRECTION_CERTIFIED` only if all `84` products overlap.

After the corrected artifact is committed, the Jacobi verifier may receive
only the correction archive as an amended product enclosure.  Its original
blind result and hashes remain preserved.  Every other Jacobi formula,
threshold, enumeration count and outcome rule remains unchanged.  A certified
roundoff correction cannot turn the structural spectra into a wave or physics
claim; it only repairs the invalid redundant product certificate.

## Classification

- missing binary-product rounding term: **DERIVED NUMERICAL DEFECT**;
- correction formula under the complete IEEE/operation-count hypotheses:
  **DERIVED NUMERICAL**;
- interpretation of the corrected Jacobi spectra: **OPEN** until the amended
  blind hierarchy is run;
- propagation, dispersion and effective speed: **OPEN**.
