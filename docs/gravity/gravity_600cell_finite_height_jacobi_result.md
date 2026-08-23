# Result: the current finite-height Jacobi operator is certified

Date: 2026-08-23

## Verdict

Under the complete frozen hypotheses below, the accepted first two
finite-height branch-B tangent maps determine a regular, target-free
three-slice Jacobi recurrence on the complete unreduced `720`-position edge
carrier:

```text
Kminus q[j-1] + Kzero q[j] + Kplus q[j+1] = 0.
```

The final targeted verifier returned

```text
CURRENT_BRANCH_JACOBI_CERTIFIED
12/12 PASS
84/84 Jacobi cells reconstructed
126/126 primary schedule comparisons SCHEDULE_ROBUST.
```

This is **DERIVED COMPUTATIONAL** as a finite action-derived recurrence.  It
is not yet a wave equation, a graviton, a physical constraint reduction or a
value of `c`.

## Complete hypotheses

The result is conditional on:

1. the fixed regular 600-cell and all `720` logarithmic signed-squared
   boundary-edge coordinates;
2. the accepted finite-height branch B at `v=3/2` and its first two
   positive-height slabs;
3. conserved homogeneous total dust and the frozen zero-`Lambda` Lorentzian
   Regge action with boundary term;
4. the literal spatial-edge identification certified by the two complete
   tangent verifiers;
5. the seven frozen minimal sectors with irrep dimensions
   `(3,2,2,2,1,1,1)` and position dimensions
   `(90,60,60,60,30,30,30)`;
6. all four `(even,even)`, `(even,odd)`, `(odd,even)`, `(odd,odd)` schedule
   pairs and all three `K01,K12,K23` derivative levels;
7. componentwise Flint re-enclosure of binary data at `80` decimal digits;
8. the separately certified binary-product roundoff correction;
9. no exact constraint quotient, independent dust perturbation, proper-time
   normalization, continuum refinement or physical mode label.

## Provenance and the preserved failure

| stage | commit |
|---|---:|
| current-branch prior-art gate | `fc52227` |
| blind Jacobi protocol | `c82274a` |
| implementation committed before first run | `5db166b` |
| preserved blind reconciliation failure | `ae63101` |
| roundoff-correction protocol | `19d5b28` |
| correction implementation | `ebc9868` |
| serialization-only fix | `0256958` |
| certified correction artifact | `21cbc6c` |
| amended Jacobi input committed before rerun | `b17acec` |
| final certified Jacobi artifact | `f80c86f` |

The first blind run did not pass.  It produced
`CURRENT_JACOBI_VARIATIONAL_IDENTITY_FAILED`, and that result remains
recoverable at commit `ae63101`.  The failure was not discarded or silently
rerun.

All principal, seam, centered and normalized identities passed.  Only the
comparison with the old committed binary product archive failed in all `84`
cells.  The old product routine propagated input radii of order `1e-130` but
did not include the rounding error of its binary64 matrix multiplication;
literal re-enclosure exposed discrepancies of order `1e-10`.

The separately preregistered correction used one frozen conservative
`gamma_(64 k)` bound, with no residual-dependent inflation.  It returned

```text
PRODUCT_ROUNDOFF_CORRECTION_CERTIFIED
8/8 PASS
uncorrected enclosure failures: 84/84.
```

The corrected deterministic archive has SHA-256

```text
90e2dfeca1fa20fe007c1870397322282ad5fa5963312cba6a1b5e615fdc741b.
```

Its maximum component radius is `2.1601112e-6`; the largest corrected/old
radius ratio is about `6.00e124`.  The correction is conditional on the
explicit conventional IEEE-754 complex-GEMM operation-count hypothesis in
the [correction protocol](gravity_600cell_finite_height_product_roundoff_correction_protocol.md).

**DERIVED NUMERICAL DEFECT:** the old product archive was not an interval
certificate of its advertised mathematical product.  This weakens only that
redundant product certificate; it does not change the already stored tangent
midpoints or the direct seam identities.

## Exact construction checks

For every source tangent

```text
T = [A B]
    [C D],
```

the `B` ball excluded zero and licensed the principal-function reconstruction

```text
S01 = -B^-1,
S00 =  B^-1 A,
S11 =  D B^-1,
S10 =  C - D B^-1 A.
```

All `168` source twist determinants, all `84` `Kplus` determinants and all
`84` centered `M` determinants excluded zero.  Every principal symmetry and
recovery identity, direct-product reconciliation, implicit/solved seam
identity, centered identity and normalized-stencil identity contained zero
entrywise.

The unique centered decomposition is

```text
M = (Kminus + Kplus)/2,
N = (Kplus  - Kminus)/2,
V =  Kminus + Kzero + Kplus,

Gamma = M^-1 N,
Omega = M^-1 V.
```

The central deterministic `M,N,V,Gamma,Omega` archive contains exactly `280`
arrays and has SHA-256

```text
64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a.
```

Both hostile controls passed: the wrong sign for `S2,01` was resolved
nonzero, and a `1e-3` product corruption was classified schedule-dependent.

## Blind structural census

The four schedule choices give the same classification counts within the
frozen uncertainty rule.

### Centered kinetic matrix

The Hermitian part `H_M=(M+M*)/2` is negative resolved in every minimal
direction:

```text
minimal carrier per schedule:  360 negative, 0 positive, 0 open
full irrep-weighted carrier:    720 negative, 0 positive, 0 open.
```

This is a definite rather than an indefinite kinetic signature.  The common
overall sign of a homogeneous linear equation can be reversed, so this is
not a ghost result.  Conversely, definiteness on this unreduced coordinate
carrier is not a proof of physical positive energy.

The midpoint adjoint-defect ratios of `M,N,V` are between about `3.1e-14` and
`1.6e-13`, and their uncertainty classification uses all three Richardson
levels rather than the best-looking one.

### Normalized operators

Every one of the `360` minimal-block eigenvalues per schedule is
`REAL_CONSISTENT` for both `Gamma` and `Omega`.  On the full irrep-weighted
carrier, one schedule gives:

| operator | negative resolved | zero consistent | positive resolved | open |
|---|---:|---:|---:|---:|
| `Gamma` | 230 | 0 | 0 | 490 |
| `Omega` | 46 | 126 | 129 | 419 |

The large `OPEN` columns are retained.  Mixed signs of `Omega` alone do not
decide stability because the recurrence contains both `Gamma` and `Omega`,
and no gauge/constraint quotient has been selected.

## What this establishes

- **DERIVED COMPUTATIONAL:** the current evolving branch, not merely the old
  near-static control, has a complete action-derived three-slice Jacobi
  recurrence.
- **DERIVED COMPUTATIONAL:** the recurrence is robust under all four frozen
  schedule pairs and all three derivative levels.
- **STRUCTURAL:** the centered kinetic form is definite on the unreduced edge
  carrier, and both normalized coefficient spectra are real-consistent.
- **OPEN:** whether any of these coordinates represents a physical local
  gravitational degree of freedom.
- **OPEN:** stability of recurrence roots, spatial dispersion, two physical
  polarizations, refinement stability and an effective limiting speed.

The result advances `P-WAVES` only halfway: the temporal Jacobi object now
exists.  The next test must independently select an intrinsic spatial
operator on the same `720` edge-length carrier before comparing spectra.  A
line-graph Laplacian is canonical combinatorially but is not automatically
the gravitational stiffness; an intrinsic three-dimensional Regge Hessian is
closer to the action but carries gauge and background hypotheses.  That
canonicity choice must be audited and preregistered before either spectrum is
read.

## Reproducibility

Run only the targeted verifiers:

```bash
/home/razvan/science/.venv/bin/python \
  reproducible/verify_gravity_600cell_finite_height_product_roundoff_correction.py

/home/razvan/science/.venv/bin/python \
  reproducible/verify_gravity_600cell_finite_height_jacobi.py
```

No full-suite run was performed or authorized for this result.
