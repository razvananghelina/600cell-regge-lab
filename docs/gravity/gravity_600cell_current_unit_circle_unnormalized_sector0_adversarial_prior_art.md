# Adversarial gate: preconditioned sector-0 contour exclusion

Date: 2026-08-25

Status: **POST-PRIMARY, PRE-REPLICATION.**  The complete primary result is
disclosed below.  No preconditioned inverse, Neumann margin or adversarial
contour value has been evaluated.

## Disclosed primary result

The preregistered direct-stencil verifier at commit `6f817a9` returned

```text
CURRENT_QEP_UNNORMALIZED_SECTOR0_CERTIFIED_EMPTY
12/12 PASS
4/4 sector-0 cells certified empty on |z|=1
31 roots inside and 149 outside in every schedule
```

The artifact was preserved at commit `b96c8ce`, with SHA-256

```text
207a3bdbf58b1d1e264fb7471476d2489df15d115c282fab575595a2eaa50bb3.
```

Its decisive classifier used binary64 smallest singular values at adaptive
arc centers plus a spectral-norm Lipschitz and coefficient-error lower bound.
Generalized Schur and determinant winding were secondary count controls.

This result is **PROVISIONAL / PENDING ADVERSARIAL REPLICATION**.  Its
`7.63e-7` minimum positive contour margin is nonzero but too important to
accept from the same SVD mechanism twice.

## Exact replicated claim and hypotheses

The replicated polynomial is exactly the same four-cell sector-0 stencil

```text
P(z) = (M+N) z^2 + (V-2M) z + (M-N),
```

with the same correlation-free errors, fixed branch-B first-two-slab
background, four schedules, `v=3/2`, zero `Lambda`, conserved homogeneous
dust, complete Lorentzian boundary term and no carrier quotient in this
nontrivial `90`-position sector.  No coefficient, target, error or cell may
change.

The claim to replicate is only:

> Every admissible polynomial in each of the four inherited coefficient
> balls is nonsingular for every `|z|=1`.

The `31/149` count is replicated as a consistency diagnostic but is not
needed to prove absence of contour roots.

## Mechanically different decisive theorem

For one arc center `z0`, choose any fixed approximate left inverse `R` of the
binary midpoint `P0=P(z0)`.  For every admissible polynomial and every `z` in
the arc,

```text
R P(z) = I - E(z).
```

If a verified subordinate-norm bound gives

```text
||E(z)||_infinity < 1,
```

then the Neumann series makes `R P(z)` invertible, hence both square matrices
`R` and `P(z)` are invertible.  This is an elementary nonsingularity theorem;
it does not use a singular value or an eigenvalue.

The adversarial route will therefore use:

- an approximate inverse computed by a linear solve, treated only as a fixed
  preconditioner rather than as a certified inverse;
- a directly observed inverse residual plus an explicit IEEE-754 matrix-
  product rounding bound;
- infinity norms and a Neumann margin;
- its own adaptive arc cover;
- no SVD in the scientific contour proof.

This differs at the decisive step from the primary spectral-norm Weyl bound.

## Post-result primary-literature search

Search terms included `verified matrix nonsingularity approximate inverse`,
`Neumann bound`, `interval matrix polynomial eigenvalue`, `validated spectral
norm`, `preconditioned contour exclusion` and `non-self-adjoint eigenvalue
exclosure`.

### KNOWN

1. Rump develops verified bounds for spectral norms and inverse norms without
   treating an unverified SVD as a proof in [*Verified bounds for singular
   values, in particular for the spectral norm of a matrix and its
   inverse*](https://doi.org/10.1007/s10543-010-0294-0).  The present audit
   instead uses a subordinate infinity norm and the elementary Neumann
   criterion.
2. Rump shows that approximate inverses remain useful as preconditioners even
   for difficult matrices in [*Approximate inverses of almost singular
   matrices still contain useful
   information*](https://doi.org/10.15480/882.319).  This supports treating
   `R` as a test matrix whose residual is verified, rather than trusting the
   inversion algorithm itself.
3. Brown, Langer, Marletta, Tretter and Wagenhofer use interval arithmetic for
   mathematically rigorous eigenvalue enclosures and exclosures in
   non-self-adjoint problems in [*Eigenvalue enclosures and exclosures for
   non-self-adjoint problems in
   hydrodynamics*](https://doi.org/10.1112/S1461157008000466).
4. Tisseur and Higham's coefficient-perturbation polynomial pseudospectrum
   remains the applicable uncertainty framework: [*Structured Pseudospectra
   for Polynomial Eigenvalue Problems, with
   Applications*](https://doi.org/10.1137/S0895479800371451).

These sources establish numerical-analysis precedents, not the present
600-cell result.  No located primary source contains this coefficient set or
four-cell certificate.  External novelty remains **OPEN**.

## Controls and attack surface

The audit must try to falsify the primary result by:

1. retaining the full correlation-free coefficient envelope;
2. bounding, rather than trusting, every binary matrix product used in the
   inverse residual;
3. repeating the Neumann certificate after multiplying every coefficient by
   seven, which should leave the mathematical margin invariant up to bounded
   roundoff;
4. repeating it under a fixed diagonal unitary similarity;
5. requiring exact-unit and coefficient-overlap scalar controls to remain
   unresolved;
6. requiring hyperbolic controls to close;
7. refusing a result if any schedule or any arc remains open.

## Interpretation ceiling

A successful replication proves a bounded numerical statement about the
frozen raw-coordinate recurrence.  It does not identify physical tensor
modes and does not refute expanding-background gravitational waves, spatial
dispersion, two polarizations or a limiting speed.

