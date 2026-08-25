# Prior-art and repository gate: unnormalized sector-0 unit-circle audit

Date: 2026-08-25

Status: **COMPLETED AFTER THE NORMALIZED CENSUS AND BEFORE EVALUATING ANY
UNNORMALIZED SECTOR-0 CONTOUR VALUE.**  This is a target-disclosed numerical
conditioning follow-up, not a blind prediction.

## Exact object and complete hypotheses

The accepted current finite-height Jacobi stencil is

```text
Kminus q[j-1] + Kzero q[j] + Kplus q[j+1] = 0,

M = (Kminus + Kplus)/2,
N = (Kplus - Kminus)/2,
V = Kminus + Kzero + Kplus.
```

Every central `M` was already certified invertible.  The normalized matrices
are

```text
Gamma = M^-1 N,
Omega = M^-1 V.
```

Consequently the normalized polynomial used in the first unit-circle census,

```text
Q(z) = (I + Gamma) z^2 + (-2 I + Omega) z + (I - Gamma),
```

and the unnormalized variational polynomial

```text
P(z) = Kplus z^2 + Kzero z + Kminus
     = (M + N) z^2 + (V - 2 M) z + (M - N)
     = M Q(z)
```

have exactly the same finite roots because `M` is independent of `z` and
nonsingular.  This identity changes neither the operator nor its carrier; it
only avoids propagating interval radii through `M^-1`.

The complete inherited physical hypotheses remain:

1. the fixed regular 600-cell and its complete edge-coordinate carrier;
2. the accepted branch-B first two positive-height slabs at incoming
   `v=3/2`;
3. zero cosmological constant, conserved homogeneous total dust and the
   complete Lorentzian Regge boundary term;
4. the four fixed staircase schedule pairs;
5. the seven complete binary-tetrahedral minimal sectors;
6. the exact quotient by only the global scale line;
7. all three Richardson levels and all certified Flint radii inherited from
   the accepted Jacobi construction;
8. no tensor, gauge, spatial-frequency, continuum, polarization, speed or
   particle target.

Only sector `0` is in scope.  It is a nontrivial irrep sector of position
dimension `90`, so the global-scale quotient acts as the identity there.

## Repository gate and disclosed target

The first adaptive normalized census is frozen at commit `0f07431`.  It
returned `14/14 PASS` and

```text
CURRENT_QEP_UNIT_CIRCLE_PARTIAL_OR_OPEN
24 certified-empty cells
 4 open cells
```

The four open cells are exactly sector `0`, one per schedule pair.  Their
cross-Richardson variation is zero.  Their normalized coefficient envelope
is dominated instead by Flint radius propagation through `M^-1`:

```text
epsilon_Gamma = 2.9293634e-4
epsilon_Omega = 4.3348139e-4
total normalized polynomial envelope = about 1.0193541e-3.
```

In the same accepted Jacobi artifact, the unnormalized central matrix radii
are of order `1e-8` or smaller.  A correlation-free reconstruction from the
stored `M,N,V` balls gives coefficient errors bounded by

```text
epsilon_A2 <= epsilon_M + epsilon_N
epsilon_A1 <= epsilon_V + 2 epsilon_M
epsilon_A0 <= epsilon_M + epsilon_N,
```

before adding explicit binary assembly and contour roundoff.  This is about
four orders of magnitude below the normalized envelope, but no unnormalized
singular value or outcome has been inspected.  The comparison is therefore
a conditioning diagnosis, not evidence that the open cells will close.

Repository searches used `unit circle`, `unnormalized Jacobi stencil`,
`quadratic matrix polynomial`, `left polynomial equivalence`, `QEP scaling`,
`Kminus Kzero Kplus`, `P-WAVES` and `pseudospectrum`.  No existing registered
verifier performs this localized direct-stencil unit-circle certificate.
The strong-expansion no-go at radius `23/20` is a different already-closed
claim and is not reopened.

## Primary literature

### KNOWN

1. Tisseur and Meerbergen survey quadratic matrix polynomials, equivalent
   linearizations, scaling, conditioning and backward error in [*The
   Quadratic Eigenvalue Problem*](https://doi.org/10.1137/S0036144500381988).
2. Tisseur and Higham formulate polynomial pseudospectra directly through
   perturbations of polynomial coefficients and smallest singular values in
   [*Structured Pseudospectra for Polynomial Eigenvalue Problems, with
   Applications*](https://doi.org/10.1137/S0895479800371451).
3. Higham, Li and Tisseur show that equivalent linearizations and scalings can
   have widely different backward errors in [*Backward Error of Polynomial
   Eigenproblems Solved by
   Linearization*](https://doi.org/10.1137/060663738).

These papers justify treating coefficient scaling and representation as a
load-bearing numerical issue.  They do not supply the present 600-cell
coefficients or a gravitational interpretation.

### CONTROL

- `P(z)=z^2-z+1` must remain open because it has exact unit roots.
- `P(z)=z^2-3z+1` must be certified nonsingular on the unit circle and counted
  one root inside and one outside.
- Left multiplication of a seeded nonsingular matrix polynomial by a fixed
  ill-conditioned but invertible matrix must preserve the QZ root count while
  demonstrating that a coefficient enclosure can become less useful.
- At least one already closed non-sector-0 cell may be used only as a method
  control; the 24 closed scientific cells must not be rerun.

### OPEN

- whether the unnormalized coefficient balls certify the unit circle empty
  in any or all four sector-0 cells;
- if empty, the inside/outside counts;
- whether a mechanically different audit reproduces any closure;
- whether any raw recurrence root is a physical mode;
- external novelty.

Search absence is not evidence of novelty; external novelty remains **OPEN**.

## Interpretation ceiling

Even a four-cell closure would establish only that the frozen raw-coordinate
polynomial has no exact unit-circle root under the complete coefficient
balls.  It would not refute gravitational waves on an expanding background:
raw amplitudes can contain Hubble damping, and no discrete canonical tensor
normalization has been derived.  It would also supply no spatial wavenumber,
dispersion relation, polarization count or limiting speed.

