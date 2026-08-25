# Protocol: unnormalized sector-0 unit-circle certificate

Date: 2026-08-25

Status: **PREREGISTERED BEFORE EVALUATING ANY UNNORMALIZED SECTOR-0 CONTOUR
SINGULAR VALUE, QZ ROOT OR WINDING COUNT.**

Prior-art gate commit: `8b75b34`.

## Frozen inputs

```text
docs/gravity/
  gravity_600cell_current_unit_circle_unnormalized_sector0_prior_art.md
  8999077c5420a91f45f01242a82f234d31ffcbfa1a21692f831292201f4f5ba2

reproducible/gravity_600cell_current_unit_circle_census.json
  7c9ea01f12394f274d294c0ac5347adf76e6fd9570de50e355b325107a8b0869

reproducible/verify_gravity_600cell_current_unit_circle_census.py
  4bd7818c68389dab38ce2b58927cc87108369a348ad54b22e47e46686c65316d

reproducible/gravity_600cell_finite_height_jacobi.json
  3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036

reproducible/gravity_600cell_finite_height_jacobi.npz
  64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a

reproducible/verify_gravity_600cell_finite_height_jacobi.py
  c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290
```

Use `/home/razvan/science/.venv/bin/python`.  The new verifier must be
registered exactly once and must refuse a duplicated registry.  It may parse
audited helper functions without executing another verifier.

Require the upstream outcomes

```text
CURRENT_BRANCH_JACOBI_CERTIFIED
CURRENT_QEP_UNIT_CIRCLE_PARTIAL_OR_OPEN
```

and the exact first-census summary `24` certified-empty and `4` open cells,
all four open records being sector `0`.

## Complete hypotheses

The result is conditional on all hypotheses in the prior-art gate, including
the fixed first-two-slab branch-B history at `v=3/2`, zero `Lambda`, conserved
homogeneous dust, complete Lorentzian boundary term, four staircase schedule
pairs, seven complete minimal sectors, three Richardson levels and quotient
by only global scale.  No physical tensor, constraint, spatial-frequency,
continuum, polarization, speed or particle input is added.

This calculation is target-disclosed: the normalized sector-0 failures and
their angular neighborhoods are already known.  It may improve a numerical
representation, not claim a blind prediction.

## Exact enumeration and prohibition on reruns

The mandatory scientific cells are exactly

```text
4 schedule pairs * sector 0 only = 4 cells,
dimension 90 each, 180 QEP roots each.
```

The other `24` cells must not be reevaluated.  Their existing certificates
are frozen inputs, not new evidence.

## 1. Correlation-free unnormalized reconstruction

For each schedule pair load only central sector-0 midpoint/radius arrays for
`M,N,V`.  Form in binary64

```text
A2 = M + N,
A1 = V - 2 M,
A0 = M - N.
```

Let the accepted JSON errors be `eM,eN,eV`.  Without exploiting hidden ball
correlations, freeze

```text
e2 = eM + eN + f2,
e1 = eV + 2 eM + f1,
e0 = eM + eN + f0,

f2=f0=1000 eps n max(1, ||M||2+||N||2),
f1=2000 eps n max(1, ||V||2+2||M||2),
n=90.
```

Require each bound to dominate the corresponding sum of stored radius
Frobenius norms plus its binary assembly floor.  The much smaller correlated
`Kminus,Kzero,Kplus` errors reported upstream are diagnostic only and may not
replace these frozen correlation-free bounds.

The exact accepted identities imply

```text
P(z)=A2 z^2+A1 z+A0=M Q(z).
```

Record the midpoint residuals

```text
A2 - M(I+Gamma),
A1 - M(-2I+Omega),
A0 - M(I-Gamma)
```

and require each to lie below its complete inherited coefficient and
binary-roundoff bound.  No inverse of `M` is formed in the decisive contour
classifier.

## 2. Adaptive whole-unit-circle exclusion

Cover `z=exp(i theta)` initially by `256` equal arcs.  For an arc with center
`theta0` and half-width `h`, compute `s=sigma_min P(exp(i theta0))` and use

```text
arc = 2 sin(h) ||A2||2 + 2 sin(h/2) ||A1||2,
ecoef = e2+e1+e0,
enum = 4000 eps n max(1,||A2||2+||A1||2+||A0||2),
lower = s - arc - ecoef - enum.
```

The arc is certified nonsingular only when `lower>0`.  Otherwise bisect it
until depth `36`, or stop earlier when `arc<=ecoef+enum`.  A stopped
unresolved arc is `OPEN`; it is never evidence for a root.

Report every unresolved angular component compactly, its minimum sampled
singular value, all error contributions and the minimum positive lower bound.

## 3. Root count only after contour exclusion

Only a completely certified cell licenses a root count.  For that cell:

1. count roots inside/outside by generalized Schur decomposition of the
   direct polynomial pencil;
2. repeat with the reversed polynomial;
3. repeat after multiplying all coefficients by `7`;
4. require all finite generalized eigenvalues, relative polynomial residual
   below `1e-10` and consistent counts;
5. independently require determinant winding counts on consecutive grids
   from `2^12` through at most `2^18`, with integer error below `1e-6` and
   maximum phase step below `pi/2`.

The total must be `180` roots in each licensed cell.  Approximate root moduli
are not used to certify unit-circle exclusion.

As an equivalence diagnostic only, compare the inside/outside midpoint QZ
count with the normalized sector-0 polynomial already frozen in the first
census.  Disagreement is a control failure; agreement does not replace the
unnormalized contour certificate.

## 4. Controls and target firewall

The verifier must require:

1. `z^2-z+1` remains `CIRCLE_OPEN` and receives no count;
2. `z^2-3z+1` is certified empty on the unit circle with one root inside and
   one outside;
3. a near-unit but separated scalar control is certified;
4. a coefficient-overlap scalar control remains open;
5. a wrong sign in the hyperbolic scalar polynomial changes the roots;
6. a fixed seeded matrix polynomial and its left multiplication by an
   invertible diagonal matrix have identical QZ counts, while an artificially
   inflated coefficient envelope cannot create a false certificate;
7. exactly four scientific cells are evaluated and every one has sector
   index `0` and dimension `90`.

Record false flags for every spatial operator, continuum harmonic, desired
unit count, polarization target, speed, `G`, Planck or particle input.

## Frozen outcome hierarchy

Apply the first matching label:

1. `CURRENT_QEP_UNNORMALIZED_SECTOR0_CONTROL_FAILED` if provenance, schema,
   equivalence, coefficient dominance, controls, registration, firewall or
   exact enumeration fails;
2. `CURRENT_QEP_UNNORMALIZED_SECTOR0_SCHEDULE_DEPENDENT` if the four contour
   labels differ, or their licensed counts differ;
3. `CURRENT_QEP_UNNORMALIZED_SECTOR0_CERTIFIED_EMPTY` only if all four unit
   circles are certified nonsingular and every QZ/winding count is certified
   and schedule-independent;
4. `CURRENT_QEP_UNNORMALIZED_SECTOR0_PARTIAL_OR_OPEN` otherwise.

No favorable cell may be deleted.  A four-cell empty result remains
**PENDING ADVERSARIAL REPLICATION** and may not yet update the theory map as a
derived no-go.  An OPEN result is the final licensed result under these
coefficient balls; further subdivision alone cannot reopen it.

## Acceptance and interpretation ceiling

`CERTIFIED_EMPTY`, after a mechanically different replication, would close
only exact undamped periodic roots of the frozen raw-coordinate recurrence.
It would not close cosmological gravitational waves, because raw expanding-
background amplitudes need not have unit modulus and no canonical tensor
normalization has been derived.  It would not derive a spatial wavenumber,
dispersion, two polarizations or `c`.

