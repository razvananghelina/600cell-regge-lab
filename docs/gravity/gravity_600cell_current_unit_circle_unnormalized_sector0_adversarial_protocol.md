# Adversarial protocol: Neumann exclusion of the sector-0 unit circle

Date: 2026-08-25

Status: **PREREGISTERED AFTER DISCLOSING THE PRIMARY RESULT AND BEFORE
EVALUATING ANY APPROXIMATE-INVERSE RESIDUAL OR NEUMANN MARGIN.**

Adversarial prior-art commit: `5374a7b`.

## Frozen inputs

```text
docs/gravity/
  gravity_600cell_current_unit_circle_unnormalized_sector0_adversarial_prior_art.md
  6da71368e1e40a119cb6d693a80afdbf16081970230cf13ea4d597c4422dbaa7

reproducible/gravity_600cell_current_unit_circle_unnormalized_sector0.json
  207a3bdbf58b1d1e264fb7471476d2489df15d115c282fab575595a2eaa50bb3

reproducible/verify_gravity_600cell_current_unit_circle_unnormalized_sector0.py
  12db7a271eff01bce8b5be4db1b298d64ad73906f858a1f34c4843580018dca5

reproducible/gravity_600cell_finite_height_jacobi.json
  3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036

reproducible/gravity_600cell_finite_height_jacobi.npz
  64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a

reproducible/verify_gravity_600cell_finite_height_jacobi.py
  c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290
```

Use `/home/razvan/science/.venv/bin/python`.  The audit must be registered
exactly once.  It may not import, execute or AST-load either unit-circle
verifier.  It may load only the frozen Jacobi JSON/NPZ data.

## Complete hypotheses and enumeration

Retain every hypothesis and correlation-free coefficient error of the
primary protocol.  Reconstruct exactly four sector-0, dimension-90
polynomials, one per schedule, and require their `A2,A1,A0` midpoint arrays
and scalar errors to agree bitwise with the primary artifact reconstruction.
Do not evaluate the other 24 cells.

The primary target is fully disclosed:

```text
four CIRCLE_NONSINGULAR_CERTIFIED labels,
31 roots inside and 149 outside per cell.
```

## 1. Rounding conventions

Set binary64 unit roundoff `u=eps/2`.  For every dimension `n`, freeze

```text
k = 32 n + 200,
gamma = k u / (1-k u).
```

This deliberately overcounts the real operations in complex products,
absolute values and row sums.  For a binary matrix `X`, define

```text
Ninf(X) = (1+gamma) fl(max_i sum_j |X_ij|)
          + gamma max(1, fl(max_i sum_j |X_ij|)).
```

No favorable empirical rounding estimate may replace this bound.

For an arc center, form the binary midpoint `P0` and compute

```text
R = solve(P0, I)
Chat = fl(R P0)
r_obs = fl(||I-Chat||_infinity).
```

Treat `R` only as a fixed binary test matrix.  Its construction need not be
backward stable for the theorem to hold.  Bound the exact residual of that
fixed binary matrix by

```text
r_bound = (1+gamma) r_obs
          + gamma max(1, Ninf(R) Ninf(P0)).
```

Also freeze the center-evaluation roundoff

```text
e_eval = gamma max(1, Ninf(A2)+Ninf(A1)+Ninf(A0)).
```

The use of the conventional IEEE-754 operation-count model is an explicit
hypothesis and must be stated in the final result.

## 2. Preconditioned Neumann arc test

Start from `256` equal arcs and bisect deterministically to maximum depth
`20`.  At exact mathematical center `z0` and half-width `h`, bound

```text
e_arc = 2 sin(h) Ninf(A2) + 2 sin(h/2) Ninf(A1),
e_coef = sqrt(n) (e2+e1+e0),
eta = r_bound + Ninf(R) (e_eval+e_arc+e_coef).
```

The `sqrt(n)` factor converts each inherited spectral-norm coefficient ball
to the subordinate infinity norm.  An arc is certified only if `eta<1`.
Otherwise bisect; any arc unresolved at depth `20` makes the cell `OPEN`.

The elementary Neumann theorem then gives

```text
||I-R P(z)||_infinity <= eta < 1
```

for every admissible coefficient and every point in the arc.  Thus `R P(z)`
and hence `P(z)` are nonsingular.  No singular value, eigenvalue or determinant
is used in this decisive test.

Report minimum `1-eta`, maximum inverse-residual bound, maximum preconditioner
norm, depth and arc count.  The verifier source must contain no call whose
name includes `svd`.

## 3. Hostile equivalent conventions

Repeat the complete Neumann cover independently for:

1. the base polynomial and base errors;
2. every coefficient and error multiplied by exactly `7`, including a fresh
   binary assembly floor;
3. the exact diagonal similarity

   ```text
   U=diag(1,i,-1,-i,1,i,...),
   A_j -> U* A_j U,
   ```

   where `U*=U^-1`; the inherited spectral errors are unchanged.

All twelve covers must close.  The scaled and similarity margins need not be
numerically equal, but any open cover is an adversarial disagreement.

## 4. Independent count diagnostic

Only after a complete Neumann cover, form the standard generalized companion
pencil `A-zB` and apply the Cayley transform

```text
w=(z-1)/(z+1),
(A-B) y = w (A+B) y.
```

Count finite roots with `Re(w)<0` as inside and `Re(w)>0` as outside.  Require
no root in the preregistered ambiguity band

```text
|Re(w)| <= 1000 eps max(1,|w|),
```

and require `31/149` for base, scale-seven and exact-similarity conventions.
This diagnostic does not license contour exclusion; it only attacks the
primary root count without comparing `|z|`.

## 5. Controls and target firewall

Require:

- `z^2-z+1` has at least one unresolved Neumann arc;
- `z^2-3z+1` closes completely and its Cayley count is `1/1`;
- a coefficient envelope deliberately overlapping the unit circle remains
  open;
- multiplying the hyperbolic polynomial by seven and by `i` preserves its
  closure and count;
- changing the sign of its middle coefficient changes the Cayley roots;
- exactly four scientific cells and twelve scientific convention covers are
  evaluated;
- the other 24 cells, spatial operators, continuum targets, polarizations,
  speeds and particle data are not loaded.

## Frozen outcome hierarchy

Apply the first matching label:

1. `CURRENT_QEP_SECTOR0_NEUMANN_CONTROL_FAILED` for any provenance, schema,
   registry, reconstruction, rounding, control, firewall or enumeration
   failure;
2. `CURRENT_QEP_SECTOR0_NEUMANN_ADVERSARIAL_DISAGREEMENT` if any of the twelve
   covers is open, any schedule/convention differs in closure, or any Cayley
   count is ambiguous or differs from `31/149`;
3. `CURRENT_QEP_SECTOR0_NEUMANN_ADVERSARIALLY_REPLICATED` only if every
   preceding gate passes.

No threshold or cover depth may be changed after execution.  A disagreement
leaves the combined unit-circle claim **OPEN** until resolved.

## Acceptance ceiling

If replicated, combine this four-cell result with the already certified
24-cell primary census to state:

> Under the complete frozen coefficient balls, all 28 raw-coordinate QEP
> cells are nonsingular on `|z|=1`.

This is a **DERIVED BOUNDED NO-GO** only for exact unit-modulus roots of the
frozen raw recurrence.  It is not a no-go for cosmological gravitational
waves, because the canonical expanding-background tensor variable and its
spatial dispersion have not been derived.

