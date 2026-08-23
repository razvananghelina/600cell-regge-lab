# Blind protocol: current finite-height action-relative shape recurrence

Date: 2026-08-23

Status: **PREREGISTERED BEFORE ANY CURRENT-BRANCH CONFORMAL/SHAPE LEAKAGE,
COMPANION MATRIX, RECURRENCE ROOT OR COMPANION SINGULAR VALUE WAS COMPUTED.**

Prior-art gate commit: `bb25ca4`.

## Frozen provenance

```text
reproducible/gravity_600cell_finite_height_jacobi.json
  3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036

reproducible/gravity_600cell_finite_height_jacobi.npz
  64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a

reproducible/verify_gravity_600cell_finite_height_jacobi.py
  c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290

reproducible/gravity_600cell_finite_height_full_boundary_tangent.json
  266638aeaa825b327b63a84eda36a499456dc4b4f9a86f964cee5f79d6d6e930

reproducible/gravity_600cell_finite_height_second_full_boundary_tangent.json
  f97db13031fd366b74e7d327abf61d8d23c24ee2889e500a2cfc747ed7dd6990

reproducible/verify_gravity_600cell_dust_full_boundary_tangent.py
  c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571

reproducible/verify_gravity_global_regge_orbits.py
  ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf

commons/cell600.py
  840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7
```

The verifier may extract named, audited geometry and high-precision sector
functions from the two frozen sources.  It may not import or execute another
verifier.  It reconstructs only the carrier geometry needed here; it does not
rerun an old Hessian or an old spectrum.

Require the accepted outcomes

```text
CURRENT_BRANCH_JACOBI_CERTIFIED
FINITE_HEIGHT_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_PRIMARY
TWO_STEP_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_PRIMARY
```

and the exact `280`-array Jacobi schema.

## Complete hypotheses

The result is conditional on all of the following:

1. the fixed regular 600-cell and its `720` logarithmic signed-squared
   boundary-edge coordinates;
2. the first two accepted positive-height branch-B slabs at `v=3/2`;
3. conserved homogeneous total dust, zero cosmological constant and the
   frozen Lorentzian Regge action including its boundary term;
4. the literal adjacent-slice edge identification and common minimal-sector
   coordinates already certified by the tangent inputs;
5. all four schedule pairs `even_even`, `even_odd`, `odd_even`, `odd_odd`;
6. all seven minimal binary-tetrahedral sectors with irrep dimensions
   `(3,2,2,2,1,1,1)` and position dimensions
   `(90,60,60,60,30,30,30)`;
7. central `K12` midpoints together with the complete three-level
   cross-level errors frozen in the Jacobi JSON;
8. the literal unsigned conformal incidence map and the action-relative
   complement defined below;
9. no exact constraint quotient, independent dust perturbation, proper-time
   unit, refinement, continuum harmonic, spatial comparator or desired
   stability count.

## Complete enumeration and look-elsewhere count

There are exactly

```text
4 schedule pairs * 7 sectors = 28 current cells.
```

No cell may be removed.  The complete doubled full-carrier census contains

```text
4 * 2 * sum(30 d)   = 2,880 directly diagonalized roots,
4 * 2 * sum(30 d^2) = 5,760 full-irrep-weighted roots.
```

If and only if all required shape invariance and regularity gates pass, the
complete doubled shape census contains

```text
4 * 2 * sum(25 d)   = 2,400 directly diagonalized roots,
4 * 2 * sum(25 d^2) = 4,800 full-irrep-weighted roots.
```

These are mandatory census sizes, not attempts from which a favorable cell
may be selected.

## 1. Independent exact carrier reconstruction

Reconstruct the 600-cell combinatorially from `commons/cell600.py`.  Extract
only the named quaternion/group functions needed to rebuild the even and odd
order-24 stabilizers.  Require:

- `120` vertices, `720` edges, vertex degree `12` and `1200` triangles;
- exactly `30` free regular edge orbits under each order-24 action;
- identical even/odd stabilizer action tables and identical sets of orbit
  seeds;
- the common orbit order fixed by lexicographically sorted orbit seeds;
- exact equivariance of the unsigned incidence map under all 24 actions;
- exact rank `120` of the full incidence, certified modulo both `101` and
  `1000003`.

Reconstruct the seven minimal sector bases with the frozen high-precision
central/splitter algorithm.  Require the old and current tangent metadata to
certify zero common-basis distance and the frozen sector dimensions.

For an irrep of dimension `d`, compress the common-order incidence to the
`30d` minimal position block.  Let `U` be its deterministic left singular
basis.  With

```text
epsilon_C = 1000 eps_machine (30d) max(1,||C_d||2),
```

require exactly `5d` singular values above `100 epsilon_C` and all remaining
ones below `10 epsilon_C`.  The conformal rank is `r=5d`; put

```text
eta_K = 2 epsilon_C/(sigma_r-2 epsilon_C)
        + 1000 eps_machine (30d).
```

A nonpositive denominator makes the carrier open.

## 2. Current action-relative shape carrier

For each cell load the central midpoint/radius pair for `M` and require the
stored JSON matrix error to dominate the radius norm and arithmetic floor.
Put

```text
H = (M+M*)/2,
A = U* H,
S_H = ker A.
```

Use the already frozen `epsilon_M` as `epsilon_H`.  Propagate

```text
epsilon_A = epsilon_H
          + 2 eta_K (||H||2 + epsilon_H)
          + 1000 eps_machine (30d) max(1,||A||2).
```

Require `A` to have resolved full row rank `r`.  Let `W` be the deterministic
right null basis of dimension `s=25d` and put

```text
eta_S = 2 epsilon_A/(sigma_r(A)-2 epsilon_A)
        + 1000 eps_machine (30d).
```

Require `[U W]` to have resolved full rank under the combined subspace and
binary-SVD floor.  Record its condition number.  No basis may be rotated in
response to `Gamma`, `Omega` or their spectra.

The restricted kinetic form

```text
B_S = -W* H W
```

must be positive definite resolved using the complete restriction error.  A
failure is a control contradiction because the committed complete `H` is
negative definite.

## 3. Primary shape-invariance tests

For `X` equal to `Gamma` and `Omega`, use the source's complete frozen error
`epsilon_X`.  The primary basis-free kernel residual is

```text
R_A(X) = A X W.
```

Use

```text
epsilon_Ainv(X)
 = epsilon_A (||X||2 + epsilon_X)
 + ||A||2 epsilon_X
 + (||A||2 + epsilon_A)(||X||2 + epsilon_X) eta_S
 + 1000 eps_machine (30d) max(1,||A||2 ||X||2).
```

Also record the Euclidean projector leakage

```text
R_P(X) = (I-WW*) X W
```

with

```text
epsilon_Pinv(X) = epsilon_X
                + 2 eta_S (||X||2 + epsilon_X)
                + 1000 eps_machine (30d) max(1,||X||2).
```

Each residual norm is classified by the frozen bands

```text
r <= 10 epsilon    INVARIANT_CONSISTENT
r > 100 epsilon    MIXING_RESOLVED
otherwise          INVARIANCE_OPEN.
```

Both formulations must agree at the level of the three-way classification.
There are `28*2*2=112` primary/projector decisions.  A shape companion is
constructed only when both operators pass both invariance formulations.

## 4. Full and restricted doubled companions

For any admitted carrier, write its compressed matrices as `G,O`, with
complete errors `epsilon_G,epsilon_O`, and let

```text
R = I+G.
```

Classify it by

```text
sigma_min(R) > 100 epsilon_G  REGULAR_RESOLVED
sigma_min(R) <= 10 epsilon_G  SINGULAR_CONSISTENT
otherwise                     REGULARITY_OPEN.
```

Only a resolved-regular carrier receives

```text
D = R^-1,
L = -D(I-G),
H =  D(2I-O),

T = [0 I]
    [L H].
```

For the shape carrier first form `G_S=W*GW`, `O_S=W*OW`.  Its source errors
include the restriction/subspace errors and the observed zero-consistent
projector leakage.  Thus the companion cannot treat measured leakage as
exactly zero for free.

Explicitly, for `X=Gamma,Omega`, first use

```text
epsilon_XS = epsilon_X
           + 2 eta_S (||X||2 + epsilon_X)
           + 1000 eps_machine (30d) max(1,||X||2),
```

and then pass to the restricted companion the conservative envelope

```text
epsilon_Xshape = epsilon_XS + ||R_P(X)||2 + epsilon_Pinv(X).
```

Use the inverse perturbation bound

```text
epsilon_D = ||D||^2 epsilon_G/(1-||D|| epsilon_G)
```

only when the denominator is positive, followed by

```text
epsilon_L = epsilon_D (||I-G||+epsilon_G)
          + ||D|| epsilon_G + roundoff,

epsilon_H = epsilon_D (||2I-O||+epsilon_O)
          + ||D|| epsilon_O + roundoff,

epsilon_T = epsilon_L + epsilon_H + block roundoff.
```

All norms are spectral norms.  Roundoff is
`1000 eps_machine m max(1,relevant norms)` for carrier dimension `m`.

## 5. Frozen root and amplification classifications

For every constructed `T`, compute all right eigenvectors `Z`, their
condition number, all eigenvalues and all singular values.  Use

```text
epsilon_root = kappa(Z) epsilon_T
             + 1000 eps_machine (2m) max(1,||T||2).
```

A nonfinite or singular eigenvector matrix makes every root in the cell open.
For each root `mu`, with `rho=|mu|`, classify

```text
rho < 1 - 100 epsilon_root   CONTRACTING_RESOLVED
rho > 1 + 100 epsilon_root   EXPANDING_RESOLVED
|rho-1| <= 10 epsilon_root   UNIT_CONSISTENT
otherwise                    MODULUS_OPEN.
```

Record the complete complex roots, labels, spectral radius, smallest and
largest singular values and eigenvector condition number.  One-step singular
amplification and root modulus are distinct diagnostics and must not be
conflated.

## 6. Exhaustive schedule-pair comparisons

For each sector and available carrier compare all six unordered pairs among
the four schedule pairs.

- Match the complete complex-root multisets by deterministic Hungarian
  minimum-total-distance assignment and record the maximum matched distance.
- Compare ordered singular-value lists directly and record their maximum
  distance.

For roots use the sum of the two `epsilon_root` values plus the binary floor;
for singular values use the sum of the two `epsilon_T` values plus the binary
floor.  Classify each comparison as

```text
distance <= 10 error  SCHEDULE_ROBUST
distance > 100 error  SCHEDULE_DEPENDENT
otherwise             SCHEDULE_OPEN.
```

There are `42` root and `42` singular comparisons on the full carriers and,
if every shape carrier is admitted, the same `42+42` shape comparisons.

## 7. Controls and target firewall

1. A scalar unit-root control uses `G=0,O=1`, whose two roots are
   `exp(+/- i pi/3)`.  Both must classify `UNIT_CONSISTENT`.
2. A scalar hyperbolic control uses `G=0,O=-1`, whose roots are
   `(3+/-sqrt(5))/2`.  It must give one expanding and one contracting root.
3. In the first valid shape cell add the frozen hostile coupling

   ```text
   delta X = 1e-1 max(1,||Gamma||2) u_0 w_0*,
   ```

   where `u_0` and `w_0` are the first columns of `U,W`.  Both invariance
   formulations must classify the corrupted operator `MIXING_RESOLVED`.

The artifact must write `false` for loading or fitting any desired root
count, continuum harmonic, polarization count, spatial Laplacian, dispersion
target, speed of light, Newton constant, Planck datum or particle datum.

## Frozen outcome ladder

Apply the first matching outcome:

1. `CURRENT_SHAPE_RECURRENCE_CONTROL_FAILED` for provenance, geometry,
   common-coordinate, source-error, carrier-rank, kinetic or hostile-control
   contradiction;
2. `CURRENT_SHAPE_RECURRENCE_CARRIER_OPEN` if any conformal/shape rank or
   direct sum is unresolved;
3. `CURRENT_FULL_RECURRENCE_SINGULAR` if any full `I+Gamma` is
   singular-consistent;
4. `CURRENT_FULL_RECURRENCE_REGULARITY_OPEN` if any full twist is open;
5. `CURRENT_FULL_RECURRENCE_SCHEDULE_DEPENDENT` if any full root or singular
   comparison is dependent;
6. `CURRENT_FULL_RECURRENCE_SCHEDULE_OPEN` if none is dependent but any full
   comparison is open;
7. `CURRENT_SHAPE_RECURRENCE_MIXED` if any shape invariance decision is
   `MIXING_RESOLVED`;
8. `CURRENT_SHAPE_RECURRENCE_INVARIANCE_OPEN` if none mixes but any is open;
9. `CURRENT_SHAPE_RECURRENCE_SINGULAR` if any admitted shape twist is
   singular-consistent;
10. `CURRENT_SHAPE_RECURRENCE_REGULARITY_OPEN` if any admitted shape twist is
    open;
11. `CURRENT_SHAPE_RECURRENCE_SCHEDULE_DEPENDENT` if any admitted shape root
    or singular comparison is dependent;
12. `CURRENT_SHAPE_RECURRENCE_SCHEDULE_OPEN` if none is dependent but any is
    open;
13. `CURRENT_SHAPE_RECURRENCE_LOCAL_NONUNIT_RESOLVED` if any shape root is
    expanding- or contracting-resolved;
14. `CURRENT_SHAPE_RECURRENCE_MODULUS_OPEN` if no root is resolved nonunit but
    any root is open;
15. `CURRENT_SHAPE_RECURRENCE_UNIT_CIRCLE_CONSISTENT` only if every required
    shape root is unit-consistent.

Every correctly computed scientific negative or open outcome is a passing
verifier result.  Full-carrier root counts are recorded under every outcome
where the full companions exist; they do not override an earlier failure of
the shape-only shortcut.

## Interpretation ceiling

This is one local, non-autonomous update on a fixed evolving background.
Resolved nonunit roots are **STRUCTURAL local hyperbolicity**, not Lyapunov
exponents, ghosts or continuum instabilities.  Unit-consistency is not an
infinite-time stability theorem.

Even the strongest positive outcome selects only a finite action-relative
subsystem.  It does not derive a gauge-invariant graviton, a spatial wave
operator, a dispersion law, `c`, an absolute tick, `G` or Planck units.  No
full-suite run is part of this protocol.
