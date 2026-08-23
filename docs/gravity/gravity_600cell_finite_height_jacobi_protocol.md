# Blind protocol: current finite-height Jacobi and centered-operator census

Date: 2026-08-23

Status: **PREREGISTERED BEFORE RECONSTRUCTING OR READING ANY CURRENT-BRANCH
JACOBI COEFFICIENT, CENTERED COEFFICIENT, DETERMINANT, INERTIA OR EIGENVALUE.**

Prior-art gate commit: `fc52227`.

## Frozen inputs

```text
reproducible/gravity_600cell_finite_height_full_boundary_tangent.json
  266638aeaa825b327b63a84eda36a499456dc4b4f9a86f964cee5f79d6d6e930

reproducible/gravity_600cell_finite_height_full_boundary_tangent.npz
  0c34f179821f9d0b74de4906051bbcb7149b4e79881410ea662241adc0aa19bf

reproducible/gravity_600cell_finite_height_second_full_boundary_tangent.json
  f97db13031fd366b74e7d327abf61d8d23c24ee2889e500a2cfc747ed7dd6990

reproducible/gravity_600cell_finite_height_second_full_boundary_tangent.npz
  c80a1af93deddc9526c362a8a76eec5dfc4b8360440a1a69f73ca61a419aac9a

reproducible/gravity_600cell_finite_height_second_full_boundary_tangent_adversarial.json
  1355f8cf339d18c1cf2855ecb1228e97e868d73f7a1ef739e4c11ce9521fcd4b

reproducible/verify_gravity_600cell_finite_height_full_boundary_tangent.py
  c4e60d6ef87131d87a93b64d5381d16d8de8d3990340efd5405ec983f64db94d

reproducible/verify_gravity_600cell_finite_height_second_full_boundary_tangent.py
  8c29c66eb4ec253229685cdbe56eb0371fb00860f0f2e15804fca0c7c64ec536

reproducible/verify_gravity_600cell_finite_height_second_full_boundary_tangent_adversarial.py
  a0793b5cbe865ed1b96c7ab1411474057cc275d4b3bcb158f01d2f92680b2d9d
```

Use `/home/razvan/science/.venv/bin/python`.  The new verifier may not import
or execute another verifier.  It may copy disclosed ball-arithmetic formulas
from the old Jacobi method control, but the current matrices must come only
from the hashes above.

Require the accepted outcomes

```text
FINITE_HEIGHT_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_PRIMARY
TWO_STEP_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_PRIMARY
TWO_STEP_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_ADVERSARIALLY_REPLICATED
```

and exact archive schemas of `168` first-map arrays and `672` second/product
arrays.

## Complete hypotheses

The result is conditional on all of the following:

1. the fixed regular 600-cell and its literal `720` logarithmic
   signed-squared boundary-edge coordinates;
2. the accepted branch-B history at `v=3/2` and its first two positive-height
   slabs;
3. conserved homogeneous total dust and the frozen zero-`Lambda` Lorentzian
   Regge action with boundary term;
4. the literal old-to-new spatial-edge identification already certified by
   the two tangent verifiers;
5. the seven frozen minimal sectors with irrep dimensions
   `(3,2,2,2,1,1,1)` and position-block dimensions
   `(90,60,60,60,30,30,30)`;
6. all four schedule pairs `(even,even)`, `(even,odd)`, `(odd,even)` and
   `(odd,odd)`;
7. all three stored Richardson levels `K01,K12,K23`;
8. componentwise re-enclosure of every binary midpoint by its stored radius
   plus a half-ULP in both real and imaginary parts;
9. no exact constraint quotient, independent dust perturbation, proper-time
   normalization, continuum refinement or physical mode label.

## Enumeration count

There is no choice of schedule, sector or derivative level:

```text
4 schedule pairs * 7 sectors * 3 levels = 84 Jacobi cells.
```

Every cell must be reconstructed.  No failed, negative, small or
ill-conditioned sector may be deleted.

## 1. Principal-function reconstruction

For each source tangent

```text
T = [A B]
    [C D]
```

re-enclose the complete matrix as an 80-decimal Flint complex ball.  Compute
`det(B)` as a ball.  Only a determinant excluding zero licenses

```text
S01 = -B^-1,
S00 =  B^-1 A,
S11 =  D B^-1,
S10 =  C - D B^-1 A.
```

Require the following residuals to contain zero entrywise:

```text
S00-S00*,
S11-S11*,
S10-S01*,
A-B S00,
C-(S10+S11 A),
D-S11 B.
```

Record midpoint and radius Frobenius norms.  An invertible full
pre-Legendre system is not accepted as evidence that `B` is invertible; the
84 twist determinants decide this separately.

## 2. Three-slice seam and product reconciliation

For every schedule pair `(s1,s2)`, sector and level form

```text
Kminus = S1,10,
Kzero  = S1,11 + S2,00,
Kplus  = S2,01.
```

Require `det(Kplus)` to exclude zero and define

```text
P = -Kplus^-1 Kzero,
Q = -Kplus^-1 Kminus.
```

Let

```text
T2 T1 = [A21 B21]
        [C21 D21].
```

Recompute this product directly from the two source balls and independently
re-enclose the matching committed product archive.  Both routes must agree
entrywise.  The implicit and solved position identities

```text
Kminus + Kzero A1 + Kplus A21 = 0,
         Kzero B1 + Kplus B21 = 0,
P A1 + Q - A21 = 0,
P B1     - B21 = 0
```

must contain zero entrywise.  This proves that the recurrence is the seam
Hessian of the same two accepted canonical steps rather than an unrelated
matrix manipulation.

## 3. Unique centered decomposition

Construct

```text
M = (Kminus + Kplus)/2,
N = (Kplus  - Kminus)/2,
V =  Kminus + Kzero + Kplus.
```

Require the exact ball identities

```text
Kminus = M-N,
Kplus  = M+N,
Kzero  = V-2M.
```

Every `det(M)` ball must exclude zero before constructing

```text
Gamma = M^-1 N,
Omega = M^-1 V.
```

Require the normalized stencil identities

```text
M^-1 Kminus = I-Gamma,
M^-1 Kplus  = I+Gamma,
M^-1 Kzero  = -2I+Omega
```

entrywise in ball arithmetic.

The deterministic NPZ stores the central `K12` midpoint and radius arrays for
exactly

```text
4 pairs * 7 sectors * 5 matrices * 2 fields = 280 arrays,
```

where the five matrices are `M,N,V,Gamma,Omega`.  The `K01` and `K23`
objects remain fully computed and enter every error and robustness decision,
but need not be duplicated in the output archive.

## 4. Frozen cross-level error

For each matrix family `X` within one schedule pair and sector, use the
central `K12` midpoint `X0` and

```text
epsilon_X = max(||X_K01-X_K12||2, ||X_K12-X_K23||2)
            + max_level ||R_X||F
            + 1000 eps n max(1,||X0||2).
```

Here `R_X` is the complete Flint component-radius matrix, `n` is the block
dimension and `eps` is binary64 machine epsilon.  This error is fixed before
any eigenvalue is read.  It treats Richardson variation as uncertainty, not
as three independent attempts from which the best-looking one may be chosen.

For a horizontally concatenated family, use the same formula after
concatenating its matrices and radii at each level.

## 5. Blind kinetic and normalized-operator census

For every central `M,N,V`, report the adjoint-defect ratio

```text
||X-X*||F/max(1,||X||F).
```

For

```text
H_M=(M+M*)/2,
```

classify each eigenvalue with `epsilon_M`:

```text
lambda >  100 epsilon_M   POSITIVE_RESOLVED
lambda < -100 epsilon_M   NEGATIVE_RESOLVED
|lambda| <= 10 epsilon_M  ZERO_CONSISTENT
otherwise                 OPEN.
```

Restore full-carrier multiplicity using the frozen irrep weight `d`.  Report
both direct minimal-block counts and weighted counts; neither count changes
the construction outcome.

For `Gamma` and `Omega`, compute singular values, condition numbers,
eigenvalues and right-eigenvector condition numbers.  Use

```text
epsilon_eig(X) = kappa(Z_X) epsilon_X
                 + 1000 eps n max(1,||X||2)
```

when the eigenvector matrix `Z_X` is finite and nonsingular.  Otherwise every
eigenvalue in that cell is `OPEN`.  Classify the imaginary part as

```text
|Im z| <= 10 epsilon_eig   REAL_CONSISTENT
|Im z| > 100 epsilon_eig   COMPLEX_RESOLVED
otherwise                  REALITY_OPEN.
```

Only real-consistent entries receive the analogous positive/negative/zero
classification on their real part.  These are target-free **STRUCTURAL**
diagnostics on the unreduced carrier.  Indefinite `H_M`, negative stiffness or
complex roots are not silently reclassified as gauge, while none alone is a
continuum ghost theorem.

## 6. Exhaustive schedule-pair robustness

For each sector compare all six unordered pairs among the four schedule
pairs.  Use the ordered singular spectra of the three complete families

```text
[Kminus Kzero Kplus],
[M N V],
[Gamma Omega].
```

This gives

```text
7 sectors * 6 pair comparisons * 3 families = 126 decisions.
```

The comparison error is the sum of the two cross-level family errors plus

```text
1000 eps n max(1,largest singular value).
```

Classify

```text
distance <= 10 error   SCHEDULE_ROBUST
distance > 100 error   SCHEDULE_DEPENDENT
otherwise              SCHEDULE_OPEN.
```

Optimally matched `Gamma` and `Omega` eigenvalue distances may be reported as
secondary diagnostics with the sum of both Bauer--Fike errors.  A resolved
secondary dependence may veto robustness; a visual eigenvalue pairing may
not create a positive result.

## 7. Negative controls and target firewall

1. The old-background Jacobi hashes must differ from every current input and
   are listed only as method controls; no old coefficient may enter a current
   matrix.
2. In the first `(even,even)` sector and central level, replace
   `S2,01=-B2^-1` by `+B2^-1`.  At least one implicit/product identity must be
   `NONZERO_RESOLVED` under the same complete residual error.
3. Add `1e-3` to one central product entry; the direct-versus-archive product
   comparison must be `SCHEDULE_DEPENDENT` under the unchanged 10/100 bands.
4. Record false flags for every spatial Laplacian, continuum harmonic,
   desired degeneracy, two-polarization target, dispersion target, `c`, `G`,
   Planck or particle input.

## Frozen outcome hierarchy

Apply the first matching label:

1. `CURRENT_JACOBI_CONTROL_FAILED` if provenance, schemas, carrier,
   negative controls, target firewall or output cardinality fail;
2. `CURRENT_JACOBI_TWIST_OPEN` if any `B` or `Kplus` determinant contains
   zero;
3. `CURRENT_JACOBI_VARIATIONAL_IDENTITY_FAILED` if any principal, product,
   seam or centered identity fails to contain zero entrywise;
4. `CURRENT_JACOBI_CENTERED_MASS_OPEN` if any `M` determinant contains zero;
5. `CURRENT_JACOBI_SCHEDULE_DEPENDENT` if any primary or resolved secondary
   comparison is dependent;
6. `CURRENT_JACOBI_SCHEDULE_OPEN` if none is dependent but any primary
   comparison is open;
7. `CURRENT_BRANCH_JACOBI_CERTIFIED` only if all 84 cells, identities and 126
   primary schedule comparisons pass.

Kinetic inertia, generalized-stiffness sign and eigenvalue reality are
reported scientific results under every structurally valid outcome.  They do
not move the hierarchy and cannot be optimized by deleting cells.

## Acceptance and kill meaning

- A final `CERTIFIED` outcome establishes an action-derived, schedule-robust
  current-branch three-slice operator.  It does **not** establish waves.
- A twist or centered-mass failure closes this coordinate recurrence on the
  declared carrier but does not invalidate the canonical maps.
- A schedule-dependent result blocks a schedule-independent physical
  interpretation on this construction.
- Resolved complex or negative sectors are honest bounded negatives for
  naive stable propagation on the unreduced carrier.

Only after this target-free artifact is committed may a separate protocol
construct and compare an independently selected intrinsic spatial operator.
No full suite is licensed.
