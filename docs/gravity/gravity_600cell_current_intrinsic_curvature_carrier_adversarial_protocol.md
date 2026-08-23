# Target-disclosed adversarial protocol: current intrinsic-curvature carrier

Date: 2026-08-23

Status: **PREREGISTERED AFTER THE PRIMARY RESULT, BEFORE ANY ADVERSARIAL
CURVATURE MATRIX, SPECTRUM OR GENERALIZED SCALE RESIDUAL WAS EVALUATED.**

Primary outcome disclosed:

```text
CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY
15/15 PASS
primary artifact SHA-256
4b16e97efbd1cb5acfbe19ed838e6c9d1173cd2b1c8fc0995286364d2c79326b
```

This audit is necessarily target-disclosed.  It tests the result by avoiding
the primary decisive constructions.

## Frozen hypotheses

Retain exactly the primary carrier, current branch, four schedule pairs,
seven sector dimensions, dust/action hypotheses and `N=2` operator census.
Load the primary JSON only to verify its provenance and to compare final
public classifications after the adversarial calculation.  Do not load its
curvature matrices, which are not serialized in that artifact.

## Independence boundary

The adversarial route must not use:

- the exact integer matrix `B` or its coefficient census;
- modular row reduction;
- the primary vector-projection formula for a tetrahedral dihedral angle;
- the high-precision minimal-sector basis or its trivial-sector index;
- the normalized matrices `Gamma=M^-1 N` and `Omega=M^-1 V`;
- the primary kernel/image projector or pseudoinverse descent control.

It may reuse the exact 600-cell tetrahedron incidence, because that is the
common declared geometry rather than the claim being replicated.

## 1. Direct Cayley--Menger curvature reconstruction

For six logarithmic squared lengths of a tetrahedron form the `5x5`
Cayley--Menger matrix

```text
C = [[0,1,1,1,1],
     [1,0,s01,s02,s03],
     [1,s01,0,s12,s13],
     [1,s02,s12,0,s23],
     [1,s03,s13,s23,0]].
```

If edge `ab` is opposite vertices `c,d`, compute its interior dihedral angle
from `Q=C^-1` as

```text
theta_ab = acos(Q_(c+1,d+1)/sqrt(Q_(c+1,c+1) Q_(d+1,d+1))).
```

At 90 decimal digits differentiate all 36 local angle/edge pairs with
centered logarithmic steps

```text
{1e-12, 5e-13, 2.5e-13, 1.25e-13}
```

and adjacent-pair fourth-order Richardson extrapolation.  Assemble the full
`720x720` raw-deficit response by literal tetrahedron incidence.  Its entry
error is the maximum last-two Richardson drift plus `1e-60`; propagate a
Frobenius/operator error using the actual nonzero count and binary rounding.

Construct the integrated-curvature Hessian from the independently evaluated
regular deficit and the numerical response through the Schlaefli first
variation,

```text
H_3 = epsilon_0 I/4 + F_fd/2.
```

Require both complete matrices to be Hermitian within their propagated
errors.  Require a deliberate corruption of one local opposite-edge
derivative by `0.1` to be detected by both Hermiticity or scale response and
the calibrated spectral census.

## 2. Independent spectral rank labels

Use symmetric `eigvalsh`, not modular arithmetic.  If `e_F,e_H` are the
propagated complete errors, classify each eigenvalue by

```text
|lambda| > 100 e       NONZERO_RESOLVED,
|lambda| <= 10 e       ZERO_CONSISTENT,
otherwise              OPEN.
```

The adversarial result corroborates the primary rank only if it returns

```text
F:   719 nonzero, 1 zero, 0 open,
H3:  720 nonzero, 0 zero, 0 open,
```

and the normalized zero eigenvector of `F` overlaps the literal all-edge
vector within `10 e_F/gap_F`.  These disclosed counts are falsification
targets, not blind evidence.

## 3. Generalized scale-line test without normalized operators

The primary result tested `Gamma` and `Omega`.  This route loads only the
stored central `M,N,V` blocks in the independently declared trivial sector
index `6`, as fixed by the primary exact group identification.  Put

```text
u = (1,...,1)/sqrt(30),
m=M u, n=N u, v=V u.
```

Since the current source certifies `M` invertible,

```text
Gamma u in span(u)  iff  n in span(m),
Omega u in span(u)  iff  v in span(m).
```

For `y` in `{n,v}`, form

```text
alpha=(m* y)/(m* m),
r=||y-alpha m||_2.
```

Propagate each source's complete `M,N,V` errors, the perturbation of the line
`span(m)` and binary arithmetic.  Use the same frozen `10/100` invariance
bands as the primary route.  Require all eight cells to be
`INVARIANT_CONSISTENT`; any resolved residual refutes the primary dynamic
claim, and any open cell leaves the replication open.

Stress the calculation by simultaneously reversing all 30 orbit coordinates
and by multiplying `u` by a nontrivial phase; classifications and normalized
residuals must remain stable.  Add a vector of norm `0.1 max(1,||y||)`
orthogonal to `m`; it must classify as resolved mixing in every cell.

## 4. Outcome

1. `ADVERSARIAL_INTRINSIC_CURVATURE_CONTROL_FAILED` for any provenance,
   geometry, Cayley--Menger, error, Hermiticity, convention or hostile-control
   failure.
2. `ADVERSARIAL_INTRINSIC_CURVATURE_DISAGREEMENT_OPEN` for any open rank or
   generalized residual, or disagreement with a primary count/label.
3. `ADVERSARIAL_INTRINSIC_CURVATURE_SCALE_QUOTIENT_CORROBORATED` only for the
   complete disclosed rank/kernel census and eight invariant generalized
   residuals.

Even outcome 3 remains **STRUCTURAL**: it corroborates only the removal of
the homogeneous scale direction by dimensionless intrinsic deficits.  It
does not select tensor modes or derive a wave, graviton, dispersion relation
or speed.

Only the adversarial targeted verifier may be run.  No full suite is
authorized.
