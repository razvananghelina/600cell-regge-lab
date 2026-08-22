# Complete `K600 -> K0 -> K1` tangential displacement chain

Execution date: 2026-08-23

## Verdict

**DERIVED COMPUTATIONAL / STRUCTURAL INFRASTRUCTURE, under every hypothesis
listed below.**

The normalized projected-face map and normalized midpoint map give a
canonical injective chain

```text
T(K600) -> T(K0) -> T(K1),

K0 = P(sd K600),
K1 = P(Esd2(sd K600)),
```

on all `360` tangential vertex-displacement directions of the original
120-vertex 600-cell.  Restriction to source singleton faces is an exact left
inverse at `K0`, and restriction first to retained `K0` vertices and then to
source singleton faces is an exact left inverse at `K1`.

This closes the alignment gap between the carrier of the exact coarse
constraint no-go and the previously accepted `K0 -> K1` carrier.  It does
**not** restore a constraint, transport momenta or supply physical modes.

## Frozen chronology

```text
839c246  correction exposing the missing source link
5fa4e0e  protocol frozen before implementation or execution
e6779b0  verifier implemented and registered before first scientific run
```

Targeted verifier:
`reproducible/verify_gravity_600cell_complete_nested_displacement.py`.
Its committed pre-run implementation has SHA-256

```text
f0d1253ca909f2544986feadaec405b5116e0418349932afd15b086ff9316562
```

The first and second executions both returned

```text
COMPLETE_K600_K0_K1_TANGENTIAL_CHAIN_DERIVED
14/14 PASS
```

and produced a byte-identical JSON artifact with SHA-256

```text
d1b5439d76d6271cb92859262e6497a003b4f0fdb37bd4f7346af3bbd04f62a9
```

## Complete hypotheses

The conclusion requires:

- the exact regular 600-cell boundary complex with f-vector
  `(120,720,1200,600)`;
- the round unit `S3` realization supplied by the frozen 600-cell builder;
- `K0` formed from every nonempty source face by projecting its vertex sum
  back to the unit sphere;
- `K1` formed from every retained `K0` vertex and every projected midpoint of
  a `K0` edge;
- the analytic derivative of those two normalized maps;
- tangential source vertex fields only;
- the exact singleton and retained-old-vertex restriction maps;
- the two frozen deterministic tangent probes, two centered long-double
  steps and the preregistered error gates;
- the two declared `O(4)` controls, one orientation preserving and one
  orientation reversing.

No Regge action, temporal schedule, Hessian, momentum, singular spectrum,
continuum eigenvalue or physics target occurs in the calculation.

## Independent constructions and exact certificates

The source-to-`K0` geometry was built in two mechanically different ways:

1. direct enumeration of all unique source faces;
2. enumeration of all `600*24=14400` complete flags, recording `57600`
   occurrences before merging.

Both routes produced exactly `2640` vertices and agreed with coordinate
residual zero.  Differentiating repeated flag occurrences was parent
independent to `3.18e-17`.

The spatial carriers are

```text
K600  (120,   720,   1200,   600)
K0    (2640,  17040, 28800,  14400)
K1    (19680, 134880,230400, 115200)
```

The exact index restrictions prove, without an SVD,

```text
rank(T_K600,K0) = rank(T_K600,K1) = 360.
```

The displayed numerical left-inverse residual at both levels is
`1.388e-17`; the rank statement itself follows from the exact singleton index
identity, not from this residual.

## Differential and metric controls

Across both deterministic probes and both finite-difference steps, all vertex
and complete squared-edge derivative errors lie between about `9.22e-15` and
`9.35e-14`, far below their frozen gates of `2e-10` to `5e-10`.

All `17040` edges of `K0` and all `134880` edges of `K1` were included.  The
maximum `O(4)` covariance residual was `2.22e-16` for controls with
determinants `+1` and `-1`.

The hostile unequal face weight moved the first projected edge-face point by
`0.1078337`, and deleting source singleton `{0}` destroyed the exact left
inverse.  Both negative controls discriminate by wide margins.

## What advances

- **DERIVED COMPUTATIONAL:** the original `K600` tangential displacement
  carrier is canonically embedded into both declared refinement levels.
- **DERIVED EXACT:** the singleton restrictions give rank `360` at both
  levels.
- **DERIVED COMPUTATIONAL:** every tested vertex and metric derivative agrees
  with the nonlinear normalized maps, and the chain is `O(4)` covariant.
- **STRUCTURAL:** this supplies a target-free common configuration carrier on
  which a later matched cross-level action comparison can be formulated.

## What remains open

- **OPEN:** a level-matched on-shell finite-height background with a coherent
  conserved-matter normalization;
- **OPEN:** transport of normal/lapse directions;
- **OPEN:** a canonical cotangent or momentum lift; the previous
  five-parameter inverse ambiguity is untouched;
- **OPEN:** any fine-only displacement classification;
- **OPEN:** Hessian or pseudo-constraint scaling toward an exact kernel;
- **NOT DERIVED:** a physical constraint quotient, graviton, dispersion law,
  `c`, `G`, Planck scale, particles or masses.

## Next falsifiable gate

Formulate the level-matched background before computing any cross-level
Hessian.  The existing static equations already show that keeping the same
radius, the same conserved total mass and exact stationarity at both finite
levels is not automatically consistent.  A normalization prescription must
therefore be derived and frozen before comparing constraint singular values.

Only the targeted verifier and governance checks are licensed for this
result.  No full suite was run.
