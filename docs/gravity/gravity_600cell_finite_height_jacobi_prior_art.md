# Prior-art gate: current finite-height three-slice Jacobi operator

Date: 2026-08-23

Status: completed before reconstructing any current-branch principal-function
block, Jacobi coefficient, centered coefficient, determinant, inertia or
eigenvalue.  Only source hashes, array names, dimensions, public result labels
and the already committed old-background results were inspected.

## Exact proposed object

Use the two accepted current finite-height branch-B tangent maps at incoming
representative `v=3/2`,

```text
T1 : (delta q0, delta p0) -> (delta q1, delta p1),
T2 : (delta q1, delta p1) -> (delta q2, delta p2),
```

where each `q` and `p` has `720` logarithmic signed-squared spatial-edge
coordinates.  In each of the seven frozen binary-tetrahedral minimal sectors,
write

```text
Ti = [ Ai  Bi ]
     [ Ci  Di ].
```

If every boundary twist `Bi` is invertible, reconstruct the Hessian blocks of
the two Hamilton principal functions,

```text
Si,01 = -Bi^-1,
Si,00 =  Bi^-1 Ai,
Si,11 =  Di Bi^-1,
Si,10 =  Ci - Di Bi^-1 Ai,
```

and form the seam equation

```text
Kminus delta q0 + Kzero delta q1 + Kplus delta q2 = 0,

Kminus = S1,10,
Kzero  = S1,11 + S2,00,
Kplus  = S2,01.
```

The unique centered three-point decomposition is

```text
M = (Kminus + Kplus)/2,
N = (Kplus  - Kminus)/2,
V =  Kminus + Kzero + Kplus.
```

This object is the linearized discrete Euler--Lagrange/Hessian operator along
the accepted changing background.  It is not assumed to be a wave operator.

## Repository provenance correction

The repository already contains a complete three-slice calculation in
`gravity_600cell_dust_three_slice_jacobi.*`, but it is not the present
finite-height branch.  Its frozen inputs are

```text
gravity_600cell_dust_full_boundary_tangent.npz
  816c605da2a655442bbadce7a23965f0822f99e7bdc1d0a4a27af548de85446b

gravity_600cell_dust_two_step_full_tangent.npz
  ce78ebf415584b1cdcf1d2cb07687135b624ad4939e0a4e54650653f7b384e6d
```

The accepted current branch instead has

```text
gravity_600cell_finite_height_full_boundary_tangent.npz
  0c34f179821f9d0b74de4906051bbcb7149b4e79881410ea662241adc0aa19bf

gravity_600cell_finite_height_second_full_boundary_tangent.npz
  c80a1af93deddc9526c362a8a76eec5dfc4b8360440a1a69f73ca61a419aac9a
```

The second current result is mechanically independently corroborated by

```text
gravity_600cell_finite_height_second_full_boundary_tangent_adversarial.json
  1355f8cf339d18c1cf2855ecb1228e97e868d73f7a1ef739e4c11ce9521fcd4b
```

and covers the branch history

```text
v=3/2,
h1=0.2040549716108...,
h2=0.06893380631345...,
r1=2.9626012583805...,
r2=3.1561959427131....
```

Therefore reusing the old `M,N,V` values would be a provenance error.  The old
verifier is a method and hostile control only.

## Primary prior art

- Marsden and West, [Discrete mechanics and variational
  integrators](https://doi.org/10.1017/S096249290100006X), derive discrete
  Euler--Lagrange equations, discrete Legendre transforms and the equivalent
  symplectic evolution.  Linearizing this structure gives the general
  three-point Jacobi recurrence.  This formalism is **KNOWN**.
- Dittrich and Hoehn, [Canonical simplicial
  gravity](https://arxiv.org/abs/1108.1974), derive action-generated canonical
  transformations for simplicial gravity and explain how constraints can
  arise or become fixed under later moves.  The canonical-to-variational
  conversion is not new here.
- Dittrich and Hoehn, [From covariant to canonical formulations of discrete
  gravity](https://arxiv.org/abs/0912.1817), analyze background-dependent
  constraints and pseudo-constraints in discrete gravity.  A regular
  recurrence on a curved finite background is not automatically a physical
  gauge-reduced wave equation.
- Hoehn, [Canonical linearized Regge Calculus: counting lattice gravitons
  with Pachner moves](https://arxiv.org/abs/1411.5672), identifies lattice
  gravitons only after separating vertex-displacement gauge variables from
  curvature variables on flat backgrounds.  This is the relevant firewall
  against calling an unreduced edge spectrum a graviton spectrum.
- De Felice and Fabri, [The Friedmann universe of dust by Regge Calculus:
  study of its ending point](https://arxiv.org/abs/gr-qc/0009093), evolve a
  dust 600-cell with a Sorkin scheme.  It is a direct model precedent but does
  not publish the present complete branch-specific `720`-position Hessian.

The primary search was repeated on 2026-08-23 with combinations of
`discrete Jacobi fields`, `variational integrator`, `canonical simplicial
gravity`, `linearized Regge`, `graviton`, `600-cell`, `dust`, `dispersion` and
recent-year filters.  No located primary source prints this exact current
branch operator.  External novelty remains **OPEN**; a search cannot prove
novelty.

## Repository-known negative controls

The old-background chain already establishes two warnings which must not be
forgotten:

1. the mere existence of `M,N,V` follows for a regular discrete variational
   system and has almost no gravitational evidential weight;
2. on the old action-relative shape carrier, at least `30` generalized
   stiffness directions were resolved negative.  Thus positivity or stable
   propagation on the current branch must not be assumed.

The current coarse Legendre maps are regular and select no nontrivial exact
constraint quotient.  Consequently every current spectrum is initially an
unreduced **STRUCTURAL** diagnostic.  A later invariant-observable or
physical-carrier construction is required before any graviton claim.

## KNOWN / DERIVED / OPEN

- **KNOWN:** regular discrete Legendre maps and discrete Euler--Lagrange
  Hessians are equivalent descriptions of the same local variational step.
- **DERIVED UPSTREAM:** two current finite-height canonical tangents and all
  four schedule-ordered products are accepted and adversarially replicated.
- **DERIVED UPSTREAM NEGATIVE:** no exact local coarse constraint quotient is
  selected by their Legendre regularity.
- **OPEN:** twist invertibility on the current branch.
- **OPEN:** current principal-function adjoint identities and seam/product
  reconciliation.
- **OPEN:** current schedule robustness of `Kminus,Kzero,Kplus` and `M,N,V`.
- **OPEN:** kinetic inertia, generalized-stiffness reality and stability on
  the current branch.
- **OPEN:** any intertwining with an independently derived intrinsic spatial
  operator.
- **NOT DERIVED:** gravitons, two polarizations, dispersion, `c`, a physical
  clock, continuum convergence or external novelty.

## Framing decision

The next test has two chronological firewalls:

1. commit the target-free current `M,N,V` construction and its complete blind
   operator census without loading a spatial comparator;
2. only after that artifact is committed may a separate comparison use an
   independently frozen intrinsic spatial operator.

A spectral correlation without an intertwiner is at most **PATTERN**.  A
negative kinetic/stiffness result is a bounded negative on this unreduced
finite carrier, not by itself a ghost theorem.  No ratio may be called `c`
without both a common physical mode and a derived time/space normalization.
