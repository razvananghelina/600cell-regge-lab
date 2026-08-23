# Prior-art gate: current intrinsic-Hessian/Jacobi intertwining

Date: 2026-08-23

Status: **COMPLETED BEFORE ANY `H_3`--`Gamma/Omega` COMMUTATOR OR
INTERTWINER RESIDUAL WAS EVALUATED.**

## Exact proposed object

Use only the fixed regular 600-cell edge carrier

```text
E = C^720
```

in logarithmic squared spatial-edge coordinates, the accepted current
finite-height branch-B Jacobi recurrence, and the already derived intrinsic
operators

```text
F   = sqrt(2) B / 6,
H_3 = epsilon_0 I/4 + F/2.
```

The exact integer matrix `B` has rank `719` and kernel equal to the global
scale line `L=span{1}`.  The current `Gamma` and `Omega` operators preserve
`L`, and `H_3` preserves it because `B 1=0`.  All three therefore induce
operators on the exact quotient

```text
Ebar = E/L,        dim Ebar = 719.
```

The proposed finite question is:

> Do the induced current `Gamma` and `Omega` preserve every eigenspace of
> the induced intrinsic `H_3`, in all four frozen schedule pairs and all
> seven complete binary-tetrahedral minimal sectors?

Because `H_3` is an affine function of `B`, this is exactly the target-free
commutator test

```text
[Bbar,Gamma_bar]=0,       [Bbar,Omega_bar]=0.       (1)
```

For a Hermitian `Bbar`, equation (1) is equivalent to invariance of every
`Bbar`/`H_3` spectral subspace.  It avoids selecting or clustering attractive
eigenvalues after inspection.

## Repository gate

Searches used the aliases

```text
H3 Jacobi intertwining
intrinsic Hessian temporal commutator
simultaneous Regge modes
spatial stiffness Jacobi modes
generalized eigenmode closure
600-cell graviton dispersion
```

The authoritative map classifies this as the single active `P-WAVES` gate.
The exact inputs are:

- [`gravity_600cell_finite_height_jacobi_result.md`](gravity_600cell_finite_height_jacobi_result.md):
  the complete current `M,N,V,Gamma,Omega` recurrence;
- [`gravity_600cell_current_intrinsic_curvature_carrier_result.md`](gravity_600cell_current_intrinsic_curvature_carrier_result.md):
  exact `rank(B)=719`, the global scale kernel, `rank(H_3)=720`, and dynamic
  invariance of the scale line;
- [`gravity_600cell_dust_centered_jacobi_prior_art.md`](gravity_600cell_dust_centered_jacobi_prior_art.md):
  the existing warning that `Omega` is not a continuum frequency operator;
- the bounded line-Laplacian and literal shape-carrier no-gos, which are
  controls and must not be rerun.

No repository artifact computes (1) for the current branch.  Older
commutator calculations use different near-static backgrounds and different
candidate subspaces, so they are method controls rather than answers.

## Primary prior art

- Dittrich and Hoehn derive canonical simplicial evolution from Hamilton's
  principal function and the underlying Regge action
  ([arXiv:1108.1974](https://arxiv.org/abs/1108.1974),
  [DOI:10.1088/0264-9381/29/11/115009](https://doi.org/10.1088/0264-9381/29/11/115009)).
  This supports using the action-derived Jacobi recurrence rather than a
  chosen external time operator.
- Dittrich and Hoehn show that exact flat-background symmetries become
  background-dependent pseudo-constraints beyond the linear flat regime
  ([arXiv:0912.1817](https://arxiv.org/abs/0912.1817),
  [DOI:10.1088/0264-9381/27/15/155001](https://doi.org/10.1088/0264-9381/27/15/155001)).
  Thus a curved dust background does not license importing a flat gauge
  quotient.
- Hoehn identifies lattice gravitons as gauge-invariant propagating
  curvature degrees of freedom only after a flat-background canonical
  constraint analysis
  ([arXiv:1411.5672](https://arxiv.org/abs/1411.5672),
  [DOI:10.1103/PhysRevD.91.124034](https://doi.org/10.1103/PhysRevD.91.124034)).
  A common finite spectral decomposition is not that construction.
- Christiansen relates the quadratic three-dimensional Regge action around a
  Euclidean metric to `curl^T curl` and proves convergence of eigenpairs in
  that finite-element setting
  ([arXiv:1106.4266](https://arxiv.org/abs/1106.4266)).
  This motivates an intrinsic spatial label but does not identify the current
  Lorentzian four-dimensional dust operator with `H_3`.
- De Felice and Fabri evolve a generalized 600-cell closed cosmology with
  more variables using a Sorkin scheme
  ([arXiv:gr-qc/0106077](https://arxiv.org/abs/gr-qc/0106077)).
  The located paper does not print the present complete edge-sector
  commutator census.

No located primary source computes the exact current `600`-cell integer
intrinsic matrix against the present finite-height dust `Gamma,Omega`
operators.  Search absence is not proof of novelty; external novelty remains
**OPEN**.

## KNOWN / CONTROL / OPEN

- **KNOWN ALGEBRA:** a matrix commutes with a Hermitian matrix exactly when it
  preserves all of the latter's spectral projectors.
- **KNOWN ALGEBRA:** the identity part of `H_3` drops from its commutator, so
  (1) can use the exact integer `B` without transcendental angle fitting.
- **DERIVED CONTROL:** `L=ker B` is the literal scale line and is invariant
  under every current temporal operator, so the quotient is canonical.
- **DERIVED CONTROL:** all four schedule pairs and seven minimal sectors are
  mandatory; no sector or schedule may be selected after inspection.
- **OPEN:** whether either commutator vanishes on the complete quotient.
- **OPEN:** the full multiset of the `4 x 7 x 2 = 56` classifications.
- **OPEN:** external novelty.

## Framing attack

The label “spatial stiffness” would be too strong here.  The current

```text
Omega=M^-1 V
```

already comes from the complete four-dimensional slab action and includes
background, extrinsic and matter effects.  The separately constructed `H_3`
is the Hessian of the intrinsic three-dimensional Regge curvature functional.
It is not proved to be the spatial term of a separated four-dimensional wave
operator, and adding it to `Omega` would risk double counting.

Consequently:

- a zero commutator establishes only a common finite structural mode label;
- it does not establish a scalar/vector/tensor split, gauge invariance,
  propagation, stability, a dispersion relation or a limiting speed;
- a resolved nonzero commutator is nevertheless decisive against the simple
  proposal that intrinsic `H_3` modes diagonalize the current recurrence;
- selecting only favorable eigenspaces after seeing a mixed census is
  forbidden.

The exact physical mode problem remains **OPEN** even after a positive
structural result.  A physical claim still requires an independently derived
constraint/tensor observable carrier and refinement stability.

## Prior-art verdict

The proposed calculation is licensed only as a **STRUCTURAL simultaneous-mode
test** and a possible **BOUNDED NO-GO** for one spectral shortcut.  It is not
licensed as a graviton or dispersion calculation.
