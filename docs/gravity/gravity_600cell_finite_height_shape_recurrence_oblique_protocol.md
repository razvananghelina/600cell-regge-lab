# Target-disclosed adversarial protocol: oblique shape-invariance resolution

Date: 2026-08-23

Status: **PREREGISTERED AFTER THE PRESERVED FIRST FAILURE, BUT BEFORE ANY
ACTION-METRIC OBLIQUE PROJECTOR OR OBLIQUE LEAKAGE RESIDUAL WAS COMPUTED.**

The blind primary run is preserved at commit `101634f`.  It returned
`CURRENT_SHAPE_RECURRENCE_CONTROL_FAILED`, `7/9`, because two equivalent
residuals received different threshold labels in `8/56` operator cells.  It
also disclosed `36/56` cells classified `MIXING_RESOLVED` by both formulas.
This follow-up is therefore target-disclosed and can corroborate or refute
that obstruction; it cannot restore the blind status of the observation.

## Frozen inputs

```text
reproducible/gravity_600cell_finite_height_shape_recurrence.json
  4fe7467fef4674e7ce78e05fa2fc82287a1dcbbbcf89b1aaade821bd2f410ae5

reproducible/verify_gravity_600cell_finite_height_shape_recurrence.py
  b993895109eab3161dced9a76422c5cd944ebb1b2b520ce0d1d0b4751a80f396

reproducible/gravity_600cell_finite_height_jacobi.json
  3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036

reproducible/gravity_600cell_finite_height_jacobi.npz
  64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a

reproducible/verify_gravity_600cell_dust_full_boundary_tangent.py
  c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571

reproducible/verify_gravity_global_regge_orbits.py
  ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf

commons/cell600.py
  840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7
```

The verifier may extract the primary script's audited carrier-reconstruction
functions, but it may not extract its `W` construction, either primary
invariance formula, companion construction or classifications.  The decisive
calculation below does not construct `W` at all.

## Complete hypotheses and enumeration

Retain exactly the primary hypotheses: fixed regular 600-cell, the first two
accepted branch-B slabs at `v=3/2`, conserved homogeneous dust, zero-`Lambda`
Lorentzian Regge action with boundary term, the four schedule pairs, seven
minimal sectors, central `K12` matrices and frozen three-level errors, with no
constraint quotient, independent dust perturbation, refinement, spatial
operator or continuum target.

Enumerate all

```text
4 schedule pairs * 7 sectors * 2 operators = 56
```

oblique residuals.  No sector may be selected from the disclosed primary
mixing list.

## Mechanically different invariant-subspace test

For each sector let `U` be the independently reconstructed orthonormal basis
of the literal conformal image `K=im C`.  For a current cell put

```text
H = (M+M*)/2,
G = U* H U.
```

Only a resolved invertible `G` licenses the action-metric oblique projectors

```text
K_H = U G^-1 U* H,
P_H = I-K_H.
```

They satisfy

```text
range(K_H)=K,
range(P_H)=ker(U*H)=S_H.
```

For `X=Gamma,Omega`, shape invariance is exactly equivalent to

```text
R_H(X) = K_H X P_H = 0.
```

This test uses neither a null-space basis `W` nor an Euclidean best-fit
projection.  It is mechanically different at the decisive step.

## Frozen error propagation

Reuse the primary conformal-subspace error `eta_K` and the source errors
`epsilon_H=epsilon_M`, `epsilon_X` frozen in the Jacobi JSON.  Put

```text
epsilon_G = epsilon_H
          + 2 eta_K (||H||+epsilon_H)
          + 1000 eps n max(1,||G||).
```

Require

```text
sigma_min(G) > 100 epsilon_G
```

and `1-||G^-1|| epsilon_G>0`.  Then

```text
epsilon_D = ||G^-1||^2 epsilon_G
          / (1-||G^-1|| epsilon_G).
```

Propagate products sequentially.  For midpoint products `AB` with operand
errors `e_A,e_B`, use the frozen helper

```text
product_error(A,B,e_A,e_B,m)
 = e_A (||B||+e_B) + ||A|| e_B
 + 1000 eps m max(1,||A|| ||B||).
```

Apply it in this order:

```text
F = U G^-1,
Q = F U*,
K_H = Q H,
P_H = I-K_H,
Y = K_H X,
R_H = Y P_H.
```

Use `eta_K` as the error of both `U` and `U*`, `epsilon_D` for `G^-1`,
`epsilon_H` for `H`, `epsilon_K` plus the identity-subtraction floor for
`P_H`, and the source `epsilon_X` for `X`.

Before any invariance interpretation, require the midpoint identities

```text
K_H^2-K_H,
K_H U-U,
U*H P_H
```

to be zero-consistent under errors propagated by the same helper.

Classify every `r=||R_H||2` by the unchanged bands

```text
r <= 10 epsilon_R   INVARIANT_CONSISTENT
r > 100 epsilon_R   MIXING_RESOLVED
otherwise           INVARIANCE_OPEN.
```

The disclosed eight boundary cases are not required to change label.

## Controls

Use the exact two-dimensional control

```text
H = diag(2,-3), U=(1,0)^T.
```

For `X_good=diag(4,5)`, the oblique leakage is exactly zero.  For

```text
X_bad = [0 1]
        [0 0],
```

it is nonzero.  With a frozen `1e-16` input envelope the two cases must be
classified `INVARIANT_CONSISTENT` and `MIXING_RESOLVED`, respectively.

The verifier also requires exact input hashes, all `56` decisions and a
target firewall excluding desired counts, spatial spectra, `c`, `G`, Planck
and particle data.

## Frozen outcome ladder

1. `CURRENT_SHAPE_OBLIQUE_CONTROL_FAILED` for provenance, geometry,
   projector-regularity, projector-identity or exact-control failure;
2. `CURRENT_SHAPE_OBLIQUE_OPEN` if no residual is resolved nonzero and at
   least one residual is open;
3. `CURRENT_SHAPE_OBLIQUE_MIXING_REPRODUCED` if at least one of the complete
   `56` oblique residuals is `MIXING_RESOLVED`;
4. `CURRENT_SHAPE_OBLIQUE_INVARIANCE_CONSISTENT` only if all `56` are
   invariant-consistent.

Outcome 3 is sufficient to refute the universal current action-relative
shape closure.  It does not license projection onto `S_H`; consequently no
shape companion or shape root is computed in this resolution.

## Interpretation ceiling

A reproduced obstruction is a **DERIVED COMPUTATIONAL BOUNDED NO-GO** for the
specific shortcut

```text
literal conformal incidence + H_M-orthogonal complement
    => autonomous current shape recurrence.
```

It does not refute the complete current Jacobi recurrence, Regge gravity,
oriented/Hodge carriers, constraint-reduced observables or a different
action-selected invariant carrier.  It derives no graviton, dispersion law,
speed, absolute tick, `G` or Planck unit.  No full-suite run is authorized.
