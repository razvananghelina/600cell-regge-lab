# Frozen primary protocol: geometric flat Regge symbol and Einstein control

Date: 2026-09-06. Prior-art gate: `184e668`.

## Carrier, variables and convention

Retain every hypothesis of the prior-art note. Coordinate order is
(time,x,y,z). The Lorentzian step lengths are (1/2,1,1,1), squared metric
weights (-1/4,1,1,1); the Euclidean control uses (1,1,1,1). Every permutation
of the four axes supplies one chain simplex in a unit coordinate cube.
An edge is recorded by its lower anchor and nonzero binary direction mask
1,...,15. Variables are signed squared-length perturbations, not logarithms
or relative lengths. Fourier convention is exp(i*k dot anchor).

The action convention is the repository's Lorentzian
`-i*sum_h A_h*(2*pi+sum_sigma theta_sigma,h)`, where A is the continued
square-root area and theta is minus the Euclidean interior angle continued
to the Lorentzian branch. The Euclidean control omits the -i prefactor.
The local flat Hessian is the area-gradient times angle-derivative sum;
the background deficits vanish and their area-Hessian term is zero.

## Exact geometry route

Use rational Gram matrices from the embedded simplex vertices. Let B have
barycentric covector columns (-1,-1,-1,-1), e1,...,e4 and C=B^T*G^-1*B.
For the angle opposite vertices a,b derive its edge derivative using C
and dC=-B^T*G^-1*dG*G^-1*B. Use the complementary-minor identity relating
`C_aa*C_bb-C_ab^2` to hinge area squared and det G to cancel roots in the
local Hessian. Continue the Euclidean expression with the declared -i
factor. No rational reconstruction of numerical coefficients is allowed.

Assemble the complete translation stencil for the 15-by-15 Hessian H and
the hinge-by-edge curvature derivative K. Use all triangles and all 24
simplices, grouping only translation-equivalent records. Report actual
counts. Do not delete a row, edge type, or unfavorable eigenmode.

Verify:

1. all local signatures, nonzero required minors, and the complementary-
   minor identity; local and global reciprocity;
2. exact stencil-coefficient identities H*Y=0 and K*Y=0 for
   `Y_b,mu=2*metric_weight_mu*b_mu*(exp(i*k dot b)-1)`;
3. the full hyperbody-diagonal Hessian row/column. Test whether its
   curvature response vanishes too, rather than declaring it gauge;
4. ranks at the frozen generic phases
   `(3+4i)/5, (5+12i)/13, (8+15i)/17, (7+24i)/25`.
   Expected gauge rank four and Hessian rank ten are disclosed known-
   control expectations, not permission to manufacture that quotient.

If an accidental Hessian null carries curvature, record it separately.
It is not a physical tensor wave merely because curvature is nonzero.

## Long-wavelength metric control

Fix the dictionary by the first variation of squared geodesic length of
a smooth Fourier metric perturbation along the background straight edge:

```text
delta q_b = (dX_b^mu*dX_b^nu*h_mu,nu)
            *exp(i*k dot b/2)*sinc(k dot b/2).
```

This is a declared external metric interpolation, not fitted Schur
coefficients. Keep all ten symmetric metric components and every edge.
Expand its contraction with H to orders zero, one and two in k. Report all
coefficients and compare the entire quadratic symbol with the linearized
Einstein operator, not just a favored transverse mode.

The normalization target is fixed by `sum A*deficit=(1/2) integral R`:

```text
H_metric(h_a,h_b) = -(cell_volume/2) * h_a,mu,nu * G_linear(h_b)^mu,nu,
```

where the Fourier covector in physical coordinates is
`p=(2*k_time,k_x,k_y,k_z)` for the Lorentzian control and p=k for the
Euclidean control. Derive G_linear explicitly with the relevant metric.
No overall amplitude is fitted after comparison.

Check off-shell gauge and on-shell null spaces of this leading operator:
Lorentzian p=(1,0,0,0), (0,1,0,0) and (1,1,0,0); retain the special
zero-momentum case separately. On the nonzero null covector, verify that
two additional independent tensor polarizations survive after the four
gauge directions and have nonzero linearized Riemann curvature.

Controls must reject (a) labeling the accidental lattice null as gauge,
(b) a non-gauge metric perturbation as a coordinate displacement, and
(c) adding a mass term to the expected massless operator. These are known
controls, not discoveries about the 600-cell.

## Finite frequency: frozen next object, not an imported scalar dispersion

Only after this complete operator calibration, examine the fixed spatial
phase `(3+4i)/5` in x, with unit phases in y,z. The temporal phase z is a
variable, not fixed by a desired wave equation. An exact reduced determinant
may remove the explicitly known all-frequency null directions only for
locating additional characteristic roots, and must retain their separate
curvature ledger. Its specific algebraic reduction and root tests require
a follow-up protocol before execution. Do not assert an exact finite
dispersion from the continuum result.

## Evidence and failure rules

Register `verify_gravity_flat_regge_wave_control.py` before running it and
write `gravity_flat_regge_wave_control.json`, including the exact stencil
or a separately hashed machine-readable coefficient artifact. A failed
comparison remains OPEN and is committed before diagnosis. Reusing the
existing angle implementation is reserved for an independently frozen
cross-check, not the primary derivation.

Acceptance requires mechanically different corroboration, including the
declared angle convention and the long-wavelength normalization. Only
targeted checks and affected governance guards; no full suite, no PDF,
no curved-background census. Passing does not complete the physics goal.
