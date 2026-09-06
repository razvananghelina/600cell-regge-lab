# Gate and protocol: prescribed dust, unknown initial geometry

Date: 2026-09-06. Starting state `303bb9a`.

## Repository and primary-literature gate

Searched the map and gravity notes for prescribed/fixed mass, local
curvature mass, conformal initial data, time symmetry, Yamabe/Lichnerowicz,
refined constraints and mass/radius matching. Reusable controls:

- `gravity_600cell_refined_local_curvature_mass_result.md`: on the fixed
  projected barycentric metric the local static equations select masses
  K_v/(8*pi), with nonuniform P1 density contrast 2.9195. This does not
  solve for a metric supporting masses fixed beforehand.
- `gravity_600cell_complete_nested_displacement_result.md`: geometric
  refinement maps exist; matched on-shell states remain open.
- The conformal/York and coarse constraint-quotient no-gos do not forbid
  using a disclosed conformal metric family to construct initial data.
  We do not classify its variables as gauge or physical polarizations.
- `gravity_vertex_temporal_residual_result.md`: the fixed concave family
  has a temporal-only particle defect. New initial constraints will not
  automatically solve free particle motion.

[Gentle, *Simplicial Brill wave initial data*](https://arxiv.org/pdf/gr-qc/9901071),
section 3, equations (17)--(18), solves time-symmetric vacuum Regge initial
constraints for vertex conformal factors. Its tetrahedral lattice and
vacuum equations are not our compact S3 dust problem. **KNOWN:** solving
initial constraints for metric variables, including this particular
edge conformal interpolation. **CONTROL:** old fixed-metric curvature
balance and regular tetrahedra. **OPEN:** a positive prescribed-dust metric
on the declared refined carrier. No claim of external novelty.

## Exact question and complete hypotheses

Keep the abstract projected barycentric boundary K0=sd(K600), with
14400 congruent rank-ordered tetrahedra, rank populations
N=(120,720,1200,600), and six fixed rank-pair edge incidences. Drop the
additional requirement that the NEW metric remain the original projected
unit-sphere chordal metric. Retain the existing zero-Lambda Lorentzian
Regge action and vertex proper-length source. We test spatial
time-symmetric initial-constraint compatibility, independently corroborated
as internal stationarity of a static product fill with fixed boundaries.
This is NOT stationarity of a repeated static history at its seams.

Fix total positive mass M=1 as an external unit. Give every rank-r vertex
the fixed mass mu_r=M/(4*N_r), so each rank has total mass M/4. These are
unchanged during the solve. All chambers are congruent in the allowed
rank-symmetric family; each contributes one quarter of its volume to
each vertex in the P1/barycentric volume convention. Consequently

```text
V_v = (14400/N_r)*V_tet/4,
mu_r/V_v = M/(14400*V_tet)
```

is independent of rank for EVERY admissible metric in this family. This
is an exact incidence statement to verify, not an assumption that the old
coordinate density stays uniform after arbitrary deformations. The
distribution across future refined carriers is not specified here.

Construct original unit-sphere chord lengths d_rs from normalized nested
face sums of a regular 600-cell tetrahedron with vertex dot product
(1+sqrt(5))/4. Let K_ref=sum_e d_e*epsilon_e. The reference length unit is
lbar_rs=(8*pi/K_ref)*d_rs, fixed before solving: its total curvature equals
8*pi for M=1 but its four local constraints need not hold.

Use the known, explicitly declared conformal initial-data ansatz

```text
l_rs = lbar_rs * ((psi_r+psi_s)/2)^2, psi_r>0.
K_r(l) = (1/2)*sum_(edges with one endpoint of rank r) l_e*epsilon_e,
K_r(l) = 8*pi*(M/4) = 2*pi, r=0,1,2,3.
```

Unknowns are four positive psi. The ansatz is STRUCTURAL, not uniquely
selected by the 600-cell or symmetry. A failure in it cannot rule out all
metrics. No spectrum target enters it. The radius is an output, not a
second fixed datum. Individual hinge deficits may have either sign;
require positive edge lengths, triangle inequalities and a positive
tetrahedral Gram matrix, NOT positive deficit at every edge.

## Primary implementation and controls

Use only the frozen local geometry and incidence metadata from
`gravity_600cell_refined_canonical_map_feasibility.json`, SHA
ab6209bc745b4c988b59b8c0416522dd2e4a434f17f4cfd596df817bb48ff02e,
and the old curvature artifact, SHA
180010a79177ba16620ebea9847443c57a7a6d2d8a3df71ad6ecb83f454ef091.
No old verifier or root census is executed.

1. Prove exact mass/dual-volume uniformity and total mass conservation.
   Derive the projected nested-face lengths. Reconstruct the tetrahedral
   Gram matrix, barycentric conormals and all six interior dihedral angles.
   Recover the old four curvature fractions to their stored precision.
2. Known-answer control BEFORE new roots: regular tetrahedron angles
   acos(1/3), positive volume, and uniform regular-600-cell vertex balance.
   A deliberately corrupted endpoint mass must fail the local constraint;
   the frozen projected metric must fail homogeneous P1 constraints.
3. Solve in x_r=log(psi_r), using damped Newton steps that remain in the
   positive Gram domain. Four seeds, frozen now: (0,0,0,0), all log(3/4),
   all log(5/4), and (1/100,-1/100,1/100,-1/100). Repeat at 80 and 120
   digits. At most 40 Newton updates per seed and 30 halvings per update;
   use strict residual decrease. Root residual gates 1e-60 and 1e-100.
   No additional seeds or tolerance changes after seeing results.
4. Record EVERY seed, including exceptions/failure and iteration count.
   A failed numerical search is OPEN, not a nonexistence proof. If a
   common admissible solution exists at both precisions, report the full
   psi, six lengths, six deficits, rank/per-vertex residuals, volume,
   equal-volume radius, mass and density, and Jacobian singular values.
   Seed agreement supports only local numerical reproducibility, not
   global uniqueness or selection of a canonical physical state.
5. Differentiate all four constraints with respect to x. Verify the exact
   common-scale derivative and check a finite-difference directional
   derivative with fixed step 1e-12 (relative gate 1e-20). Report the
   Jacobian without interpreting small singular values as gauge.
6. Global covariance control: l -> (3/2)*l, M -> (3/2)*M preserves the
   equations. No absolute mass, c, G, Planck normalization or tick is derived.

## Mechanically different corroboration, before acceptance

Do not import the primary verifier or its conormal curvature function.
Use the existing complete FOUR-dimensional Lorentzian action definitions
only, loaded without executing their old tests. Source SHA
89aab727792e20a81e7577e0425f8fa4b1e84e2a7ae66caa9e79a4aebf3581e7;
frozen full incidence artifact SHA
283be37bc7530a3cc4fce9e279272359f107f09fb7b1b0eaff141059bfb4e018.

1. Read saved candidate edge lengths only after the primary result is
   committed. Construct its static Lorentzian product: old=new=l^2,
   cross=l^2-tau^2, rho=tau^2. Masses remain M/4 per rank. Evaluate all
   four independent vertical and six cross-diagonal gradients for the
   order (0,1,2,3) and its reverse, at tau=1/100 and 1/200, 80/120 digits.
   No new full combinatorial census: parse the committed unmixed complete
   incidence signatures. The action domain is the same abstract carrier.
2. Check direct action residuals with unit floor, 1e-50 and 1e-90, retaining
   complex branch contamination. Assert every 4-simplex Gram matrix has
   Lorentzian inertia and the original signed-angle identities hold. Check
   all cross coordinates are nonzero to avoid a logarithmic derivative
   concealing an unconstrained zero edge coordinate.
3. Independently reconstruct Euclidean coordinates from the six lengths
   and compute dihedral angles by cross-product face normals. Compare
   the action vertical gradient to tau*(K_r-2*pi)/2. Check volume and
   positive uniform P1 density without primary geometry functions.
4. Reconstruct the uncorrected reference lengths independently; with the
   SAME fixed M its P1 residual must remain nonzero. Deliberately move
   1/100 of total mass from rank 1 to rank 0; total mass stays fixed but
   the local equations must fail. Consistent schedule reversal must pass.
5. Verify one direct action derivative, not just the Schlaefli-assembled
   gradient, by symmetric log-rho differences h=1e-10 and h/2 with
   Richardson extrapolation; unit-floor gate 1e-30 at 80 digits. This is
   a derivative check, not a new solve. No adjustment of geometry or mass.

Both primary and independent sources must be registered and committed
before their respective execution. Preserve failures before any diagnosis.

## What each outcome means

If independently corroborated, this is DERIVED NUMERICAL initial
compatibility in a disclosed STRUCTURAL metric family. It would refute
the stronger interpretation that the fixed P1 masses themselves cannot
support this abstract carrier. It is not a formal interval existence or
uniqueness theorem, and not yet a refined finite-time solution.

Remaining gates: initial extrinsic/canonical data, the particle equations,
full evolving edge equations, coherent mass transfer across refinements,
and actual gauge-invariant propagating modes. The existing bounded no-gos
remain true for their old metrics and states. Success does not select the
conformal ansatz or derive a physical tick. Failure or disagreement is
recorded OPEN with the exact tested family and seeds, never generalized.

No full suite, PDF, large Hessian or old root search is authorized.
