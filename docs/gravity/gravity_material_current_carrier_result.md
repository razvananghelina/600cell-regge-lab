# A finite conserved-current carrier that detects artificial material motion

Date: 2026-09-07. Exact primary **121/121**, independent **112/112**.

## Verdict and scope

**DERIVED CONDITIONAL:** the declared lowest-order facet-flux matter space
on the existing subdivided chamber product has nonzero admissible material
variations. Its weak equations accept constant freely moving Minkowski
currents and reject the already known expanding mesh-following volume flow.
Two mechanically different constructions agree on every reduced equation
after exact change of basis, not merely on one nonzero entry.

This is a finite matter variational building block for the joint successor.
It is NOT a solved coupled Regge-fluid history, a proof that weak equations
enforce exact geodesics, general vortical dust, global H4 gluing, or new
physics selected by the 600-cell. The material law and numerical space
remain **STRUCTURAL** inputs. The old geometry and evolution machinery
remain reusable; no old scientific verifier was rerun.

## Complete hypotheses

The [preregistered protocol](gravity_material_current_carrier_protocol.md)
specifies a single local reference material tetrahedron `0,e1,e2,e3`,
unit reference interval, and both opposite staircase orders. It uses the
unrefined product and the ALREADY EXISTING spatial barycentric subdivision
inside that tetrahedron, not a new global refinement level. Its 15 spatial
subset barycenters and 24 child tetrahedra give 96 spacetime 4-simplices.
This is a local chamber with prescribed lateral flux, not an implicit
H4-invariance theorem. Reference duration is not physical time selection.

The matter variables are signed integrated fluxes F on tetrahedral facets,
with exact cell incidence `D3*F=0`. Lowest-order Whitney 3-forms / RT0
currents are used. Closure removes the local linear part, leaving a
constant vector density j per simplex. Require a nondegenerate Lorentzian
metric, a common future orientation and strictly timelike currents.

The supplied reference density is 6, giving parent mass one. The old-source
restriction here covers uniform child density, not arbitrary affine density.
Boundary comparisons use the flux induced by EACH tested current; the
constant physical current and reference current do not share boundary data.
In particular, a constant physical current can cross the moving lateral
boundary. It is not mislabelled a no-through-flow solution.

## Exact dimension counts: nonvacuity is essential

| Local carrier, either order | Cells | Facets | Boundary / internal | Variations, all boundary fixed | Variations, bottom and lateral fixed |
|---|---:|---:|---:|---:|---:|
| Single tetrahedron product | 4 | 17 | 14 / 3 | 0 | 0 |
| Existing subdivided product | 96 | 300 | 120 / 180 | 85 | 108 |

The subdivided boundary has 24 bottom, 24 top and 72 lateral facets.
The connected dual graph gives internal rank 95 and cycle dimension
`180-95=85`. Releasing the 24 top fluxes adds exactly 23 independent
redistributions; total mass remains fixed. The independent augmented
dual graph and its complete cycle basis confirm both the 108-dimensional
space and rank 23 of its top-flux projection.

These are current coefficient counts, NOT physical particles, graviton
polarizations or propagating modes. The unsubdivided fixed-boundary test
has no variation at all. Every feasible current is then weakly stationary,
including the known artificial one: that apparent success is VACUOUS.
This negative closes that particular validation argument, not RT0 on a
larger mesh or a different boundary-value problem.

## Finite action and derivatives

Let N_f be the metric-independent reference flux row
`N_f*j=det[j,v1-v0,v2-v0,v3-v0]/6`. Any four local facet rows reconstruct
j uniquely; closure supplies the fifth. Every reconstructed variation
was checked against all five fluxes, all cell conservation equations and
the fixed boundary values.

With V the reference four-volume and `s=sqrt(-j^T G j)`, the matter term is

```text
S_m/(8*pi) = -sum_cells V*s,
d_j (S_m/(8*pi)) = V*G*j/s,
d_G (S_m/(8*pi))[H] = V*j^T H*j/(2*s),
H_j = V*(G/s + (G*j)*(G*j)^T/s^3).
```

All four current derivatives, ten independent metric derivatives, the
full local Hessian and its radial null identity are checked symbolically.
Metric reconstruction from signed squared edges is affine in each cell;
thus these give the matter-side geometry derivatives by the chain rule.
No coupled Regge Hessian or solve is claimed in this audit.

At reference flow `j=6*e_time`, the action equals the existing child P1
strut source exactly, retaining its factor 8*pi. Unit mass crosses both
temporal boundaries with the appropriate orientation. The earlier
unrestricted-metric source identity remains the general proof; the present
flat controls verify its implementation in the finite current variables.

## Calibrated weak equations, with all entries retained

Flat controls have duration 1/10, top dilation 1 or 101/100 and physical
constant current `(1/10,0,0,1)`. The primary pulls that current to reference
coordinates with the vector-density Piola rule. Omitting its determinant
would be a different, nonconservative problem. The independent calculation
works wholly in physical Minkowski coordinates and reconstructs currents
from barycentric facet gradients and simplex volumes.

The static reference flow and constant physical flow in both static and
moving domains pass every fixed-boundary equation. In the moving reference
case, the actual 85-dimensional space detects nonstationarity for both
orders. The primary RREF basis has 30 nonzero entries in either order.
The independent graph-cycle basis has 36 and 30: entry counts depend on
basis and are NOT evidence of a differing number of physical modes.
An exact basis transport proves all 85 derivatives agree in each case.

For example, one independent forward-cycle derivative of S_m/(8*pi) is

```text
-sqrt(898)/3592 + sqrt(1597)/6388 < 0.
```

The sign follows from `sqrt(898)/3592=1/(4*sqrt(898))` and
`sqrt(1597)/6388=1/(4*sqrt(1597))`, with 1597>898. This is an exact descent
direction, not a tolerance decision. All cells are strictly future timelike,
so sufficiently small variations of either sign remain admissible. This
does not promise that an arbitrary finite Newton step remains timelike.
The exact vectors and both bases are preserved in the artifacts.

Passing these controls is necessary evidence of sensitivity, not a theorem
that every finite stationary current is a collection of exact free paths.
The latter would require stronger consistency/convergence or trajectory
analysis and remains **OPEN**.

## What the coupled successor now needs

The finite flux space and matter action are explicit. The next task is to
form the joint geometric/current boundary canonical problem on the accepted
fine seed, not solve another static level or repeat flat controls.

Three matters must not be silently decided by a solver:

1. Glue the local chamber currents with the correct orientation/reflection
   signs if using an H4-symmetric sector. Zero normal lateral flux is a
   disclosed restriction, not already a global current theorem.
2. Derive the boundary conjugate to mass flux and specify incoming
   material potential / flow data as well as incoming geometric momentum.
   Releasing top masses with no conjugate data imposes natural boundary
   equations; it does not automatically define a physical successor.
3. Preserve the nonzero total mass class globally and distinguish potential
   dust from vortical matter. On a closed S3 slice, taking every flux to be
   globally exact would give zero total mass by Stokes. Use a supplied
   nonzero-class representative plus allowed zero-class variations.

The geometry-current equations must then be solved together, including
all retained internal and junction equations, with no source retuning.
The homogeneous successors and old two-step response do not already
include these current variables. No derived tick, c, G or wave sector follows
from the present result.

## Literature, status and reproducibility

[Arnold--Falk--Winther](https://arxiv.org/pdf/0906.4325), section 5.1.3,
theorem 5.4 and section 5.5 supplies the finite-element structure.
[Brown](https://arxiv.org/pdf/gr-qc/9304026), (2.2)--(2.8), gives the
current action and explains why omitting advected labels restricts the
variational model to potential flow. Neither result is a project discovery.
Post-result searches used relativistic dust Raviart--Thomas, conserved
Whitney current and mixed/nonconforming equivalence. The latter has known
elliptic precedents, for example [Hu--Ma](https://arxiv.org/abs/1401.0977);
no such equivalence or stability theorem is imported for Lorentzian dust.
Search absence does not establish novelty.

- **DERIVED CONDITIONAL:** counts, action implementation and calibrated
  weak-equation sensitivity, independently corroborated.
- **STRUCTURAL:** external classical dust law, RT0 truncation, fixed
  reference measure, local boundary data and potential-flow sector.
- **OPEN:** global lift, coupled evolving solution, exact-path equivalence,
  convergence, wave observables, constants and external novelty.
- No number or count is promoted as a **PATTERN** of particle physics.

| Stage | Commit | Outcome |
|---|---|---|
| Prospective protocol | `549ce32` | before new calculation |
| Primary source/registration | `d6b0be1` | before execution |
| Primary artifact | `10f1a20` | first run 121/121 |
| Independent source/registration | `18d39a0` | parse error before science |
| Failure preserved | `991fc79` | no passing run claimed |
| Syntax-only correction | `bc8b6d5` | before next execution |
| Independent artifact | `ec2be04` | corrected run 112/112 |

The [execution ledger](gravity_material_current_carrier_execution_ledger.md)
preserves the syntax failure. Counts are assertions, not independent
physical experiments. The primary was not rerun. No full suite, PDF,
external push, old root search or new global refined mesh was run.

Targeted governance: theory map 17/17 (45 routes, 49 hard edges), layout
7/7, actual registry-only guard 293 unique entries. This is not a full-suite
pass count. The maps, Mermaid source and current-status bookmark were
updated with this consolidated result.

Primary JSON SHA-256:
`28746b4f66161d1ed05c0f64960049fa76d8bbf541cf126b2e4a6487ee30e8cb`.
Independent JSON SHA-256:
`ac4336487140d4a57494fd5a6d502001f8ec12550773522c3e8ca2672156fd7f`.
