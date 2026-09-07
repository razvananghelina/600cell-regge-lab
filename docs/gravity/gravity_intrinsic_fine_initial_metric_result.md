# Conserved material admits a relaxed fine initial metric

Date: 2026-09-07.

Follow-up: the separately preregistered
[fine 4D action audit](gravity_intrinsic_fine_product_action_result.md)
now passes `66/66` plus independent `85/85`. It corroborates every internal
product equation, not the nonstationary junction or freely moving matter.
The spatial result below retains its original scope; its proposed 4D test
has been completed and must not be rerun.

## Result and exact boundary

**DERIVED NUMERICAL within a disclosed STRUCTURAL metric family:** the
intrinsic subdivision of the corrected K0 seed admits an admissible metric
satisfying every declared nodal spatial initial constraint, with all
material masses fixed beforehand. The primary passes **21/21** and the
mechanically different Cartesian/star implementation passes **27/27**.

This is a new solved initial-constraint level, not merely weak projection
of the old equations. It removes the unchanged-metric obstruction by
changing the metric, not by dropping fine equations or changing the source.
It is NOT yet a complete 4D on-shell background, a finite history, free dust,
a convergence theorem, physical wave propagation or a derived clock.
The old unchanged-metric no-go remains true under its original hypotheses.

## Complete problem

Use K0=sd(K600), the fixed corrected six-length reference metric from the
previous initial solve, and its intrinsic subdivision Kfine=sd(K0).
The fine counts are (62880,408480,691200,345600). This is not projected K1.
There is no spatial boundary. All 14400 reference chambers carry equal
material mass 1/14400; all 24 children of each carry 1/345600. M=1 is an
external unit. P1 mass integration fixes every fine nodal weight before
relaxation. Physical child density is its fixed mass divided by its new
volume; it is not reset to uniform after solving.

The material is initially comoving and the spatial problem is taken at
zero extrinsic curvature. The declared endpoint-half localization is

```text
K_v = (1/2) sum_(e incident v) l_e epsilon_e,
K_v = 8*pi*m_v.
```

The normalization is inherited from the repository action/source
convention. It is not a claim that this localization is uniquely physical
on arbitrary irregular meshes. Its prior direct 4D confirmation was on K0;
it is not automatically inherited by this new fine geometry.

For each nonempty subset S of the four old chamber ranks, introduce one
factor u_S. Its population is N_S and its fixed nodal mass is
1/[4*binomial(4,|S|)*N_S]. The 50 nested subset pairs carry lengths

```text
l_ST = lbar_ST * exp((u_S+u_T)/2).
```

All 15 factors are unknown, including the four old-node factors. The
family is a disclosed known conformal parameterization, not an output of
the field equations. It differs from the older arithmetic-psi seed family.
No six coarse-length constraints or associated multipliers are imposed.
The old marked path lengths are outputs, not targets. This does not solve
an improved action at fixed coarse data or preserve the old numerical
coarse geometry exactly.

H4 acts transitively on the rank-ordered old chambers. An old face of a
given rank subset, and hence its barycenter, can be mapped to any other of
that type by extending both to chambers. The inherited metric, the fixed
material measure and the new subset factors are invariant under this
action. Thus each type consists of vertices with identical residuals.
Vanishing of all 15 type equations implies all 62880 individual nodal
equations in this family; it is not cancellation of different residuals
inside an aggregate. It does not prove stability under arbitrary
symmetry-breaking perturbations, or identify 15 physical degrees of freedom.

## Frozen solve and independent numerical evidence

The zero and prescribed alternating seeds each converge at 80 and 120
digits, with 6 and 7 updates respectively. No rejected Newton halving was
needed. The first seed supplied the displayed candidate, without selection
by radius, density, closeness to the old geometry or desired spectrum.
Agreement of these four runs is not a uniqueness theorem.

The primary evaluates inverse-Gram conormal angles and their analytic
derivatives. Before solving, regular-tetrahedron calibration passes and
the unchanged reference reproduces the existing new-rank obstruction
(+1/4,+1/4,-1/4,-1/4). Fixed-step derivatives, Schlaefli symmetry and the
common-scaling derivative check the Jacobian. Its normalized singular
values range from about 0.8006 to 8594.0, condition number about 10735.
This is a conditioning diagnostic, not a gauge count or uniqueness proof.

The independent implementation imports no primary function. It builds
reference Cartesian barycenters, reconstructs each changed tetrahedron by
trilateration, obtains dihedrals from outward cross-product normals, and
sums each individual vertex star. Recursively generated bit-mask chains
and material quadrature independently reproduce every population and mass.
All 50 edge lengths/deficits and all 24 child volumes agree. Its maximum
relative nodal residual is about 2.11e-74 at 80 digits and 2.35e-114 at
120 digits; the latter reflects rounding the saved root for transfer.

Orientation reversal leaves the result unchanged. The unchanged reference
fails the fine equations with maximum relative residual 1.9678. A positive
total-mass-preserving redistribution between two node types produces
residual 0.001603 and is rejected. Independent finite differences of EHR
confirm the conformal curvature gradient, not the Lorentzian dust action.
No interval existence or global uniqueness certificate is claimed.

## Measured changes, not fitted observables

All child Gram matrices are positive definite. There are 19 negative
individual hinge-deficit types among the 50, despite positive nodal source
curvatures. Positivity of every sectional hinge deficit was not required;
no hinge or equation was discarded after inspecting its sign.

| Marked old edge | Length change from the corrected reference |
|---|---:|
| 0--1 | -0.1757% |
| 0--2 | -0.1593% |
| 0--3 | -0.2234% |
| 1--2 | +0.2103% |
| 1--3 | -0.0555% |
| 2--3 | -0.4289% |

The new volume is approximately 1.501886 in the supplied units. Child
densities range from 0.65635 to 0.67840 (ratio 1.03361). These are outputs,
not constants of nature or a calibrated Friedmann match. The small coarse
length drift is not evidence by itself of refinement convergence. Complete
precision is retained in JSON only to reproduce the candidate.

## Literature and next physical gate

[Gentle](https://arxiv.org/pdf/gr-qc/9901071), section 3, and
[Glickenstein](https://arxiv.org/pdf/0906.1560), section 5.3 and Theorem 24,
already supply the initial-data method and the conformal curvature
mechanism. Post-result searches for prescribed Regge curvature and
barycentric initial data do not establish external novelty. This is a
repository-specific numerical construction using KNOWN mathematics.

There is a relevant warning in [Barrett et al.](https://arxiv.org/pdf/gr-qc/9411008),
section 5, printed page 10 / PDF page 10 (zero-based page 9): repeated
unrelaxed barycentric subdivision produces increasingly squashed simplices.
This single finite relaxed level does not prove a shape-regular limit or
remove that concern. Do not initiate an automatic tower just because this
solve succeeds. Any continuum test needs quality control and a declared
physical refinement map. This warning is prior art, not a new no-go derived
for the solved metric family.

Next: independently construct the unchanged complete Lorentzian action on
a product over the NEW fine metric, audit its actual internal incidence
classes and all vertical/cross equations before calling it 4D stationary.
Then specify canonical/extrinsic data and the particle/current equations
for a finite history. The static product must not be confused with
repeatable static evolution. Free matter and physical P-WAVES remain OPEN.

## Status and provenance

- **DERIVED NUMERICAL:** full nodal spatial constraint compatibility in the
  stated invariant family with fixed material weights.
- **STRUCTURAL:** source quadrature, curvature localization, comoving
  time-symmetric initial convention and conformal family.
- **OPEN:** 4D corroboration on this level, selected physical data,
  shape-regular convergence, free matter, dynamics, waves and new physics.
- **PATTERN:** none used for root acceptance; small drift is diagnostic only.

| Stage | Commit |
|---|---|
| Prior-art gate and prospective protocol | 54bcfb3 |
| Registered analytic primary before execution | 9c8f2e1 |
| Primary 21/21 artifact before comparison | ef2a7e4 |
| Registered independent Cartesian/star implementation | 068da67 |
| Independent 27/27 artifact | 6f2ed7c |

Both scientific verifiers passed on their first executions. A later
read-only one-line display of saved diagnostics had an unmatched parenthesis;
correcting that display did not execute a solver or alter any artifact.
No old scientific verifier, full suite or PDF was run. No external push.
Targeted governance passes map `17/17` (43 routes, 46 hard edges), layout
`7/7`, and the actual registry-only coverage/duplicate guard with `287`
unique entries. These counts are not a full-suite claim.
