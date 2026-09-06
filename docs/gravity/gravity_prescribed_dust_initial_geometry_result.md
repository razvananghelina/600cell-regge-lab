# Prescribed uniform P1 dust admits a corrected refined initial metric

Date: 2026-09-06.

## Result

**DERIVED NUMERICAL, in a disclosed STRUCTURAL metric family:** fixing
the dust masses beforehand does not prevent local initial-constraint
compatibility on the barycentric 600-cell carrier. A small change of the
six spatial edge lengths gives an admissible metric satisfying all four
rank equations. Direct evaluation of the unchanged four-dimensional
Lorentzian action corroborates every internal vertical and cross-diagonal
equation for two opposite schedules and two supplied durations.

Primary: `27/27`. Mechanically different corroboration: `62/62`.
Both passed on their first executions. No old scientific test was rerun.

The change from the reference lengths lies between -0.542% and +0.892%.
The masses were not changed to support the result. The old density contrast
2.9195 was a consequence of holding the old projected metric fixed; it is
not a necessary property of dust on this abstract carrier.

This is a numerical initial-compatibility result, not a formal interval
existence theorem, unique physical state, evolution solution, exact free
fall theorem, or physical wave result.

## Complete hypotheses

Keep the abstract barycentric subdivision K0=sd(K600), with 2640 vertices,
17040 edges and 14400 tetrahedra, rank populations

```text
N=(120,720,1200,600).
```

The six edge populations for ranks 01,02,03,12,13,23 are respectively
(1440,3600,2400,3600,3600,2400). All rank-ordered chambers are congruent in
the tested metric family. Use the already certified zero-Lambda Lorentzian
Regge action with boundary terms and vertex proper-length source. The
boundaries of the corroborating static product are fixed. No boundary
junction equation for repeated copies is assumed satisfied.

M=1 is a supplied mass unit, not a derived scale. Before any solve, each
rank-r vertex receives mu_r=M/(4*N_r), namely

```text
(1/480, 1/2880, 1/4800, 1/2400).
```

Each rank therefore carries M/4. In the specified barycentric/P1 volume
convention, a vertex receives one quarter of each incident tetrahedral
volume. Since there are 14400/N_r incident congruent tetrahedra per
rank-r vertex,

```text
V_v = 14400*V_tet/(4*N_r),
mu_r/V_v = M/(14400*V_tet),
```

independently of rank and of the conformal corrections. Uniform density
and mass conservation here are exact incidence consequences, not new
mass assignments after the metric solve. They do not define a mass
transport law to another spatial refinement or through time.

## Metric variables, not mass fitting

Let d_rs be the original normalized nested-face chord lengths. With
K_ref=sum_e d_e*epsilon_e, fix the reference
lbar_rs=8*pi*d_rs/K_ref. This sets its total static curvature to 8*pi for
the already fixed M=1; its local rank constraints remain unsatisfied.

Use the prospectively declared known conformal interpolation

```text
l_rs = lbar_rs*((psi_r+psi_s)/2)^2, psi_r>0,
K_r=(1/2)*sum_(edges with an endpoint of rank r) l_e*epsilon_e,
K_r=8*pi*(M/4)=2*pi.
```

The radius is computed from the resulting total volume, not imposed as a
second condition. Positive edge lengths, triangle inequalities and a
positive tetrahedral Gram matrix are required. Positive individual
deficits were not an acceptance condition, although all six happen to
be positive for this candidate.

The ansatz is a **STRUCTURAL choice** imported from known initial-data
methods. The action does not select that interpolation or eliminate
other admissible metric families. Solving its equations is not fitting
to a continuum radius or desired spectrum; no such target was used.

## Numerical evidence

The four frozen seeds all converge independently at 80 and 120 digits,
in 6--8 damped Newton updates. The first successful seed in the frozen
order, not a target-dependent selector, supplies the displayed candidate.

| Vertex rank | psi, rounded |
|---|---:|
| 0 | 1.00938536 |
| 1 | 0.99729341 |
| 2 | 0.99728340 |
| 3 | 0.99950997 |

| Edge ranks | Change from reference |
|---|---:|
| 01 | +0.668992% |
| 02 | +0.667988% |
| 03 | +0.891510% |
| 12 | -0.541583% |
| 13 | -0.319407% |
| 23 | -0.320406% |

With the stated M=1 normalization the total volume is approximately
1.48799879 and the equal-volume radius 0.42243278. These are outputs in
the supplied units, not new physical constants or a calibrated FLRW match.
The complete precision is retained only for reproducibility in the JSON.

The primary reconstructs the spatial Gram matrix and conormal dihedrals.
All four relative constraint residuals are below 4.3e-119 at 120 digits.
It checks known regular-tetrahedron angles and volume before the new
roots, reproduces the old curvature fractions, and verifies exact P1
uniformity, common-scale differentiation and a fixed-step directional
derivative. The constraint Jacobian singular values are approximately
(660.95,242.03,47.95,2.00), with condition number 330.47. This is a
numerical derivative diagnostic, not a theorem of global uniqueness or
a gauge classification.

## Different mechanism: the full four-dimensional action

The independent implementation imports no primary function. It loads
only the original complete Lorentzian action definitions, without running
their historical tests, and parses the committed unmixed full-incidence
signatures. For orders 0123 and 3210 and durations tau=1/100 and 1/200,
it constructs the candidate product from the saved lengths:

```text
old=new=l^2, cross=l^2-tau^2, rho=tau^2.
```

At both 80 and 120 digits it verifies Lorentzian inertia of every simplex
type, the unchanged angle branch and all four vertical plus six internal
cross equations. The complete internal residual is at most 1.95e-74
across all runs, and 1.06e-114 across the 120-digit runs. Cross coordinates
are nonzero, so log-coordinate derivatives do not conceal zero-coordinate
equations. Unmixed incidence signatures justify the corresponding
individual edge equations, not merely a cancellation in their sums.

It also constructs Cartesian tetrahedral coordinates and cross-product
normals, independently reproducing the spatial balance

```text
dS_total/dlog(rho_r) = tau*(K_r-2*pi)/2.
```

A direct finite difference of the varied 4D action, with fixed Richardson
steps, agrees with the assembled derivative to 7.24e-46. Reversing the
complete staircase passes. The uncorrected reference with exactly the
same masses fails. A fixed mass transfer between two ranks preserves
total mass but breaks the local equations as required.

Only the two specified schedules were evaluated on the new metric; no
24-schedule or infinite-duration acceptance is claimed. Boundary momenta
were not matched across a new multi-slab history.

## Provenance and status ledger

| Stage | Commit | Evidence |
|---|---|---|
| Full gate and prospective primary/independent protocol | `887169c` | Before new roots |
| Primary source and registration | `c3da137` | Before execution |
| Primary candidate artifact | `0854796` | `27/27` |
| Independent source and registration | `eaf5525` | Before execution |
| Independent artifact | `b3277ee` | `62/62` |

Protocol: [full specification](gravity_prescribed_dust_initial_geometry_protocol.md).
Registered verifiers in `reproducible/`:

```text
verify_gravity_prescribed_dust_initial_geometry.py
verify_gravity_prescribed_dust_initial_geometry_adversarial.py
```

Artifact SHA-256:

```text
gravity_prescribed_dust_initial_geometry.json
9a76e48a042a7d3e0c7e2c17f62e2249727fd5d22c6d55bfdd4f3db9c3d377f1
gravity_prescribed_dust_initial_geometry_adversarial.json
9c5243bf19e22d73c09347cf8f0b2bfb1d72dd2b706504c686fc8fc20abda8bf
```

| Claim | Status |
|---|---|
| Positive fixed masses give uniform P1 density in this family | DERIVED EXACT incidence identity |
| Corrected metric satisfies the local spatial and tested 4D internal equations | DERIVED NUMERICAL, independently corroborated |
| Choice of four conformal factors and their edge interpolation | STRUCTURAL, not unique or physically selected |
| Old fixed projected metric supports these P1 masses | Still refuted under the old hypotheses |
| New metric is an exact round S3 chordal embedding | Not assumed or derived; only the abstract S3 triangulation is retained |
| Formal existence/global uniqueness/canonical state selection | OPEN |
| Consistent finite-time matter and metric evolution from this seed | OPEN |
| Spatially matched initial states with conserved mass transfer | OPEN |
| Physical gravitational waves, speed, tick or new dimensional constant | OPEN |

## Prior art and actual next physical gate

[Gentle](https://arxiv.org/pdf/gr-qc/9901071), section 3, equations
(17)--(18), already uses the vertex conformal interpolation to solve
time-symmetric vacuum Regge initial data. The method is known; his
vacuum Brill-wave examples do not prove our compact prescribed-dust
case. Post-result searches using prescribed mass, conformal initial data,
barycentric curvature and 600-cell aliases do not establish novelty.
External novelty remains OPEN.

The practical advance is a corrected source-compatible seed, not another
long continuation of the rejected old background. Next, derive what
canonical and particle initial data this seed actually supplies and how
the prescribed matter is conserved under a spatial refinement. Do not
equate a static internal fill with a repeatable cosmology, transfer the
old centered momentum dictionary without derivation, or infer freely
falling particles from the source constraints. The known fixed-cell
temporal-only particle no-go is not repealed by changing initial geometry.

A controlled moving/weak-matter interpretation and physical observables
are still needed before a large wave matrix is useful. The independent
flat finite-frequency calibration remains separately open. No full suite,
PDF, old root census, full refined Hessian or wave spectrum was run.

## Consolidation governance ledger

The first consolidation check returned theory-map `16/17`: the failing
check is "the human dependency audit records the missing-object rule and
all corrected chronology/control edges". This output is preserved before
diagnosing the documentation discrepancy. The machine map itself has
41 distinct routes and 46 matching, fully documented hard arrows; both
Mermaid hard-edge comparisons passed. Documentation layout passed `7/7`;
the registry-only guard passed with `279` unique registrations. These
governance counts are not a full-suite scientific result.

Diagnosis after preservation at `03fe801`: the audit's introductory count
still read `44`, although its added section and the JSON already correctly
recorded 46. The prospective correction changes only that stale prose
count to `46`. No dependency, verifier condition, scientific result or
tolerance is changed; only the targeted governance guard is rerun.

After that one-line correction the theory-map guard passes `17/17`:
41 routes, 46 hard edges, one active gate, and matching Markdown/Mermaid
arrows. The final targeted governance state is therefore map `17/17`,
layout `7/7`, and registry-only `279` unique entries. Scientific artifacts
remain unchanged at `27/27` and `62/62`; no full suite was executed.
