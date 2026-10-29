# Material existence on the two frozen endpoint geometries

Date: 2026-10-29. Status: **DERIVED under the stated finite-carrier hypotheses**, with two different interval certificates and an explicit support proof.

The original material equations have a unique strictly future-timelike
solution at EACH of the two fixed iteration-24 geometries. This closes
the zero-current-cell question left by the global convexity theorem.
It does not make the saved currents stationary or solve any geometric
equation. Both earlier coupled searches retain their **0/2 histories**
outcome.

Primary **21/21**, 1.572 s. Corrected independent audit **28/28**, 2.573 s.
The first independent attempt failed in reverse-cell indexing and is
preserved separately; it is not counted as a passing audit.

## Scope and certified geometry

Keep the same intrinsic sd(K0) 600-cell and H4 reflection sector, with
24 spatial child tetrahedra and 96 spacetime simplices per chamber, both
opposite staircase schedules, fixed incoming mass 1/24 per child and
the full 108 incoming-fixed material coordinates. Currents are closed RT0
vector densities, constant inside each cell with matching normal traces.
The potential-dust action and zero lateral wall flux are unchanged.

The two geometries are exactly those of iteration 24 of the original
60-digit direct preparation. Saved decimals and exponentials of saved
log lengths retain their prior exact-input meaning. These are fixed
metrics, not boxes containing unknown gravitational roots. The accepted
[dual-bound audit](gravity_material_dual_bound_result.md) already certifies
their Lorentzian and strict-feasibility hypotheses.

| Quantity per schedule | Certified value |
|---|---:|
| Four-cells | 96 |
| Tetrahedral facets | 300 |
| Spacelike facets | 120 |
| Other facets, with independently resolved positive conormal norm | 180 |
| Shared spacelike facets | 72 |
| Incoming nonzero-flux facets | 24 |
| Spacelike-connected components | 24, each a four-cell staircase |
| Cells connected to nonzero incoming data | **96/96** |

The primary encloses all three leading determinants of each induced
3-metric at 100 digits. The independent calculation encloses each facet
conormal's norm in every incident inverse 4-metric at 140 digits. Every
classification agrees; no unresolved sign or fitted cutoff is used.

## Support theorem

Let a connected component consist of constant causal-current cells joined
by spacelike facets, with matching normal flux. On a shared facet f,
write its nonzero flux covector as N_f. Its kernel is precisely the
three-dimensional tangent space of the facet.

If `N_f j=0`, then j is tangent. The induced metric is positive definite,
so a nonzero tangent vector is spacelike. Thus a causal j with zero flux
must be the zero vector. Consequently, matching traces imply

    j_c = 0  if and only if  j_d = 0

across a spacelike facet. A prescribed nonzero incoming flux forces the
incident current to be nonzero; propagation along the component excludes
zero in all its cells. Every component in both metrics has such an
incoming facet. Therefore **every feasible causal current has nonzero
current in all 96 cells**.

The independent local argument uses a Lorentz frame where the conormal is
temporal. Any nonzero causal vector has a nonzero temporal component and
therefore a nonzero pairing. Instead of graph traversal, the independent
global argument follows each explicitly generated staircase backwards
from any proposed zero cell to its nonzero incoming flux.

Constancy in each simplex and spacelikeness of the linking facets are
essential. Timelike interfaces permit a nonzero timelike current tangent
to them; null interfaces permit nonzero null tangent currents. Both are
explicit rejection controls. This is not a claim that continuum dust
cannot form vacuum regions.

## Consequence for stationarity

The [accepted global theorem](gravity_material_global_convexity_result.md)
establishes a unique minimizer on the compact causal relaxation whenever
the fixed geometry admits a strictly feasible current and every incoming
mass is fixed as specified. It also excludes nonzero null cells at the
minimizer. Strict feasibility at both target metrics is already certified.

The new support theorem excludes the remaining possibility of zero cells.
The minimizer is therefore strictly future timelike in every cell and
solves all 108 ORIGINAL material stationarity equations. Uniqueness is
inherited from the same global theorem. Existence is proved without
computing its coordinates.

At this interior solution, the accepted positive-definite material Hessian
permits local smooth elimination of all 108 currents. The clock-reduced
problem locally has the form

    Psi(qhat) = g(qhat) - mbar(qhat)^2/(2*kappa),
    mbar(qhat) = m(qhat, y_*(qhat)),
    mbar_ab = m_ab - m_ay * m_yy^-1 * m_yb.

This local consequence has no quantified neighbourhood or condition
number. Every mixed term must remain. No convexity, coercivity or
critical-point existence for the remaining 115 geometric equations
follows. The saved currents remain only the earlier feasible trial states.

## Independent audit and preserved failure

The primary computes induced facet metrics directly from the six signed
squared edges and constructs a breadth-first witness forest. It verifies
incoming flux constancy on the entire 108-coordinate affine space.

The adversary imports neither the new primary nor its Gram/signature
test. It solves ten edge equations for each 4-metric, integrates facet
normals from reference minors, inverts the full metric and checks both
sides of each shared facet. It separately verifies all affine flux traces
and enumerates the 24 staircases from tetrahedral permutations. Known
timelike and null counterexamples, coordinate changes, normal reversal,
missing graph seeds and a broken chain are rejected as required.

The first independent execution fully corroborated forward coverage but
failed with a KeyError while locating reverse cells. Its 22 completed
assertions do not constitute a passed run. The [correction](gravity_material_spacelike_support_indexing_correction.md)
replaces order-sensitive identity lookup with vertex sets while retaining
all oriented metric and flux data. The corrected run has a new artifact;
the primary and first failure were not overwritten.

## Literature and provenance

This is an application of known causal geometry. The local fact follows
from [Minguzzi, section 1.4 and Theorem 1.2](https://link.springer.com/article/10.1007/s41114-019-0019-x).
The broader holographic flow literature, including
[Headrick--Hubeny, section 4](https://arxiv.org/pdf/1710.09516), suggested
examining fluxes across spacelike hypersurfaces. Their norm-constrained
flow optimization is not equated with this dust model. Pasterski's
celestial construction is not an input to the proof.

The post-result search repeated spacelike-facet, causal-current,
conservation, support and RT0 queries. The relevant established ingredient
remains the local causal pairing fact. External novelty is OPEN; neither
search nonmatches nor this repository-specific certificate establishes it.

| Stage | Commit |
|---|---|
| Gate, prospective protocol, primary source and registry | `0d969ca` |
| First primary artifact | `5ab997d` |
| Independent protocol and source binding | `7670941` |
| First independent failure preserved | `3383edc` |
| Identity-indexing correction before rerun | `8b4c40c` |
| Corrected independent artifact | `7dc70ab` |

Primary artifact SHA256:
`e4877463d45c981517009060e3b939de0be20358161d0eb84123ff547bb6794b`.

First failed audit SHA256:
`71c42d7d880004ec2068f1b69b718c165df05b016d4147ca01dfece1c4e49140`.

Corrected audit SHA256:
`14f8e1693d0e4a8ed0db426d147e06b1f839d20bb6b11b7179c7ab7cd0acd39f`.

Consolidation checks: theory map **17/17**, documentation layout **7/7**,
actual registry guard **311 unique entries**. Source hashes agree with
the corresponding execution commits; all frozen input hashes and complete
coverage records were rechecked. These are targeted checks, not a full-suite
result. No old scientific verifier, solver, diagram build or push ran.

## Next mathematical question

The material support/existence gate on these two metrics is CLOSED with
a positive result. The next task is a useful compatibility or existence
condition for the reduced geometric critical-point problem, or an
explicitly justified prescription for its free boundary data. If material
solutions or derivatives are needed for that purpose, preregister a
validated material-only construction at the same metrics. Existence does
not supply their numerical values or permit dropping mixed derivatives.

No coupled solver was restarted and no new physical history, wave sector,
celestial duality, dimensional scale or quantum theory is established.
