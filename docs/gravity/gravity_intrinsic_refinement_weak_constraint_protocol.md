# Intrinsic refinement: conserved matter and weak initial constraints

Date: 2026-09-07. Prospective verification protocol; no new roots or spectra.

## Repository and primary-literature gates

The active route remains P-WAVES. This is a bounded initial-state dictionary
test feeding that route and P-REFINEMENT-CONSTRAINT, not a replacement physics
goal. Searches for intrinsic subdivision, weak constraints, curvature measures,
mass restriction, conservative transport, P1 and barycentric mass found:

- the accepted conditional P1 quadrature in
  `gravity_600cell_projected_rank_edgewise_local_dust_result.md`;
- the corrected prescribed-mass seed in
  `gravity_prescribed_dust_initial_geometry_result.md`;
- a configuration-only PROJECTED refinement carrier, not an intrinsic
  metric-preserving subdivision, in CTRL-NESTED-TANGENTIAL-CARRIER;
- open matched-state/refinement gates, not a proved cross-level solution.

These controls are reused without rerunning their verifiers. A wider search
found no saved proof of the two transpose-restriction identities below.
Absence from that search does not prove novelty.

Primary sources inspected before preregistration:

1. Christiansen, [arXiv:1307.3376v2](https://arxiv.org/pdf/1307.3376),
   section 4.1, equations (35)--(36), defines Regge action and curvature as
   a hinge-supported measure tested against functions. This is the known
   geometric mechanism behind the curvature restriction, not a new effect.
2. Bahr--Dittrich, [arXiv:0907.4323](https://arxiv.org/pdf/0907.4323),
   section 4.1, equations (4.1)--(4.5), defines improved actions by solving
   a refined problem with prescribed coarse data. It does NOT assert that
   a metric-preserving subdivision of a matter solution is already on shell.

KNOWN: barycentric affine quadrature, hinge-supported curvature and
Galerkin restriction of linear functionals. CONTROL: an intrinsically
subdivided tetrahedron and a regular boundary of a 4-simplex. OPEN before
verification: the exact combined certificate and its implications for our
corrected seed. External novelty remains OPEN; no new physical law claimed.

## Complete hypotheses and objects

Let K be a finite closed nondegenerate Euclidean piecewise-flat tetrahedral
3-manifold, in particular the corrected K0 seed. Take one INTRINSIC
barycentric subdivision sd(K), with the identical piecewise-flat metric:
new vertices are affine face barycenters within each parent tetrahedron,
not radially projected points. This is NOT the previously named projected
edgewise carrier K1. No metric relaxation or new solution is assumed.

Keep a nonnegative, parent-tetrahedron-wise constant material density
rho_t, with positive total mass M. Global constant density is the intended
seed specialization. At either level use m_v = integral rho*lambda_v dV,
where lambda_v is the continuous nodal P1 hat. This is a spatial mass
measure, not literal transport of indivisible particles or a dust clock.

Use the declared time-symmetric spatial operator

    K_v = (1/2) sum_(e incident on v) l_e epsilon_e,
    C_v = K_v - 8*pi*m_v.

This is the operator certified for the static seed. This protocol does not
certify every equation of a newly refined 4D action, extrinsic curvature,
particle motion, boundary momenta or a finite-time history.

Let P map coarse P1 test functions to their values at fine vertices:
P_(barycenter(sigma),v) = 1/|sigma| for v in sigma, zero otherwise.
Test the exact identities

    P^T m_fine = m_coarse,
    P^T K_fine = K_coarse,
    P^T C_fine = C_coarse.

The coarse nodal masses alone need not determine rho_t. The density field
is an explicit supplied part of the dictionary, not reconstructed uniquely
from its moments. P^T is the dual of a test-function inclusion, not an
invented inverse map for geometry or canonical momenta.

## Disclosed analytic expectations, before execution

Reasoning before coding suggests that each new barycentric rank carries
M/4. Curvature remains on old edges: subdividing an edge at its midpoint
assigns its l*epsilon contribution in fractions (1/4,1/2,1/4) to its two
old endpoints and midpoint. Thus global rank curvature totals should be
(K_total/2,K_total/2,0,0).

If K_total=8*pi*M, the rank sums of C/(8*pi*M) should consequently be
(1/4,1/4,-1/4,-1/4), even while every coarse P1 test of C vanishes for
a coarse solution. These expectations are disclosed algebraic predictions,
not a blind discovery claim. Registration protects against changing the
test after execution; it cannot erase this prior reasoning.

## Primary certificate

Use exact rational arithmetic, no thresholds. Enumerate all 24 barycentric
tetrahedra of a reference tetrahedron and verify their determinant volume
ratios, positive absolute volumes, and complete face chains. Assemble the
mass and curvature coefficient matrices on the closed boundary of the
4-simplex (five tetrahedra). Verify the restriction identities as MATRIX
identities for arbitrary parent masses and arbitrary old hinge weights,
not only on a symmetry-selected vector. Record the matrices in JSON.

Known-answer control: one tetrahedron has affine mass integrals V/4;
the regular 4-simplex boundary admits uniform coarse balance after the
single curvature/source scale normalization. Use normalized hinge weights
1/10 and parent masses 1/5, giving total M=1. Test both fine failure and
coarse weak balance, all rank sums and total preservation. Include unequal
parent masses and signed hinge coefficients as an off-shell algebra test.

Negative controls: transfer a fixed 1/1000 mass between two fine nodes with
different coarse barycentric coordinates; total mass remains unchanged but
the full restriction must fail. Remove the half-edge split in the curvature
assembly; the curvature identity must fail. A coarse weak pass must not be
classified as a fine solution. A new tetrahedron-center hat has a nonzero
negative residual and is not a prolongated coarse hat.

## Mechanically different corroboration

No primary import or saved primary matrix is used in the decisive steps.
Independently integrate reference-simplex hat polynomials and interval
piecewise-linear hats symbolically. Reconstruct local rank weights from
face-chain factorial counts and verify all four affine coarse tests. The
interval integral supplies the curvature weights and restriction identity.

Independently build coordinates for the tetrahedron
(0,0,0),(2,0,0),(1/3,3,0),(1/5,2/7,4), and its reflected copy. At 80 and
120 digits sum actual interior dihedral angles of all 24 children around
all 50 fine edges. Use projected transverse vectors, not curvature weights
from the primary. Expected angle sums within the parent are: old half-edge,
the parent dihedral; parent-face interior, pi; parent interior, 2*pi.
Require absolute errors below 1e-65 / 1e-105 respectively. No clamping.
Check volumes and mirror invariance. Inject a fixed 1/1000 angle error:
the star gate must reject it. The geometric argument, not finite precision,
proves zero deficit on new edges away from the old hinges.

Compare the independently derived rank and restriction results with the
committed primary artifact only after forming them. Preserve any failure
before diagnosis. Register and commit each source before executing it.

## Meaning and continuation boundary

Success supplies a precise mass/weak-constraint dictionary and a BOUNDED
negative for identical-metric prolongation as a full fine solution. It is
not a refinement no-go: fine geometric relaxation, altered effective
actions, and weak convergence remain open. A zero coarse projection must
not be used to delete a genuine fine equation. Conversely a fine residual
on new test functions is not by itself failure of coarse consistency.

The next action must separate same-state geometric embedding from on-shell
refinement: define a coarse-data map and eliminate new fine variables by
their equations, or justify a weak solution limit. This test alone selects
neither map uniquely nor an action, a clock, matter motion or the 600-cell.
No full suite, PDF, old root census, refined global matrix or wave run.
