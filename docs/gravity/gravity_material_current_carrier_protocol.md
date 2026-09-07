# Finite material currents: prospective nonvacuity and action audit

Date: 2026-09-07. Starting state `48c5423`.

## Repository and literature gate

The accepted material-flow completion supplies the action, not a finite
matter phase space. Searches for Raviart, Whitney, facet flux, conserved
current and irrotational flow in both maps and the wider tree find only
that proposal. The older Hamiltonian-constraint note concerns identification
of duplicated cochains, not mass conservation. No old calculation is rerun.

**KNOWN:** [Arnold--Falk--Winther](https://arxiv.org/pdf/0906.4325),
section 5.1.3, theorem 5.4 and section 5.5, gives the lowest Whitney
3-form space in four dimensions, its facet integral degrees of freedom,
and the fact that a closed lowest-order form is constant on each simplex.
Equivalently its vector density is Raviart--Thomas `j=a+b*x`, with
divergence `4*b`; conservation sets b=0. No elliptic convergence theorem
is imported for nonlinear Lorentzian matter or Regge gravity.

[Brown](https://arxiv.org/pdf/gr-qc/9304026), (2.2)--(2.8) and the dust
specialization after (6.14), supplies the current-density action. Omitting
advected label terms in (2.8a) makes the momentum locally a scalar
gradient. Thus varying only a conserved current describes potential /
irrotational dust, NOT general vortical dust. This is a disclosed possible
sector of initially comoving matter, not a derivation of all matter.

**CONTROL:** exact incidence, constant Minkowski current and the previous
flat mesh-following failure. **OPEN:** whether this finite carrier has
enough variations to distinguish those controls on the existing mesh.
The method and dust law are external inputs; no novelty claim is made.

## Complete hypotheses and frozen carriers

Work locally on one material tetrahedral chamber, not on an asserted
global H4 quotient. Its reference vertices are `0,e1,e2,e3` and reference
time runs from 0 to 1. This interval is not a physical tick.

Use (a) its unrefined product with four staircase 4-simplices and
(b) the ALREADY USED barycentric spatial subdivision, with 15 nonempty
subset barycenters and 24 maximal chains, giving 96 product simplices.
Use both increasing and decreasing cardinality orders; for (a), the two
opposite vertex orders. These are not newly generated refinement levels.
Canonical vertices are sorted by (reference time, subset mask).

A single oriented integrated mass flux F_f is attached to each tetrahedral
facet. Opposite cell orientations share this same signed coefficient.
Conservation is the exact integer incidence equation `D3*F=0`.
In a reference affine chart, define the constant-current flux row by

```text
N_f*j = det[j, v1-v0, v2-v0, v3-v0]/6.
```

For a cell, the five facet fluxes reconstruct a constant vector density
j iff the one closure equation holds. Require a nondegenerate Lorentzian
metric G, future time orientation, and strictly timelike j in every cell.
The supplied material measure has uniform reference density 6, hence
unit mass on the parent tetrahedron. For the action, multiply all results
by the existing fixed factor 8*pi; diagnostics may report S_m/(8*pi).

```text
S_m/(8*pi) = -sum_cells V_ref * sqrt(-j^T G j),
d_j S = V_ref * G*j/sqrt(-j^T G j),
d_G S[H] = V_ref * j^T H j/(2*sqrt(-j^T G j)).
```

Reference volumes and flux reconstruction are independent of edge metric.
G depends affinely on the signed squared edge lengths through edge-Gram
reconstruction. These formulas therefore define the matter contribution
to the coupled equations without adding a fitted geometric coefficient.
The current Hessian is
`V_ref*(G/s+(G*j)*(G*j)^T/s^3)`, s=sqrt(-j^T G*j).
Its radial null direction is not by itself a gauge mode of a global problem.

Keep two boundary questions separate: all boundary facet fluxes fixed;
or bottom and lateral fluxes fixed, top fluxes free. The latter counts
possible outgoing mass distributions; it is NOT a complete canonical
initial-value specification. An eventual successor also needs conjugate
material potential / flow data. For a global closed S3 slice, preserve the
nonzero total mass cohomology class: F=F0+deltaF, not F=dB globally.
Stokes would otherwise force total mass to zero. Local chamber calculations
do not establish the global gluing or cohomology implementation.

## Prospective outcomes, not fitted acceptance

1. Build all incidences exactly and count the full allowed variation spaces.
   Expected unrefined counts: 4 cells, 17 facets, 14 boundary, 3 internal,
   zero fixed-all-boundary variations. A stationary answer in that space
   is VACUOUS and cannot validate free fall.
   Expected subdivided counts: 96 cells, 300 facets, 120 boundary, 180
   internal. A connected dual graph predicts 85 fixed-boundary variations
   and 108 if the 24 top facet fluxes are released. Verify these rather
   than equating them to physical modes. The extra 23 are redistribution
   coefficients with fixed total mass, not independent total masses.

2. Verify unique constant reconstruction for every closed local flux and
   the reference action identity: at j=6*e_time it equals the old uniform
   P1 strut action on every child. State that RT0 contains piecewise
   constant density, not the full arbitrary-affine-density extension.
   Verify the current and metric differential formulas symbolically.

3. Known positive control: embed all vertices in flat Minkowski space with
   physical duration 1/10, and top dilation either 1 or 101/100. The constant
   physical timelike current `(1/10,0,0,1)` must pass the finite stationarity
   equation under fixed boundary fluxes taken from THAT current. Pull it
   back by the vector-density/Piola rule, not by a bare vector rule. The
   moving-domain lateral flux need not vanish. Also test static reference
   flow with its own prescribed boundary data.

4. Hostile control: on the same expanding flat domain, test reference
   j=6*e_time with its own boundary flux held fixed. The previous volume
   paths are not free. Compute ALL 85 reduced-gradient entries exactly,
   not just a selected direction or numerical norm. If nonzero, preserve
   a concrete admissible infinitesimal descent direction. If zero, record
   a finite weak-equation blind spot; do not call the flow geodesic, fit a
   coefficient, or move the boundary data to make it fail. The unrefined
   zero-dimensional test is explicitly expected to be blind.

5. Exact rational matrices and sums of rational square-root terms determine
   zero/nonzero classifications. Decimals only display magnitudes. Check
   conservation and boundary vanishing for every kernel basis vector.
   Strict timelikeness at the tested current ensures sufficiently small
   variations of either sign remain in the cone; do not assume finite
   Newton steps preserve it.

## Independent verification and boundary of the result

Commit protocol and each registered source before executing it; preserve
the output/failure before interpretation. Primary: cofactor normal fluxes,
exact rational nullspace and reference-metric action gradient. Independent:
affine barycentric facet gradients / volume identities, dual-graph cycle
space, and action variation in physical Minkowski coordinates. The decisive
reconstruction and constrained-gradient computation must not be imported
from the primary. Compare the same invariant stationarity outcomes even
when kernel bases differ.

A successful audit supplies finite matter variables and nonvacuous weak
equations usable in a coupled solve. It does not prove exact path matching,
convergence, a joint Regge-fluid successor, H4-invariant global flow,
propagating modes, c, G or a selected tick. If it passes, next derive the
actual material boundary canonical data and solve geometry AND flux; do
not return to a static refinement or old successor census. No full suite,
PDF, external push, old science rerun or unrelated root search.
