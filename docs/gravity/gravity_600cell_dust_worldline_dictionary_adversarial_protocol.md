# Adversarial protocol: explicit frustum geometry and normal-frame energy

Date: 2026-09-06. Primary protocol: `dd9e7ac`; source: `9a1eac5`.

The primary result is disclosed: 23/23 checks, including a nonzero
quadratic matter difference and a central-dust midpoint bound. This is a
mechanically independent attack, not researcher independence or blindness.
No primary module or decisive symbolic function may be imported.

## Geometric route

Construct an explicit regular tetrahedron using the four even-minus sign
vectors `(+-1,+-1,+-1)/(2*sqrt(2))`. Embed the two scaled copies at Minkowski
times 0 and T. Derive squared vertex durations, facet conormals, lateral
areas from two triangle Gram determinants, and the boundary boost from
normal contractions. Assemble the complete homogeneous gravity action
using 720 lateral trapezoids and 1200 spatial triangles per boundary.

All endpoint scales and T are positive. The vertex model requires positive
vertex proper-duration square; the central model requires timelike lateral
trapezoids. The shared and extended domains must be tested separately.

For a particle of rest mass m, obtain its unit timelike four-velocity from
the endpoint displacement. Compute its energy by contraction with the
tetrahedron's unit future normal. Derive the matter T derivative directly
from the Lorentzian interval and compare with that contraction. Count
shared vertices explicitly: 120 vertices, 20 incident tetrahedra per
vertex, and 4 vertices per each of 600 tetrahedra. No mass is double-counted.
This is a local normal-frame energy, not a global conserved energy or a
derived effective cosmological fluid.

## Independent constraint and bound

Start from the published equation (62), not the primary differentiated
g(w). Reparametrize it by the real dihedral angle theta. Derive the
velocity/angle relation from the explicit conormals. Prove the sign of the
constraint derivative in theta and its limiting values. This proof uses a
different monotone variable from the primary z=w^2 proof.

The finite action's T derivative must agree with the published constraint
times the arithmetic endpoint mean. Verify this with the independently
assembled geometric action. Infer the mean-scale bound and its endpoint
consequence only after the geometric and monotonicity checks pass.

## Frozen controls

At 90 and 140 decimal digits use b=2, T=1/4, total M=3, and

```text
w in {0, -4/5, 7/5, 5/2}.
```

Set L0=b-w*T/2 and L1=b+w*T/2. These are new controls, not copied from the
primary. w=5/2 is a central-only case and must explicitly reject a timelike
vertex particle. Use tolerance 1e-70 for direct-derivative comparisons.

The static case must give equal matter actions and zero spatial matter
force. Nonstatic common-domain controls must reject replacement of the
normal energy by rest mass, the Euclidean interval sign, and omission of
matter's endpoint derivative. The positive controls also include a central
stationary lapse obtained algebraically by setting M=b*D(w^2)/(8*pi),
followed by a deliberately overlarge b=2*M/mu0 with the same fixed M; the
latter must not be misclassified as a central solution for any w.
This manufactured local lapse solution is not a canonical history or a
claim that junction/particle equations have been satisfied.

Only after all independent calculations finish may the primary artifact be
opened for domain and coefficient comparison. No finite-root search, no
branch-B rerun, no new calibration, and no full suite. Preserve any failed
artifact before modifying the implementation or interpretation.

Acceptance is conditional on agreement, correct causal domains and the
hostile controls. Novel matter selection, new cosmology, local waves and
fundamental constants remain outside this audit.
