# Prior-art and repository gate: particle junction variations

Date: 2026-09-06.

## Object and complete scope

Two successive, homogeneous regular tetrahedral Minkowski frusta are glued
by the identity on their common spacelike tetrahedron. A fixed cell
permutation is allowed by transporting all coordinates consistently.
Lengths L0,L1,L2 and normal durations T0,T1 are positive. The metric and
geometry are held fixed while a massive test particle's crossing point on
the shared tetrahedron is varied. Its action is minus mass times the sum
of the two proper durations. All segments tested must remain timelike and
inside the corresponding pair of cells. No gravitational equation is
re-solved, and the particle is not assigned an independent backreaction.

Two domains must be kept separate:

1. A strictly interior comoving position: the crossing point has an open
   three-dimensional neighborhood and ordinary stationarity is meaningful.
2. A vertex position: the worldline is on the singular skeleton. Each
   incident tetrahedron supplies a one-sided cone of admissible crossing
   displacements. The regular-interior gradient test is not a global
   differentiable geodesic equation at that vertex.

A proof for paths confined to these cells does not cover paths which leave
and re-enter the cell star, smoothing of curvature defects, self-force, or
the complete coupled particle/Regge variational problem.

## Repository gate

Searched both authoritative maps and gravity/verifier files for worldline,
particle variation, free fall, geodesic and junction. Existing evidence:

- `gravity_600cell_dust_worldline_dictionary_result.md`: two matter
  prescriptions differ, but neither has a full particle-equation theorem.
- `gravity_600cell_dust_mass_response_result.md`: mass contrasts are frozen
  parameters; particle positions and momenta were not varied.
- `gravity_600cell_finite_height_composition.json`: existing two-slab roots
  and geometry momenta; no particle crossing-point stationarity check.
- `CTRL-DUST-WORLDLINES`: reusable action/clock dictionary, not a particle
  selection theorem. `P-WAVES` remains the only active route.

The new object is a bounded matter-interpretation audit, not another branch
search. The known flat tensor control remains independently available.

## Primary literature and claim boundaries

[Liu--Williams, arXiv:1502.03000v2](https://arxiv.org/pdf/1502.03000),
section IV.B, printed page 16, distinguishes cellwise straight comoving
paths from globally geodesic paths and advocates cell centers. Their
section III, equations (24)--(34), concerns placement-dependent continuum-
time constraints. Their position variable v is not our incoming velocity.

KNOWN: varying minus proper time gives the particle equation. KNOWN:
comoving does not automatically mean freely falling in a cellular model.
CONTROL: a central path and a constant unfolded velocity must pass.

OPEN: can the interior argument legitimately be applied at a singular
vertex? We explicitly attack that inference rather than treating the
published wording as a theorem for every admissible nonsmooth variation.
The search is not evidence of external novelty. The elementary variational
calculus below is a known-physics control, not a new law of motion.

## Disclosed analytic expectations, before numerical checks

Writing w_i=(L_(i+1)-L_i)/T_i and a comoving vector u, preliminary algebra
suggests an interior mismatch proportional to

```text
u * [w0/sqrt(1-|u|^2*w0^2) - w1/sqrt(1-|u|^2*w1^2)].
```

It vanishes at the center or at equal w, not only in static geometry.
At a vertex, admissible displacements have negative dot product with its
outward radius. The same expression can therefore give a one-sided action
minimum without vanishing. This would invalidate the shortcut from an
interior mismatch to a vertex-worldline no-go. These expectations are
disclosed; preregistration here is not cognitive blinding.

No selection of central dust, no repair of the old closed-dust no-go and no
claim of a complete singular geodesic theorem follows from either result.
