# Matter is unique at fixed geometry; zero-current cells are the remaining boundary test

Date: 2026-09-09. **DERIVED, conditional finite-dimensional theorem.**

For the SAME turning-boundary preparation and a fixed geometry admitting
at least one strictly future-timelike current, the material action has a
unique minimizer on its closed causal relaxation. That minimizer has no
nonzero null cell. The original strictly timelike material equations
have a solution exactly when this minimizer has no zero-current cell;
the solution, when present, is unique. No coupled geometry was solved.

The corrected primary audit passes **22/22**. The mechanically different
quadratic weighted-Stokes audit passes **24/24**. The first primary
20/22 failure remains preserved and is explained below, not hidden.

## Complete hypotheses and what is held fixed

Use either frozen opposite staircase on intrinsic sd(K0), in the full H4
reflection sector: 14400 parent chambers, 24 spatial children and 96
four-cells per chamber. Hold all metric edge data fixed for this theorem,
on the original nonnull signed branch. Each four-metric is Lorentzian and
nondegenerate, with positive-definite constant-reference-time spatial
sections. The global affine reference t runs from 0 to 1; dt is strictly
positive on nonzero future causal vectors.

The unchanged closed RT0 vector-density current is constant per cell,
has matching facet normal traces and vanishing wall traces from H4
reflection. The affine coordinate representation is faithful. Fix all
24 incoming child fluxes individually to M/24, M>0, using the previously
certified global/reference normalization (M=1 in the engine). Outgoing
flux distribution is free; closure fixes its total to M. These are the
85 internal and 23 outgoing material coordinates, not 108 physical DOFs.
The zero outgoing relative-mass momentum condition is the natural boundary
condition for these variations. This is NOT arbitrary incoming canonical
velocity/potential data or a universal Cauchy-evolution statement.

The action is exactly

    m(j) = -8*pi*sum_c V_c*sqrt(-G_c(j_c,j_c)),     V_c>0.

Reference volumes/bases, mass and metric are fixed. No matter counterterm,
norm lower bound, pressure, labels or altered source is introduced. This
chosen potential-dust discretization is STRUCTURAL, not a derived matter law.

Let D be the intersection of the full affine current space with strictly
future-timelike currents in every cell. Assume D is nonempty; this is a
real hypothesis, not a consequence of arbitrary geometric admissibility.
Future currents give positive horizontal boundary masses. Let K replace
each cone by its closure, including zero. K is only a mathematical proof
tool: null or zero cells do not pass the original physical protocol.

## Two proofs of the crucial strictness step

For r_c=sqrt(-G_c(j_c,j_c))>0,

    delta^2 m/(8*pi)
      = sum_c V_c/r_c * G_c(v_perp,c,v_perp,c),
    v_perp,c = v_c + G_c(j_c,v_c)*j_c/r_c^2.

Each transverse term is nonnegative. Equality in a cell only says
v_c=alpha_c*j_c: the isolated-cell radial Hessian is genuinely null.
Local Lorentz norm convexity alone cannot establish global strictness.

First proof: matching fluxes of j and v make alpha equal across every
nonzero-flux facet. On each resulting support component, closure and
affine Stokes imply

    sum_(component) V_c*j_c^t = outgoing_top = incoming_bottom.

Every nonempty future component therefore reaches a nonzero incoming
flux. Fixed incoming variations force its alpha to zero. This proves
the Hessian positive definite on all 108 material directions, throughout
D, not merely near the old static point. There is no assumption about
the number of components or directed graph acyclicity.

Second proof, not component enumeration: form k_c=alpha_c^2*j_c.
It is closed in every cell. For a shared base flux F,

    (alpha_c^2-alpha_d^2)*F
      = (alpha_c+alpha_d)*(alpha_c-alpha_d)*F = 0.

Thus k also has matching normal traces, including on zero-flux facets
without any extra matching condition on alpha. Its bottom and wall traces
vanish. Stokes applied directly to (1-t)k gives the positive certificate

    sum_c V_c*alpha_c^2*j_c^t = incoming_bottom(k) = 0.

All active coefficients vanish. This certificate covers every possible
flux-support pattern, not a finite sampling of such patterns.

The primary obtains local curvature by differentiation; the independent
audit instead matches coefficients after squaring a proper-norm Taylor
polynomial. Neither executes the old carrier census. The accepted all-cell
Stokes, gluing and faithful-space certificates are reused with frozen hashes.
The [protocol](gravity_material_global_convexity_protocol.md) contains the
full arbitrary-cell proof; verifier examples do not replace that proof.

## Existence on K and the exact limit of existence on D

Closure and affine Stokes give `sum V_c*j_c^t=M`. Every j_c^t is
nonnegative, bounded by M/V_c. Since dt is timelike, a fixed-time section
of each Lorentz cone is compact; completing the spatial square proves
this even with shift. Therefore K is compact in the faithful finite
coordinates and the continuous action attains a minimum. Mixing with
one strictly feasible current shows K is the closure of D.

The reverse triangle equality says two causal vectors can give equality
in norm concavity only on one nonnegative ray (also allowing zero).
If two different feasible currents gave equality in action convexity,
their difference would be cellwise radial relative to their midpoint.
Either proof above, restricted to the nonzero support of that midpoint,
forces the difference to vanish. Thus m is strictly convex on K and its
minimizer is unique. The future condition is essential to the positive
certificate; mixing past and future vectors invalidates it.

If a minimizing cell were nonzero null, mixing toward the strictly
feasible current improves its action by order sqrt(epsilon). All timelike
or zero cells change by order epsilon; other nonzero null cells improve
with the same sign. The finite sum contradicts minimality. Hence each
minimizing cell is either timelike or exactly zero.

If none is zero, the minimizer is interior to the original affine-domain
constraints and solves every material equation. Conversely, an interior
stationary point of the convex action is its global minimizer; uniqueness
excludes any other minimizer on K. This proves the stated if-and-only-if.
It does NOT establish which alternative holds on the sought geometry.

## What is eliminated from the coupled problem

The [clock reduction](gravity_joint_clock_reduction_result.md) gives
`Phi=g-m^2/(2*kappa)`, kappa=8*pi*M*T0>0, m<0. Gravity g is independent
of material coordinates y. Hence `Phi_y=-(m/kappa)*m_y`.
At material stationarity the current Hessian of Phi is the positive
multiple `-(m/kappa)*m_yy`. Off stationarity there is also the negative
outer-product term: Phi itself is NOT claimed globally convex.

Where the unique material minimizer is interior, the implicit-function
theorem supplies a smooth local y_*(qhat). The accepted static current is
one such point, so this statement is nonvacuous near the known reference.
All 108 material equations can locally be eliminated. The original
preparation becomes the remaining 115-geometric-coordinate condition

    grad(Psi)=0,
    Psi = g - mbar^2/(2*kappa),
    mbar(qhat) = m(qhat,y_*(qhat)),
    mbar_ab = m_ab - m_ay*m_yy^-1*m_yb.

Every mixed term remains. This is not a geometric minimum theorem, physical
mode count or wave action. It does not claim global smoothness through
zero-current cells, uniform Hessian bounds, coupled uniqueness or a next
slab. T0 and M remain supplied inputs, and physical gluing still uses the
original action, not Psi as a new fundamental law.

## Falsification controls and scope discipline

- Fixing ONLY total incoming mass fails: disconnected rest pipes can
  exchange density with equal action. The known 23-dimensional static
  density freedom is consistent with, not a counterexample to, this theorem.
- Strict feasibility plus convexity does not alone force an interior
  optimum. The frozen abstract causal-norm example
  `-sqrt(1-x^2)-x-2*(1-x)` has an interior feasible point but its unique
  minimum is x=0. It is NOT asserted to be an embedded RT0 simplicial mesh.
  It refutes only that general inference; it does not show actual empty
  cells in our carrier or exclude a stronger mesh-specific positivity theorem.
- A nonzero-null vector improves toward a future timelike vector, while
  a zero-current cell has only linear response. They must not be conflated.
- A positive closed-cone optimum is not automatically a physical pass:
  every cell must remain strictly timelike, all geometric equations and
  the direct two-slab seam must subsequently hold.

## Provenance, status and next action

| Commit | Event |
|---|---|
| `5de68f9` | Inherited clean clock-reduction baseline |
| `11f13e5` | Protocol and registered primary before execution |
| `8d2ea7f` | First 20/22 failure preserved, exit 1 |
| `3510da3` | Exact equality and pointwise-jet semantic corrections, before rerun |
| `dd91d82` | Corrected 22/22 preserved, exit 0 |
| `a4b60db` | Independent weighted-Stokes source bound after corrected primary |
| `5f72b89` | First independent 24/24 preserved, exit 0 |

The [correction ledger](gravity_material_global_convexity_correction.md)
records both errors: structural comparison of factored/expanded expressions,
and treating a pointwise first-derivative zero as an identically zero
function. No hypothesis, formula or tolerance was changed. The failed
artifact remains separate from the corrected one. Shared authorship and
disclosed results mean this is mechanically different, not blind human,
replication.

Corrected primary SHA256:
`0d27537613a1f9538e49b22076c996a464b50576b3b6d74c4cfe01a469f81d6d`.
Independent SHA256:
`9af8497319b4105689adf9faa60149a8fc10904b7e91b48e9f6d16f60c1aa7e7`.
First failure SHA256:
`b04499fec1d2cecadcb80991d435f9d5ede68d6ec3afc795fce06c41fce7ca67`.
Sources and complete input hashes are recorded in each artifact.

**DERIVED:** fixed-geometry current strictness, unique causal minimizer,
the conditional no-zero-cell criterion, and local reduction to geometric
stationarity. **STRUCTURAL:** potential matter and the symmetric boundary
preparation. **OPEN:** whether the sought geometry has an interior material
minimizer; existence of a critical point of Psi; glued history, physical
waves, c, G and a derived tick. No new physics is claimed.

The post-result search used "Lorentzian strict convexity flux uniqueness",
"timelike current unique minimizer" and "Lorentzian Beckmann vacuum null
current discrete convex optimization fixed incoming flux". No exact
equation-level identification was established. The primary references and
their distinct hypotheses remain in the protocol. External novelty stays
OPEN; absent search hits are not evidence.

Next seek a checkable material support/dual certificate and then a useful
condition on the remaining geometric critical-point problem. This theorem
justifies separating matter optimization from geometry, but does not
justify dropping matter equations, accepting vacuum cells, fitting the
old shape or immediately rerunning a coupled Newton search. A support
test must keep any geometry chosen BEFORE execution and cannot select a
favorable state after seeing its outcome. The earlier two bounded
0/2 history failures remain unchanged and CLOSED, not global no-go results.

No carrier evaluation, old scientific verifier, coupled root search, full
suite, PDF or external push was run. All executions are terminal; no
physical experiment is running.

Targeted consolidation: map **17/17** (46 routes, 51 hard edges), layout
**7/7**, actual registry-only coverage guard **307 entries, 307 unique**.
These are not full-suite results. Both authoritative maps and Mermaid
source are updated together; rendered snapshots are intentionally not rebuilt.
