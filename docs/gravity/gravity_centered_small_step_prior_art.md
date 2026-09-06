# Gate: centered geometric data and local two-slab continuation

Date: 2026-09-06. Starting consolidated state: `0d41cf8`.

## Why this is a different, authorized question

The accepted midpoint theorem excludes arbitrarily short slabs on an
exactly fixed *boundary* leading-state curve. It does not exclude a
consistent discrete representation of fixed geometric data at cell
centers. A new physical-background candidate must justify its seed before
solving the second slab. Merely adjusting a boundary momentum until a root
exists is not such a justification.

Use the unchanged homogeneous regular-600-cell frustum action, zero Lambda,
positive conserved vertex dust and the same vertex proper-time convention.
In the first cell fix its midpoint edge length B and its edge-change rate
v. A first duration h is explicitly an external resolution parameter:

```text
l0=B-h*v/2, l1=B+h*v/2,
q1=v, m=8*pi*M=B*E(v), E(v)=F(v)-v*F'(v).
```

The midpoint is fixed geometrically by half proper distance on each
homothetic strut. Its volume is proportional to B^3 and its instantaneous
log-volume rate in this stated clock is 3*v/B, independent of h. This is
a declared centered discretization of initial data, not a unique physical
initial state selected by the theory. Nor is vertex proper time silently
identified with central-normal cosmic time.

For comparison across durations, B,v,M are fixed at this common center;
the boundary slices are at different times. Their canonical momenta must
come from the unaltered endpoint action, not remain artificially fixed as
the intervals change. No mass is reset at the junction. Whether this
dictionary approximates full Einstein--dust data requires separate
spatial-refinement and matter tests.

## Repository gate and scope

Searched centered seed, midpoint initial phase, short-step family,
two-slab composition, resolution-dependent momentum and their aliases in
the map and all gravity notes. The old centered Jacobi operators are
different objects. Relevant existing evidence:

- `CTRL-MIDPOINT-OBSTRUCTION`: exact boundary-state obstruction retained.
- `H-NONUNIQUE` and `H-DUST-CORRESPONDENCE`: remote finite branch and its
  physical failure retained; no root is erased or relabeled.
- `gravity_600cell_generic_velocity_composition_result.md`: supplies the
  leading continuous-time scalar Lagrangian, not the present exact
  centered finite-height family.
- `CTRL-DUST-WORLDLINES`: fixes the matter/clock distinction. No central
  dust replacement is made.
- `P-REFINEMENT-CONSTRAINT`: spatially matched local backgrounds remain
  open; the present scalar test does not furnish them by itself.

The proposed task is only the same-action homogeneous two-slab seed family
and its temporal consistency, not a full refined carrier, a tensor wave,
global deterministic evolution, a selected absolute tick or an empirical
test. P-WAVES stays the only active route.

## Primary literature

[Bahr--Dittrich](https://arxiv.org/pdf/0905.1670), section 8,
(8.3)--(8.15), discusses discretization of parametrized dynamics and the
difference between approximate midpoint and exact principal functions.
[Marrero--Martin de Diego--Martinez](https://arxiv.org/pdf/1608.01586),
Theorems 5.5 and 5.7, relates exact discrete Legendre maps and the order of
regular variational integrators. Those regular-system convergence results
cannot simply be imported for a lapse-varied constrained system.
[Dittrich--Gielen--Schander](https://arxiv.org/html/2109.00875v4),
(44)--(46), explicitly separates continuous-time spatial shells from full
FLRW and explains the higher-velocity spatial-discretization terms. Its
central-clock/dust conventions differ from the old vertex model.

KNOWN: variational momentum matching and centered discretizations.
CONTROL: the same action's continuous-time limit, not a fitted Friedmann
target. OPEN: existence, local uniqueness and consistency of the centered
finite second slab under the frozen conditions. External novelty remains
OPEN; no failed literature search can establish it.

## Exploratory disclosure before the protocol

Paper algebra during this gate suggests a reversed first slab with signed
height -h, and a distinct small positive successor. With ordinary endpoint
momentum Pi, eliminating the second duration appears to produce

```text
R(q;h)=(B+h*v/2)*F(q)-q*(B*F'(v)+h*F(v)/2)-B*E(v).
```

The known reverse root is q=v. Dividing by q-v using a smooth integral
remainder suggests an implicit-function argument, with prospective
q2-v=h*E(v)/(B*F''(v))+O(h^2) and h2/h tending to one.
These are disclosed candidate identities, not blinded discoveries. No new
second-slab solution, Taylor coefficient verifier or mesh was run before
this gate. Freeze proof obligations, controls and numerical cases next.
