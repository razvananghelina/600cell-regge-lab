# Independent causal normal and staircase support audit

Date: 2026-10-29. Bound after primary preservation at `5ab997d`.
Primary 21/21 reports 96/96 covered cells in both orders, with 72 shared
spacelike facets and 24 components each. This is the claim to challenge.

The [prospective primary protocol](gravity_material_spacelike_support_protocol.md)
and [prior-art gate](gravity_material_spacelike_support_prior_art.md)
remain binding. No target, action, metric, boundary mass or precision of
the primary is changed. No minimizer or coupled history is computed.

## Different construction

Use only the preexisting independent dual-bound loader, frozen by hash.
It rebuilds each 4-metric from ten edge equations in reference coordinates.
The new primary is neither imported nor used to select an interface.
Use 140-digit outward intervals. Compute inverse metrics by cofactors and
facet normals by signed reference-volume minors. A facet is certified
spacelike only when its normal is strictly timelike in BOTH incident
metrics (one at the outer boundary). Normal sign does not affect this test.

Rebuild the full affine facet flux space independently, checking constant
current reconstruction and its fifth-facet identity for all cells and all
108 directions. Bottom rows have fixed nonzero flux of magnitude 1/24.

Enumerate the 24 permutations of the original tetrahedron's four vertex
labels, hence its 24 barycentric child tetrahedra. Each child supplies a
four-cell staircase; reverse the order for the reverse schedule. The
bottom-incident cell is the stage k=3. For each cell, trace backwards to
that bottom cell along the three (or fewer) staircase interfaces, without
graph search. All of these interfaces must independently pass the
timelike-normal test. Coverage of these chains alone must account for
exactly the 96 saved cells. Compare primary classification/coverage only
after these independent constructions.

## Independent proof and controls

A nonzero causal vector pairs nontrivially with a timelike normal: in a
Lorentz frame where the normal is temporal, its pairing is a nonzero
multiple of the nonzero time component. Equivalently, write a future
vector `(x,t)` with `t>=|x|` and a future-positive normal `(b,a)` with
`a>|b|`; then `a*t+b.x >= (a-|b|)*t >0` for a nonzero vector. This is the
known causal-cone argument, separate from the primary's positive tangent
metric proof. Matching fluxes transport zero backwards along a chain;
the nonzero incoming flux gives a contradiction.

Before targets, exact controls include a temporal normal, a spacelike
normal with a nonzero timelike vector in its kernel, and a null normal
with a nonzero null vector in its kernel. Check a rational tilted timelike
normal's strict bound, normal-sign invariance, a nonorthogonal rational
coordinate transformation, reversed vertex order, and a chain with one
deliberately invalid interface. A small determinant or norm is not rounded
to zero or admitted by tolerance.

Store the first artifact, including all normal-norm intervals and chain
witnesses, without overwrite. Any disagreement or implementation failure
is preserved and leaves acceptance OPEN. A fully matching certificate
combines with the already accepted global-minimum/no-nonzero-null theorem
to prove fixed-metric material stationarity. It proves neither geometric
stationarity nor a quantitative minimizer error or a physical history.
