# Protocol: complete `K600 -> K0 -> K1` tangential displacement chain

Date: 2026-08-22

Status: frozen before implementation and before evaluating the missing
source-to-barycentric derivative or its composition.

Alignment-correction commit: `839c246`

## Frozen inputs

```text
commons/cell600.py
  840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7

reproducible/verify_gravity_600cell_overlay_face_poset.py
  d732964501c090a2d49e09b59ab7ceb5bddc5a2c2421ca91460c9d15daf43ad9

reproducible/gravity_600cell_overlay_face_poset.json
  439a3d067d50415f0a47c79091ec746c12dd7975b2246b6143f3f7a70847ce13

reproducible/verify_gravity_600cell_projected_rank_edgewise_carrier.py
  50876c582cf22d86296f3f2b715ff1cf3276a9f1320baa3b37d365ce91f2aa23

reproducible/gravity_600cell_projected_rank_edgewise_carrier.json
  b57955b85a972df00b5673ddf7ee295757848f5afb43314857cf3de2dc85ac84

reproducible/verify_gravity_600cell_nested_vertex_displacement.py
  2b4351258e0e2f0f1a6fccb61abd6d8f11e574e1975ed28f07fb34d69088250d

reproducible/gravity_600cell_nested_vertex_displacement.json
  ef7f565fd54487885e9de459d97fbe61af8dcc6e9add30768ae2fe94ca7d4250
```

Use `/home/razvan/science/.venv/bin/python`.  The new verifier may import
`build_600cell` but may not import or execute another verifier.

## Frozen objects

```text
K_minus = K_600,
K0      = P(sd K_600),
K1      = P(Esd_2(sd K_600)).
```

For each nonempty source face `F`, define

```text
y_F = P(sum_(i in F) x_i),
U_F = (I-y_F y_F^T) sum_(i in F) u_i
      / ||sum_(i in F) x_i||.
```

Compose this with the already accepted normalized midpoint derivative

```text
z_(F,G) = P(y_F+y_G),
Z_(F,G) = (I-z z^T)(U_F+U_G)/||y_F+y_G||
```

for singleton keys `(F,F)` and edges `(F,G)` of `K0`.

The source domain is the direct sum of the 120 tangent spaces of the unit
source `S^3`, with dimension `360`.  No action, momentum or Hessian is part of
this test.

## Mechanically distinct face routes

### Route A: full face poset

Enumerate every unique face of dimensions zero through three directly from
the 600 source tetrahedra.  Order faces first by dimension and then
lexicographically.  This must give populations `(120,720,1200,600)`.

### Route B: complete flags

Traverse all `600*24=14400` complete vertex orders of the source tetrahedra.
For each order emit the four nested faces of sizes one through four.  Merge
only after recording all `57600` occurrences.  This route must recover the
same face set and the same projected positions as Route A.

Parent independence is checked by differentiating each actual flag
occurrence and comparing it with the merged Route-A value.

## Deterministic probes and arithmetic

Use two source tangent fields, with source index `i`:

```text
u_i^(0) = (I-x_i x_i^T)
          (1,((i mod 7)-3)/7,((i mod 11)-5)/11,((i mod 13)-6)/13),

u_i^(1) = (I-x_i x_i^T)
          (((i mod 5)-2)/5,1,((i mod 17)-8)/17,((i mod 19)-9)/19).
```

Normalize each complete field to unit Euclidean norm.  Use centered nonlinear
steps `(2^-18,2^-20)` in `numpy.longdouble`, normalizing source vertices,
face sums and midpoint sums at every stage.  Compare with the unchanged
analytic derivatives.

Frozen gates:

```text
unit/tangency residual                         <= 2e-10
Route-A/Route-B coordinate residual            <= 2e-10
flag-parent coordinate/tangent residual        <= 2e-10
analytic/finite-difference K_minus->K0 error   <= 2e-10
analytic/finite-difference composed K1 error   <= 3e-10
K0/K1 squared-edge derivative error            <= 5e-10
O(4)-covariance residual                       <= 2e-10
left-inverse numerical residual                <= 2e-15
```

For every finite-difference error pair, the smaller step must improve the
error unless both errors are below `2e-10`.

Use the same two fixed `O(4)` controls as the accepted second-link verifier:
one determinant `+1` signed coordinate cycle and the determinant `-1`
Householder reflection with `w=(1,1,1,1)/2`.

## Exact rank and composition certificates

Do not use an SVD.  Every source singleton face must appear exactly once in
Route A.  Restriction from `K0` to those singleton faces must give identity.

Every `K0` vertex must appear as an old singleton key in `K1`.  Restricting
the composed field from `K1` first to old `K0` vertices and then to source
singleton faces must again give identity.  These index identities prove

```text
rank(T_minus,0) = rank(T_0,1 T_minus,0) = 360.
```

They do not assert surjectivity or identify fine-only directions.

## Metric response

Enumerate all `17040` edges of `K0` and all `134880` edges of `K1`.  Compare
the analytic squared-chord derivative

```text
2(p_a-p_b).(v_a-v_b)
```

with direct centered differentiation of the complete nonlinear source map at
both levels.  This tests the metric image of the original coarse tangential
carrier, not the full fine edge-configuration space.

## Negative controls and firewall

1. On the first source edge face, replace the equal face sum by
   `2*x_i+x_j`; require a projected-point discrepancy greater than `1e-4`.
2. Delete source singleton `{0}`; the exact source left inverse must fail.
3. Assert that no temporal schedule, action Hessian, continuum eigenvalue,
   graviton, `c`, `G`, Planck or particle target is loaded.

## Fourteen frozen checks

1. exact provenance;
2. source closed topology;
3. Route-A face-poset census;
4. Route-B flag census;
5. route agreement;
6. nonzero face denominators and flag-parent independence;
7. source and `K0` tangency;
8. exact source-to-`K0` left inverse and rank `360`;
9. source-to-`K0` nonlinear derivative;
10. `K0` metric derivative;
11. composed `K1` left inverse and nonlinear derivative;
12. composed `K1` metric derivative and both-class `O(4)` covariance;
13. both negative controls discriminate;
14. target firewall and unique outcome.

Outcome hierarchy:

```text
COMPLETE_NESTED_DISPLACEMENT_CONTROL_FAILED
SOURCE_BARYCENTRIC_PROLONGATION_NOT_CANONICAL
COMPLETE_NESTED_DISPLACEMENT_DERIVATIVE_FAILED
COMPLETE_K600_K0_K1_TANGENTIAL_CHAIN_DERIVED
```

Only the last outcome advances.  Run it twice and require a byte-identical
artifact.  Run only this verifier plus static governance checks, never the
full suite.

## Scope after a positive result

A positive result completes the spatial tangential configuration chain only.
The next gate remains the independently preregistered construction of a
level-matched on-shell background and matter normalization.  Normal/lapse
transport, inverse cotangent transport, constraint restoration and all
downstream physics remain **OPEN**.
