# Preregistered exact protocol: edge line-Laplacian comparator no-go

Date: 2026-08-23

Status: **PREREGISTERED BEFORE CONSTRUCTING THE NEW INCIDENCE MATRIX, LINE
GRAPH OR EXACT RANK CERTIFICATE.**

Prior-art gate commit: `eaa4af4`.

## Frozen inputs

```text
commons/cell600.py
  840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7

reproducible/gravity_metric_phase_space_canonicity.json
  f41d1db3d3e0453c7d8c9fa75d6ea5649f340474fba0eea780cbeaffea52ce1a
reproducible/verify_gravity_metric_phase_space_canonicity.py
  2c9bb28ab6ab0b0a445d2610b80f49bb40353f5e44b41f44ad59108318c52037

reproducible/gravity_600cell_prism_shift_action.json
  63c9fe41ea4b4de2457f1308a91689786e3871d09ffe8be9008912300e6a4260
reproducible/verify_gravity_600cell_prism_shift_action.py
  cd07a8e381854e5af3d6aba92b062d65a407bb3ddc2e8643132f60959dc08452

reproducible/gravity_600cell_prism_shift_action_adversarial.json
  d806e2011e288d411dadf9c14d0d5ee92253206c1fdc29df4fd9c187a52206fb
reproducible/verify_gravity_600cell_prism_shift_action_adversarial.py
  be7c34e32ac01a64ad3a2b8c3add7004e807b9945cf4b5af4e5475b58dac7dbe

reproducible/gravity_600cell_prism_shift_dynamic_extension.json
  32d5269b27756a4c6fec4603855db643106e571007d3f3dd1a0a6c69d33a0095
reproducible/verify_gravity_600cell_prism_shift_dynamic_extension.py
  14f2c98e17ca43b32c4f90d2a59cc2b892d801b3ca63d3a8189e4c925592f9ea
```

Require the frozen upstream statements:

```text
symmetric H4 commutant dimension       47
nearest-neighbour local dimension       4
common-tetrahedron local dimension      3

SHIFT_HESSIAN_IS_GRAPH_LAPLACIAN
SHIFT_LAPLACIAN_HESSIAN_CORROBORATED
DYNAMIC_SHIFT_EXTENSION_OBSTRUCTED.
```

The new verifier may import only `build_600cell` from the frozen commons
module.  It may read the frozen JSON metadata but may not execute or import an
upstream verifier.

## Complete hypotheses

1. the fixed regular 600-cell vertex graph reconstructed by the frozen common
   utility;
2. the `720` **unoriented** graph edges as scalar edge-function coordinates;
3. the unsigned incidence convention `C[e,v]=1` when vertex `v` is an
   endpoint of edge `e`;
4. the ordinary unweighted line graph, where two distinct edge coordinates
   are adjacent iff the underlying edges share one endpoint;
5. the combinatorial Laplacian convention `L_line=D_line-A_line`;
6. exact integer arithmetic for every incidence and line-graph identity;
7. modular rank only as a lower bound, combined with the literal `120`
   columns as the upper bound;
8. no action-relative shape basis, oriented cochain dictionary, Jacobi
   coefficient, desired harmonic, dispersion, speed, graviton or particle
   target.

## Frozen exact predictions

The carrier must have

```text
vertices=120, edges=720, vertex degree=12, line degree=22.
```

Construct `C` independently from the edge list and construct `A_line`
independently from shared endpoints.  Require exact integer equality

```text
A_line = C C^T - 2I,
L_line = 22I-A_line = 24I-C C^T.
```

Compute the rank of `C` modulo both `101` and `1000003`.  The preregistered
prediction is rank `120` at both primes.  Since `C` has only `120` columns,
this proves `rank_Q C=120`.  Over the real carrier,

```text
rank(C C^T)=rank(C)=120,
nullity(C C^T)=600.
```

Thus eigenvalue `24` of `L_line` has multiplicity exactly `600`, with
eigenspace `ker(C^T)`.

Record exact checksums

```text
Tr(L_line), Tr(L_line^2),
sum(A_line), sum(L_line),
```

but do not compare them to any desired physical number.

## Hostile controls

1. Replace degree `22` by `21`; the identity with `24I-C C^T` must fail
   exactly.
2. Delete one endpoint entry from the first incidence row while leaving the
   independently built line graph fixed; `A_line=C_bad C_bad^T-2I` must fail
   exactly.
3. The target firewall records false for Jacobi, continuum, dispersion,
   polarization, `c`, `G`, Planck and particle inputs.

## Outcome ladder

Apply the first matching label:

1. `EDGE_LINE_LAPLACIAN_CONTROL_FAILED` for provenance, upstream metadata,
   f-vector/degree, modular-rank, hostile-control or firewall failure;
2. `EDGE_LINE_LAPLACIAN_IDENTITY_FAILED` if either exact incidence identity
   fails;
3. `EDGE_LINE_LAPLACIAN_COMPLEMENT_OPEN` if the exact rank is not `120` or
   the eigenvalue-`24` multiplicity is not exactly `600`;
4. `EDGE_LINE_LAPLACIAN_COMPARATOR_BOUNDED_NO_GO` if all checks pass.

The last label closes only this claim:

> the ordinary unweighted line-graph Laplacian supplies a nontrivial spatial
> frequency ordering on the full 600-dimensional unsigned incidence
> complement and is uniquely selected as the physical edge stiffness by the
> current symmetry/locality hypotheses.

It does **not** close oriented Hodge operators, an action-derived physical
constraint carrier, a different local operator selected before spectra, or a
refinement-derived tensor operator.

## Classification

- exact incidence/line-graph identities and multiplicity: **DERIVED** if the
  final label passes;
- failure of symmetry/locality/positivity to select a unique ray: **DERIVED
  NEGATIVE upstream**;
- use of `L_line` as a structural control: **STRUCTURAL**;
- physical gravitational comparator, wave, graviton and `c`: **OPEN**.
