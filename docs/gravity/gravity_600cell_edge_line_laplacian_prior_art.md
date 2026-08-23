# Prior-art and framing gate: the edge line-Laplacian comparator

Date: 2026-08-23

Status: completed before constructing the new exact line-Laplacian
reconciliation verifier.

## Proposed object

The newly certified current-branch Jacobi recurrence acts on `720` unoriented
logarithmic squared-edge perturbations.  A tempting next step is to use the
ordinary line graph of the 600-cell vertex graph as the independent spatial
operator:

```text
two edge variables are neighbours iff their 600-cell edges share a vertex.
```

The proposed control operator is

```text
L_line = 22 I - A_line,
```

because every 600-cell vertex has degree `12`, hence every edge has
`2*(12-1)=22` line-graph neighbours.

This audit asks what that operator actually measures and whether it can be
mistaken for the missing gravitational spatial stiffness.

## External prior art

The relevant algebra is standard spectral graph theory, not a new 600-cell
discovery.  For an unsigned vertex-edge incidence matrix `C`,

```text
A_line = C C^T - 2 I.
```

Equivalently, the nonzero spectrum of `C C^T` is the signless-Laplacian
spectrum of the original graph, and the remaining line-graph adjacency
eigenvalues are `-2`.  See Brouwer and Haemers, *Spectra of Graphs*, section
on line graphs ([author-hosted text](https://www.win.tue.nl/~aeb/2WF02/spectra.pdf)).

Combinatorial/Hodge Laplacians on simplicial complexes are also established
objects, but they act on **oriented cochains** and depend on the chosen upper,
lower and weighting conventions; see Horak and Jost
([arXiv:1105.2712](https://arxiv.org/abs/1105.2712)) and Schaub et al.
([arXiv:1807.05044](https://arxiv.org/abs/1807.05044)).  An oriented
one-cochain is not automatically the same representation as an unoriented
edge length.

Canonical linearized Regge calculus separates lapse/shift, constraints and
lattice-graviton variables through the action and Pachner evolution, not by
declaring an arbitrary edge graph to be the tensor Laplacian; see Hoehn
([arXiv:1411.5672](https://arxiv.org/abs/1411.5672)) and Dittrich--Hoehn
([arXiv:1108.1974](https://arxiv.org/abs/1108.1974)).

No novelty claim is available or needed for the line-graph identity.

## Repository prior art: do not rediscover

Three existing exact results already constrain the interpretation.

### 1. Spatial symmetry and locality do not select a ray

`gravity_metric_phase_space_canonicity_result.md` proves on the same `720`
unoriented edge carrier:

```text
dim symmetric H4 commutant       = 47,
dim nearest-neighbour local class = 4,
dim common-tetrahedron class      = 3.
```

Positive nonproportional witnesses exist.  Therefore `H4` symmetry,
nearest-neighbour support and positivity do not select `L_line` or any other
unique quadratic form.

### 2. A graph Laplacian is action-selected only on a different carrier

`gravity_600cell_prism_shift_action_result.md` proves the complete static
equal-scale Regge Hessian

```text
H_phi = kappa (12 I-A_600),  kappa>0,
```

on `119` vertex-potential shifts modulo constants.  This is a real
action-selection result, but its carrier is a vertex potential, not a `720`
boundary edge-length perturbation.

### 3. That shift carrier does not continue through unequal scale

`gravity_600cell_prism_shift_dynamic_extension_result.md` proves

```text
(q-1) s = 0.
```

The free vertex-potential carrier exists at equal scale and collapses on the
unequal-scale homogeneous branch unless nonuniform strut differences are
introduced.  It cannot be copied onto the present evolving branch as the
missing spatial tensor carrier.

## Derived framing before the new calculation

Let `C` be the `720 x 120` unsigned incidence used by the already certified
conformal/shape split.  The 600-cell graph is connected and contains
triangles, so `C` has rank `120`.  If the standard line-graph identity holds,

```text
L_line = 22I-(C C^T-2I) = 24I-C C^T.
```

Therefore every `x` in `ker(C^T)` obeys

```text
L_line x = 24 x,
dim ker(C^T)=720-120=600.
```

This is the preregistered prediction.  It means the ordinary unweighted edge
line-Laplacian is completely flat on the `600`-dimensional unsigned
incidence complement.  It cannot order those directions by a nontrivial
spatial frequency and therefore cannot, by itself, support a dispersion
relation across that carrier.

The action-relative shape carrier in the Jacobi programme is

```text
ker(C^* H_M),
```

not necessarily `ker(C^T)`.  The predicted degeneracy must therefore not be
silently transferred to the action-relative carrier.  Conversely, using
`L_line` there requires first proving that the carrier is invariant under it.

## Attack on the mission framing

The phrase “independently selected intrinsic spatial operator” hides three
different objects:

1. **Combinatorial control:** `L_line` is selected functorially by the
   600-cell graph, but it is not selected by the gravitational action and is
   flat on the raw 600-dimensional complement.
2. **Oriented Hodge operator:** a simplicial one-form Laplacian is richer, but
   it acts on oriented cochains; a field dictionary from edge lengths is
   missing.
3. **Regge gravitational stiffness:** the current four-dimensional action
   already selects `V`, but turning it into spatial momentum requires
   constraints/gauge reduction or a physical observable.  A standalone
   three-dimensional Regge Hessian would add background, cosmological and
   gauge hypotheses not present in the current zero-`Lambda` slab theory.

Thus no single independent **physical** spatial comparator is presently
selected.  This does not block two independent calculations:

- local temporal amplification of the certified Jacobi recurrence can be
  tested without a spatial comparator;
- `L_line` can be used as an explicitly labelled structural control.

They are parallel probes.  A physical dispersion statement requires both a
nontrivial spatial-frequency carrier and the temporal response on the same
physical modes.

## Exact next test

Construct the 600-cell vertex graph and its `720 x 120` unsigned incidence by
a route independent of the Jacobi matrices.  Certify:

1. f-vector edge count `120/720`, vertex degree `12`, line degree `22`;
2. exact integer identity `A_line=C C^T-2I`;
3. exact rank `rank_Q C=120` using modular lower bound plus column count;
4. exact identity `L_line=24I-C C^T` and `600`-dimensional eigenvalue-`24`
   complement;
5. the frozen existing `47/4/3` non-selection result by artifact hash;
6. the frozen vertex-potential Laplacian result and unequal-scale obstruction
   by artifact hashes;
7. hostile controls changing line degree `22 -> 21` and changing one incidence
   entry.

No Jacobi coefficient, desired spatial eigenvalue, continuum harmonic,
speed, graviton count or particle input may enter.

## Status before execution

- line-graph/incidence theorem: **KNOWN**;
- predicted `600`-fold flat complement for this carrier: **DERIVED
  ALGEBRAIC, awaiting registered exact reconciliation**;
- uniqueness of `L_line` from symmetry/locality/positivity: **DERIVED
  NEGATIVE upstream**;
- use of `L_line` as a combinatorial control: **STRUCTURAL**;
- use as the physical gravitational spatial operator: **OPEN / NOT
  SELECTED**;
- external novelty: **OPEN**, with no novelty claim for the graph theorem.
