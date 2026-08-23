# Result: the ordinary edge line-Laplacian is not the missing spatial comparator

Date: 2026-08-23

## Verdict

The preregistered exact verifier returned

```text
EDGE_LINE_LAPLACIAN_COMPARATOR_BOUNDED_NO_GO
12/12 PASS.
```

On the `720` unoriented scalar edge functions of the regular 600-cell, let
`C` be the unsigned `720 x 120` edge-vertex incidence and let `A_line` be the
ordinary shared-endpoint line-graph adjacency.  Exact integer assembly gives

```text
A_line = C C^T - 2I,
L_line = 22I-A_line = 24I-C C^T.
```

The incidence has exact rational rank `120`; hence

```text
dim ker(C^T) = 600,
L_line x = 24 x  for every x in ker(C^T).
```

The ordinary unweighted line-Laplacian is therefore completely flat on the
full `600`-dimensional unsigned incidence complement.  It cannot provide a
nontrivial spatial-frequency ordering there.

This is a **DERIVED BOUNDED NO-GO** for one tempting shortcut.  It does not
close an oriented Hodge operator with a derived field dictionary, an
action-derived physical constraint carrier or a refined tensor operator.

## Complete hypotheses

The conclusion assumes:

1. the fixed regular 600-cell vertex graph;
2. `720` unoriented scalar edge coordinates;
3. unsigned endpoint incidence;
4. the ordinary unweighted line graph;
5. the combinatorial convention `L=D-A`;
6. no action-relative shape projection, orientation, cochain metric,
   continuum target or fitted weights.

Changing any item creates a different operator and is outside the no-go.

## Provenance

| stage | commit |
|---|---:|
| prior-art and framing gate | `eaa4af4` |
| exact protocol | `2f61995` |
| registered implementation before execution | `ff601f0` |
| certified artifact | `3f74b87` |

Artifact SHA-256:

```text
ca56f8e896dc9856f8ef24e2ee11ff56e8a5d0ee87f2c5bb8d9b0a70ecf2d18a.
```

## Exact reconstruction

The independent graph build gives

```text
vertices       120
edges          720
vertex degree   12
line degree     22.
```

The incidence rank is `120` modulo both `101` and `1000003`.  Since the
matrix has only `120` columns, either modular lower bound plus the column
upper bound proves rank `120` over the rationals.

The exact checksums are

```text
Tr(L_line)    = 15840
Tr(L_line^2)  = 364320
sum(A_line)   = 15840
sum(L_line)   = 0.
```

Both hostile controls pass.  Replacing degree `22` by `21` breaks the
complement identity exactly; deleting one endpoint entry from `C` breaks the
independently assembled adjacency identity exactly.

## Canonicity attack

The result is stronger than a disappointing spectrum because selection had
already failed upstream.  On this same edge carrier,

```text
dim symmetric H4-invariant forms        47
dim nearest-neighbour local forms         4
dim common-tetrahedron local forms         3.
```

Positivity leaves nonproportional families.  Thus symmetry, local support and
positivity do not select the line-Laplacian as a physical stiffness.

There is an exact action-selected 600-cell graph Laplacian elsewhere in the
repository, but on a different carrier: the equal-scale Regge Hessian of
`119` vertex-potential shifts is proportional to `12I-A_600`.  The exact
unequal-scale extension theorem then gives `(q-1)s=0`, so that free shift
carrier collapses on the evolving homogeneous branch.  Reusing it for the
current `720` boundary edge recurrence would conflate different variables
and contradict its own dynamic no-go.

## What this means for the wave route

The schematic equation

```text
Delta_t^2 h + c_lattice^2 L_line h = 0
```

cannot be extracted on the raw unsigned shape complement: `L_line` assigns
the same value `24` to all `600` directions.  A fit of current Jacobi modes to
that flat band would have no spatial-resolution content.

This does **not** say that the current Jacobi recurrence has no local growth,
oscillation or coupled propagation.  Those are properties of its own
`M,N,V` coefficients and can be tested without any independent spatial
comparator.  The arrow audit therefore splits the remaining work:

- local temporal/shape recurrence stability is independently attackable now;
- a physical dispersion relation additionally requires a nontrivial spatial
  carrier/operator selected on the same physical modes.

Serializing the first behind the second would be work chronology, not a hard
dependency.

## Status ledger

| statement | status |
|---|---|
| exact incidence and line-graph identities | **DERIVED EXACT** |
| eigenvalue `24` multiplicity `600` on `ker(C^T)` | **DERIVED EXACT** |
| symmetry/locality/positivity uniquely select `L_line` | **DERIVED NEGATIVE upstream** |
| `L_line` is a useful combinatorial control | **STRUCTURAL** |
| `L_line` is the physical gravitational edge stiffness | **OPEN / NOT SELECTED** |
| naive full-complement frequency ordering from `L_line` | **DERIVED BOUNDED NO-GO** |
| oriented Hodge/tensor operator with field dictionary | **OPEN** |
| local Jacobi stability, graviton, dispersion and `c` | **OPEN** |

## Reopening condition

The comparator route can be reopened by an action-derived physical carrier
and operator, an oriented-cochain field dictionary, or a separately selected
refined tensor operator.  Changing weights after reading the Jacobi spectrum
is fitting and does not reopen it.

## Reproduction

Run only

```bash
/home/razvan/science/.venv/bin/python \
  reproducible/verify_gravity_600cell_edge_line_laplacian.py
```

No full-suite run was performed.
