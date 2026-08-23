# Prior-art and canonicity gate: current intrinsic-curvature carrier

Date: 2026-08-23

## Exact question and complete hypotheses

Use the fixed regular spatial 600-cell with `120` vertices, `720` edges,
`1200` triangular faces and `600` Euclidean tetrahedra.  The position
coordinates are the same logarithmic squared edge lengths as in the accepted
current finite-height Jacobi equation,

```text
q_e = delta log(l_e^2),                 E = R^720.
```

For every spatial edge define its intrinsic three-dimensional Regge deficit

```text
epsilon_e(q) = 2*pi - sum_(tetrahedra t containing e) theta_(e,t)(q).
```

The regular 600-cell background is homothetic on all three current slices,
so the dimensionless deficit response in `q` coordinates is the same on each
slice.  Define the two complete edge-supported operators selected without a
dual-cell or vertex-localization convention:

```text
F = D_q epsilon |_(regular 600-cell),                         (1)

S_3(q) = sum_e l_e(q) epsilon_e(q),
g_e(q) = partial S_3 / partial q_e = l_e epsilon_e / 2,
H_3 = D_q g |_(regular 600-cell) = Hess_q S_3.                (2)
```

The expression for `g` is the three-dimensional Schlaefli identity.  Overall
normalizations of `S_3`, `F` or `H_3` do not affect any kernel or invariance
decision.

For each `R` in `{F,H_3}` the target-free questions are:

1. what are the exact/calibrated rank and kernel on the complete edge
   carrier and in every frozen minimal binary-tetrahedral sector;
2. is `ker R` preserved by both current normalized Jacobi operators
   `Gamma` and `Omega` in all four schedule pairs;
3. consequently, do `Gamma` and `Omega` descend to well-defined operators on
   the curvature observation space `E/ker R`, equivalently `im R`;
4. does the construction select a proper nonzero carrier, or is it only a
   full-coordinate change or a trivial quotient?

No recurrence eigenvalue, desired rank, continuum harmonic, polarization
count, speed or refinement target is part of this gate.

The result is conditional on the accepted first two positive-height branch-B
dust slabs at `v=3/2`, conserved homogeneous total dust, zero cosmological
constant, the frozen Lorentzian Regge action with boundary term, the literal
adjacent-slice identification, all four schedule pairs and all seven minimal
sectors.  It does not add independent dust perturbations or an exact
constraint quotient.

## Canonicity census before calculation

There are exactly two admitted complete operators.

1. `F` records the linearized conjugacy angle of the intrinsic hinge
   holonomy at every edge.  No base frame or parallel-transport path is
   needed to define a deficit angle.
2. `H_3` is the Hessian of the intrinsic Regge scalar-curvature action in the
   already frozen edge coordinates.  It is the action-selected spatial
   stiffness, not a graph Laplacian chosen by analogy.

The following tempting objects are deliberately not candidates:

- endpoint-half vertex curvature: distributing `l_e epsilon_e` between
  vertices is a declared localization convention, already used elsewhere in
  the repository, but is not uniquely selected by the present action;
- deficit divided by a dual area or a vertex dual volume: this requires a
  circumcentric, barycentric or other dual-cell prescription not present in
  the frozen current action;
- a full rotational holonomy matrix: its axis components require a frame and
  transport convention, whereas its conjugacy angle is `epsilon_e`;
- an eigenspace of `Gamma`, `Omega`, `F` or `H_3` chosen after inspecting a
  desired count;
- any weighted graph operator adjusted to imitate a continuum spectrum.

Thus the look-elsewhere count is fixed at `N=2`.  A zero kernel is not a
successful physical reduction.  A one-dimensional scale quotient is not a
graviton sector.  Only a nontrivial kernel/image selected before the dynamic
comparison and preserved by both operators can advance the carrier question.

## Repository gate and reconciliation

### REUSABLE CONTROLS

- The repository already reconstructs complete four-dimensional internal
  deficit-response maps on an older near-static dust trajectory.  There the
  first two instantaneous maps had rank `1439/1440`, but their unique kernel
  lines were not transported; two successive observations were injective.
  That is a method control, not the present intrinsic three-dimensional
  operator.
- The old near-static centered Jacobi calculation reported a dynamically
  closed `120+600` conformal/shape split.  The current finite-height audit
  instead resolves mixing in `32/56` cells.  These statements are not
  contradictory: their backgrounds and Jacobi artifacts differ.  The old
  result is a background-specific control and cannot be imported to the
  current branch.
- The ordinary edge line-Laplacian is already closed as a comparator: it is
  constant on the entire unsigned-incidence complement.  Neither `F` nor
  `H_3` is that operator.

### OPEN

- the complete rank and kernel of `F` and `H_3` on this carrier;
- current recurrence compatibility of either kernel;
- whether either operator supplies more than a trivial scale quotient or a
  full-coordinate reparametrization;
- any scalar/vector/tensor interpretation, refinement stability or continuum
  dispersion;
- external novelty of the exact 600-cell census.

The theory-map alias search found no current finite-height intrinsic
curvature-carrier result.  The older internal-curvature and near-static shape
calculations are controls under different hypotheses, not duplicates.

## Primary literature

### KNOWN

1. Regge curvature is supported on codimension-two hinges and the intrinsic
   scalar-curvature action is the hinge measure times deficit.  The
   Schlaefli identity makes the deficit the first variation with respect to
   hinge measure; this is the standard Regge construction.
2. Glickenstein derives angle and curvature variations for piecewise-flat
   two- and three-manifolds and treats the Regge Einstein--Hilbert
   functional: <https://arxiv.org/abs/0906.1560>.
3. Christiansen relates the three-dimensional linearized Regge quadratic
   form to the continuum `curl^T curl` operator, but around Euclidean metric
   and in a convergence framework different from the present closed curved
   lattice: <https://arxiv.org/abs/1106.4266>.
4. Hoehn identifies gauge-invariant lattice gravitons with propagating
   curvature degrees of freedom only after deriving flat-background vertex
   displacement constraints: <https://arxiv.org/abs/1411.5672>.
5. Dittrich--Hoehn and Bahr--Dittrich show why curved Regge backgrounds need
   not retain those exact gauge constraints and instead develop
   background-dependent pseudo-constraints:
   <https://arxiv.org/abs/0912.1817> and
   <https://arxiv.org/abs/0905.1670>.
6. Vertex scalar curvature constructed with a circumcentric dual is a valid
   additional geometric construction, not a consequence of the bare hinge
   action alone; see McDonald--Miller:
   <https://arxiv.org/abs/0805.2411>.

These sources license the curvature and Hessian objects and impose the gauge
warning.  They do not prove the present ranks or their compatibility with the
current 600-cell Jacobi recurrence.  Search failure is not novelty evidence;
external novelty remains **OPEN**.

## Framing attack and decision boundary

For any linear observation `R`, a closed recurrence for `y=R q` exists only
if equality of observations is preserved.  Algebraically this is exactly

```text
ker R invariant under Gamma and Omega.
```

When it holds, induced operators on `E/ker R` exist without choosing a right
inverse.  When it fails, projecting back into `im R` would add a fitted
closure and is forbidden.

Even a passing quotient is not automatically physical.  Curvature-changing
directions can include scalar, vector, constraint-violating, frozen-matter
and discretization modes.  Conversely, a raw deficit kernel may contain an
overall scale direction simply because angles are dimensionless.  Therefore:

- **advance:** a proper, nonzero, dynamically compatible quotient selected
  by one of the two frozen operators;
- **structural only:** an invertible operator, a zero kernel, or only the
  known global scale quotient;
- **bounded no-go:** every proper admitted kernel fails dynamic invariance;
- **open:** any rank or residual which cannot be separated from its frozen
  error envelope.

The next commit must preregister the analytic assembly, the independent
finite-difference control, all rank/invariance decisions and error bands
before any new singular value or cross residual is evaluated.
