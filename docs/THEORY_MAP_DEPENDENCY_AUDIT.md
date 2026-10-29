# Hard-dependency audit

Date: 2026-08-24; updated 2026-10-29.

The current graph has **47 routes / 52 hard edges**. The added
P-FROZEN-SHAPE-RAYS node records an interval-certified two-ray exclusion,
with one concrete material-root input and a dotted obstruction to P-WAVES.

The 2026-09-08 nonlinear preparation outcome is recorded under P-WAVES:
0/2 pairs found by its capped procedure, not a family nonexistence theorem.
It added no constructor or hard dependency. At that checkpoint the graph
had 46 routes / 51 hard edges; P-WAVES is still the sole active gate. A failed solver
procedure is not an upstream mathematical object needed to define waves.

## Purpose

This is a governance audit, not a new physical result.  It applies one test
to every solid arrow in the authoritative theory map:

> What concrete object in the target becomes impossible to define if the
> source is removed?

An arrow is hard only when that question has a concrete answer.  A result
which merely motivated, preceded, obstructed or calibrated another route is
represented as a dotted control edge or omitted from `depends_on`.

The complete machine-readable answer is the `dependency_edges` array in
[`theory_map.json`](theory_map.json).  Every one of its `52` records now
contains both:

- `provides`: the object supplied by the source;
- `target_undefined_without`: the part of the target which cannot be defined
  without that object.

The registered governance verifier requires a one-to-one correspondence
between those records and every route's `depends_on` list.  This cannot prove
that a sentence is scientifically correct, but it prevents an unexamined
edge or a bare chronology edge from entering the machine graph.

## Corrections found by the audit

`CTRL-JOINT-CANONICAL` has two concrete inputs: the saved fine static
geometric point from CTRL-PRESCRIBED-DUST-METRIC, and the full current
basis/action/boundary pair from CTRL-MATERIAL-CURRENT-CARRIER. Without the
first, this pointwise derivative has no specified geometric evaluation
point; without the second, its material and mixed blocks are undefined.
Its connection to P-WAVES is dotted, because local regularity on this
particular model is not a universal wave prerequisite or a solved history.
At that stage the map had 46 routes and 51 hard edges. Earlier counts below are
historical checkpoints.

`CTRL-MATERIAL-CURRENT-CARRIER` has one hard input from the material-flow
completion: the action and old-source/flat artificial-flow comparator being
discretized. Its local mesh is specified directly; accepting the old fine
geometric equations is not required to define this matter test. The new
edge raises 48 to 49. Its connection to P-WAVES is dotted: this calibrated
finite matter choice is not a prerequisite of every possible wave route.

That same node now includes its global reflection lift and conditional
matter canonical boundary theorem (33/33 plus independent 30/30). No new
chronological node or hard arrow is added. The theorem applies to arbitrary
compatible positive static child metrics, not just the saved numerical
geometric root. Application to the coupled successor remains open. The
map still has 45 routes and 49 hard dependencies.

`P-CENTERED-VERTEX-DUST` has two hard inputs: the actual centered successor
and slope derivative from CTRL-CENTERED-SMALL-STEP, and the permitted
particle cone/criterion from CTRL-DUST-WORLDLINES. Without either, this
specific candidate's free-particle decision is undefined. Its connection
to P-WAVES is only a dotted obstruction. These two edges raise 42 to 44.

`CTRL-CENTERED-SMALL-STEP` is also a general-F local theorem with a
separately verified 600-cell specialization. It supplies a candidate, not
physical dust or a mandatory constructor of every wave probe. Its edge to
P-WAVES is dotted; all 42 hard dependencies remain unchanged.

`CTRL-MIDPOINT-OBSTRUCTION` is a generic scalar action-class theorem;
its only connections to P-WAVES and refinement are dotted interpretation
controls. The arbitrary-F theorem does not require a 600-cell carrier.
The 600-cell specialization is checked separately against frozen evidence.
Adding the control leaves all 42 hard dependencies unchanged.

The external `CTRL-FLAT-REGGE` calibration has no hard dependency on the
600-cell carrier or dust background. Its independently declared flat
geometry supplies its domain, and its dotted connection to P-WAVES is a
method control. Adding it leaves the 42 hard dependencies unchanged.

Three former solid arrows failed the missing-object test.

| Former arrow | Verdict | Correction |
|---|---|---|
| `H-EXTENDIBILITY -> H-UNIVERSAL-LIMIT` | chronology/context | The compactified fixed family is defined by the homogeneous canonical relation, whether or not branch B was selected.  The hard source is now `F-ACTION`; branch extendibility is only finite-history context. |
| `P-CONSTRAINT-QUOTIENT -> P-REFINEMENT-CONSTRAINT` | obstruction/control | The coarse no-go does not create a refined Hessian or a common carrier.  The hard sources are now `F-ACTION` and `CTRL-NESTED-TANGENTIAL-CARRIER`; the coarse result remains a dotted comparator. |
| `R-FRIEDMANN -> P-CONTINUUM-LIMIT` | finite pattern control | Three homogeneous acceleration values do not define a local physical continuum observable.  The hard source is the coherent physical refinement route; `R-FRIEDMANN` remains dotted `PATTERN` evidence. |

These changes remove false support as well as false serialization.  In
particular, neither the refinement alignment route nor its coarse no-go is a
hard prerequisite for the current `P-WAVES` calculation.

The later `H_3` intertwining result caused one further route decomposition,
not a retrospective correction to the earlier calculation.  The former hard
edge `P-INTRINSIC-CURVATURE-CARRIER -> P-WAVES` supplied the spatial half of
that specific intertwining test.  Once the test became a bounded no-go, it
was split into `P-H3-JACOBI-INTERTWINING`, with solid inputs from the temporal
Jacobi and intrinsic-curvature routes.  Its edge to the broader `P-WAVES`
programme is dotted: a failed shortcut is an obstruction, not an object which
constructs the remaining full noncommuting recurrence.

## Surviving dependency classes

The original audit retained `35` previously declared arrows and introduced
the two correct direct-action replacements.  The later `H_3` route split
replaced one broad hard edge with two narrower, concrete inputs, giving `38`
hard dependencies at that stage.  The later full-QEP subroute adds one hard
input from `NH-SECOND-TANGENT`, giving `39` in the current graph.  Its result
points to the broader `P-WAVES` gate only as a dotted obstruction.  Their
missing objects fall into the following explicit classes:

| Class | Hard object which would be absent |
|---|---|
| carrier to action/operator | labelled simplices, hinges, incidence matrices or a declared tangent domain |
| action to solution/control | Euler--Lagrange, Legendre, Hessian or scaling equations |
| state to next-step problem | the frozen incoming canonical state or selected on-shell branch |
| one tangent factor to two-step response | one of the two factors in the canonical composition |
| invariant region to infinite/basin question | a certified infinite finite-step sequence or the meaning of the `ENTERED_D` terminal label |
| current temporal response to mode tests | the `M,N,V` or induced `Gamma,Omega` operators |
| current temporal and intrinsic curvature to the `H_3` subroute | the complete `Gamma/Omega` blocks, exact scale quotient and intrinsic `H_3` operator |
| physical wave sectors to `P-C` | a common temporal/spatial coefficient ratio |
| coherent refinement to continuum | a common physical carrier and constraint/observable classifier across levels |
| scale, speed and continuum to Planck physics | absolute quantum units, causal conversion and continuum Newton-coupling normalization |

The exact statement for each arrow is intentionally kept in JSON rather than
duplicated in prose, so the verifier can detect missing, extra and duplicate
records.

## Active-route consequence

**2026-10-29 addition:** `P-FROZEN-SHAPE-RAYS` adds one solid input from
`CTRL-MATERIAL-CURRENT-CARRIER`: it supplies the full affine current space
and validated unique material roots needed to exclude ALL current choices
on each normalized shape ray. Without those, a nonzero geometric residual
would only exclude a trial state. This brings the current hard-edge count
to 52. Its arrow to P-WAVES is dotted: excluding two shapes does not
construct a different geometric solution or a physical wave background.

The material-flow completion adds two concrete inputs. F-ACTION supplies
the old source and normalization whose extension is being claimed;
CTRL-MATERIAL-COARSE-DATA supplies the fixed volume measure and P1 weights
that must be preserved. Without these the equality to this specific source
is undefined, even though a generic continuum fluid can be discussed.
At that completion the registry had 48 hard edges. The outgoing arrow to P-WAVES
is dotted: an action specification is not a constructed physical background
or a compulsory prerequisite for unrelated wave controls.

The prescribed-dust initial-metric control adds two solid edges:
`F-CARRIER` supplies the barycentric rank/edge incidence and reference
lengths, without which neither the fixed per-vertex masses nor the local
constraint sums are defined; `F-ACTION` supplies their source normalization
and full Lorentzian equations. The registry had 46 hard edges at that stage.
Its outgoing edges to P-WAVES and P-REFINEMENT-CONSTRAINT are dotted:
one corrected initial seed does not construct propagating modes, canonical
cross-level data or a conserved refinement matter map. This is not a new
chronological prerequisite for the independent flat-wave control.

The dust-worldline dictionary adds one hard edge, `F-ACTION` to
`CTRL-DUST-WORLDLINES`: it needs the existing action to define the compared
vertex prescription. Its arrow to P-WAVES is dotted. A known flat-wave
control does not require choosing central dust or solving the matter audit.

**2026-09-06 addition:** `H-DUST-CORRESPONDENCE` has hard inputs from
`F-ACTION` (conserved mass and branch definition) and `H-INVARIANT-REGION`
(the set and continued history covered by its global claim), bringing the
record count from 39 to 41. Its arrow to `P-WAVES` is dotted: the
correspondence failure does not construct a wave observable or forbid an
independent known-answer wave control. It changes the research priority and
invalidates automatic interpretation of branch B as Einstein--dust FLRW.
The next paragraphs describe the earlier structural spectral tests.

The bounded `P-H3-JACOBI-INTERTWINING` subroute has exactly two hard inputs:

1. `NH-SECOND-TANGENT` supplies the current temporal Jacobi operators;
2. `P-INTRINSIC-CURVATURE-CARRIER` supplies the intrinsic spatial operator
   and the common global-scale quotient.

That subroute is now a bounded no-go.  The separate
`P-FULL-QEP-NONEXPANSION` subroute has one hard input,
`NH-SECOND-TANGENT`, because it supplies the `28` complete direct quadratic
polynomials whose universal strong-nonexpansion conjunction is tested.  Its
`28/28` expansion result is a dotted obstruction, not a constructor of
physical waves.  The broader active `P-WAVES` route likewise has one current
hard input, `NH-SECOND-TANGENT`, because it supplies the complete
noncommuting temporal recurrence and its scale lift.  Neither the failed
`H_3` shortcut, the full-QEP no-go nor `P-REFINEMENT-CONSTRAINT` constructs a
physical spatial wavenumber or observable carrier.  Refinement and an
independently derived spatial tensor/constraint observable remain necessary
interpretation gates before any structural root can become a physical wave
or continuum mode; they are not chronology prerequisites for the completed
finite quadratic-pencil diagnostic.  The next physical target must name the
missing carrier and spatial operator before a unit-circle dispersion relation
can be defined.

This distinction is **STRUCTURAL governance**, not evidence that propagating
gravitons exist.
