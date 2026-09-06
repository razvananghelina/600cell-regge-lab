# Repository and prior-art gate: is the cubic obstruction geometric?

Date: 2026-09-06.

## Question and disclosed exploratory reasoning

The latest user-facing review proposed testing whether the old cubic
obstruction disappears with refinement because its displayed formula is
proportional to a squared Regge deficit. This is a hypothesis, not a
refinement result. Before allocating another refined lattice, audit the
normalization and the dependence on the one-slab action.

The already-published formulas are

```text
mu(v)=180*epsilon(v)/(pi*sqrt(v^2+4)),
Delta(v)=129600*epsilon(v)^2/(v^2+4).
```

Exploratory algebra during this gate suggested `Delta=4*pi^2*mu^2` and
a more general mechanism for actions of the form

```text
S(l0,l1,h)=h*(l0+l1)/2*F((l1-l0)/h)-m*h.
```

In the old convention `m=8*pi*M`, with incoming `l0=1`. A candidate
universal cross-resultant is `m^2/16` on the zero-height constraint, and
eliminating h appears to give a tangent-line remainder of F. These
candidate identities were noticed before the verification protocol. The
protocol will test disclosed claims, not claim blinded discovery of them.
No new numerical root, refined operator, or symbolic verifier has been run.

## Complete intended scope

Real scalar endpoints, positive duration and positive endpoints; a real
C4 function F near incoming velocity v; constant nonzero m; l0=1 fixed by
units; `m=F(v)-v*F'(v)` and incoming momentum `p0=F'(v)/2` held exactly
fixed. Momentum means `-partial_l0 S/2` at l0=1, matching the repository's
log-squared-edge convention there. The generic jet statement assumes
`F''(v)!=0`. The exact local tangent argument will state its separate
regularity assumptions. A conditional theorem for this action class does
not establish that every refined Regge carrier or matter prescription is
in the class. Nor is a scalar resultant a Hessian eigenvalue or physical
norm. Residual rescalings must be tracked explicitly.

## Repository gate

- `gravity_600cell_generic_velocity_cubic_result.md`: accepted positive
  cross-resultant, exact fixed leading-state no-jet; not a refinement
  theorem. Do not rerun its all-velocity census.
- `gravity_600cell_finite_height_classification_result.md`: exact finite
  scalar reduction on the same incoming curve. Finite remote roots are
  not excluded by the proposed local theorem.
- `gravity_600cell_dust_worldline_dictionary_result.md`: the unchanged
  gravitational action has a midpoint factor, but changing matter position
  changes the action. Central dust is not silently adopted here.
- `P-REFINEMENT-CONSTRAINT`: matched on-shell physical data and matter
  normalization remain OPEN. Configuration prolongation does not supply
  momenta or a constraint-restoration theorem.
- `CTRL-FLAT-REGGE`: accepted known-wave control; finite-frequency work is
  not a dependency of this scalar interpretation audit.
- `H-DUST-CORRESPONDENCE`: branch B's physical negative remains unchanged.

Search aliases checked in the map and wider notes include cubic
obstruction, deficit squared, curvature squared, midpoint, fixed state,
modified Lagrangian, refinement, pseudo-constraint and continuum data.
The explicit arbitrary-F identity is not supplied by the cited results.
This is a small equation-level interpretation audit within the background
review, not a restart of a closed census. P-WAVES remains the only active
route; the old large raw-root calculation remains paused.

## Primary-literature gate

[Bahr--Dittrich, arXiv:0905.1670](https://arxiv.org/pdf/0905.1670),
sections 5--6 and 8, is directly relevant. Section 5 reports small Hessian
eigenvalues quadratic in curvature in its example. Section 6 describes
small-step initial data near a finite-width constraint surface and a
3D-with-Lambda example where temporal refinement alone does not restore
all symmetries. Section 8, (8.3)--(8.15), treats midpoint discretizations,
their broken reparametrization invariance, the free-particle exception and
exact Hamilton--Jacobi actions. These are different mathematical objects;
none identifies our scalar resultant with a gauge eigenvalue.

The earlier repository audit also cites
[modified Lagrangians](https://arxiv.org/abs/1505.05411) and
[exact discrete Lagrangians](https://arxiv.org/abs/1608.01586).
They are general frameworks, not evidence for the candidate coefficient.
No novelty claim is based on failure to find that coefficient in a search.

## Classification and decision

KNOWN: discretization may break the continuum time symmetry; exact
discrete actions and approximate midpoint actions need not agree.

CONTROL: use a nongeometric quadratic F and an exact free-particle action
so that a detector cannot identify every scalar mismatch as special
600-cell geometry or reject every variable-duration dynamics.

OPEN: whether the disclosed general identity and exact tangent reduction
are correct, and whether they undermine the squared-deficit refinement
heuristic. Actual matched refinement and local gravity remain OPEN even
if all these identities pass.

Next: freeze the symbolic audit and its hostile controls before execution;
corroborate any result by an unexpanded-action/tangent proof rather than
rerunning the old cubic coefficient calculation.
