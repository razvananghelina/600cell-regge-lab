# Result: the dust placement changes the dynamics, not just the clock

Date: 2026-09-06.

## Verdict

**DERIVED CONDITIONAL / mechanically corroborated:** the existing vertex
dust and the published central-axis dust are different matter actions on
the same homogeneous gravitational cells. Their static equality does not
extend to moving cells. The difference includes a definite quadratic
velocity term and changes the lapse constraint's mass dependence.

Primary **23/23**; independent explicit-Minkowski route **18/18** after a
preserved **15/17 OPEN** symbolic-comparison failure. Only targeted science
checks were executed. This is an equation dictionary and a known-physics
control, not newly discovered gravity or adoption of a new matter model.

## Complete hypotheses and two distinct domains

The gravitational action is the accepted homogeneous regular-600-cell
tetrahedral-frustum action, including its boundary term, at Lambda=0.
Endpoint edge lengths L0,L1, total rest mass M and central duration T are
positive; G=c=1. The old matter prescription has 120 vertex worldlines;
the comparator has 600 central axes, with the same total M. Positions are
prescribed, not independently varied particle variables.

Define

```text
b=(L0+L1)/2, delta=L1-L0,
T^2=tau^2+3*delta^2/8,
w=delta/T, r=sqrt(1-3*w^2/8), tau=T*r.
```

The shared domain is `w^2<8/3`, where the vertex particles are timelike.
The central model also permits `8/3<=w^2<8`; the struts can cease to be
timelike while the central particles and lateral trapezoids remain timelike.
That larger domain is not silently assigned to the old matter model.

## Exact action and energy dictionary

Let

```text
epsilon(w)=2*pi-5*acos((8+w^2)/(24-w^2)),
g(w)=180*sqrt(2)*sqrt(8-w^2)*epsilon(w)
     -1200*sqrt(3)*w*asinh(w/sqrt(24-w^2)).
```

The unchanged finite gravitational action is exactly `b*T*g(w)`.
Its infinitesimal-time limit agrees with Dittrich--Gielen--Schander's
published shell Lagrangian, equation (44), at Lambda=0. Their central
particle prescription is specified in VI.1, equation (60):
[primary source](https://arxiv.org/html/2109.00875v4).

| Matter prescription | Finite matter action | Minus its T derivative, at fixed endpoints |
|---|---|---|
| Existing vertex dust | `-8*pi*M*T*r` | `8*pi*M/r` |
| External central dust | `-8*pi*M*T` | `8*pi*M` |

The factor `1/r` is the particle's Lorentz factor relative to the local
tetrahedral normal. The independent route obtains it from the normalized
Minkowski displacement and contraction of four-momentum with that normal.
It is not a new constant and not a derived global conserved energy. No
effective fluid pressure or averaging theorem has been established.

Changing from tau to T while keeping `-8*pi*M*T*r` preserves the old action.
Replacing that term by `-8*pi*M*T` changes the action. Its endpoint matter
force changes too. Treating these operations as the same would omit a
load-bearing chain-rule term.

At fixed b,T,M and small w,

```text
S_vertex-S_central
  =(3*pi*M*T/2)*w^2+(9*pi*M*T/64)*w^4+O(w^6).
```

Thus a static test could not have falsified equivalence of the two moving
matter models. Both pass the static test for a mathematical reason.

## The finite central constraint supplies a midpoint bound

Direct differentiation gives

```text
g-w*g' = 8*pi*mu_c(w),
mu_c(w)=180*sqrt(2)*epsilon(w)/(pi*sqrt(8-w^2)),
mu0=mu_c(0)=90*[2*pi-5*acos(1/3)]/pi.

central dust: b*mu_c(w)=M,
vertex dust:  b*r(w)*mu_c(w)=M.
```

On `0<=w^2<8`, mu_c strictly increases from mu0 to infinity. The primary
proof differentiates with respect to w^2 and proves the positive factors.
The adversary instead uses the real dihedral angle theta and the relation

```text
mu_c(theta)=45*sqrt(2)*(2*pi-5*theta)*cot(theta/2)/pi,
0<theta<=acos(1/3),
```

which strictly decreases with theta. Therefore every central-dust slab
satisfying its lapse equation obeys

```text
b<=M/mu0; consequently L0,L1<2*M/mu0.
```

This is an all-domain finite midpoint bound, not a count or existence theorem
for full canonical updates. A fixed-M history of such central slabs cannot
have endpoint sizes growing without bound. We have not constructed that
history or proved it reproduces Friedmann.

On the shared domain, the old constraint is recovered exactly by the extra
factor r. That factor can approach zero at the null-vertex boundary even
though mu_c remains finite. Hence constant rest mass and central normal
energy are not interchangeable in the coarse, high-velocity regime.
This identifies an actual equation-level difference; it does not prove a
unique explanation for every feature of branch B.

## Known small-velocity control, not new physics

The purely gravitational quadratic coefficients, using the equal-volume
radius, are

```text
curvature coefficient: 1.0202069,
kinetic coefficient:   1.0272353.
```

They reproduce Table 3 of the shell paper. The corresponding central-dust
Lagrangian has the published Friedmann-like small-velocity form (61).
These are finite-carrier coefficients, not an exact continuum trajectory,
not the earlier 7.90% refinement-acceleration experiment and not new data.

## Stronger post-result precedent

The post-result search found an especially direct earlier precedent:
[Liu--Williams, Regge calculus models of closed lattice
universes](https://arxiv.org/pdf/1502.03000), section III, printed pages
8--9, and the discussion of particle trajectories on printed page 16.
They analyze dependence on particle position and identify a central region
without the vertex-placement divergence. They also distinguish locally
straight particle segments from globally geodesic comoving trajectories.

This makes the qualitative placement problem **KNOWN**. Their continuum-time
CW analysis is not a proof of identity with our finite canonical branch B.
Their stability/convergence terminology is not an infinite mesh-convergence
theorem. No such stronger statement is imported into this result.

## Status and next action

Follow-up: the [particle junction audit](gravity_600cell_particle_junction_result.md)
now resolves a bounded part of this question. Interior stationarity cannot
be imported onto singular vertices; branch B passes the restricted
one-sided crossing test. A complete singular free-fall theorem and matter
selection remain open. The old action dictionary below is unchanged.

| Claim | Status |
|---|---|
| Exact clock change preserves the existing vertex action | DERIVED |
| Replacing vertex by central dust changes the dynamics | DERIVED |
| Two independent mechanisms corroborate the dictionary | DERIVED COMPUTATIONAL |
| Static equality validates moving dust equivalence | DERIVED NEGATIVE |
| Central lapse equation bounds the midpoint for fixed M | DERIVED CONDITIONAL |
| Published small-velocity coefficients are recovered | KNOWN CONTROL |
| Matter placement is the unique cause of branch B's pathology | OPEN |
| Central dust is uniquely selected by physics | OPEN |
| Either prescribed matter model satisfies full particle equations | OPEN |
| Existing branch-B closed-FLRW no-go is repaired | NO; old hypotheses and verdict unchanged |
| Local gravity, propagating modes or fundamental constants | not derived |

The next homogeneous question is now the **matter variational problem**:
under which prescribed worldlines do the particle free-fall/junction
equations hold, and what physical initial-data dictionary is justified?
First inspect Liu--Williams' detailed equations and the repository's
worldline variation scope. Do not run another central-dust branch census
merely because its lapse bound is more attractive.

The independent P-WAVES flat-background tensor control remains legitimate
and does not require this matter problem to be completed. Raw branch-B
unit-circle work remains paused. No fundamental action is silently changed.

## Reproducibility, preserved failure and provenance

| Stage | Commit |
|---|---|
| Prior-art gate | `31b808f` |
| Primary protocol | `dd9e7ac` |
| Registered primary source | `9a1eac5` |
| Primary 23/23 artifact | `eb038cf` |
| Independent protocol | `218e15a` |
| Registered independent source | `d133ed4` |
| First 15/17 OPEN artifact | `9eabf96` |
| Frozen symbolic correction | `cfc198f` |
| Corrected exact comparisons | `2c7f8a6` |
| Independent 18/18 artifact | `3b51338` |

The two failed checks used structural equality on differently factored
polynomials. Exact differences were zero. The correction compares those
differences and adds a +1 corruption control; no physics, tolerance or
domain changed. See the separate
[failure/correction record](gravity_600cell_dust_worldline_dictionary_symbolic_correction.md).

Artifact SHA-256:

```text
primary: 53a0fef10bd3cc4ace8d0df5ea7874ff7d37b261269194e9ae74f96d1272284a
adversary: d916306ef1b59aa3ca751460c0b5a0f9804573edd6d4567783c891464e529ac2
```

Both verifiers are registered in `reproducible/run_all.py`. No full suite or
PDF build. This does not complete the goal of real local physics.

The affected theory-map and documentation-layout guards pass `17/17` and
`7/7`. Executing only the real registry's coverage-guard prefix finds
`265` unique registrations with no missing or duplicate names; it does not
execute the suite. Both authoritative maps and the Mermaid source include
`CTRL-DUST-WORLDLINES` in this consolidation, with one active P-WAVES gate.
