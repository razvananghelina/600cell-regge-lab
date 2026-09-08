# Off-static linearization: corroborated derivatives, unresolved nonlinear preparation

Date: 2026-09-08. Starting consolidated checkpoint: `28e81bc`.

**DERIVED NUMERICAL, bounded diagnostic:** the complete action Hessian and
turning-residual Jacobian at BOTH saved failed endpoints agree with a
mechanically different implementation. The large nonlinear residual along
the proposed Newton direction is independently reproduced. No new iterate
was accepted and no nonlinear pair was found by this diagnostic. The
original **0/2 pairs found** remains unchanged, not a nonexistence theorem.

## Complete hypotheses and objects

This concerns only the two saved iteration-24 states of the
[original turning preparation](gravity_joint_turning_pair_protocol.md),
not every point on its trajectories and not the old homogeneous model.

The carrier is the rank-labelled intrinsic barycentric refinement of the
600-cell in its H4 reflection sector: 24 spatial children and 96 spacetime
four-simplices per old chamber, with both opposite product orders. Use the
unchanged Lorentzian Regge action and the potential/irrotational RT0
conserved-current action `S_m = -8*pi*integral sqrt(-j^T G j)`, without
advected particle labels. Global mass is fixed at 1. The old spatial shape
is the saved 120-digit metric, with one free common shooting scale
`L=exp(a)`; old child masses are 1/24. New geometric and relative-mass
momenta must vanish. All internal geometric and material equations remain.
The initial mean proper duration is externally specified as `T0=0.001`.
All 15 strut durations remain variables; no lapse equation is discarded.

The domain keeps positive spatial edge squares and boundary masses,
positive spatial Gram matrices, nondegenerate Lorentzian simplices on the
original signed-face branch, and future-timelike material currents. This
is a specified model and initial boundary problem, not a uniquely selected
law of matter or a derived physical clock.

There are 296 full coordinates: 165 logarithmic geometric variables and
131 linear current variables. The 223 free action coordinates U comprise
65 internal geometric, 50 new geometric, 23 new relative-mass and 85
internal-current variables. Appending a gives 224 unknowns. With T the
296-by-224 coordinate tangent (identity on U and 2 on the 50 old geometric
coordinates in its last column), the tested objects are

    H = full action Hessian,
    F = (S_U/(8*pi*T0), (-S_m/(8*pi)-T0)/T0),
    A_action = H[U,:] T / (8*pi*T0),
    A_clock = -grad(S_m)^T T / (8*pi*T0).

H is reciprocal; A is a residual Jacobian, not a symmetric Hessian. Neither
its coordinate condition number nor its weak singular directions count
physical modes or establish gauge symmetry at these off-shell points.

## Provenance and independence

| Stage | Commit | First execution |
|---|---|---|
| Primary protocol and registered source | `f1096c9` | Before calculation |
| Complete primary artifact | `c9ad215` | Session 63009, exit 0, **9/9** |
| Independent source and binding | `b6de12e` | After preserving primary; not blind |
| Complete independent artifact | `5d3833f` | Session 11914, exit 0, **51/51** |

The [protocol](gravity_joint_turning_linearization_protocol.md) fixed the
independent method before primary execution. Its SHA256 is
`9898c3b8f0ce6d87e194d650cbd0928e7966ae91c3a412e8f233d526305ab167`.
The [primary artifact](../../reproducible/gravity_joint_turning_linearization.json)
has SHA256
`81a1d691627f5cf741c9324e55296dc6de49e8f109205178d6a1eeecefb408e7`;
the [independent artifact](../../reproducible/gravity_joint_turning_linearization_adversarial.json)
has SHA256
`1c3cb07f5acb3d962e79dcb3060a76e8ecc5fcff69d342acfbca533a2a60f4ee`.
Each final checkpoint is byte-identical to its corresponding artifact.

Primary assembly uses analytic local derivatives at 80 and 110 digits.
The independent 110-digit audit reconstructs currents from exact facet
normals, inserts the actual nonrest currents, differentiates local first
gradients by centered differences with Richardson extrapolation, and
scatters every mixed block. Appending the local matter action to the
differenced outputs gives its first gradient independently. Hinge base
terms and the diagonal logarithmic-coordinate gradient correction are
included. The residual Jacobian is built from the declared coordinate
map, not the primary Jacobian routine.

The audit compares every H and A entry, the whole clock row and every
residual component at all 18 prescribed diagnostic ray points. Known
regular/polynomial controls pass; singular and deliberately incorrect
mixed-derivative comparators are rejected. This is mechanical independence
of the decisive derivative assembly, not an independent choice of action,
carrier, boundary problem or symbolic angle convention. Prior artifacts
and sources remain byte-identical. No old scientific verifier was rerun.

## Results

Errors use the preregistered unit-floor entry denominator
`max(1, abs(reference entry))`; they are not rigorous interval bounds.

| Diagnostic | Forward order | Reverse order |
|---|---:|---:|
| Analytic H, 80/110-digit difference | 6.20e-75 | 7.48e-76 |
| Analytic A, 80/110-digit difference | 4.19e-74 | 7.70e-75 |
| Independent H, worst entry error | 1.01e-53 | 9.82e-54 |
| Independent A, worst entry error | 7.49e-53 | 1.38e-52 |
| Independent whole clock-row error | 5.81e-59 | 7.94e-59 |
| Independent `A*delta + F` max norm | 4.00e-53 | 3.63e-54 |
| Row/column-equilibrated binary64 condition ratio | 1.32e10 | 2.33e9 |
| Unapplied Newton direction max coordinate norm | 0.8475 | 0.2183 |

The every-entry independent gate was 1e-35, the independent linear-residual
gate 1e-30. All pass. The coordinate norms mix logarithmic geometry and
linear currents; they are not invariant physical amplitudes. The stored
singular spectra are numerical conditioning diagnostics, not exact ranks.

For `A*delta=-F`, the linear prediction at a fraction alpha of the step is
`(1-alpha)*F`. The following are actual nonlinear max norms, not accepted
iterates. Every sampled point is domain-admissible; all-component
independent agreement is better than 3.13e-93.

| alpha | Forward residual | Reverse residual |
|---|---:|---:|
| 0, saved failed endpoint | 0.0353515 | 0.0101240 |
| 1 | 15.1597 | 0.526430 |
| 1/2 | 4.02225 | 0.132572 |
| 1/4 | 1.05971 | 0.0353065 |
| 1/8 | 0.293586 | 0.0129197 |
| 1/16 | 0.0993722 | 0.0105063 |
| 1/32 | 0.0508766 | 0.0100614 |
| 1/64 | 0.0389657 | 0.0100293 |
| 1/128 | 0.0361181 | 0.0100608 |
| 1/256 | 0.0354742 | 0.0100884 |

None of the nine forward samples decreases the old norm. Four reverse
samples do, but remain far above the original 1e-28 acceptance gate.
At alpha=1/256 the Taylor-remainder norm divided by alpha squared is
17.0946 / 0.519735. This is observed nonlinear curvature of the residual
in the chosen coordinates, not spacetime curvature or physical instability.

In particular, failure of all nine forward samples does NOT show failure
for every smaller step. Under the explicit hypotheses that F is C1 on an
open domain, A is invertible and F is nonzero, the Newton direction obeys
`F(x+alpha*delta)=(1-alpha)*F(x)+o(alpha)`. The triangle inequality gives
strict norm decrease for sufficiently small positive alpha. This standard
local fact supplies no practical step bound, global convergence or root
existence. Our finite ray does not test arbitrarily small alpha.

## Status ledger and what follows

| Claim | Status |
|---|---|
| Both fixed off-static linearizations and ray profiles agree across methods | DERIVED NUMERICAL, bounded |
| Direct Newton directions have large finite-step nonlinear remainders here | DERIVED NUMERICAL in declared coordinates |
| The entire earlier trajectory is derivative-correct | OPEN; only these endpoints were checked |
| Another numerical algorithm will solve this boundary problem | OPEN |
| The original frozen 24-step procedure found a nonlinear pair | DERIVED NEGATIVE: 0/2, unchanged |
| No admissible pair exists for these boundary conditions | OPEN; not proved by either failure |
| A positive joint geometry-current history, physical waves or a tick is obtained | OPEN; none obtained here |

This diagnostic is CLOSED. Its evidence motivates evaluating a different
globalization method for the SAME complete boundary equations; it does not
justify another derivative census or an unexplained extension of the old
iteration cap. A prospective candidate is bounded boundary-load
continuation from the saved static preparation to zero new momentum,
keeping the clock row and every internal/material equation. Intermediate
loaded states would be numerical auxiliaries, NOT physical histories.
Only the original zero-load target and a separate direct reflected-pair
audit could count. No such new algorithm has been preregistered or run in
this diagnostic. Boundary compatibility and branch existence remain open.

Do not change the action, matter law, mass, target duration or old shape to
get a pass. Do not repeat the known duration-collapse homotopy, delete weak
equations as gauge, or promote an off-shell state to a wave background.
The earlier homogeneous evolution results retain their distinct scopes.

## Post-result literature gate

The 2026-09-08 follow-up used the terms "Newton Jacobian finite-difference
check", "line search nonlinear residual" and "off-shell Regge Hessian
gauge". The [PETSc SNES manual](https://petsc.org/main/manual/snes/#checking-accuracy-of-derivatives)
describes Jacobian checks and distinguishes several globalization methods.
Its [continuation section](https://petsc.org/main/manual/snes/#newton-with-arc-length-continuation)
explicitly distinguishes a load path from time stepping. These are KNOWN
numerical methods, not new physics; PETSc was not installed or used.
[Bahr--Dittrich, section 2](https://arxiv.org/pdf/0905.1670) formulates the
continuous-gauge Hessian criterion on solutions. These off-shell
conditioning numbers cannot establish that criterion. Novelty remains
OPEN, and no literature search proves it.

The primary and independent scientific counts above refer to the two
already completed first executions. Targeted consolidation governance:
map **17/17** (46 routes, 51 hard edges), layout **7/7**, registry-only
**301 unique entries**, including both new verifiers exactly once. These
are not full-suite counts. No scientific verifier, full suite, PDF build
or external push was run during consolidation.
