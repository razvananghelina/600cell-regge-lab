# Nonlinear geometry-current turning pair: prospective boundary problem

Drafted: 2026-09-07. Frozen for execution: 2026-09-08.
Starting accepted checkpoint `e4209f1`.

## Repository / prior-art gate and the framing change

Joint canonical regularity is accepted numerically, not a positive-height
history. The map and a wider search recover the old static-copy seam,
fixed-state analytic half-step no-go, centered scalar successor, and old
two-step response. None solves the new coupled current problem. Those
negatives remain valid. In particular, do NOT repeat the static incoming
momentum sign-flip homotopy or reset momenta to fit a next slab.

**KNOWN:** time-symmetric initial preparation and two-surface Regge data
are standard, not discoveries: [De Felice--Fabri](https://arxiv.org/pdf/gr-qc/0009093),
section 3, and [Gentle--Miller](https://arxiv.org/pdf/gr-qc/9706034),
initial-value discussion. Their fixed-source/vacuum examples do not prove
this finite potential-current construction. [Brown](https://arxiv.org/pdf/gr-qc/9304026),
section 3, distinguishes fluid boundary and canonical initial data.
[Dittrich--Hohn](https://arxiv.org/pdf/1108.1974), (2.2)--(2.5), relates
stationary gluing to momentum matching. Use these known principles without
claiming a new gravity law or copying an unproved continuum solution.

**CONTROL:** the saved fine metric/current bases and corroborated joint
derivatives. **OPEN:** a nonstatic two-slab solution of every free interior
and junction equation. The proposed initial preparation is a **STRUCTURAL
time-reflection-symmetric boundary family**, not unique state selection.

This is NOT continuation from the old static outgoing data. Boundary data
are changed explicitly and prospectively: seek a moment of time reflection,
and determine a compatible outer boundary scale as an output. No target
expansion coefficient, frequency, mass or desired c is supplied.

## Complete hypotheses and unknowns

Use the same intrinsic fine carrier, full H4 reflection sector, positive
global M=1, closed RT0 potential current, both opposite staircase orders
and unchanged Regge plus -8*pi*integral sqrt(-j^T G j) action. No advected
labels, cosmological constant, source relocation or coefficient change.
The open domain requires positive edge quantities, spacelike spatial
sections, nondegenerate Lorentzian simplices, the original causal face
sign component, strictly future-timelike currents and positive boundary
child masses. This is a finite weak-fluid model, not exact point particles.

For the first half, the old 50 spatial lengths have the fixed saved shape
and a free common multiplier L=exp(a). Thus old edge squares equal
exp(2*a) times the saved squares. All 50 new edge quantities, all 65
internal geometric quantities, all 85 internal currents and all 23 new
fixed-total masses are unknown. Old child masses are fixed to 1/24.
The total is 223 ordinary unknowns plus a, **224**, not 224 physical DOFs.

Impose EVERY internal geometric/current equation and zero new geometric
and relative mass momentum:

    S_q_internal = 0 (65), S_z = 0 (85),
    S_q_new = 0 (50),      S_c = 0 (23).

Zero new momenta prepare a reflection surface; they are not derived as a
generic property of the universe. Add ONE resolution condition:

    T_m = -S_m/(8*pi*M) = 0.001.

T_m is the action-defined mean material proper duration, externally fixed
for the prepared half. All 15 individual strut durations remain variables;
no lapse equation is dropped. The boundary scale a is an unknown shooting
datum, not varied as an interior action variable. Once determined, that
outer boundary is held fixed: every actual free bulk/junction equation must
hold. This construction does not claim an emergent or absolute tick.

The second half is the time-reflected first one on the opposite staircase.
With R=diag(1,1,1,-1), G_2=R^T G_1 R and j_2=-R j_1, preserving future
orientation. The associated oriented three-form pulls back without an
extra sign: reversal of current cancels det(R)=-1. Facet coefficients
therefore transform by the permutation sign of the time-reflected ordered
facet. Check this from actual reconstruction, not an assumed coset order.
The two-slab action is invariant. At a stationary half the seam is twice
its new-boundary derivative, so the 73 zero-momentum conditions enforce
every shared geometric and material equation. Verify this directly with
the full opposite-order action too; do not rely only on symmetry prose.

## Frozen execution and falsifiable outcomes

For each first-half order, start from the saved static geometry at
tau=0.001, a=0, b=c=z=0. This is the ONLY search seed; no census. Solve the
224 equations with the full nonlinear gradient and Hessian at 60 digits,
then refine the same candidate at 90 digits. Maximum 24 Newton iterations
per precision, backtracking factors 1,1/2,...,2^-20. Domain-violating steps
are rejected with a reason. An accepted step must reduce the fixed
normalized residual; a failure is preserved, not repaired by changing
data/tolerances. Newton systems may eliminate z algebraically but must
retain all mixed terms. The initial static matrix is reused as an engine
calibration against its saved artifact, not rerun as a rank mission.

Normalize action derivatives by 8*pi*T0 (unit floor is not used to hide
small-time source residuals), and the duration equation by T0=0.001.
Use the maximum absolute component of this normalized residual. Newton
linear systems use arbitrary-precision LU after algebraic row/column
maximum equilibration, with a relative residual below 10^(-dps+20).
An unresolved linear system is a preserved bounded failure, not a rank
theorem. It does not prevent the other preregistered order from running.
Require normalized residual <1e-28 at 60 digits, <1e-55 at 90 digits.
The high-precision state must agree with the first to 24 digits using a
unit floor. Store full unknowns and gradient data at each accepted step.
The global action is scale-covariant, but M is NOT changed in the solve.

At any candidate, evaluate the reflected half independently as an action
configuration: all 300 internal equations and 73 interface derivatives
must meet the high-precision gate, same mass on all three slices. Record
all strut durations, T_m, outer/central volumes, spatial metric changes,
current changes and boundary momenta. Do not require a preferred sign of
expansion or call a symmetric pair uniquely selected. A completely static
candidate would contradict the already proved seam and must be rejected.

Known controls: the generalized engine at the reference agrees with the
saved full gradient/Hessian; the clock has its prescribed reference value;
time reflection preserves action, future current and positive mass. A
deliberately reversed current sign must fail future orientation. These
controls calibrate the new nonlinear use, not another old verifier run.

If Newton fails or leaves the domain, report an unresolved bounded search,
not a universal no-go. If it succeeds, preserve primary evidence BEFORE a
mechanically different audit using first-gradient evaluation / normal-flux
reconstruction to check both halves and every seam. No acceptance based on
the Newton residual alone. External novelty remains OPEN.

After a corroborated pair, the next task is an unreflected THIRD slab
from its actual outgoing geometry, mass and both conjugate momenta, with
duration free. The clock condition belongs only to this initial
preparation; imposing it again on future steps would change the mission.
Positive preparation is not yet indefinite physical evolution or waves.

Commit protocol and registered source before execution; checkpoint every
accepted Newton step and preserve all failures. No full suite, old census,
static refinement, PDF or push.

The verifier's PASS count concerns its explicit checks, not existence of
a pair: the per-order `search_outcome` must be reported separately, including
bounded failures. `execution_completed` means the frozen procedure ended,
not that the scientific target succeeded.
