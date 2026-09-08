# Off-static turning residual linearization: diagnostic, not another root search

Date: 2026-09-08. Accepted starting checkpoint `28e81bc`.

## Repository and literature gate

The two capped turning-pair attempts found no solution. Their final first
gradients were independently corroborated, but their off-static Newton
matrices were not. This is the explicit OPEN diagnostic in P-WAVES and the
current bookmark, not the already completed static Hessian test or another
successor census. The exact objects are the two saved iteration-24 states,
the full 296-variable action Hessian H, and the 224-by-224 derivative A of
the SAME turning-preparation residual F.

**KNOWN:** checking a hand-coded Jacobian against finite differences is a
standard solver diagnostic, explicitly described in the
[PETSc SNES manual, Checking Accuracy of Derivatives](https://petsc.org/main/manual/snes/#checking-accuracy-of-derivatives).
PETSc is not being installed or used here. [Bahr--Dittrich](https://arxiv.org/pdf/0905.1670),
section 2, requires an on-shell null direction for its continuous-gauge
criterion; our points are OFF SHELL. No weak singular value is called gauge.
**CONTROL:** the accepted normal-flux and first-gradient implementations.
**OPEN:** correctness and conditioning of the actual off-static residual
linearization. This is numerical-method diagnosis, not proposed new physics.

## Complete frozen problem

Retain all hypotheses of the turning-pair protocol at `e822722`: same
intrinsic fine carrier, H4 reflection sector, both opposite product orders,
closed RT0 potential current without advected labels, fixed global M=1,
unchanged 8*pi action, positive future-timelike branch, old spatial shape
with free overall shooting scale, old masses 1/24, zero new geometric and
relative-mass momenta, all internal equations and external mean duration
T0=0.001. Do not change any boundary data or accept an off-shell frame.

Use ONLY the two last fully evaluated 60-digit states in the committed
first search artifact. No earlier/later state selection and no new seed.
The 223 free action rows/coordinates U are internal geometry, new geometry,
new relative masses and internal currents; the last unknown is a. Old log
edge squares change by 2a. Define

    F = (S_U/(8*pi*T0), (-S_m/(8*pi)-T0)/T0),
    A_action = H[U,:] * T / (8*pi*T0),
    A_clock  = -grad(S_m)^T * T / (8*pi*T0),

where T has identity columns on U and a last column equal to 2 on the
50 old geometric coordinates, zero elsewhere. A is NOT a symmetric Hessian.

## Primary and mechanically different audit

Primary: evaluate the unchanged nonlinear engine at 80 and 110 digits.
Store the complete H and A at 110 digits, all first derivatives and clock
derivatives. Require every-entry precision agreement below 1e-50, using
max(1,abs(high-precision entry)) denominators, and reciprocal real H.
Calibrate the reused linear solve on a known regular matrix and require
the singular comparator to fail before target diagnostics.

For each A, record row- then column-max equilibration and the FULL binary64
singular spectrum as a diagnostic, never an exact rank or physical spectrum.
Solve A*d=-F at 110 digits with the same algebraic equilibration and
arbitrary-precision LU; require linear residual below 1e-80 relative to
max(1,norm(F)). Store d, but DO NOT accept or apply a new Newton iterate.
Evaluate a diagnostic ray at alpha=1,1/2,...,1/256. Record every domain
rejection, F(x+alpha*d), its difference from (1-alpha)*F(x), and norms.
This is a frozen Taylor/line-search profile, not a restarted search or a
choice of another branch. No outcome is preferred.

Independent: at 110 digits reconstruct currents from exact facet normals.
Use local first gradients with each saved NONZERO spatial current inserted;
differentiate all ten raw metric and four physical-current directions using
centered differences and Richardson, relative steps 1e-16 and 5e-17, raw-q
scales abs(q), current scales 6. Append the local matter ACTION to these
outputs to obtain its first gradient independently by scalar differences.
Scatter all columns, add hinge base-angle derivatives separately, and
perform the full log-q conversion including its diagonal gradient term.
Construct A independently from the declared parameter map, not by calling
the primary Jacobian routine. Compare EVERY H and A entry, including the
whole clock row, with tolerance 1e-35. Preserve all column errors and A.

Before target differences, verify a polynomial mixed-gradient/action control
and reject a deliberately wrong mixed entry. For each declared admissible
ray point, independently evaluate every component of F and compare to the
primary profile within 1e-35. Do not run a new solve. Check A_ind*d+F_ind
directly, with tolerance 1e-30 relative to max(1,norm(F)).

## Decision boundaries and exclusions

Disagreement leaves the derivative diagnosis OPEN and identifies an actual
implementation issue to inspect before further dynamics. Agreement rules
out a resolved Jacobian discrepancy at THESE TWO points; it is not a proof
for every old trajectory state. A large inverse sensitivity or large Taylor
remainder may motivate a different globalization algorithm for the SAME
equations, but does not itself select that algorithm or guarantee a root.
No exact gauge, physical instability, nonexistence, tick, waves or novelty
claim follows. All singular values and profiles are operational numerical
diagnostics. Root existence and boundary admissibility remain separate.

Commit primary source and this protocol before execution; preserve the
primary artifact before freezing and executing the separate registered
independent verifier. Every failure is kept. Update both maps after any
consolidated result. No old science, full suite, PDF, push, changed clock,
altered source, extra root iteration or target-state fitting.
