# Joint Regge-current Legendre derivative: prospective protocol

Date: 2026-09-07. Starting checkpoint `e346f72`.

## Repository and literature gate

The map's current control supplies the full reflection-sector current lift
and local matter reduction, not a coupled Hessian. Searches for joint,
coupled, material Schur, mass potential and Legendre recover the old
65-variable fixed-source rank result and refined feasibility notes. Those
do not contain the new 131 current coordinates or their geometry couplings.
Reuse their methods, not their physical conclusions or rank counts.

**KNOWN:** [Dittrich--Hohn](https://arxiv.org/pdf/1108.1974), (2.2)--(2.5)
and section 6, defines bulk elimination, pre/post matching and singular
Legendre systems. [Brown](https://arxiv.org/pdf/gr-qc/9304026), section 3,
specifies joint gravitational/fluid canonical data and constraints; matter
and geometry initial data are not independently arbitrary.
[Dittrich--Freidel--Speziale](https://arxiv.org/pdf/0707.4513), appendix A,
(45)--(48), gives inverse-metric angle derivatives in the Riemannian case.
Here derive the derivative on the repository's Lorentzian branch instead
of importing Riemannian signs. The newer
[Tzanavaris](https://arxiv.org/pdf/2606.17084), introduction and section III,
emphasizes boundary data and distinguishes null from timelike fluid
variation; its null-fluid result is not a timelike-dust no-go here.

**CONTROL:** saved static fine state, action primitives, exact current
bases and boundary lifts. No predecessor scientific verifier is rerun.
**OPEN:** regularity of the actual joint canonical derivative, and its
relation to the known static lapse direction. External novelty remains OPEN.

## Full hypotheses and fixed measurement

Retain all hypotheses of the accepted material boundary theorem, including
the full H4 reflection sector, potential-dust restriction, positive fixed
global mass M=1 and all mixed terms. Use the saved 120-digit fine spatial
length strings without resolving the initial metric. Fix tau=0.001 as the
already declared numerical resolution, not a derived clock. Use both
opposite product orders. No other state, duration, source or fitted seed
is chosen after the spectrum is seen.

Use log coordinates for the 165 positive geometric quantities (50 old,
50 new, 50 cross and 15 positive squared strut durations). Currents use the
linear 131 coefficients (b[23],c[23],z[85]) from the frozen boundary lift.
At the reference b=c=z=0 and j=6*e_time. Include the logarithmic-coordinate
diagonal gradient term when transforming the raw geometric Hessian.

Construct the FULL action gradient and Hessian H on all 296 coordinates.
The static point is internally stationary but has nonzero boundary
momenta. Use its own pre-momenta as the local reference; do not call it a
static repeated history. Internal variables X=(q_internal,z) have 150
coordinates; old and new boundaries O=(q_old,b), N=(q_new,c) have 73 each.

    J = [[H_XX,H_XN],[-H_OX,-H_ON]]       (223 by 223).

Stationary elimination of z gives the 211-coordinate Hessian
Hbar=H_aa-H_az*H_zz^{-1}*H_za, then the corresponding 138-by-138 Jbar.
Do not drop any block, project to scale, or prescribe individual lapses.
This inventory is not a physical DOF prediction. No target rank or gauge
count is assumed: report resolved regularity, unresolved singularity, or
disagreement. Small nonzero singular values are not exact gauge modes.

## Primary computation and calibration

Analytic first/second derivatives, at 60 and 90 digits, same saved input.
Angles use the existing signed branch and a separately differentiated
inverse affine Gram matrix. For n_a the five barycentric normal covectors,
W_ab=n_a^T G^{-1} n_b and dW=-N G^{-1} dG G^{-1} N^T. Differentiate the
existing cosine, then dtheta=-dcos/sin(theta). Check the cosine identity.
Assemble every triangle occurrence with its existing global multiplicity.

For matter -8*pi*V*sqrt(-j^T G j), G is linear in raw edge squares and j
linear in current coefficients. Differentiate both arguments, including
the mixed metric/current Hessian. Check that the static matter gradient
agrees with the old source while its mixed derivatives are retained.

Before target analysis, calibrate all 100 local angle derivatives on a
fixed generic Minkowski simplex: vertices (0,0,0,0),(2,0,0,0),(1,3,0,0),
(1/5,2/5,4,0),(3/10,7/10,2/5,1/2). Use central differences at relative
steps 1e-18 and 5e-19, Richardson extrapolation at 90 digits. Gate 1e-35
relative to max(1,derivative norm). Check known invertible and singular
small-matrix rank controls before inspecting the target.

For each target require Hessian reciprocity, imaginary residue and
60/90-digit relative agreement below 1e-40. This is operational
arbitrary-precision corroboration, NOT a rigorous analytic error interval.
Keep the whole spectrum, not only rank. Equilibrate once by each row's
maximum absolute entry, then each column's maximum. Do not tune scaling
after a result. Binary64 SVD is diagnostic. Test its candidate inverse in
90-digit arithmetic with Frobenius residual ||I-R*Jbar||<1/10; if it fails,
record unresolved instead of asserting singularity. A residual bound
certifies the stored matrix only, not unbounded analytic rounding error.

Apply the complete derivative to the known log-tau tangent:
q_cross derivative -2*tau^2/q_cross; q_rho derivative 2; all boundary and
current coordinates zero. Internal rows should vanish and pre-momentum
rows differentiate the saved static pre-momenta. Report this vector and
its image. A sign-flip continuation merely collapsing tau is already known
and must NOT be rerun or counted as new evolution.

## Independent acceptance gate and outcomes

Before any consolidated regularity claim, independently differentiate the
existing gravitational first-gradient action and the newly explicit
matter first gradient, in every one of the 296 directions. Use centered
steps and Richardson, not the analytic angle/Hessian formulas. Compare
all retained blocks and the Schur reduction. Freeze this audit's source
before its execution and preserve any discrepancies first. The primary
alone remains provisional even if every check passes.

Regular Jbar permits a local joint initial-value argument at this seed;
it does not prove its outgoing state has an admissible next slab or a
positive global evolution. A rank defect requires its exact scope and
constraints, not an automatic gauge label. Disagreement blocks acceptance,
not all future progress. After the derivative gate, address the physical
successor using the complete system; no more preliminary current controls.

Commit protocol and registered source BEFORE execution. Preserve outputs,
exceptions and incremental checkpoints. No full suite, old root census,
static refinement, PDF or push.
