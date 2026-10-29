# Direct-gravity audit and boundary-mass strengthening

Date: 2026-10-29. Primary first artifact preserved at `095409f`, SHA256
`2d609e254a5a5c4e1ae4ab288893d195e529a0db871975af2ce32abcddfcb830`.
Primary 24/24 resolves no obstruction: K_g is negative definite in both
orders, and the uniform-clock margins are approximately 4.4293e-5 and
5.9629e-5. These numerical results are disclosed, not blind inputs.

## Mechanically different gravity audit

Do not import the new primary source, its stored total gradient or its
matter subtraction. Reconstruct the exact fixed metric through the old
independent input decoder at 140 interval / 120 point digits. Assemble
the original real-branch gravitational derivative directly from every
hinge. The accepted Schlaefli identity cancels angle variations. For a
triangle with 2-Gram H and vertex-difference test matrix P,

    delta A = (A/2) trace(H^-1 delta H),
    delta H = (P alpha)(P alpha)^T,
    K_g += -i * population * curvature * (A/2) P^T H^-1 P.

Retain the actual boundary angle terms. This is triangle-Gram matrix
assembly, not the primary edge-gradient subtraction. Compare all entries
to the preserved primary at relative unit-floor 1e-35; require imaginary
parts below 1e-80 times the entry scale and angle identities below 1e-90.
Recompute eigenvalues and the uniform-clock margin. Known timelike and
spacelike triangle area derivatives, a wrong-sign control and a rational
coordinate change precede the two target evaluations.

## Prospective stronger test, separate from primary acceptance

The first necessary test is too weak to exclude these shapes numerically.
There is additional exact boundary information. For any such affine phi,
Stokes gives

    sum_c V_c*j_c.dphi = sum_(top tetra f) mass_f * average_f(phi).

The normal RT0 flux is constant on a face, so the average is the arithmetic
mean of its four vertex values. Every outgoing mass is positive, with sum
M=1. Let F be the 24 by 15 matrix of these vertex averages. Therefore
F alpha >= 1 implies sum V*j.dphi >= M for ALL allowed outgoing masses.
Cauchy--Schwarz and stationarity imply the stronger family

    alpha^T A alpha >= 1/T0 for every alpha with F alpha >= 1,
    A = -K_g/(4*pi), M=1.

This is an exact necessary inequality. It need not be sufficient. The
choice of a test function does not change the physical data or action.
If a violating alpha is found, its rational coefficients and all 24 exact
face constraints must be stored. A point-arithmetic violation is still
only numerical until a separate interval gravitational evaluation.

Each spatial child has one vertex of each subset rank. Thus the 15 by 4
rank-incidence matrix R obeys F R=(1/4)*ones. For B=R^T A R and
b=(1/4,...,1/4), the equality-constrained least energy is
1/(b^T B^-1 b), attained by R B^-1 b/(b^T B^-1 b).
Compute this independently of the general optimizer.

Also minimize alpha^T A alpha subject to F alpha>=1 with SLSQP in
binary64, supplied analytic derivatives, start alpha=ones, maxiter=500,
ftol=1e-13. Normalize A by its uniform-test energy for the numerical
optimization only. No second seed, settings change or retry. Store
success/failure, message and iterations. This only proposes a witness;
it does not prove a global numerical minimum or physical solution.
Round its coordinates to 12 decimal places as exact rationals, then divide
by the smallest exact face average (which must be positive). Evaluate
this one now-feasible rational vector at 120 digits. Record T0*energy-1
and classify against +/-1e-30, even if the optimizer did not converge.
Without a valid vector report no witness, never an exclusion.

Controls: the 2D problem A=diag(1,4), F=(1/2,1/2) has minimum 16/5
at (8/5,2/5); wrong normalization of face integrals must fail; exact
projection of a rounded candidate must restore all inequalities. Check
the 24 real facet rows are proper tetrahedral averages and F R=1/4,
and that the uniform vector is feasible. No hypothesis requires the new
test to violate anything. Preserve a nonviolating outcome unchanged.

## Additional prior-art gate

The rank-one condition uses Brown's established metric stress law, not
the approximate Bianchi identity; see the first prior-art note. The
strengthening is ordinary Stokes, weighted Cauchy--Schwarz and constrained
quadratic optimization. Repository searches for energy-condition and
metric-variation aliases found no prior certificate for this target.
[Boyd and Vandenberghe, Convex Optimization](https://stanford.edu/~boyd/cvxbook/)
is the standard mathematical reference, not a claim of a new principle.
The implementation follows the [official SLSQP interface](https://docs.scipy.org/doc/scipy/reference/optimize.minimize-slsqp.html).
No optimizer convergence claim substitutes for explicit inequalities.

Commit this scope and source before execution. Preserve its first output.
Any later interval certificate is a new preregistered mission, not a
retroactive strengthening of the numerical precision claim. No coupled
solver, minimizer computation, changed boundary data or physical history.
