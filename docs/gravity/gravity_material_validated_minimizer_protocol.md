# Validated material minimizers and the clock-lifted geometric residual

Date: 2026-10-29. Baseline `c0b0b77`. Prospective protocol: commit it,
registered source and frozen hashes before execution.

## Gates and why this calculation is justified

The map's sole ACTIVE_GATE is P-WAVES. Fixed-metric material existence,
uniqueness and strict support are already proved on both original
iteration-24 metrics. The completed stress/clock diagnostic excludes
neither. It does not provide current coordinates or the reduced gradient.
Repository searches for validated minimizer, Krawczyk, interval Newton and
reduced material residual found only old conditional discussions on other
carriers, not a construction on these metrics. Do not repeat old
coupled solvers or add a seed. This is a material-only construction for
the already proved unique minima, not a third coupled search.

**KNOWN:** Newton steps for convex functions are standard; see
[Boyd--Vandenberghe, chapter 9](https://stanford.edu/~boyd/cvxbook/).
Numerical convergence alone does not certify a root. The enclosure step
uses the standard preconditioned fixed-point method:
[Krawczyk--Neumaier (1986)](https://arnold-neumaier.at/scan/45.pdf), and
[Alefeld, (38)--(42), Theorem 4](https://na.math.kit.edu/alefeld/download/2009_Verified_Numerical_Computation_for_Nonlinear_Equations.pdf).
The precise sufficient contraction proof is supplied below, so a theorem
is not imported without its hypotheses. Brown's dust law and the accepted
Regge branch/Schlaefli identity remain the physical/mathematical inputs.
External novelty is OPEN; no new gravity law is proposed.

## Fixed problem and point construction

Keep exactly the original forward/reverse failed iteration-24 metrics,
full 108 affine current coordinates, each incoming mass 1/24, walls closed,
the same intrinsic sd(K0) H4 carrier and strict future timelike domain.
Use the established exact rational/exp-decimal input interpretation.
At fixed geometry minimize f=-sum V*r, r=sqrt(-j^T G j), without 8*pi.
The unique minimizer solves its original 108 stationarity equations.

For j=j0+B*y, the derivatives are

    grad f = sum V*B^T G j/r,
    Hess f = sum V*(B^T G B/r + (B^T G j)(B^T G j)^T/r^3).

Start ONLY from the corresponding saved current. Newton uses all 108
coordinates, 80 digits and at most 20 updates, then the same candidate
at 120 digits and at most 10 updates. Stop when max|grad f|<1e-60 and
1e-90 respectively. Each step must remain strictly future timelike and
strictly reduce that same gradient norm. Try factors 1,1/2,...,2^-30;
record failure if none works. No new start, retuning, extra iteration or
geometry optimization. Save every accepted step, including all coordinates,
to a new checkpoint. A failure is a bounded method failure, not a denial
of the existing existence theorem; retain both orders whenever possible.

## Root enclosure, independent of convergence heuristics

Round the 120-digit candidate and point inverse Hessian to 100 significant
decimal digits, interpreted as exact rationals y0 and C. Use one uniform
absolute coordinate radius rbox=1e-60. At 140 interval digits enclose the
exact metric, gradient g0=grad f(y0), and Hessian H(Y) throughout the box
Y=y0+[-rbox,rbox]^108. Certify strictly positive temporal currents and
proper-norm squares throughout Y; reference flux constraints remain exact.

Let beta=||C*g0||_infinity and eta=||I-C*H(Y)||_infinity, with outward
upper bounds. Require eta<1 and beta+eta*rbox<rbox. Then T(y)=y-C*grad f(y)
maps Y strictly into itself and is a contraction. Its unique fixed point
is a material root: eta<1 implies C*H is nonsingular at every point,
hence C is nonsingular. By the accepted global theorem it is the unique
physical material minimizer. Store exact center, radius, C, beta, eta,
domain margins and all interval endpoints. No radius/precision retry.

## Geometric rows and exact clock lift

Evaluate all 165 geometry derivatives of the same real gravitational
action with outward intervals, and all matter geometry derivatives on Y.
The 115 free geometric rows are selected only after full assembly.
For the original complex area-angle expression, its real derivative is
the absolute-area derivative times Im(curvature) on spacelike hinges,
and times Re(curvature) on timelike hinges. Use the existing fixed branch:
spacelike-hinge angle imaginary parts are -log|cos(theta)+i sin(theta)|;
timelike-hinge angles have strictly negative sine and are obtained with
atan2(sine,cosine) on (-pi,0). Certify every required signed volume and
nonzero argument. Keep original boundary constants (pi or 2*pi).
No new principal-branch substitution is permitted.

At fixed current the matter log-edge derivative is
4*pi*sum V*j^T (partial G/partial log q_e) j/r. The finite reference
current map is metric independent. At material stationarity the envelope
theorem therefore supplies the reduced first derivative without solving
for dy*/dq. This does NOT permit dropping mixed terms in a Hessian.

The minimizing current is invariant under uniform metric scaling. Its
mean duration is T*=sum V*r for M=1. The existing exact clock theorem
gives the unique scale multiplier lambda=T0/T*, T0=0.001. Thus the
clock-satisfying geometric rows are exactly

    R_e=lambda^2*g_gravity,e + lambda*g_matter,e.

Compute rigorous enclosures for lambda and every R_e/(8*pi*T0). Record
all rows, the maximum residual bounds, and the number whose intervals
exclude zero. This is the SAME normalized shape, with its common shooting
scale fixed analytically by the clock, not a numerical geometry search.
If a free row excludes zero after the validated current root, that shape's
ENTIRE uniform-scale family is incompatible with the original full target:
no different current or common scale can rescue it. Other shapes, the
whole original boundary problem, histories and physical observables remain
OPEN. A nonzero residual at a trial current is insufficient for this claim.

## Controls, preservation and independent gate

Before targets test material gradient/Hessian on known flat rest/moving
examples; a one-dimensional known contraction succeeds and a box excluding
the known root fails; wrong preconditioner must not pass; interval sqrt,
log and atan2 contain known values. Test timelike/spacelike triangle area
signs. Direct interval geometry gradients must agree with already stored
independent gradients after independently subtracting saved matter, to
1e-65 relative unit-floor numerical comparison (not an interval error
claim for stored decimals). The interval certificate itself must pass its
strict inequalities without using that tolerance.

Preserve primary output BEFORE a separately bound audit. It must use
facet-integral current reconstruction, independent metric edge equations,
and a different local Hessian/gradient construction; reconstruct and check
the same root box and clock-lifted geometric rows. Any disagreement keeps
the scientific conclusion OPEN. Never overwrite a first output. No full
suite, old solver, external push or physical-history acceptance.
