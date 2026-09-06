# Gate and protocol: time-normalized vertex particle residual

Date: 2026-09-06. Starting state `51b51d9`.

## Repository and primary-literature gate

Searched particle residual, normalized corner, rapidity, proper acceleration,
temporal free fall and continuum-normalized aliases in the map and gravity
results. P-CENTERED-VERTEX-DUST proves the finite-step failure but explicitly
leaves this limit open. CTRL-CENTERED-SMALL-STEP supplies the exact local
jet and same-action temporal vector field. The existing shifted/centered
Jacobi operators concern different objects. No root or large matrix rerun.

[Liu--Williams](https://arxiv.org/pdf/1502.03000), IV.B, printed p.16,
distinguishes comoving trajectories from geodesics and discusses hoped-for
continuum recovery. [Brewin (1993)](https://users.monash.edu.au/~leo/research/papers/files/lcb93-02.pdf),
abstract and section 1 (previously inspected; its fresh fetch failed),
shows why particle-path error needs a refinement analysis on a known
background. Neither establishes this fixed-spatial-cell temporal limit.
[Kinney's authored relativity notes](https://www.acsu.buffalo.edu/~whkinney/SpecialRelativityBootCamp/),
sections 4.1--4.3, equations (68)--(91), give the proper-time four-velocity,
acceleration and rapidity conventions. We use signature (-,+,+,+), the
opposite consistent convention to those notes.

KNOWN: Minkowski particle variation and rapidity/acceleration kinematics.
CONTROL: inertial and constant-proper-acceleration worldlines. OPEN: the
normalized allowed vertex variation on this new centered family. Novelty
is not inferred from search absence.

## Complete hypotheses and non-blind analytical disclosure

Keep fixed B>0, v, positive constant source m=B*E(v), the original
zero-Lambda vertex-dust Regge action, and the local positive centered
successor. For the generic theorem take real C4 F, E(v)>0, F''(v)<0.
The certified Regge specialization includes every |v|<=1. The first h is
external temporal resolution; spatial tetrahedra are NOT refined. Use
positive endpoint lengths and vertex proper durations h,k, identity
spatial gluing, consistent future normal, and the same fixed-geometry
test-particle variation as the preceding all-cone theorem. No claim about
singular self-force, coupled freely moving sources or a full refined GR
background is authorized.

For a unit-edge tetrahedron set rho=sqrt(3/8), |u|=rho. Let W=(0,-u/rho)
be the UNIT inward displacement at the shared spatial slice, N its future
unit normal, and U0,U1 the normalized timelike segment vectors in an
unfolded cell pair. The first variation per test mass is the scalar

```text
j=(U0-U1) dot W = rho*(q1-q0),
Delta_tau=(h+k)/2,
Delta_T=(T0+T1)/2, T_i=h_i*sqrt(1+rho^2*q_i^2).
R_tau=j/Delta_tau, R_T=j/Delta_T.
```

W and N must transform along with U under a change of inertial coordinates.
The normal clock is not silently substituted for vertex proper time.

The old jet suggests, with a=E(v)/(B*F''(v)) and
gamma=sqrt(1+rho^2*v^2),

```text
R_tau -> rho*a,
R_T -> rho*a/gamma,
[asinh(rho*q1)-asinh(rho*q0)]/Delta_tau -> rho*a/gamma.
```

These are disclosed candidates, not blinded predictions. A nonzero
UNSIGNED rapidity alone is NOT a vertex geodesic classifier: an increasing
slope can pass the one-sided cone test despite a kink. Retain that control.

## Primary route

1. Derive the three limits symbolically from the most general local jet
   q1=v+a*h+b*h^2, k=h+c*h^2. Check turning point v=0 without division by v.
   Derive U dot U=-1, U dot A=0 and the cellwise acceleration norm.
2. Derive j from the actual two-segment particle action under W, not a
   chosen norm of a coordinate residual. Distinguish inward unit distance
   from the old unnormalized tetrahedron-edge generator.
3. For the previous displacement alpha=c0*h^2 toward the center, derive
   the proper-time gain coefficient directly from its two intervals.
   The exploratory candidate is gain/h^3 ->
   -rho^2*c0*a-rho^2*(1+rho^2*v^2)*c0^2. A shrinking raw gain alone cannot
   settle the normalized equation.
4. Calibrate rapidity rate on an inertial worldline and a Minkowski
   hyperbola with proper acceleration 3/5, at proper separation 1/20,
   BEFORE evaluating any Regge row. Include increasing/decreasing-slope
   controls so unsigned rapidity cannot accidentally become the verdict.
5. Use ALL 40 saved primary centered rows, unchanged SHA
   10008882aa995fa9b55df81b9125016bf080b46f6df8146d07b851ab1f8a3bab.
   Evaluate at 90/140 digits. No new roots. Both R values and signed
   rapidity must be negative. For each velocity and source precision, the
   maximum absolute error of the three rates against their exact limits
   must decrease at every halving and be below .01 at h=1/800. Store all
   rates and errors. This finite diagnostic is not a uniform error theorem.
   The exact sign theorem, not the samples, establishes persistence near h=0.
6. Check global rescaling by 3/2: rates have inverse-length degree and
   B times a rate is unchanged. No absolute force, c or G is derived.

## Mechanically independent corroboration

Use the frozen independently solved geometry, SHA
eb9f56029023d4d1aa49260e3bfb160e64bc878d47200c648fdcbc713c80aa5b,
all 40 cases and both source seeds, at 90/140 digits. Reconstruct four
displacements, normalize them by their Minkowski lengths, and obtain j
by the covariant dot product. Obtain unsigned relative rapidity from
acosh(-U0 dot U1), NOT an asinh slope difference. Do not import the primary
verifier or call its formulas to construct these quantities. Compare only
after the independent computations.

Prove an independent continuum interpretation by varying
`-mu*sqrt(1-X_T^2)` in one radial Minkowski coordinate. For
X(T)=rho*b(T), identify the Euler--Lagrange density under an inward
compactly supported displacement. Translate normal and proper-time
derivatives explicitly. If b_TT<0 nearby, a nonnegative inward bump has
negative action variation. This supplies the meaning of the limiting
residual; it is not a proof of a full finite-time Regge history.

Calibrate on the same known hyperbola and inertial controls first. Apply
the exact rational boost with cosh=5/4, sinh=3/4 to U, W and N together;
normalized residuals and rapidity magnitude must agree before/after boost.
Reversing a completed pair must preserve the inward variation decision;
an inconsistent one-vector/sign change must fail a normalization or scalar
comparison control. No clamping an acosh argument or deleting a source row.

High-precision control residuals: 1e-60 at 90 digits, 1e-100 at 140 digits,
with a unit floor. Comparison with 60-digit stored primary diagnostics:
1e-50, not more precision than was saved. Preserve failures before any
diagnosis or prospective correction. Register and commit source before
execution; independent artifacts are required before consolidation.

## Claim boundary and next physical decision

A negative nonzero limiting inward variation closes TEMPORAL refinement
alone as a cure for this fixed-cell centered particle prescription. It
does not establish a global smooth tangent at a singular vertex or exclude
spatial refinement, weak matter or a new explicitly justified coupling.
If the limit vanishes or the two methods disagree, retain OPEN and report
the counterexample. Do not jump to a central source because it passes.
No full suite, PDF, finite-root census or large Hessian.
