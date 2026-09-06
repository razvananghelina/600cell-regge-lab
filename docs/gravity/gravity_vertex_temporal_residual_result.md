# Temporal refinement alone does not repair the centered vertex-particle model

Date: 2026-09-06. Consolidated from committed artifacts; no scientific rerun.

## Result and complete scope

**DERIVED BOUNDED NO-GO:** on the fixed spatial 600-cell, the allowed inward
particle-action variation per unit time has a strictly negative nonzero
limit on the concave centered family. Shrinking the temporal step alone
does not restore its interpretation as freely falling vertex particles.
The primary verifier passes `77/77`; the mechanically different four-vector
and continuous-particle-action verifier passes `34/34`.

The hypotheses are the unchanged homogeneous zero-Lambda Lorentzian
tetrahedral-frustum action with positive conserved vertex source,

```text
S(l0,l1,h) = h*b*F(q) - m*h,
b=(l0+l1)/2, q=(l1-l0)/h, E(q)=F(q)-q*F'(q),
l0=B-h*v/2, l1=B+h*v/2, m=B*E(v).
```

Here B>0 and v,m are held fixed as h decreases; F is real C4 with E(v)>0
and F''(v)<0. The previously certified Regge specialization covers every
|v|<=1. Endpoint lengths and proper durations are positive, and the local
positive successor is the one in the
[centered existence theorem](gravity_centered_small_step_result.md).
The first h is an external resolution, not a selected tick.

For the matter test, hold the geometry and particle endpoints fixed. Glue
two corresponding flat tetrahedral cells by the identity on the common
spacelike tetrahedron, with a consistent future normal. A positive test
mass mu has action minus mu times proper length. Its permitted inward
crossing variation remains within the two cells. These coordinates are
not variables of the original graph-pinned source action.

This is not a fully coupled moving-source solution, a self-force claim at
a singular source, a smooth chart through the entire singular vertex star,
or a spatial-refinement theorem. The reduced geometric solution survives.

## Exact limiting statement

For a unit-edge tetrahedron let |u|=rho=sqrt(3/8). The old existence theorem
gives q1=v+a*h+O(h^2), k=h+O(h^2), where

```text
a=E(v)/(B*F''(v)) < 0.
```

In an unfolded Minkowski frame, with signature (-,+,+,+), set

```text
U_i=(sqrt(1+rho^2*q_i^2), q_i*u),
W=(0,-u/rho), N=(1,0,0,0),
j=(U0-U1).W = rho*(q1-q0),
Delta_tau=(h+k)/2,
T_i=h_i*sqrt(1+rho^2*q_i^2), Delta_T=(T0+T1)/2.
```

j is the action derivative per mu and per unit inward displacement, not
an arbitrarily chosen residual norm. With gamma=sqrt(1+rho^2*v^2),

```text
j/Delta_tau -> rho*a < 0,
j/Delta_T   -> rho*a/gamma < 0,
[asinh(rho*q1)-asinh(rho*q0)]/Delta_tau -> rho*a/gamma < 0.
```

The proof retains arbitrary second-order coefficients in both local jets
and covers v=0 without division by v. Consistent Lorentz transformations
move U,W,N together and leave the scalar observables unchanged.

**Important classifier restriction:** an unsigned rapidity kink alone is
not a singular-vertex geodesic test. Increasing q can pass the restricted
one-sided cone test despite a kink. The negative sign of the allowed
inward action variation is essential.

## Independent continuous variational meaning

In a radial flat-cell world tube use normal time T, X(T)=rho*b(T), and
the particle Lagrangian -mu*sqrt(1-X_T^2). Write w=b_T, beta=b_TT and
D=1-rho^2*w^2>0. For an inward compactly supported variation delta X=-f,
f>=0, direct Euler--Lagrange variation gives the action density per mu

```text
rho*beta / D^(3/2).
```

The independently derived clock conversion is
q=w/sqrt(D), a=beta/D^2. At the center, w=v/gamma and beta=a/gamma^4.
Thus the normal-time density is rho*a/gamma and the proper-time density
is rho*a. For a C2 timelike scale curve, negativity at the center persists
on a small interval; any nontrivial nonnegative inward bump supported
there decreases the action. This supplies a physical meaning for the
normalization, not merely a division chosen to magnify a small number.

The result concerns the local jet and any smooth temporal realization
with these jets. Convergence of complete finite-time Regge histories is
not proved. The cellwise acceleration vector obeys U.A=0 and
A.A=(rho*a/gamma)^2; this is not a claimed global smooth acceleration at
the singular vertex.

The earlier centerward displacement -alpha*u, alpha=c0*h^2, has

```text
proper-time gain/h^3 -> -rho^2*c0*a-rho^2*(1+rho^2*v^2)*c0^2.
```

Consequently a positive gain can vanish cubically while the signed
variational density stays nonzero. Absolute rates scale as inverse length
under a global rescaling; B times a rate is invariant. No dimensional
constant or preferred force scale is extracted.

## Coverage and controls

The primary uses all 40 frozen primary centered cases at 90 and 140 digits,
with no new roots. It calibrates inertial motion and a Minkowski hyperbola
of proper acceleration 3/5 before evaluating Regge cases. The three signed
rate errors decrease at every halving of h for every fixed velocity and
source precision; the final maximum error is below .01. This sampled
error behavior is not an infinite-mesh error theorem; the symbolic limit
and exact sign give the near-zero result.

The independent implementation reconstructs four-displacements from all
40 independently solved geometries, both original seeds and both
evaluation precisions (160 rows). It normalizes by Minkowski norms and
computes relative rapidity using acosh(-U0.U1), without importing the
primary implementation or clamping arguments. It independently derives
the continuous particle variation above. Known inertial/hyperbola and
increasing/decreasing controls pass. A rational boost (cosh=5/4,
sinh=3/4) and consistent completed time reversal preserve the decision;
inconsistent frame/time-orientation controls fail as required.

Both new verifiers passed on their first runs. The inherited scientific
artifacts were read, not recomputed.

## Provenance

| Stage | Commit | Outcome |
|---|---|---|
| Full gate and primary/independent protocol | `5c2258f` | Candidate limits disclosed before calculation |
| Primary source and registration | `5b49e38` | Before execution |
| Primary artifact | `02c65da` | `77/77` |
| Independent source and registration | `4f49ea7` | Before execution |
| Independent artifact | `a5d423c` | `34/34` |

Protocol: [frozen specification](gravity_vertex_temporal_residual_protocol.md).
Registered verifiers: `verify_gravity_vertex_temporal_residual.py` and
`verify_gravity_vertex_temporal_residual_adversarial.py` in `reproducible/`.

```text
gravity_vertex_temporal_residual.json
76084ffe9a584cc1f64199d047d9ec55eeee6c1642bf6dbc2e186711da9cb844
gravity_vertex_temporal_residual_adversarial.json
9d33aaad085eb7a323b1346de2ac1b359c7f98b27d2980459edb75bb02392071
```

The primary artifact's historical pending-independent label is unchanged;
the subsequent independent artifact and this note close that acceptance
gate. Neither scientific artifact is retroactively edited.

## Literature, reopening and next decision

The kinematics are known. [Liu--Williams](https://arxiv.org/pdf/1502.03000),
IV.B, printed p.16, distinguish comoving from globally geodesic trajectories
and discuss approximate continuum recovery. Their discussion does not
prove this fixed-spatial-cell limit. [Brewin--Gentle](https://arxiv.org/abs/gr-qc/0006017)
show why failure of a Regge equation residual to vanish on sampled
continuum data need not imply failure of solution convergence. Our signed
particle-action result is a different object and is not a general
counterexample to their convergence mechanism. External novelty is OPEN.

**Closed:** temporal refinement alone as a cure for the declared fixed-cell
centered free-vertex interpretation. **Still OPEN:** coherent spatial or
weak matter limits, or an independently justified moving-matter action.
Moving sources to a favorable location is not an automatic repair.

The next review tests whether refined initial geometry has been excessively
fixed: keep a prescribed conserved mass profile and solve for the geometry,
rather than solve for masses that support the frozen geometry. Initial-data
compatibility would not itself repair particle motion or prove waves.
The flat finite-frequency tensor control remains independently open.
No full suite, PDF, old root census or large wave matrix was run here.

Consolidation-only governance checks: theory map `17/17`, documentation
layout `7/7`, registry-only coverage/duplicate guard `277` unique entries.
These are not a full-suite scientific pass count.
