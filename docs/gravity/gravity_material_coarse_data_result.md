# Conserved material and nonlinear coarse spatial data

Date: 2026-09-07.

## Verdict

**DERIVED EXACT, under disclosed STRUCTURAL data choices:** metric relaxation
can preserve a supplied material measure and all its reference affine
moments without keeping physical density fixed. Separately, preserving a
marked coarse edge length requires a nonlinear midpoint rule in the tested
conformal family. The old scalar inclusion P is not that geometric rule.

Primary **17/17**, independent **16/16**. No metric root, global fine mesh,
spectrum or time evolution was computed. This closes a conditional DATA
dictionary gate, not the fine equations, free fall, physical waves or a
uniquely selected matter action. The known same-metric fine-stationarity
obstruction is unchanged.

## Complete hypotheses and supplied inputs

- K0=sd(K600) is the closed reference material carrier of the accepted
  initial seed; use one intrinsic barycentric subdivision, not projected K1.
- A nonnegative parent-constant reference density supplies parent masses
  M_t with positive total M. Each reference child initially carries M_t/24.
  Keep this material measure and the reference labels fixed when admissible
  positive-definite child metrics vary. No global embedding is required.
- This is an initial COMOVING rest-slice convention. With nonzero relative
  matter velocity, current, boost factor and Hamiltonian energy density
  require additional data. No flow or geodesic equation is solved here.
- Fine P1 hats are affine in the fixed material cells. Their mass integrals
  are quadrature weights, not necessarily fundamental point particles.
- The coarse spatial observable is marked-path arclength, the sum of the
  two half-edge lengths, not an assumed shortest geodesic distance.
- The parameterization audit uses the known vertex-scaling family
  l_ij=lbar_ij*exp((u_i+u_j)/2)=lbar_ij*x_i*x_j. It is a new disclosed
  candidate family, NOT the arithmetic-psi family used to find the earlier
  seed. That root and its source remain unchanged. No new root is sought.

The reference material measure, coarse observable and conformal family are
explicit inputs. Conservation and consistency do not select them uniquely.

## What must be conserved

For child c with current volume V_c, the material prescription is

```text
M_c = fixed
rho_c = M_c/V_c
m_v = sum_(c incident on v) M_c/4.
```

An affine reference tetrahedron has volume 1/6. If its positive geometric
Jacobian is J_c, its physical density is 6*M_c/J_c. In the mass integral,
that density cancels J_c exactly. Each of its four hats integrates to
M_c/4 for any admissible metric. The independent current-three-form and
affine-centroid argument gives the same result without the primary's
explicit polynomial integration.

Reference affine coarse tests retain their material moments, including
unequal parent masses. This extends the MATERIAL part of the old dictionary
to changing metrics. It does **not** extend its curvature identity: once
the metric changes, deficits and lengths must be recomputed.

Two invalid shortcuts are mechanically distinguished:

1. Fixed positive physical density under uniform spatial doubling increases
   material mass by eight. It does not describe the same material state.
2. Preserving only total mass by continually re-uniformizing density can
   move mass between labelled cells. Two cells with masses (1/2,1/2) and
   new volumes (1,2) would receive (1/3,2/3) under that shortcut.

There is a physical equation-of-state distinction, not merely bookkeeping:
for a comoving rest-volume element, fixed M gives E=M and pressure
-dE/dV=0; fixed physical rho gives E=rho*V and pressure -rho. The independent
thermodynamic identity p=n*d(rho)/dn-rho gives the same contrast between
rho=m*n and constant rho. This is KNOWN fluid physics, not a new cosmological
constant or a complete discrete fluid-action derivation.

Conserved mass does not enforce free fall. A flat timelike accelerated
path x(t)=a*t^2 has nonzero particle Euler derivative at t=0 despite fixed
mass. The adversary rejects it through an endpoint-fixed proper-time
variation instead. Inertial controls pass. Thus this new dictionary does
not erase the earlier vertex-particle no-go.

## Why scalar interpolation is not geometric interpolation

Let the reference coarse edge have length L and two halves L/2. Give
its old endpoints factors a=exp(u_a/2), b=exp(u_b/2), and its midpoint
factor x_m. The measured coarse path length is

```text
B = L*x_m*(a+b)/2.
```

The coarse conformal target is L*a*b. Affine scalar interpolation in u
sets x_m=sqrt(a*b), giving

```text
B/(L*a*b) = (a+b)/(2*sqrt(a*b))
          = cosh((u_a-u_b)/4)
          = 1 + (u_a-u_b)^2/32 + higher orders.
```

It agrees at constant scale and to first order, but exceeds the target for
unequal endpoints. The independent arithmetic/geometric-mean identity
proves the excess is nonnegative and vanishes only when a=b. For the
illustrative inputs a=1,b=4, the ratio is 5/4; this is an exact control,
not a phenomenological number.

The unique positive midpoint within this parameterization that preserves
that target is instead

```text
x_m = 2*a*b/(a+b).
```

For a general independently supplied target L_target, the corresponding
formula is x_m=2*L_target/[L*(a+b)]. This is an inverse of a specified
geometric observable, not coefficient fitting or selection by dynamics.

Marked arclength is itself a choice of observable. A bent two-segment
path can have length 5/2 while the flat endpoint distance is 2. Therefore
the coarse map must name which quantity is held fixed; the two readings
are not interchangeable under relaxation.

## Exact carrier count and remaining freedom

The reference K0 f-vector is (2640,17040,28800,14400). Its intrinsic
subdivision has

```text
(vertices, edges, triangles, tetrahedra)
= (62880, 408480, 691200, 345600).
```

These counts are obtained from saved face incidence and independently from
ordered-set-partition/Stirling counts, without building the global mesh.
Euler zero is a consistency check, not a topology proof from an f-vector.

Within a rank-ordered reference chamber, nonempty rank subsets S give
15 vertex types and nested pairs give 50 edge types. If N_S is the global
population of type S and all reference parents have mass M/14400, then

```text
mass per type-S vertex = M/[4*binomial(4,|S|)*N_S].
```

The full population/mass table is in the primary JSON. Each barycentric
size carries M/4. It is the reference material distribution; arbitrary
metric relaxation generally makes the physical child densities unequal.

With four old endpoint factors fixed, six independent marked-edge
equations fix six midpoint factors. Four face-center factors and one
tetrahedron-center factor remain. The independent audit checks the ACTUAL
full geometric Jacobians: rank six for the coarse map on the eleven new
coordinates, zero sensitivity to those five remaining factors, and rank
five of their variations in the fine squared-edge metric.

For the independent standard-tetrahedron control, all 24 child Gram matrices
remain positive at two distinct center factors (1 and 1001/1000), with
unchanged marked coarse edges. This is not a 1001/1000 certificate on the
numerical K0 seed. For any finite nondegenerate reference mesh, strict
positivity at its reference metric and continuity give a
small admissible neighbourhood in all five remaining coordinates.
This is non-selection of the fine metric by these data, not five physical
gravitons, five unconstrained canonical degrees of freedom, or a no-go for
selection by field equations.

## Literature and next actual equation problem

[Brown](https://arxiv.org/pdf/gr-qc/9304026), sections 2, 3 and 5.1,
distinguishes the conserved material current from physical density and
from the remaining fluid equations. [Glickenstein](https://arxiv.org/pdf/0906.1560),
section 5.3, supplies the conformal family; its mathematical convenience
does not select it physically. [Bahr--Dittrich](https://arxiv.org/pdf/0907.4323),
(4.1)--(4.2), uses prescribed sums of fine lengths in THREE dimensions.
Its section 5 instead uses hinge (D-2)-volumes in higher dimensions.
This spatial map is therefore not a complete four-dimensional improved
action. Post-result searches do not establish external novelty; the
mechanisms here are KNOWN / CONTROL.

The next calculation must specify which equations determine the remaining
fine variables. Two different tasks must not be conflated:

- Solving a fine problem at FIXED coarse data gives a constrained solution;
  its multipliers/coarse response are not automatically zero.
- Solving the effective coarse equations as well may change coarse data;
  that cannot be called exact preservation of the old numerical seed.

Likewise, a potential whose conformal gradient reproduces a spatial initial
constraint is not automatically the Lorentzian Regge--dust action. Before
another solve, declare the actual fine equation carrier, boundary versus
bulk data, and which particle/material equations remain to be enforced.
Retain generated effective terms and every unmet equation. No new flat
control, old branch census or fitted mass redistribution is needed.

## Status and provenance

- **DERIVED EXACT:** material moment preservation with variable metric,
  pressure distinction under stated variations, nonlinear marked-edge map,
  finite type/count identities, and remaining geometric freedom.
- **STRUCTURAL:** reference material measure, comoving initial convention,
  marked arclength and the candidate conformal family.
- **OPEN:** full fine stationarity, canonical data, free matter, dynamics,
  600-cell waves, action selection and dimensional/quantum scales.
- **PATTERN:** none used for selection. No claim of new physical constants.

| Stage | Commit |
|---|---|
| Full prospective protocol and prior-art gate | a7f0cea |
| Registered primary before execution | c825a12 |
| Primary 17/17 before comparison | 6a9053d |
| Registered independent source | 27bd9aa |
| Independent 16/16 artifact | 67123b8 |
| Stronger full-geometric-Jacobian assertion, also 16/16 | 787d95b |

Review strengthened an initially weak absent-symbol check into actual
coarse/fine Jacobian ranks before acceptance. Only that current, subsecond
independent verifier was rerun; its saved values/check labels are unchanged.
This is one independent route, not two independent confirmations. No failure
or root was suppressed.

Artifact SHA256:

```text
gravity_material_coarse_data.json
fc1039c3342acb1e5fb5eaf4b414160f4107f93fe6e7c4c5b894e47a1aad7a9e
gravity_material_coarse_data_adversarial.json
b4fb35f2a16d3098e64774641c25482dcef9318a6401bb04b3d7ccf81b545279
```

Both verifiers are registered once in `reproducible/run_all.py`.
No full suite, PDF, old scientific rerun or live process.

Targeted governance passes: map **17/17** (43 routes, 46 hard dependencies),
layout **7/7**, actual registry-only prefix **285 unique entries**. That
prefix executes no scientific verifier; 285 is not a suite pass count.
