# Centered data admit a local positive homogeneous successor

Date: 2026-09-06.

## Verdict and complete hypotheses

**DERIVED CONDITIONAL, mechanically corroborated:** the unchanged scalar
frustum action admits a distinct positive small second slab from explicitly
centered data. It inherits the first outgoing momentum and the same source.
Primary **79/79**, independent **77/77**. The theorem is local and analytic,
not an extrapolation from the 40 numerical cases. These are assertion
counts, not independent physical experiments.

Take real C4 F near real v, B>0, F''(v)!=0 and E(v)>0, where

```text
S(l0,l1,h)=h*b*F(q)-m*h,
b=(l0+l1)/2, q=(l1-l0)/h, E(q)=F(q)-q*F'(q).
l0=B-h*v/2, l1=B+h*v/2, m=B*E(v).
```

Physical endpoints and durations are positive. For the specialization,
F is the certified regular-600-cell Lorentzian frustum function, m=8*pi*M,
Lambda=0, with unchanged vertex dust and VERTEX proper time. Central-normal
cosmic time and central dust are not substituted. B, v and M are fixed
across the seed family; center volume is proportional to B^3 and its
log-volume rate in this clock is 3*v/B. Endpoint times change with h.
This is a declared centered data representation, not a unique physical
initial state or a full Einstein initial-data dictionary. The FIRST h is
external resolution, not a derived tick.

The first lapse equation holds exactly. Its ordinary momenta are

```text
Pi_pre,1=B*F'(v)-h*F(v)/2,
Pi_post,1=B*F'(v)+h*F(v)/2.
```

Log-squared-edge momenta are `(l_endpoint/2)*Pi`; the l0=1 shortcut cannot
be used at another endpoint. With k=h2 and q=q2, the successor satisfies

```text
l2=l1+k*q, b2=l1+k*q/2,
C=b2*E(q)-m=0,
J=l1*F'(q)-k*E(q)/2-Pi_post,1=0.
```

## Independent local proofs

Primary elimination gives

```text
R=(B+h*v/2)*F(q)-q*(B*F'(v)+h*F(v)/2)-B*E(v).
```

Its q=v root reconstructs k=-h, a SIGNED analytic extension, not an
allowed negative physical duration. The smooth divided difference
D=R/(q-v), defined by an integral remainder, has at (q,h)=(v,0)

```text
D=0, D_q=B*F''(v)/2 != 0, D_h=-E(v)/2.
```

The implicit-function theorem and reconstruction therefore give

```text
q2=v+h*E(v)/(B*F''(v))+O(h^2), h2=h+O(h^2).
```

There is a unique distinct nearby positive successor for sufficiently
small h>0; remote roots are not classified. The exact Jacobian of (C,J)
in (k,q) is k*E(q)^2/4, not a gauge null at positive k.

The independent route differentiates TWO unexpanded endpoint actions
before setting `k=h*r, q=v+h*a`. Lower powers cancel; J/h and
(C+v*J)/h^2 extend to h=0. With e=E(v), f2=F''(v), the limits are

```text
A=B*f2*a-e*(1+r)/2=0,
Q=a*(e*r-B*f2*a)/2=0.
```

Eliminating a in this limiting system yields
`e^2*(r^2-1)/(8*B*f2)=0`. ALL finite scaled roots are

```text
(a,r)=(e/(B*f2),1), determinant +e^2/4;
(a,r)=(0,-1),      determinant -e^2/4.
```

This supplies a separate coupled implicit-function proof near the positive
root. At e=0 the determinant vanishes; at f2=0,e>0 the first equation
excludes every positive r. Neither excluded stratum is treated by division
by zero. A nongeometric quadratic control F=1-q^2 is also solved directly
in rational endpoint variables, keeping the positive and signed reverse
roots. No equal-successive-duration condition is imposed.

## Temporal consistency and diagnostics

The SAME action's temporal Lagrangian L=b*F(b_dot)-m with lapse constraint
b*E(q)=m gives `b_dot=q, q_dot=E(q)/(b*F''(q))`. The center separation is
(h+h2)/2. Both center finite-difference rates approach this vector field.
This is not fixed-elapsed-time convergence or spatial convergence to GR.

B=1, all five listed velocities, all h in {1/100,1/200,1/400,1/800},
and 80/120 digits are retained.

| v | h2/h at h=.01 | h2/h at h=.00125 | Rate error, coarse | Rate error, fine |
|---:|---:|---:|---:|---:|
| -1 | .9830803 | .9978857 | .0272717 | .0033581 |
| -.5 | .9937332 | .9992176 | .0029721 | .0003695 |
| 0 | .9999868 | .9999998 | .0011522 | .0001440 |
| .5 | 1.0062501 | 1.0007822 | .0029355 | .0003689 |
| 1 | 1.0169078 | 1.0021141 | .0263585 | .0033438 |

These rounded numbers are not preferred physical constants. The independent
route differentiates the original acos/asinh action including boundary and
mass terms. All 80 solves from the two frozen seed factors .9 and 1.1
pass. It never evaluates the primary scalar deflation and reads its JSON
only after the independent work. Ordinary/logarithmic conventions agree;
mass reset and wrong incoming sign fail. Numerical checks are high-precision
diagnostics, not interval enclosures. The primary JSON retains its historical
pending-acceptance field; this note records the subsequent corroboration.

## Prior art, physical limits, next test

Subsequent correction: the proposed vertex test below has now been run and
fails in the declared concave sector, with exact `24/24` and independent
direct paths `20/20`. See the [bounded matter result](gravity_centered_vertex_test_result.md).
This leaves the geometric theorem intact but closes its immediate
interpretation as exact freely falling vertex particles.

[Bahr--Dittrich](https://arxiv.org/pdf/0905.1670), section 8,
(8.3)--(8.15), distinguishes midpoint and exact principal functions.
Post-result searches for "adaptive time step", "energy conservation",
"solvability" and "variational integrator" identify
[Kane--Marsden--Ortiz (1999)](https://authors.library.caltech.edu/records/hhgqy-wmf82),
DOI 10.1063/1.532892. Its abstract describes step adaptation for energy
conservation and solvability criteria. That framework is KNOWN. The
full-text fetch failed here, so no specific theorem in that paper is
claimed identical to ours. External novelty remains OPEN.

[Dittrich--Gielen--Schander](https://arxiv.org/html/2109.00875v4),
(44)--(46), separates the temporal limit of spatial shells from full FLRW.
Matching our own temporal limit supplies neither spatial nor matter
correspondence.

The immediate physical check reuses the independently corroborated
[vertex criterion](gravity_600cell_particle_junction_result.md):
cell-confined free fall requires q_next>=q_previous. Our slope derivative
has the sign of F''(v), suggesting a concave-sector conflict. This is a
disclosed next-test hypothesis, not yet an accepted no-go for this family.
Test it before large full-edge matrices. Its scope would be freely moving
test particles on fixed singular geometry, not every Regge discretization.

Full internal stationarity, freely falling source matter, finite-time and
spatial convergence, local waves, c, G and Planck scales remain OPEN. Old
fixed-boundary-state and branch-B negatives remain valid. Neither the
generic theorem nor its numerical specialization derives a physical tick.

## Provenance

| Stage | Commit |
|---|---|
| Prior-art and data gate | `8266f8b` |
| Primary protocol / registered source | `2482209` / `b50de4d` |
| First 77/78 OPEN artifact | `e0e816f` |
| Prospective exact-input correction / source | `59ebcab` / `57e77b3` |
| Primary 79/79 artifact | `92b54e6` |
| Independent protocol / registered source | `c8f599f` / `4120f5d` |
| Independent 77/77 artifact | `7117621` |

The first failure was a symbolic Float(0.0) versus exact zero comparison.
The frozen correction differentiates actual center coordinates with exact
inputs; it changes no physical gates. All primary numerical rows remain
identical to the preserved first artifact.

```text
primary SHA-256:
10008882aa995fa9b55df81b9125016bf080b46f6df8146d07b851ab1f8a3bab
independent SHA-256:
eb9f56029023d4d1aa49260e3bfb160e64bc878d47200c648fdcbc713c80aa5b
```

Both verifiers are registered. This turn executed only the new independent
one; the primary was not rerun. No full suite or PDF was run.

Consolidation guards: theory map `17/17`, documentation layout `7/7`,
registry-only coverage/duplicate guard `273` unique registrations. This
is not a `273/273` suite run. Both authoritative maps and Mermaid source
are updated together; the rendered snapshot remains explicitly stale.
