# The small-step geometric successor fails the free vertex-particle test

Date: 2026-09-06.

## Verdict

**DERIVED BOUNDED NO-GO, independently corroborated:** on the concave
centered family below, the comoving vertex path fails even a cell-confined
proper-time test. A small allowed inward displacement at the shared slice
increases proper time. The new geometric continuation remains a valid
solution of the ORIGINAL homogeneous graph-pinned source action; it does
not thereby become an exact freely falling particle background.

Primary **24/24**, direct-coordinate independent check **20/20**. The
sign decisions agree for all 40 inherited rows; the independent test has
320 displaced-path evaluations (20 geometries, two source precisions,
two source seeds, two displacements and two evaluation precisions), not
320 independent physical backgrounds. No Regge root was solved again.

## Full hypotheses and exact scope

Use the same Lambda=0 regular-600-cell homogeneous Lorentzian frustum
action with constant positive vertex source m=8*pi*M. The centered first
slab has B>0, q0=v, m=B*E(v), positive first vertex proper duration h,
and the local positive successor of the corroborated centered theorem.
For the generic statement F is real C4, E(v)>0 and F''(v)<0. For the
explicit Regge corollary, every |v|<=1 is included. For each such v and B
the assertion holds for all sufficiently small h>0; no common numerical
height bound for the whole continuum interval is claimed.

Take corresponding regular tetrahedral cells and glue their shared
spacelike tetrahedron by the identity with consistent future normal.
Hold geometry and two particle endpoints fixed. A test mass mu>0 has
action -mu times proper time; allow its crossing point to move inward
from the vertex, with both future timelike straight segments contained
in their respective cells. No smooth tangent chart through the entire
singular star is assumed.

These particle-coordinate variations are NOT included in the original
graph-pinned source action. This test does not compute singular self-force,
solve a fully coupled particle/Regge system, or exclude a spatial/weak
continuum limit. Its negative concerns freely moving test particles under
the explicit two-cell variation, not every possible meaning of discrete
dust. Changing source locations or matter action is a new model choice,
not a correction licensed merely by wanting a positive result.

## Exact deduction, not a new search

The centered continuation theorem gives

```text
q1-v=h*E(v)/(B*F''(v))+O(h^2).
```

Under positive E and negative F'', q1<q0 for sufficiently small positive h.
The already corroborated all-cone particle theorem gives, along every
inward tetrahedron-edge generator, the first variation

```text
dS_particle/dalpha = (mu/2)*(q1-q0).
```

It is negative, so the vertex is not a one-sided minimum of particle
action. This is not the invalid use of an INTERIOR gradient at a singular
vertex: the direction is within its explicitly allowed cone.

The Regge sign is established for an interval, not just samples. Set
x=v^2 and epsilon=2*pi-5*acos((x+2)/(2*(x+3))). Exact differentiation gives

```text
E(v)=1440*epsilon/sqrt(x+4),
F''(v)=-1440*K(x)/[(x+4)^(3/2)*(x+3)*sqrt(3*x+8)],
K(x)=10*sqrt(x+4)-(x+3)*sqrt(3*x+8)*epsilon.
```

For x>=0 the acos argument is between 1/3 and 1/2, with strict upper
bound. Since cos(2*pi/5)<1/3, 0<epsilon<pi/3. On 0<=x<=1,

```text
K(x) > 20-4*sqrt(11)*pi/3 > 380/63 > 0.
```

The final inequality uses sqrt(11)<10/3 and pi<22/7, the latter certified
by the exact positive integral of t^4*(1-t)^4/(1+t^2) on (0,1).
Thus E>0 and F''<0 throughout the declared interval. The convex quadratic
control has the opposite leading sign; zero energy and zero curvature
are not silently included in this nondegenerate theorem.

## Independent actual paths

The independent route takes only lengths and proper durations from the
separately solved centered artifact. It reconstructs each normal duration
as `T_i=sqrt(h_i^2+(3/8)*(L_next-L_previous)^2)` and uses an explicit
regular tetrahedron in Minkowski coordinates. No Regge F, scalar
elimination or particle-action derivative is evaluated.

At a vertex u it moves the crossing from L1*u to (L1-alpha)*u with BOTH
frozen alpha=h^2/100 and h^2/200. The barycentric weights are
`1-3*alpha/(4*L1)` and three copies of `alpha/(4*L1)`; all are nonnegative.
Convexity of the flat cells puts the straight segments inside them. Both
Minkowski squared intervals are checked positive before their square roots
are compared.

Every mandatory displacement improves proper time. Gains in the declared
units range approximately from 8.26e-13 to 4.94e-9, well above the frozen
1e-45 floor. Their small size is not a physical constant. Equal-slope
and increasing-slope controls do not improve; the decreasing-slope control
does. Reversing the completed pair leaves every decision unchanged.
Evaluation at 90 and 140 digits agrees with the independently derived
sign decisions. The signed reverse Regge root is never used as a physical
negative-duration slab.

## Framing correction and prior art

The useful distinction is now explicit:

- local positive GEOMETRIC continuation: **DERIVED**, unchanged;
- interpretation as exact freely falling vertex particles: **DERIVED
  NEGATIVE**, in the specified class;
- inference that all Regge gravity or all continuum limits fail: **not
  established**.

[Liu--Williams](https://arxiv.org/pdf/1502.03000), IV.B, printed p.16,
already distinguishes comoving piecewise straight paths from global
geodesics. It explicitly relaxes geodesicity in its perturbed approximation
and discusses a hoped-for continuum recovery. The qualitative warning
therefore predates this project. Our quantitative interval/candidate audit
is not evidence of external novelty.

Post-result searches for "Regge particle paths", "continuous time",
"geodesic convergence" and "Lorentzian length spaces" also locate
[Brewin (1993)](https://users.monash.edu.au/~leo/research/papers/files/lcb93-02.pdf),
*Particle paths in a Schwarzschild spacetime via the Regge calculus*,
abstract and section 1. It studies errors in reconstructed particle paths
and their refinement dependence on a different, known background. This
supports testing a continuum error rather than treating every finite-grid
path defect as an unrestricted no-go; its modifications are not imported
into our action. [Kunzinger--Saemann](https://arxiv.org/abs/1711.08990)
provides a general nonsmooth causal framework, not a theorem whose full
star hypotheses we have verified here. External novelty remains OPEN.

## Next physical gate and reopening condition

Before constructing larger wave operators on this candidate, distinguish
a vanishing single-corner defect from a vanishing CONTINUUM-NORMALIZED
matter equation at fixed physical data. Preregister that test using the
accepted small-h theorem and actual center time separation. It must not
infer convergence just because the raw proper-time gains become small.

If temporal refinement alone leaves a matter residual, a controlled spatial
refinement or explicitly derived free-matter completion is needed. Neither
has been computed here. A different matter prescription needs independent
variational justification; putting particles at cell centers solely to
pass this test is not selection by the original theory. The independently
pending flat finite-frequency control remains available and does not
depend on settling this matter model.

## Provenance and reproducibility

| Stage | Commit |
|---|---|
| Gate and protocol | `54014c1` |
| Both registered sources before execution | `6ce8945` |
| First 20/22 OPEN symbolic artifact | `123a818` |
| Prospective positive-radical correction | `4d8bbfa`, `3c01e25` |
| First scoped correction source | `eb6bd9c` |
| Preserved 23/24 OPEN intermediate artifact | `eaa6945` |
| Denominator-safe positive rational factor correction | `730315f` |
| Exact primary 24/24 artifact | `230a33f` |
| Direct-path 20/20 artifact | `296550c` |

The two intermediate failures were exact-expression normalization failures,
not negative root decisions. Every changed radical base is proven equal
to its factorization, with strictly positive factors for real v and
nonzero denominators. No tolerance, F, sample or physical criterion was
changed. The frozen correction and conversion ledger remain inspectable.

```text
primary SHA-256:
b70df9a38e883615bbec3811cfcece7d5ffa742ff9be5c590fc3931defa898b6
independent SHA-256:
77bbbaeff0259c312858c7be81784c1f5d5b9c6c4ce2cc27a2453f0bf661ffa2
```

No full suite, PDF, large matrix or repeated background-root calculation.
Both new verifiers are registered. The objective of real local physics
remains unachieved; this is a bounded physical interpretation failure.

Final affected guards: theory map `17/17` (40 routes, 44 hard edges),
documentation layout `7/7`, and registry-only coverage/duplicate check
with `275` unique registrations. This is NOT a `275/275` suite result.
The Markdown/JSON maps, Mermaid source, README and resume bookmark are
updated in the same consolidation; the PDF/SVG snapshot is not rebuilt.
