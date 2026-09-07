# A material-flow extension of the existing source, with explicit missing equations

Date: 2026-09-07. Exact primary `53/53`, independent `68/68`.

## Verdict and complete hypotheses

**DERIVED CONDITIONAL, mechanically corroborated:** on an ordered tetrahedral
reference prism, the volume-material proper-time action restricted to fixed
reference flow equals the old P1-weighted strut source for arbitrary
admissible edge geometry. It is not merely a static equality. Releasing
the flow adds regular facet momentum equations that the restricted source
problem never imposed. The completion is specified, not uniquely selected
by the 600-cell, and no coupled evolving history has been solved.

The [prospective protocol](gravity_material_prism_completion_protocol.md)
fixes all of the following:

- A reference tetrahedron with fixed material measure dmu and P1 hats
  lambda_i, and its product with a unit REFERENCE interval. Reference
  coordinate time is not a physical tick.
- A compatible staircase triangulation and its piecewise-constant
  Lorentzian metric from all 22 independent signed local edge squares.
  Vertical squares are -rho_i, with rho_i>0. No equal-boundary geometry
  or product-metric identities are imposed in the general action identity.
- Future timelike material paths, nondegenerate simplices and nonnull
  regular crossed facets. The fluid interpretation uses volume material,
  not an assertion of smooth tangent charts at singular vertex sources.
- The existing gravitational action and its 8*pi source normalization;
  no mass redistribution, central dust substitution or fitted coefficient.
- Variable material flow X with fixed boundary data, locally before
  caustics. The reference choice X0(a,s)=(a,s) is a restriction, not an
  equation of motion. Both opposite orders are checked numerically-free;
  permutation covariance gives the same local identity for other orders.

The standard classical dust proper-time action is an external physical
input. Deriving its discretized consequences is not deriving matter or
gravity from self-reference alone.

## Exact connection to the existing action

In the 4-simplex with duplicated spatial vertex i, the reference time
vector is precisely that vertex's vertical edge. Hence
`g(e_s,e_s)=-rho_i` for every admissible edge metric. The reference material
fibre crosses this simplex for a coordinate interval of length lambda_i.
Thus

```text
S_total[q,X] = S_Regge[q] - 8*pi*integral dmu(a) integral ds
                              sqrt(-g_q(X)(X_s,X_s)),

S_m[q,X0] = -8*pi*sum_i m_i*sqrt(rho_i),
m_i = integral lambda_i dmu.
```

This is the existing source with the supplied P1 weights. Its complete
fixed-X0 geometry derivatives agree as well. The identity is local and
additive, so it applies on the fine carrier with its frozen parent/child
material weights without a new root or source fit.

The primary proves the unrestricted metric component by edge-Gram
reconstruction and integrates symbolic fibre intervals. The independent
route instead integrates each reference 4-simplex by its determinant
volume and affine-density centroid. Each pivot appears twice among its
five vertices. Uniform material gives M/4 per pivot; arbitrary positive
affine density coefficients a_i give

```text
m_i = M*(sum_j a_j+a_i)/(5*sum_j a_j).
```

Every coefficient and the total mass agree. Replacing these by uniform
weights for unequal material is rejected. This is a simplex quadrature
identity, not a preferred particle number or physical constant.

## The equations that were missing

At a regular shared facet, a trajectory formed from straight segments
must match its tangential covariant momentum. With T_f spanning that
facet, fixed reference flow would require

```text
T_f^T [g_minus*e_s/sqrt(rho_minus)
       -g_plus*e_s/sqrt(rho_plus)] = 0.
```

For a variable flow replace e_s by its respective segment tangent. This
condition comes from varying the crossing point while holding endpoints
and geometry fixed. Temporal slab junctions require it too. The geometry
equations and these material equations must be solved together for a
coupled solution; conservation of mass alone does not supply them.

The old source varied q only. Therefore identity of the restricted action
does not mean the old variational problem already included these equations.
Nor can an old singular-vertex crossing criterion be substituted for the
regular volume-fluid matching just derived.

## Flat moving counterexample and a real free path

The frozen control is a globally Minkowski tetrahedral prism: spatial
vertices `0,e1,e2,e3`, physical duration 1/10, and upper scale 101/100.
There is no gravitational curvature to explain a particle force here.
The reference volume fibre through lambda_i=1/4 switches between different
vertex velocities at all three internal facets. Both orders give nonzero
tangential momentum jumps, verified by two-segment action differentiation
and independently by physical Minkowski four-vectors.

The straight path between the SAME endpoints is admissible through all
four cells and satisfies every regular matching equation. The independent
implementation derives its crossings by clipping a physical affine line
against all five barycentric inequalities of each simplex. Its coordinate
crossings are `100/403,100/201,300/401`, not the fixed-flow quarters.
Those rationals describe this artificial control, not cosmology.

The strict Minkowski reverse-triangle inequality independently proves the
straight path has more proper time. The static control instead saturates
the bound and has zero jumps. Changing staircase changes the reference
interpolation but not the physical straight endpoint path. All segments
are future timelike and the crossed facets nonnull.

**DERIVED NEGATIVE, precise scope:** mesh-following volume flow is not
automatically freely falling, even inside a single flat moving prism.
This is NOT a claim that the literal vertex worldlines in that flat prism
are bent: those individual struts are straight. It is also not a no-go for
the completed free-flow action, which passes the same flat control.

## What can be reused, and what still cannot

The old action, fixed material weights, geometric derivatives, canonical
sign conventions, and previously constructed evolution machinery remain
usable on their stated domains. There is no reason to rediscover them.
What changes in the enlarged problem is the space of variations and,
after solving for moving matter, its metric-dependent backreaction.

An analytic static-product corollary identifies why the existing seed is
useful. With metric `-tau^2 ds^2+h`, h positive spatially and time
independent, any future timelike material path parametrized by s obeys

```text
integral_0^1 sqrt(tau^2-h(x_s,x_s)) ds <= tau.
```

The fixed spatial path attains equality for identical spatial endpoints.
This pointwise norm bound also works cellwise across a piecewise-flat
spatial metric; it does not assume a smooth vertex tangent chart. Thus
reference flow is stationary in this STATIC product, not merely conserved.
Together with the audited action identity and the previously accepted
fine internal geometry equations, this gives conditional fixed-boundary
interior compatibility with volume-material variations as well. This is
an analytic corollary, not another numerical verifier run or an evolving
two-slab solution. The nonzero geometric seam is unchanged.

The missing finite history needs canonical geometry AND material data.
Mass distribution is not all of the latter: relative flow/momentum and
allowed variations must be supplied. The old homogeneous successor and
1440D tangent do not automatically include these new variables.

## Next finite problem, not another static control

The full flow action is specified but still has a continuum of labels;
this audit does not secretly provide a finite phase space. A concrete next
candidate is a conserved flux discretization on the existing spacetime
facets, using lowest-order Whitney 3-forms / Raviart--Thomas currents.
Its conservation law is a finite incidence equation and it may contain
the present fixed-flow sector. That is a proposed **STRUCTURAL** numerical
carrier, not geometry selecting a unique fluid model.

Before using it in a coupled successor, the next prospective gate must
establish the action and its geometry/current derivatives, old-sector
reduction, future-timelike admissibility, boundary canonical data and the
actual omitted versus included material equations. Two traps are explicit:

- Varying only a conserved current, without the additional advected-label
  data, can restrict the fluid to potential/irrotational flow. That must
  be disclosed and justified by the initial data, not called general dust.
- Closed mass flux is not necessarily an exact form. For a closed S3
  slice, representing all flux as dB would force its integral to zero by
  Stokes; the supplied nonzero total mass must retain its cohomology class.

A weak finite current equation is not automatically the pointwise
particle-matching equation above. That distinction must be checked before
claiming freely falling matter. No coupled solution or approximation
theorem for that proposed flux system has been computed yet.

## Prior art, status and provenance

[Brown](https://arxiv.org/pdf/gr-qc/9304026), section 5.1,
(5.1), (5.4)--(5.8), and the pressureless specialization after (6.14),
supplies the volume-material/current variational framework. It distinguishes
conservation from the Euler equations. This is **KNOWN**, not a project
discovery. [Brown--Kuchar](https://arxiv.org/pdf/gr-qc/9409001), appendix D,
supplies relativistic particle dynamics; it does not select a discrete tick.
Post-result searches used material prism proper time and conserved dust
flux; absence of a matching search result is not evidence of novelty.

For the proposed finite carrier, [Arnold--Falk--Winther](https://arxiv.org/pdf/0906.4325),
sections 2.3.1 and 5, supplies Raviart--Thomas/Whitney spaces and their
de Rham structure. Its elliptic stability results are NOT imported as
stability or convergence of nonlinear Lorentzian dust plus Regge gravity.

- **DERIVED CONDITIONAL:** exact restricted source and regular matching;
  static-product norm-bound corollary and the explicit flat counterexample.
- **STRUCTURAL:** the supplied classical dust law, material reference
  measure, reference interpolation and proposed finite current carrier.
- **OPEN:** finite coupled history, selected matter theory, refinement
  convergence, physical waves, c, G, Planck scales and external novelty.
- No numerical coincidence is used as a **PATTERN** selector.

| Stage | Commit | Result |
|---|---|---|
| Protocol | `79a67cc` | prospective and target-disclosed |
| Primary source/registration | `1de03be` | before execution |
| Primary artifact | `d0163ff` | first run, 53/53 |
| Independent source/registration | `a5b0d6b` | before execution |
| Independent artifact | `7ffec3f` | first run, 68/68 |

Primary artifact SHA-256:
`5af9086d19da7fc0177d7b262277353d26ecd7a3e9cab19114d1383b6a266947`.
Independent artifact SHA-256:
`d28ee6b52f8540478f96e2d465285dc3612831ab37b7f29e088bd7a184fbb503`.
The counts are assertions, not independent physics experiments. No prior
scientific rerun, full suite, global mesh, new Regge root, PDF or external
push. The active goal of real physics is not completed by this dictionary.
