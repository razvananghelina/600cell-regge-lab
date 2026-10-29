# Validated material roots exclude both frozen normalized shape rays

Date: 2026-10-29. Status: **DERIVED under the exact finite-carrier hypotheses**,
with outward interval certificates and a mechanically different audit.

Both unique material minimizers are now constructed, not only proved to
exist. Each lies inside an explicit 108-dimensional rational box of radius
1e-60. After imposing the clock by its unique exact scale lift, **all 115
free geometric equations exclude zero at each shape**. Consequently no
redistribution of matter or positive common rescaling can turn either
original iteration-24 normalized shape into the requested coupled state.

This is an exclusion of TWO shape rays, not of the full original boundary
problem. A solution could still have different dimensionless geometric
ratios while retaining the same old-shape family and physical equations.
The two original bounded searches remain 0/2; they are not rerun.

Primary **13/13**, 61.264 s; independent **22/22**, 19.504 s. Both first
executions succeeded, with no correction or retry. Only these two new
targeted scientific scripts ran for this result, not the full suite.

## Precisely what is fixed and what is excluded

Use the SAME original failed forward/reverse iteration-24 metrics on
intrinsic sd(K0), full H4 reflection sector, 24 child tetrahedra / 96
four-cells per representative chamber, and the unchanged real-branch
Regge plus potential-current dust action. Incoming child masses are
individually 1/24, total M=1; wall fluxes vanish; the top distribution
and all 85 internal currents are free. The original 108-dimensional
affine current space and strict future timelike domain are retained.
There is no pressure, cosmological constant, new matter law or fitted datum.

Saved decimals are exact rationals and log-edge values define exact
exponentials, as in the preceding interval certificates. For each frozen
metric q*, the excluded family is

    {lambda^2*q*: lambda>0},

with all admissible material coordinates allowed, and the original fixed
mean duration T0=0.001. This is not a neighbourhood in shape space, not
an exclusion of all shapes with the same old boundary, and not a general
Regge or continuum no-go. The old shape is still the original prescribed
shape up to a common scale; no boundary prescription has been changed.

## Actual material construction and certification

For f=S_m/(8*pi)=-sum V*r, r=sqrt(-j^T G j), the source solves
grad_y(f)=0 at fixed geometry using all 108 coordinates. Both orders take
four Newton updates at 80 digits and one further update at 120 digits,
starting solely from their saved feasible currents. There is no coupled
geometry step. All iterations and coordinates are preserved.

The point iteration is only a candidate generator. Its accepted root
certificate uses exact rational center y0 and inverse proposal C, plus
Y=y0+[-1e-60,1e-60]^108. Outward intervals enclose the gradient at y0 and
the entire Hessian over Y. Strict future timelikeness is verified over
the entire box. With

    beta >= ||C*grad f(y0)||_infinity,
    eta >= ||I-C*Hess f(Y)||_infinity,

the independently verified inequalities are eta<1 and
beta+eta*1e-60<1e-60. Hence y -> y-C*grad f(y) is a strict contraction
mapping Y into itself. Its fixed point is a root, because eta<1 also
implies C is nonsingular. The accepted global convexity theorem identifies
this root with the unique material minimizer on the full feasible domain.

Rounded conservative magnitudes (exact bounds are in the artifacts):

| Quantity | Forward | Reverse |
|---|---:|---:|
| Absolute coordinate box radius | 1e-60 | 1e-60 |
| beta upper bound, less than | 1.68e-104 | 5.00e-105 |
| eta upper bound, less than | 2.15e-53 | 5.62e-54 |
| Material mean duration before scale lift | 0.00100005141331275 | 0.00100001498701032 |
| Unique clock scale multiplier | 0.999948589330441 | 0.999985013214283 |

These bounds refer to the declared material coordinates and exact fixed
metrics. They do not provide a global condition number or a quantified
neighbourhood of geometric existence.

## From a material root to a shape-ray exclusion

At a material stationary point, the envelope theorem gives the reduced
first geometric derivative by holding the minimizing current fixed.
For second derivatives, all mixed Schur terms are still necessary.
The gravitational log-edge derivative is enclosed directly from the
original hinge areas and angles; no stored floating-point derivative is
treated as an exact oracle. The fixed branch is checked throughout.

Uniform scaling preserves the minimizing current and multiplies its
proper duration by lambda. Therefore the clock supplies exactly one
possible lift, lambda=T0/T*. Gravitational and material log-edge gradients
scale respectively by lambda^2 and lambda. Every original geometric row
at the only possible clock lift is thus enclosed as

    R_e=lambda^2*g_gravity,e+lambda*g_matter,e.

Every full coupled solution on that ray would need this same material
root and scale. A single free R_e interval excluding zero rules it out.
Here all 115 free rows exclude zero independently in both implementations.

| Result, rows normalized by 8*pi*T0 | Forward | Reverse |
|---|---:|---:|
| Free geometric rows excluding zero | **115/115** | **115/115** |
| Maximum absolute residual, rounded | 0.0353478357567 | 0.0101236732192 |
| Strongest declared edge coordinate | new(1,15) | cross(14,15) |

The masks in the last row are the existing subset-type edge labels, not
new physical labels. These residuals are dimensionless diagnostic values,
not a percentage uncertainty on a physical prediction. Material correction
and the exact clock lift leave substantial nonzero geometric equations.

## Independent attack

The primary uses omitted-vertex current reconstruction, reference-Gram
metric conjugation, direct proper-norm Hessians, volume-derivative angle
cosines and Heron edge derivatives. The independent implementation imports
none of that new source. It instead:

- integrates oriented facet normals, reconstructs currents from four
  traces and verifies the fifth;
- solves ten edge equations for the metric and each metric derivative;
- derives Hessian entries from the squared proper-norm Taylor identity;
- uses barycentric conormal contractions for dihedral cosines and an
  inverse-triangle-Gram trace for area derivatives;
- independently rechecks the contraction at 160 interval digits, all
  165 gravity and matter rows, the exact clock lift and every exclusion sign.

All independently enclosed rows intersect their primary counterparts;
every claimed nonzero free row independently excludes zero with the same
sign. The original incoming/wall constraints are checked exactly. Known
flat-current, invalid-inverse, signature, tilted-coordinate and branch
controls precede the target states. This is mechanically different
certificate verification by the same author, not blind human replication.

## Provenance, prior art and next gate

| Stage | Commit |
|---|---|
| Primary protocol, registered source before execution | `7b558d1` |
| Primary artifact and complete checkpoint preserved | `51f132f` |
| Independent protocol/source bound after preservation | `4b895cd` |
| First independent artifact preserved | `e12464f` |

Primary SHA256:
`0bd23ce12fab44ee736936a941a57a15a2dc17ec591ca6056b6833a8346512fc`.
Independent SHA256:
`f4daf598f2c8ef8582ee0509c66c5c57256fed29ba07169500775ea454c0f0ce`.

The [primary protocol](gravity_material_validated_minimizer_protocol.md)
and [independent protocol](gravity_material_validated_minimizer_adversarial_protocol.md)
state the full input semantics and acceptance gates. The method is standard
validated numerics: [Krawczyk--Neumaier](https://arnold-neumaier.at/scan/45.pdf)
and [Alefeld, (38)--(42), Theorem 4](https://na.math.kit.edu/alefeld/download/2009_Verified_Numerical_Computation_for_Nonlinear_Equations.pdf).
No new physical law or external novelty is claimed. The post-result
literature check concerns interval material elimination, Krawczyk dust
roots and fixed-shape scale exclusion; the repository application does
not establish external novelty.

**Reopening condition:** change dimensionless internal/new geometric
ratios in a separately justified and preregistered construction, retaining
the original equations and old boundary family. Merely changing currents,
common scale, solver tolerance or calling either saved state approximately
on shell cannot reopen these rays. No all-shape nonexistence is proved.

**Next actual task:** seek a constructive geometric correction or existence
condition using the now validated material elimination and reduced
functional. Any reduced second derivative must retain the full material
Schur term. The two frozen rays, the material solve and the stress
diagnostic are complete and are not rerun. No wave calculation or new
coupled solver is justified merely by the nonzero residual. The larger
request for a useful coupled history remains OPEN.

Consolidation checks: map **17/17**, layout **7/7**, actual registry-only
guard **315 entries, 315 unique**. The map now has 47 routes and 52 hard
dependencies, with exactly one active route. An initial governance check
found a stale dependency-count sentence; updating that sentence restored
17/17 without changing the scientific result. Both executed sources match
their preregistered commits, all frozen input hashes match, and the exact
rational contraction inequalities and all exclusion signs were rechecked
from the saved artifacts. No scientific rerun, full suite, diagram build
or external push occurred.
