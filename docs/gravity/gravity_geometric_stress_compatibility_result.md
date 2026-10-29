# Geometric stress compatibility: necessary conditions, no exclusion found

Date: 2026-10-29. **DERIVED conditional inequalities; NUMERICAL application.**

Positive dust supplies a necessary condition on geometry without solving
for its currents. The two fixed failed geometries satisfy the tested
conditions numerically. This rules out this diagnostic as an explanation
of their failure; it does NOT prove compatibility, a geometric solution,
or the nonexistence of other obstructions.

Primary **24/24**. Corrected mechanically different direct-gravity audit
**26/26**. The first audit failed before the stronger test due to a symbolic
integer conversion and remains preserved. Both coupled searches stay 0/2.

## Exact condition and unchanged problem

Retain the full intrinsic sd(K0) H4 sector, both original staircase orders,
fixed old shape and incoming child masses, original Regge boundary terms,
positive strictly future RT0 dust, fixed M=1 and mean clock T0=0.001.
No equation, geometry, matter law or physical boundary datum is changed.

Use a continuous piecewise affine test function phi, zero on the old
surface, with 15 arbitrary new vertex-type values alpha. It is not a new
physical field. The compatible signed edge variation

    delta s_vw = (phi_v-phi_w)^2

gives `delta G_c=dphi_c*dphi_c^T`. It lies wholly in the 115 free geometric
directions, including the correct negative sign on positive rho variables.
The original geometric equations therefore require

    alpha^T K_g alpha = -4*pi*sum_c V_c*(j_c.dphi_c)^2/r_c <= 0,
    r_c = sqrt(-j_c^T G_c j_c),
    K_g = sum_e (sigma_e/q_e)*(partial S_g/partial log q_e)*b_e^T b_e.

Here b_e alpha is the vertex difference, and sigma_e=-1 for rho, +1
otherwise. Thus the gravitational test matrix must be negative semidefinite.
No material stationarity or approximate Bianchi identity is assumed.
This matrix is not the physical wave operator or a stability Hessian.

For alpha=1, phi=t. Exact Stokes and the clock give
`sum V*j^t=M` and `sum V*r=M*T0`. Cauchy--Schwarz implies

    -1^T K_g 1 >= 4*pi*M/T0.

Uniform length scaling leaves K_g invariant. A verified strict violation
would exclude all common scales of the tested normalized shape for this
clock. It would still not exclude different shapes or all solutions.

## Additional boundary information

Every top RT0 normal trace is constant and positive. If F contains the
24 top tetrahedral averages, Stokes gives

    sum V*j.dphi = sum_f mass_f*(F alpha)_f.

Consequently `F alpha>=1` guarantees the left side is at least M for
ANY admissible outgoing mass distribution. At M=1, a necessary family is

    alpha^T A alpha >= 1/T0 for every alpha with F alpha>=1,
    A=-K_g/(4*pi).

The inequality can also be checked without invoking the Cauchy--Schwarz
name: put Z=sum V*r and B=sum V*j.dphi. The exact identity

    sum (V/r)*(j.dphi - B*r/Z)^2
      = sum (V/r)*(j.dphi)^2 - B^2/Z >= 0

gives the same bound. This is an ordinary positive variance certificate,
not new physics. Every tetrahedron has one vertex of each subset rank,
so four independent rank-average constraints are available. The formula
and predetermined quadratic witness construction are in the
[audit protocol](gravity_geometric_stress_compatibility_adversarial_protocol.md).

## Results at the two fixed endpoint metrics

All entries of the 15 by 15 gravitational matrix agree between stored
total-gradient minus explicit matter stress and direct hinge-Gram
differentiation. The largest relative unit-floor difference is below
2.27e-89. Both matrices have 15 resolved negative eigenvalues. All signs
are numerical, not interval-certified statements about the exact metric.

| Dimensionless margin, required nonnegative | Forward | Reverse |
|---|---:|---:|
| Uniform time test | 4.4292519e-5 | 5.9629253e-5 |
| Analytic four-rank minimum | 3.2551341e-5 | 4.9910653e-5 |
| Proposed rational 15-variable test | 3.2551342e-5 | 4.9910653e-5 |

The latter two margins are T0*energy-1. Both fixed SLSQP runs ended after
13 iterations; their returned vectors were rounded to exact rationals,
normalized and checked against ALL 24 face inequalities. They supply no
violation. Optimizer success is not proof of a global minimum; absence of
a witness is not a proof that every allowed test function passes. The
four-rank minimum is an analytic constrained quadratic formula, evaluated
numerically. No geometric root or current minimizer was sought.

## Provenance and limits

| Stage | Commit |
|---|---|
| Prior-art gate, primary protocol/source and registry | `8cf2dd8` |
| First primary artifact, 24/24 | `095409f` |
| Independent direct-gravity binding and stronger-test protocol | `b74db8d` |
| First failed audit preserved | `3872931` |
| Narrow symbolic integer correction before rerun | `2928efa` |
| Corrected audit, 26/26 | `9c38131` |

The first audit has `execution_completed=false` after 14 completed checks;
it is not a passed 14/14 audit. The [correction ledger](gravity_geometric_stress_compatibility_type_correction.md)
retains the failure and explains the conversion to a Python integer.
The corrected output is separate. No input, threshold or direction was
retuned after a result.

Primary SHA256:
`2d609e254a5a5c4e1ae4ab288893d195e529a0db871975af2ce32abcddfcb830`.
Corrected independent SHA256:
`7b940d86c4baa7310ba7c14bd533dc65ecc27af27067a12fc202bf7eb0982eca`.

The standard source of the positive stress variation is
[Brown, (2.2)--(2.7)](https://arxiv.org/pdf/gr-qc/9304026).
The [Kirchhoff-like Regge identity, section 6 and (15)](https://arxiv.org/pdf/0807.3041)
has different hypotheses and approximation status and was not used as an
exact constraint. Post-result searches repeated rank-one Regge stress,
dust metric variation and proper-time bounds; no external novelty claim
is made. See the [prior-art gate](gravity_geometric_stress_compatibility_prior_art.md).

This diagnostic is complete and should not be repeated to hunt for a
preferred sign. It supplies a reusable necessary test, not the desired
solution. The next useful construction is the already proved unique
material minimizer on these SAME metrics, with validated error control,
so that the actual reduced geometric gradient can be assessed. Retain
all mixed derivatives when going beyond first derivatives. A new
material-only protocol is required; no coupled solver is authorized by
this nonviolating diagnostic. The larger geometry/history goal is OPEN.

Consolidation: map **17/17**, documentation layout **7/7**, actual
registry-only guard **313 entries, 313 unique**. The three execution-source
hashes match their historical commits and every frozen input hash remains
unchanged. No scientific rerun, full suite, diagram build or push occurred.
