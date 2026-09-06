# Branch B fails the closed Einstein--dust correspondence test

Date: 2026-09-06.

## Verdict and complete hypotheses

**DERIVED BOUNDED NO-GO, mechanically corroborated:** the accepted expanding
branch B of the fixed homogeneous regular-600-cell tetrahedral-frustum
Regge action cannot be identified with a real closed FLRW Einstein--dust
history under the fixed equal-volume radius map and either native total
rest mass or the published static mass calibration. The obstruction already
occurs at the second outgoing slice, and holds uniformly on the whole
previously certified invariant domain D.

Hypotheses are essential: zero cosmological constant, positive conserved
total pressureless dust mass, homogeneous/isotropic smooth comparison with
spatial curvature +1, real expansion rate, G=c=1, and fixed mass and radius
conversions. The lattice is the fixed regular spatial 600-cell, not an
infinite refinement. The finite witness is exactly the existing v=3/2,
branch-B first-two-slab history. Invariance and root existence are inherited
from the accepted earlier theorems, not re-proved by decimal root finding.

This does **not** disprove that the Regge branch solves its own discrete
equations. It does **not** exclude all Regge refinements, different initial
states, inhomogeneous spacetimes, other matter, nonzero Lambda, gravitational
waves, or the 600-cell programme. It does not settle convergence of a family
of discretizations. The result is a correspondence failure of this branch,
not a new law of gravity or a discovered cosmological component.

## Physical dictionary and clock-independent obstruction

The standard intrinsic volume of a regular slice is

    V=600*(sqrt(2)/12)*L^3=50*sqrt(2)*L^3.
    a=kappa*L,  kappa=(25*sqrt(2)/pi^2)^(1/3),  V=2*pi^2*a^3.

The dust coefficient in the fixed action is -8*pi*M*tau, the sum of the
120 worldline rest-mass terms. The main identification is M_star=M.
The disclosed published control instead uses

    M_star=beta*M,
    mu0=90*[2*pi-5*acos(1/3)]/pi,
    beta=3*pi*kappa/(4*mu0).

This reproduces the De Felice--Fabri turning-point convention; it is a
fixed external calibration, not a derived identity of lattice and continuum
rest masses. It is never reset at each slice.

Closed FLRW dust must obey

    a_dot^2 + 1 = 4*M_star/(3*pi*a).

For every real a_dot, therefore,

    Q := a/[4*M_star/(3*pi)] <= 1.

No choice of proper-time sampling, lapse, or sign of expansion can rescue a
slice with Q>1. The independent ADM derivation gives the equivalent ceiling

    V <= 128*M_star^3/(27*pi).

These equations are established continuum physics. The equal-volume map,
static lattice mass and distinction between M and M_star are already in
[De Felice and Fabri](https://arxiv.org/pdf/gr-qc/0009093), sections 1, 3.1
and 3.2.3. Their use here is an external falsification control, not fitting.

## Finite witness, not a new history scan

| Slice | Native mass Q | Published calibration Q | Necessary-bound verdict |
|---|---:|---:|---|
| Initial L0 | 0.306763 | 0.312961 | not excluded |
| After first slab L1 | 0.908815 | 0.927180 | not excluded |
| After second branch-B slab L2 | 2.868399 | 2.926361 | excluded |

"Not excluded" is not a positive trajectory test. Even the first two
permitted slices have not thereby been shown to possess the correct
momenta or satisfy the remaining Einstein equations.

The primary reads exactly the existing first-two-slab artifact. Its 1e-50
envelopes are disclosed numerical-witness envelopes, not new root-existence
certificates. The adversary instead differentiates the unchanged action in
midpoint coordinates, derives its incoming mass/momentum, and solves the
two original two-variable systems at 80 and 120 decimal digits without
reading the old roots. Only then are comparison numbers disclosed.

## Uniform all-domain statement

For every state in the already accepted

    D={0<m<=2/5, x>=125},   m=M/L,

the minimum Q values are

| Fixed dictionary | Lower endpoint of Q | Minimum residual lower bound |
|---|---:|---:|
| Native rest mass | 9.013004 | 0.889049 |
| Published static matching | 9.195129 | 0.891247 |

The residual is a_dot^2+1-1/Q. Its smallest value over all real a_dot is
1-1/Q. Thus this is not a tiny failure of exact equality in a finite
discretization: the stated dimensionless constraint has an order-one gap
throughout D. This bound is not itself an estimate of metric convergence
error under refinement.

Furthermore, the prior certificate has 1-U>0.51997 and r=2/U-1. A separate
direct primitive Arb box evaluation also establishes U<1/2 on the complete
registered domain, without the earlier Taylor certificate. Hence r>3.
Invariance gives, for n>=1,

    L_n > 3^n * L_entry.

At fixed positive M this eventually violates the closed-dust upper bound
for **every fixed finite positive linear radius and mass rescaling**.
Changing units, adjusting one constant calibration or reparametrizing time
cannot turn this entire branch into closed conserved-dust FLRW. No claim
about infinite accumulated proper time is made.

## Adversarial routes, controls, and preserved failure

Primary: equal-volume radius plus Friedmann first integral; Arb at 80/120
digits; exact cycloid, overlarge-slice, global-unit and published-static
controls. A positive-Lambda control explicitly defeats extension of the
dust-only bound outside Lambda=0.

Adversary: Cayley--Menger volume; tensor contraction of the ADM constraint;
cubed-volume inequalities; independent primitive bound on U; midpoint-action
derivatives and direct first/second updates. Wrong post-momentum sign and
reset mass spoil the reconstructed junction. This is mechanical independence,
not a claim of independent researchers or cognitive blindness.

The first adversarial run was **14/15 OPEN**. An integer `fn(0)` argument
allowed a rational angle subexpression to be evaluated in Python binary64,
spoiling only the numerical published-calibration comparison. Both requested
precisions reproduced the leak. The full failure was committed before
diagnosis. A preregistered correction changed that argument to exact mpmath
zero, added a hostile control, and retained every tolerance, seed, equation
and target. The corrected run is **16/16**; see the
[precision-correction record](gravity_600cell_branch_b_dust_correspondence_precision_correction.md).

The old invariant-region note also printed mu(0)=30. The actual formula
gives mu(0)=3.67805158623..., and the needed mu(0)>2/5 still holds. The
documentation error is corrected with this result, not hidden in history.

## Status ledger and research consequence

| Claim | Status |
|---|---|
| Branch B solves the stated discrete homogeneous equations | earlier DERIVED result retained |
| Branch B has every later finite successor in D | earlier DERIVED conditional theorem retained |
| Its slices describe closed FLRW conserved dust with the stated dictionary | DERIVED BOUNDED NEGATIVE |
| A choice of clock or constant calibration fixes the complete branch | DERIVED NEGATIVE under the stated linear dictionary |
| Three-level turning-point acceleration approaches Friedmann | earlier PATTERN retained; different regime |
| Every Regge refinement or other incoming branch fails | OPEN; not tested |
| A dynamically selected lapse is a fundamental clock | not derived |
| Raw unit-circle absence rules out cosmological waves | not licensed |
| External novelty of this branch-specific audit | OPEN |
| Realistic local gravity, c, G, Planck units or particles | not derived |

The pending raw sector-zero contour replication remains paused and
unaccepted. Its numerical object still exists, but branch B must not be
advertised as a validated Einstein--dust background for physical waves.

The next useful P-WAVES work is a **known-answer physical calibration**:
derive the tensor observable and canonical normalization in a controlled
GR/Regge example that really has waves, and test a nonautonomous or properly
normalized criterion. A separate background/refinement programme must match
physical initial data; it cannot inherit branch-B correspondence from the
successful turning-point acceleration control. No new action, matter term
or selected subspace may be fitted to rescue this result.

Prior-art reconciliation: lapse selection through broken discrete symmetry
is known from [Bahr--Dittrich](https://arxiv.org/abs/0905.1670). The distinct
flat scalar-field model of [Jercher--Steinhaus](https://arxiv.org/html/2312.11639v2)
also separates height selection from recovery of Friedmann in a small-deficit
limit. These precedents support the interpretation discipline; neither
proves our specific branch no-go or its external novelty.

**Stronger post-result primary precedent:** searching the now-specific terms
"Regge dust expanding branch" and "Friedmann maximum mass" led back to
[Barrett et al., A Parallelizable Implicit Evolution Scheme for Regge
Calculus](https://arxiv.org/pdf/gr-qc/9411008), section 6, printed page 14
(PDF page 14). Alongside the expanding/recontracting solutions, the authors
explicitly describe another root pair with unbounded expansion from finite
initial volume, and discuss non-Friedmann/spurious branches and omitted
equations. Thus the qualitative phenomenon is **KNOWN**, not our discovery.
Their truncated evolution equations are not automatically identical to our
complete cellular action and canonical data: identity of the branches or
mechanisms remains **OPEN**. A cheap equation-level correspondence audit
should precede any new large-matrix physics run. This passage was inspected
after the present numerical result, not secretly part of its preregistration.

## Reproducibility and provenance

| Stage | Commit |
|---|---|
| Prior-art and disclosed review concern | `23ff02a` |
| Prospective primary protocol | `7fa4a08` |
| Registered primary before execution | `5807136` |
| Primary 15/15 artifact | `de9f6b2` |
| Independent protocol | `89ef33c` |
| Registered adversary before execution | `561762e` |
| Preserved first 14/15 OPEN artifact | `5930a4a` |
| Frozen precision correction | `d0052db` |
| Exact-input correction before rerun | `b3ab50c` |
| Independent 16/16 artifact | `3ff4a9a` |

Artifact SHA-256:

    primary: 8039f37711c1cb3d75ec51b977755366c55da8e8cdf8ff9af1f2d8e0a83f95a7
    adversarial: 555657df1b9c3fcb010696c2bcd8cbce2790b976cbeada7d39d8d62a2a636612

Registered targeted commands:

```bash
/home/razvan/science/.venv/bin/python reproducible/verify_gravity_600cell_branch_b_dust_correspondence.py
/home/razvan/science/.venv/bin/python reproducible/verify_gravity_600cell_branch_b_dust_correspondence_adversarial.py
```

Primary **15/15**, final adversary **16/16**. Directly affected map and layout
checks returned **17/17** and **7/7**. The actual run_all coverage-guard prefix
was executed without its suite loop: **263 unique registrations**, no missing
or duplicate entries. This is not a 263/263 suite result. No full suite or PDF build.
The result is not completion of the broader goal of obtaining real local
physics from the model.
