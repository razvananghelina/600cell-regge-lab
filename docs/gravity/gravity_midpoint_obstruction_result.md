# The cubic obstruction is a midpoint fixed-state effect, not a 600-cell fingerprint

Date: 2026-09-06.

## Verdict and correction to the review

**DERIVED CONDITIONAL, mechanically corroborated:** for the action class
below, the cubic fixed-state cross-resultant is the square of the constant
source divided by sixteen. It does not depend on the detailed function F
after the compatible first-order jet is imposed. The old 600-cell
deficit-square formula is exactly this identity in its existing mass
parameterization. Primary **23/23**, independent **40/40**.

The frustum action is still the accepted exact Regge action on the declared
piecewise-flat cells. Calling its scalar form a midpoint action does not
identify a coding mistake, authorize replacing it with a perfect action,
or say that the entire model is physically equivalent to the quadratic
control.

The suggestion that the displayed squared deficit alone predicts decay
under refinement was therefore premature. A changing local deficit is not
the entire expression, and the cross-resultant is not a gauge eigenvalue
or an invariant physical norm. This result does not disprove constraint
restoration under an actual matched refinement.

## Complete hypotheses

Let F be real C4 near a real v. Use positive scalar endpoints and h>0,
constant nonzero source m, and

```text
S(l0,l1,h)=h*b*F(q)-m*h,
b=(l0+l1)/2, q=(l1-l0)/h,
l0=1, m=F(v)-v*F'(v), p0=F'(v)/2.
```

Both m and p0 are held exactly fixed. The constraint is `partial_h S=0`
at fixed endpoints; momentum is `-partial_l0 S/2` at l0=1. This equals
the repository's log-squared-length momentum there, not at arbitrary l0.
The generic jet assumes F''(v)!=0. The exact local proof only needs F C2
and F''(v)!=0. No assertion is made that every refined matter-plus-Regge
action has this form. Geometry, source normalization and canonical
coordinates must not be changed silently between levels.

## Two independent proofs

Write E(q)=F(q)-q*F'(q). Direct differentiation gives the exact residuals

```text
C=(1+h*q/2)*E(q)-m,
P=(F'(q)-F'(v))/2-h*E(q)/4.
```

First proof: insert the most general C3 endpoint jet

```text
l1=1+v*h+u*h^2+w*h^3+o(h^3),
u=m/(2*F''(v)).
```

At the next order write C2=Cc*w+C0 and P2=Pc*w+P0. The symbolic verifier
retains arbitrary Taylor coefficients of F, not a numerical polynomial fit:

```text
Cc=-v*F''(v), Pc=F''(v)/2,
C0*Pc-P0*Cc=m^2/16,
C2+2*v*P2=m^2/(8*F''(v)).
```

The final expression is independent of w and nonzero. Thus no such
same-state jet solves both equations. The v=0 limit is checked without
division by v. If F''(v)=0, the first-order momentum equation already has
the nonzero term -m/4 for every regular jet. The zero-source case is not
covered by this no-go and has a passing static control.

Second proof: differentiate the unexpanded action before introducing q,
then combine the full equations, with no truncated Taylor series:

```text
C+2*q*P=F(q)-F(v)-F'(v)*(q-v)=T_v(q).
```

The exact integral remainder is

```text
T_v(q)=(q-v)^2 * integral_0^1 (1-s)*F''(v+s*(q-v)) ds.
```

Continuity of the nonzero F''(v) fixes its sign in a neighbourhood. Hence
T_v(q) cannot vanish there unless q=v, where P=-h*m/4 forces h=0.
This excludes all sufficiently local positive-height solutions tending
to that slope, not merely a sampled or analytic family. It does not
exclude remote finite roots; the old finite-height classification remains
valid. For F=A-B*q^2, A,B>0, the tangent remainder is exactly
`-B*(q-v)^2`, giving the same mechanism without any 600-cell geometry.
An independent polynomial elimination confirms that control globally.

## The old formula and what it does not measure

The fixed homogeneous frustum action has

```text
F(q)=360*sqrt(q^2+4)*epsilon(q)
     -1200*sqrt(3)*q*asinh(q/sqrt(8*(q^2+3))),
epsilon(q)=2*pi-5*acos((q^2+2)/(2*(q^2+3))),
m=8*pi*M, M=mu(v) at l0=1.
```

Both frozen cubic artifacts satisfy exactly

```text
Delta=129600*epsilon(v)^2/(v^2+4)=4*pi^2*mu(v)^2=m^2/16.
```

If the two residuals are multiplied by alpha and beta, their resultant is
multiplied by alpha*beta. An overall action scaling rescales it quadratically.
The coefficient cannot be compared with a Hessian eigenvalue just because
both contain squared deficits. F still controls the state dictionary,
the actual residuals, their conditioning and the remote finite roots.
None of those is eliminated by this scalar identity.

## A derived, but not adopted, momentum offset

For v!=0 and F''(v)!=0, the lapse equation alone determines a local q(h).
Its discrete pre-momentum obeys

```text
p_discrete(h)-p0 = h^2*m^2/(16*v*F''(v)) + O(h^3).
```

This follows from the unchanged action; it is not a fitted coefficient.
Independent direct derivatives of the original acos/asinh frustum action
at v=-7/5,2/3,3 confirm it at 80 and 120 digits. Four duration halvings
give coefficient-error ratios from 1.9783 to 2.0047; final relative errors
are below 0.00122. The source mass is unchanged throughout each family.

This is NOT permission to replace the fixed p0 in the old theorem.
Those are different discrete states. It identifies the missing physical
question: can a geometry/action-derived map of the same continuum initial
data legitimately give such resolution-dependent discrete momenta and
then support stationary multi-slab evolution? Neither that state dictionary
nor a new second slab has been established here.

## Controls, prior art and provenance limits

The exact free-particle principal function passes arbitrary positive
durations, with its ordinary momentum convention. Reversing its energy
sign fails. A nongeometric quadratic midpoint action fails the small-step
fixed-state gate. Deleting the midpoint momentum term, reversing the old
pre-momentum sign and claiming invariance under independent residual
rescaling are all rejected. No failure was suppressed in these two runs.

The qualitative mechanism is **KNOWN**:
[Bahr--Dittrich](https://arxiv.org/pdf/0905.1670), section 8,
(8.3)--(8.15), contrasts ordinary midpoint discretizations, the free-particle
exception and exact Hamilton--Jacobi actions. The post-result search used
midpoint constraint surfaces, initial momenta and discrete Hamilton--Jacobi
terms; no source was used to prove the arbitrary-F coefficient. External
novelty of that identity remains **OPEN**. The candidate identities were
explicitly disclosed before the verification protocol; this is not a
claim of blinded discovery or independent researchers.

## Status ledger and next gate

| Claim | Status |
|---|---|
| Universal fixed-state obstruction for the declared midpoint class | DERIVED CONDITIONAL |
| The old displayed deficit-square formula equals the source-square identity | DERIVED |
| This scalar formula is a unique signature of 600-cell geometry | DERIVED NEGATIVE |
| The displayed formula alone predicts constraint decay under refinement | NOT ESTABLISHED; heuristic withdrawn |
| All refined actions retain this class with a common normalization | OPEN |
| Exact fixed-state obstruction rules out physically convergent discrete histories | NOT ESTABLISHED |
| An O(h^2) momentum offset is selected by a physical initial-data dictionary | OPEN |
| Branch B now passes its closed-dust correspondence test | NO; old no-go unchanged |
| Finite-frequency flat control or physical 600-cell waves are complete | NO |

The next background question is a matched-data small-height composition,
not another scan on the exact leading-state curve: first derive an
initial-data dictionary from geometry and the unchanged action, holding
mass and physical initial geometry fixed. If h is prescribed to compare
resolutions, call it an external resolution parameter, not an emergent
tick. A second slab must inherit the first post-momentum and satisfy both
its lapse and junction equations without a reset. The acceptance target
is a controlled family, not an isolated favorable root. The dictionary and
this composition test require a new gate/protocol before calculation.

The accepted flat wave control and its pending finite-frequency extension
are independent methodological work, not a cure for a bad background.
P-WAVES stays the sole active route. No refined mesh, old census, full
suite, PDF, background process or new matter action was used.

## Reproducibility

| Stage | Commit |
|---|---|
| Gate and disclosed hypotheses | `b6cd5ea` |
| Primary protocol | `02ad347` |
| Primary source/registration | `47e394a` |
| Primary 23/23 artifact | `24c36b6` |
| Independent protocol | `45d90e2` |
| Independent source/registration | `5acef45` |
| Independent 40/40 artifact | `073ad14` |

```text
primary SHA-256: c335b8930e88ceb78f87cfb01c8ba868ba4ec37edfb9ace48d119cd8a82de7d2
independent SHA-256: a9259d0e24575a85c99a7b1b86d1602600a17452b7600454e5ad41eee5eb28d8
```

Registered verifiers: `verify_gravity_midpoint_obstruction.py` and
`verify_gravity_midpoint_obstruction_adversarial.py`, using
`/home/razvan/science/.venv/bin/python`. The objective of physical local
gravity is not completed by this interpretation theorem.

Affected governance checks: theory map **17/17**, documentation layout
**7/7**. The real registry-only coverage prefix passes with **271 unique
registrations**, not a 271/271 suite run. The map has 38 routes and the same
42 hard dependencies. Markdown/JSON and Mermaid source are updated together;
the existing PDF/SVG snapshots are not rebuilt.
