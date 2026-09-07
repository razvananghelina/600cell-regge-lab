# Exact finite-frequency flat Regge control

Date: 2026-09-07.

## Verdict and complete scope

**DERIVED EXACT / KNOWN PHYSICS CONTROL, mechanically corroborated:** the
saved flat Lorentzian Regge action has the axial massless lattice
characteristic. At the spatial phase fixed before this calculation, both
nonzero temporal roots lie on the unit circle. Each supports exactly two
additional transverse, trace-free curvature modes, beyond four coordinate
gauge directions and a separate curvature-carrying accidental null.

This is an external calibration, **not physical 600-cell waves**. Gauge
here means coordinate displacement, not a derived Standard-Model internal
gauge group. No new background, action, matter prescription or scale was
selected. The accidental null remains a limitation of the quadratic model;
two good dispersive modes do not establish full-system nonlinear stability.

Complete hypotheses:

- Infinite translation-invariant flat hypercubic Freudenthal lattice,
  all 24 chain four-simplices per cube, vacuum and zero Lambda.
- Signature (-,+,+,+), supplied temporal spacing 1/2 and spatial spacings
  1, unchanged continued Regge action and its audited angle conventions.
- All 15 signed squared-edge variations, all 50 causal-curvature rows and
  all four geometric displacement columns. Bit 0 denotes time.
- Axial Bloch phases (z,w,1,1), z,w complex and nonzero. The symbolic
  characteristic retains w; the complete root-kernel audit is at the
  previously frozen w=(3+4i)/5. No spatial-direction census was performed.
- Adjoint means reciprocal phases and transpose before specializing to the
  unit circle. The hyperdiagonal is removed only from a regular determinant,
  not classified as gauge or discarded from the full-kernel ledger.

Primary **24/24**; full-edge Smith/direct-kernel adversary **22/22**;
focused complete gauge-chart exception audit **6/6**. These are assertion
counts from three executions, not independent physical experiments or a
full suite. Two earlier implementation failures are retained below.

## Action-based elimination and complete characteristic

The four body masks (7,11,13,14) have the exact auxiliary block

```text
Haa = diag(1,1,1,-1/4),       det(Haa) = -1/4.
```

There is no auxiliary exceptional phase. Eliminating them by their own
equations gives E=Hmm-Hma Haa^-1 Ham. The complete block congruence and
the reconstructed gauge columns are checked exactly. The correction is
nonzero: setting the body variables to zero would change the equations.

The declared gauge section is q2=0, q3=w*q1, q6=0, q10=0. Its gauge
determinant is 4(w-1)^4, independent of z. Thus for w!=1 it has no temporal
chart singularity. Its six-coordinate action matrix R has determinant

```text
Delta(z,w) = -4*(2-z-1/z) + (2-w-1/w)
det(R) = -(w-1)^8/(4096*w^4) * Delta(z,w)^2.
```

This factorization was saved before comparison to the disclosed
literature-based expectation. The complete exceptional ledger is z=0,w=0
(outside the Laurent domain), w=1 (gauge chart), and Delta=0 (characteristic).
There are no omitted z-dependent factors. The w=1 case is not assigned a
mode count through a singular chart.

At w=(3+4i)/5, let P(z)=z^2-(9/5)z+1. Then

```text
det(R) = -P(z)^2/(625*z^2)
z_minus = (9-i*sqrt(19))/10
z_plus  = (9+i*sqrt(19))/10.
```

Both roots have determinant multiplicity two. That fact alone would not
prove two physical polarizations; the full equations below supply the test.

## Full modes, not just a determinant

At **each** root:

| Quantity | Exact value |
|---|---:|
| Full action rank / kernel dimension | 8 / 7 |
| Geometric displacement rank | 4 |
| Gauge plus accidental-null rank | 5 |
| Additional independent null modes | 2 |
| Full curvature rank | 11 |
| New curvature rank modulo accidental curvature | 2 |
| Rank of transverse plus/cross observables | 2 |
| Transverse trace on new modes | 0 |

The observables are (q4-q8)/2 and (q12-q4-q8)/2, with trace q4+q8.
They annihilate all geometric displacement columns at axial momentum.
Reconstruction through the auxiliary equations satisfies every one of the
15 original action equations. Gauge, accidental and new columns together
span the complete original kernel. A shifted mass term destroys the modes.
Off shell at z=2, the action rank is 10, curvature rank 11 and gauge rank 4:
there are no additional action-null modes.

The hyperdiagonal is an action null at every frequency but has nonzero
curvature. It is neither a proved nonlinear gauge symmetry nor evidence
of a propagating polarization. Its status is not repaired by this control.

## Independent mechanism and the gauge-chart trap

The adversary retains all four body variables and constructs a full
10-variable gauge-section matrix directly from the original H. Multiplying
it by z clears only Laurent powers. Over Q(i)[z], its Smith invariants,
up to nonzero constant units, are

```text
1, 1, 1, z, z, z, z, z, z*P(z), z^2*P(z).
```

The actual last invariant is z^2*P(z)/2500. On the nonzero-phase domain,
the only nonconstant factors are two copies of P. Each root is simple in
each individual invariant: there is no repeated nonzero elementary divisor
hidden by the squared determinant. Independent full-H kernels, without
primary mode vectors or Schur blocks, reproduce the mode and observable
counts. Raw-stencil normalized residuals are below 4.6e-80 at 80 digits
and 2.5e-120 at 120 digits (gates 1e-65 and 1e-105).

The second chart sets q1,q3,q5,q9 to zero. Its gauge determinant is

```text
-4*(z-1)^3*(w*z-1).
```

The protocol's anticipated exception z=1 was **not the whole list**:
z=1/w is another failure. Both are on the unit circle at the frozen w.
A focused complete exception census, without repeating Smith or physical
root kernels, gives:

| Chart zero | Full H rank | Good chart rank | Singular chart rank |
|---|---:|---:|---:|
| z=1/w | 10 | 10 | 9 |
| z=1 | 10 | 10 | 7 |

Neither is an additional physical mode. The second determinant differs
from the first only by its exact gauge-volume factor and reciprocal.
This is a concrete warning: **even unit-circle roots can be gauge-chart
artifacts**. The complete original equations, not a selected determinant,
must decide what propagates.

## Dispersion and what the supplied units mean

Writing z=exp(i*omega), w=exp(i*k), the characteristic implies

```text
sin(omega/2)^2 = sin(k/2)^2/4
Omega(k) = 4*asin(sin(k/2)/2),      0<k<=pi
Omega(k) = k - k^3/32 - k^5/2048 + O(k^6).
```

Here Omega=2*omega because the temporal step was supplied as 1/2. The
small-k slope is exactly 1 in those supplied Minkowski coordinates. At
the frozen k=acos(3/5), phase speed is about 0.9728 and group speed about
0.9177. These numbers describe ordinary finite-spacing dispersion. They
are not particle parameters, a new fundamental c, or evidence for the
old c^2=5 claim. Both audited polarizations share the characteristic;
no all-direction isotropy or full Lorentz invariance is established.

The formula determines the two axial characteristic branches for nonzero
k; the full two-polarization reconstruction was tested at the frozen k.
The k->0 statement is a limit, not an evaluation of a singular gauge chart.

## Literature, novelty and next physical gate

The post-result primary-source check confirms the relevant precedent:
[Dittrich, arXiv:2105.10808](https://arxiv.org/pdf/2105.10808), IV.B.5,
printed pp. 10--11, explicitly treats **Length** Regge, separates four
body diagonals and the hyperdiagonal, and gives the lattice Einstein
operator and Laplacian in (4.8)--(4.9). Its Euclidean signs are not used
as Lorentzian inputs here. The broader area/spin-foam conclusions are not
part of this calculation. [Hamber--Williams](https://aeneas.ps.uci.edu/ttmodes_prd.pdf),
II.B, (2.39)--(2.40), supplies the earlier hyperdiagonal/weak-field
precedent. This is **KNOWN / CONTROL**, not a claim of new gravity.

Useful progress is methodological: a complete action-derived reduction
now separates waves, gauge artifacts and a non-gauge quadratic null at
finite spacing. No further flat direction census is needed to call this
declared calibration complete. Return to the actual 600-cell gate:
define coarse geometric data and conserved material data for fine-variable
elimination or a justified moving-source construction. The existing weak
dictionary is not fine stationarity; the supplied dust seed is not free
matter or a finite history. Do not restart the closed branch-B root census
or transplant this flat dispersion onto an unjustified curved background.

## Status ledger

- **DERIVED:** exact auxiliary elimination, complete axial characteristic,
  full frozen-root kernels and independent transverse curvature ranks.
- **DERIVED:** the two recorded second-chart singularities are not physical
  modes; the original equations remove the apparent extra roots.
- **STRUCTURAL / external inputs:** flat lattice, spacing ratio, signature,
  action choice and the use of this model as a calibration.
- **PATTERN:** none used to select an operator, coefficient or root.
- **OPEN:** physical 600-cell waves, justified free matter, nonlinear
  stability including the accidental null, all-direction continuum limit,
  fundamental time/speed/quantum scale and Standard-Model matter.

## Provenance and targeted reproduction

| Stage | Commit |
|---|---|
| Prospective protocol | 75486dd |
| Primary source before first run | 0dacb55 |
| Preserved first failure | 0dcc3db |
| Complex-phase/serialization correction | e73833d |
| Preserved expression-rank failure | 8ed5d23 |
| Exact algebraic-field correction | 645ad24 |
| Independent source before execution | fd2af6a |
| Primary 24/24 artifact before comparison | 51b359c |
| Independent 22/22 artifact | 5d0eff9 |
| Complete chart-exception source | 42204cb |
| Focused 6/6 chart artifact | 3da37b7 |

See the [execution ledger](gravity_flat_regge_finite_frequency_execution_ledger.md)
for the two implementation failures and the scope correction. No failed
physics assertion was retuned away. The amended registered independent
default source includes the exception checks; it was not rerun in full.

Artifacts and SHA256:

```text
gravity_flat_regge_finite_frequency.json
443d572bdc23f604b7176425f8862c14ec387122d187538418eac14e871eb8cf
gravity_flat_regge_finite_frequency_adversarial.json
42a15bb8f3993fc283fba20a89881c40bdaab910fb571c271e20097159095b1e
gravity_flat_regge_chart_exceptions.json
43e1c55819205c26561be1c7a453c28379213869fba8ea27452146d8f202a867
```

Both scientific sources are registered once in `reproducible/run_all.py`.
Only the current primary, adversary and focused exception mode were run.
No old scientific verifier, full suite, PDF build or curved-root census.

Targeted governance: theory-map guard **17/17** (42 routes, 46 hard
dependencies), documentation layout **7/7**, actual registry prefix
**283 unique entries** with no verifier executed by that prefix. The count
283 is an inventory, not a claim that 283 scientific verifiers were run.
