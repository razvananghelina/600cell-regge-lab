# Nonlinear turning-pair preparation: zero solutions found in two frozen attempts

Date: 2026-09-08. **DERIVED NUMERICAL OBSERVATION; existence remains OPEN.**

Both preregistered Newton attempts reached their fixed iteration caps
without satisfying the nonlinear equations. Independent first-gradient
evaluation corroborates both final residuals. This closes the execution of
this procedure, NOT the space of solutions or the gravity-matter route.
There is no accepted reflected pair and no third slab to evolve from it.

**Counts must not be conflated:** primary controls **8/8**; independent
endpoint checks **13/13**; scientific search outcome **0/2 pairs found**.
The PASS counts are not successful evolutions or independent experiments
about nature. Neither program was restarted.

## Complete boundary problem and numerical scope

The [prospective protocol](gravity_joint_turning_pair_protocol.md) fixes:

- The existing rank-labelled intrinsic fine 600-cell chamber carrier and
  its full H4 reflection sector, with 24 spatial children and 96 four-cells
  per chamber, in each of the two opposite staircase orders.
- The unchanged Lorentzian Regge plus volume proper-time action, coefficient
  8*pi, fixed global M=1, closed RT0 current with its nonzero mass class,
  and potential/irrotational matter without advected labels. These are
  **STRUCTURAL model choices**, not matter or gravity derived from self-reference.
- The saved 120-digit spatial shape on the old boundary, one unknown
  overall scale exp(a), and fixed old child masses 1/24. New geometry,
  relative masses, all internal geometry and all internal currents vary.
- Zero new geometric and relative-mass momenta as an explicitly chosen
  time-reflection preparation. This is NOT the old static outgoing state,
  nor a generic claim that physical momenta should vanish.
- All 223 action equations, plus the external initial-resolution condition
  T_m=-S_m/(8*pi*M)=0.001. The shooting scale is boundary data solved for,
  not an omitted interior variation. All 15 strut durations remain variable.
- Positive spatial edge quantities and boundary masses, spacelike
  coordinate-time hyperplanes, Lorentzian nondegenerate simplices, the
  original causal subsimplex component and strictly future-timelike currents.
- One saved static seed per order, 60 decimal digits, at most 24 Newton
  steps, the frozen dyadic backtracking schedule and normalized max-norm
  target 1e-28. No second seed, extra iterations, modified tolerance or
  source adjustment. The conditional 90-digit refinement and reflected-half
  tests are not reached because neither first solve converged.

This is a 224-variable boundary preparation, not 224 physical degrees of
freedom or an emergent clock. Its interval was an external resolution.

## Outcomes, with all action blocks retained

All entries below are normalized by the same 8*pi*T0 for action derivatives,
and by T0 for the duration equation, T0=0.001. They describe the last
OFF-SHELL states, not approximate histories accepted at a relaxed threshold.

| Final quantity | Forward | Reverse |
|---|---:|---:|
| Newton steps / fixed cap | 24 / 24 | 24 / 24 |
| Overall residual | 0.0353515 | 0.0101240 |
| Internal cross-edge equations | 0.0347168 | 0.0101240 |
| Internal strut equations | 1.88e-5 | 2.73e-6 |
| New geometric momentum equations | 0.0353515 | 0.0039690 |
| New relative-mass momentum equations | 4.15e-5 | 5.33e-5 |
| Internal current equations | 2.40e-4 | 5.97e-5 |
| Mean-duration equation | 5.14e-5 | 1.50e-5 |
| Strut-duration range | 0.0009694--0.0010099 | 0.0009758--0.0010128 |
| Mean material duration | 0.0010000514 | 0.0010000150 |
| Independent worst-entry gradient difference | 2.66e-55 | 6.08e-57 |

Every accepted state stayed in the declared domain. None of the 146 / 93
line-search trials was rejected for a domain violation; rejections were
for insufficient residual decrease. This is not the old zero-duration
collapse. The dominant unsatisfied equations are geometric. It is also
NOT merely a residual at a seam between stationary halves: bulk cross-edge
equations remain unsatisfied in each proposed half itself.

No dimensionless decimal here is interpreted as a physical constant.

## Independent corroboration and its limits

Before Newton, the generalized arbitrary-current engine reproduces the
saved full static gradient and Hessian to below 4.9e-55 componentwise
(using max(1,abs(reference)) denominators). Its action-defined clock and
deliberately past-directed current controls pass.

The [independent audit](gravity_joint_turning_pair_adversarial_protocol.md)
does not use that nonlinear engine, its Hessian, its Newton matrix or its
reflection-coordinate transform. Exact signed-minor facet normals rebuild
the current in every four-cell and recover all five traces. At 100 digits,
local FIRST gradients are scattered into all 296 global coordinates;
hinge base-angle terms are added separately. A known Minkowski norm
derivative control passes, and a past current is rejected despite its
unchanged proper-time norm. Both final gradients and the full normalized
residuals agree at the precision shown above. The original signed-angle
branch and scientific inputs are shared, not independently selected.

Thus the displayed endpoint residuals are corroborated, not a lost
floating-point cancellation in one implementation. This does NOT certify
every nonlinear Hessian entry along the Newton path, establish absence of
roots, identify gauge directions, or separate a difficult Newton basin
from incompatible boundary data. None of those stronger conclusions is
supported by this audit.

## Status and next decision

- **DERIVED NUMERICAL:** the fixed procedure found no pair in either order;
  its nonzero final action residuals agree by mechanically different evaluation.
- **STRUCTURAL:** the reflection-symmetric initial family, old shape,
  finite potential-current model and external duration.
- **OPEN:** existence in this boundary family, the cause of Newton's slow
  progress, any positive-height coupled history, physical waves and c/G.
- **No new universal or bounded FAMILY no-go.** A finite solver budget can
  exclude success of that procedure, not all solutions of its equations.
- **No new physics claim or external novelty claim.** No PATTERN is used
  to select a parameter or rescue the attempt.

The next justified action is a targeted diagnostic of the SAME failed
residual map before another nonlinear search: corroborate its off-static
linearization and assess boundary-data compatibility. Do not restart this
Newton procedure, extend its cap, change its clock/shape/source, or compute
waves on these off-shell states. Any different algorithm needs an explicit
diagnosis and a new prospective protocol with the original failure retained.
Local regularity of the earlier static canonical map remains valid but
does not supply a neighborhood containing this zero-momentum target.

Time-symmetric Regge preparation is **KNOWN**:
[De Felice--Fabri](https://arxiv.org/pdf/gr-qc/0009093), section 3.2.2, even
mentions earlier alternatives with a single maximal slice. That is not a
solution of the present variable-current problem. The post-execution
literature check also revisited [Bahr--Dittrich](https://arxiv.org/pdf/0905.1670),
section 6: restricted small-step canonical data in its 3D cosmological-constant
model is a warning, not a theorem or diagnosis imported into this 4D dust
calculation. Search matches do not establish novelty or nonexistence here.

## Reproducibility ledger

| Stage | Commit | Actual outcome |
|---|---|---|
| Complete primary protocol/source before execution | `e822722` | Preregistered |
| Independent scope/source while primary was live | `e1b4c7b` | Partial residuals disclosed, not blind |
| Forward failure with reverse still live | `95a42db` | Mid-run checkpoint, not completion |
| Complete primary artifact | `bebcb18` | 8/8 controls, 0/2 pairs; 1915.584 s |
| Independent binding to committed primary | `df1e396` | Before independent execution |
| First independent artifact | `599eedf` | 13/13; neither endpoint is a pair |

Primary SHA256: `20c523f2130e69fad456966c5fdedc928b05e8110ca5ed1a60da286bed9ce145`.
Independent SHA256: `79df6a446eec269094f3e838d3b366730f729bd940026ff1a2293fd1e1ee5b4c`.
Sessions 24455 and 59918 are terminal, exit 0; no solver is live.
The two scientific verifiers are registered exactly once. No old science,
full suite, PDF, external push or additional nonlinear search was run.

Targeted consolidation governance: map 17/17 (46 routes, 51 hard edges),
documentation layout 7/7, registry-only guard 299 unique entries. These are
not a full-suite result or 299 scientific tests executed for this mission.
