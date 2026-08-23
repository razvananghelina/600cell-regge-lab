# Preserved first run: current shape recurrence control failure

Date: 2026-08-23

The implementation was committed at `e7ab5a0` before execution.  The first
targeted run returned exit code `1` and

```text
CURRENT_SHAPE_RECURRENCE_CONTROL_FAILED
7/9 PASS.
```

This failure is preserved rather than overwritten.

## What passed

- exact frozen provenance and the `280`-array schema;
- the target firewall;
- the independently reconstructed common-order 600-cell incidence, with
  rank `120` modulo both `101` and `1000003`;
- all seven conformal ranks `5d`;
- the scalar unit-circle and hyperbolic controls;
- all `28` action-relative carrier ranks and direct sums;
- all `28` restricted kinetic forms;
- the hostile off-block coupling in both invariance formulations;
- all `28` full companions, all `2,880` direct full roots and all `42+42`
  full schedule comparisons.

The full comparisons were `84/84 SCHEDULE_ROBUST`.

## Exact failure

For each of the `56` `(cell,operator)` cases, the protocol compared two
mathematically equivalent shape-invariance residuals:

```text
U*H X W = 0,
(I-WW*) X W = 0.
```

Their classification-pair counts were

| kernel formulation | projector formulation | count |
|---|---|---:|
| `MIXING_RESOLVED` | `MIXING_RESOLVED` | 36 |
| `INVARIANCE_OPEN` | `INVARIANCE_OPEN` | 12 |
| `INVARIANT_CONSISTENT` | `INVARIANCE_OPEN` | 4 |
| `INVARIANCE_OPEN` | `MIXING_RESOLVED` | 4 |

The last eight disagreements triggered the preregistered control-failure
branch.  No shape companion was constructed, so no shape root was silently
obtained by projection.

The discrepancy is a classification-envelope issue, not a contradiction of
the exact equivalence.  Four `Gamma` cases sit at error ratios about `8.90`
versus `12.39`, straddling the `10` boundary.  Four `Omega` cases sit at
about `86.71` versus `111.66`, straddling the `100` boundary.  The thresholds
are not changed after inspection.

## Status before a separate resolution

- **DERIVED COMPUTATIONAL:** the full current recurrence exists and its
  schedule comparison is robust within the frozen error model.
- **OPEN:** acceptance of the shape-mixing no-go, because the original
  protocol explicitly required classification agreement everywhere.
- **STRUCTURAL OBSERVATION:** `36/56` cases were independently classified
  `MIXING_RESOLVED` by both formulas.  This is strong evidence against a
  universal autonomous shape carrier, but it is not promoted while the
  protocol's control gate remains failed.

A separate target-disclosed adversarial resolution must avoid the failing
all-cell agreement criterion and mechanically reconstruct the invariant
subspace test.  It may prove the universal closure claim false from one
certified counterexample, but it may not relabel any of the eight boundary
cases or loosen the original thresholds.
