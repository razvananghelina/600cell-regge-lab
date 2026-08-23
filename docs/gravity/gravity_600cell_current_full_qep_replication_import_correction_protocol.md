# Correction protocol: restore the extracted geometry helper global

Date: 2026-08-23

Status: **PREREGISTERED AFTER THE PRESERVED PRE-SCIENTIFIC EXCEPTION AND
BEFORE THE CORRECTED FIRST SCIENTIFIC EXECUTION.**

## Frozen failure

```text
failure-preservation commit  583c650

failed source SHA-256
  10ad4644ee90aba6eb5f28bd81afc483390409ce872551f5c7cc54dc02ebd844

failure note
  docs/gravity/gravity_600cell_current_full_qep_replication_first_run_failure.md
```

The run passed provenance and target-firewall controls, then raised

```text
NameError: name 'combinations' is not defined
```

before carrier reconstruction and before any scientific cell.

## Exact correction

Add exactly

```python
from itertools import combinations
```

to the registered verifier's imports.  The AST-extracted frozen
`construct_model` helper will then resolve the same standard-library global
that its original module used.

No other source line may change before the corrected run.  In particular keep
unchanged:

- all frozen hashes and inherited outcomes;
- the `N=28` census and target-disclosed radius `23/20`;
- the difference-coordinate scale quotient;
- direct polynomial coefficients and errors;
- adaptive grids, contour bound and generalized-Schur/winding counts;
- synthetic, scaling, schedule and permutation controls;
- the disclosed comparison and outcome hierarchy.

## Outcome

The corrected verifier remains governed by the original protocol commit
`be9a565`.  This correction can only make carrier reconstruction executable;
it cannot assign or change a scientific classification.

Only the targeted corrected verifier may be run.  No full suite is
authorized.
