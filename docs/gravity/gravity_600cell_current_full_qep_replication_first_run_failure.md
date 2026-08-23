# Preserved first-run failure: omitted extracted-helper global

Date: 2026-08-23

## Verdict

The first registered execution of

```text
reproducible/verify_gravity_600cell_current_full_qep_replication.py
```

terminated before reconstructing the carrier and before evaluating any
scientific quotient polynomial, contour singular value or root count.
It is a **HARNESS CONTROL FAILURE**, not a scientific outcome.

## Frozen provenance

```text
prior-art commit        b4f37ee
protocol commit         be9a565
registration commit     5b0fe11

first-run source SHA-256
10ad4644ee90aba6eb5f28bd81afc483390409ce872551f5c7cc54dc02ebd844
```

No output JSON was written.

## Exact observed execution

The two controls reached before carrier reconstruction passed:

```text
[PASS] frozen provenance, disclosed target and unique registration pass
[PASS] the target firewall and N=28 look-elsewhere count are frozen
```

Execution then stopped with

```text
NameError: name 'combinations' is not defined
```

inside the frozen `construct_model` helper called by `reconstruct_carrier`.

## Cause

The verifier deliberately extracted named geometry functions through the AST
instead of executing another verifier.  The extracted function
`construct_model` refers to `itertools.combinations` through the caller's
global namespace.  The new verifier imported neither that name nor the
original source module globals.  The geometry helper therefore could not be
executed.

This failure occurred before the first line

```text
[schedule] sector=..., n=...
```

and hence disclosed no contour margin, generalized-Schur count or scientific
label.

## Licensed correction boundary

A separate correction protocol must freeze the addition of exactly

```python
from itertools import combinations
```

to the new verifier.  No matrix, radius, grid, uncertainty formula,
classifier, outcome hierarchy or target comparison may change.  The first
scientific execution after that import remains the corrected first
scientific run.
