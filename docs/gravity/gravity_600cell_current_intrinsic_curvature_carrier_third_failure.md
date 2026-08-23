# Preserved third execution failure: JSON scalar serialization

Date: 2026-08-23

The third execution completed all fifteen preregistered mathematical and
control checks and printed the provisional hierarchy label

```text
CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY.
```

It then failed before writing the result artifact because the
`source_error_dominated` record retained a NumPy Boolean scalar, which the
standard JSON encoder does not serialize.  No JSON artifact was created, and
the provisional scientific output is not accepted from this failed run.

The only licensed correction is to cast that record field to a built-in
Python `bool`.  No numerical array, operator, candidate count, rank,
residual, error, threshold, classifier or outcome rule may change.  The
corrected run must recompute the complete census and pass independently.
