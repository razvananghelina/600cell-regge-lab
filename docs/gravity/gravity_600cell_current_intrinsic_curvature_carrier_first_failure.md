# Preserved first execution failure: missing extracted-helper import

Date: 2026-08-23

The first execution of
`verify_gravity_600cell_current_intrinsic_curvature_carrier.py`, from commit
`ec3d975`, stopped after `2/2` pre-geometry controls and before constructing a
curvature matrix, rank, kernel or dynamic residual.

The verifier extracts the frozen `construct_model` helper through the Python
AST without executing its source module.  That helper calls
`itertools.combinations`, but the new verifier omitted the corresponding
local import.  Execution therefore terminated with

```text
NameError: name 'combinations' is not defined
```

This is a harness dependency failure, not a scientific outcome.  The only
licensed correction is to import `combinations` in the new verifier.  No
operator, candidate count, formula, matrix entry, error, threshold, outcome
rule or target firewall may change.
