# Preserved second execution failure: missing extracted-helper constant

Date: 2026-08-23

After the single missing-import repair, the second execution again stopped
before constructing a curvature matrix, rank, kernel or dynamic residual.
The AST-extracted `high_precision_sector_bases` helper refers to its source
module's global complex unit

```text
I = mp.mpc(0,1),
```

which was not present in the new verifier.  Execution terminated with

```text
NameError: name 'I' is not defined.
```

The only licensed correction is to define that constant locally.  No
operator, candidate count, formula, matrix entry, error, threshold, outcome
rule or target firewall may change.
