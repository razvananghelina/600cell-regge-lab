# Correction protocol: restore the frozen sector-basis precision

Date: 2026-08-23

Status: **PREREGISTERED AFTER THE PRESERVED THIRD PRE-SCIENTIFIC FAILURE AND
BEFORE ANY SCIENTIFIC CELL WAS EVALUATED.**

## Frozen failure

```text
third-failure preservation commit  ceed3e5

failed source SHA-256
  707357641221e0b411d04bac3691f39b0b3b422b42d2b15a276eb37ece12526a

frozen sector source
  reproducible/verify_gravity_600cell_dust_full_boundary_tangent.py
```

The sector source declares `DPS=100` and `mp.mp.dps=DPS`.  AST extraction
retained the helper but omitted that module-level assignment, causing its
`1e-70` clustering rule to execute at default precision.

## Exact correction

Immediately before the already restored definition `I=mp.mpc(0,1)`, add

```python
mp.mp.dps = 100
```

No other line may change.  This value is copied from the frozen helper source;
it is not selected from a contour or root result.

All original protocol objects and outcome rules remain unchanged.  Only the
targeted verifier may be run; no full suite is authorized.
