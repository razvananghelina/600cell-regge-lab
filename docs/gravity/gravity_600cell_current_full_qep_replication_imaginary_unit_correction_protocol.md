# Correction protocol: restore the sector-basis imaginary-unit global

Date: 2026-08-23

Status: **PREREGISTERED AFTER THE PRESERVED SECOND PRE-SCIENTIFIC EXCEPTION
AND BEFORE ANY SCIENTIFIC CELL WAS EVALUATED.**

## Frozen failure

```text
second-failure preservation commit  7000f89

failed source SHA-256
  7bdbce010ca0447c666783995570e8c89182987a65ffeae9045691a7cf9b4ccd

failure note
  docs/gravity/gravity_600cell_current_full_qep_replication_second_run_failure.md
```

The extracted frozen high-precision sector helper stopped at its first use of
the original source's module global `I`.

## Exact correction

After the existing imports, add exactly

```python
I = mp.mpc(0, 1)
```

at module scope in the registered verifier.

No import, matrix, quotient coordinate, target radius, grid, uncertainty
formula, polynomial, root-count method, control or outcome hierarchy may
change.  The verifier remains governed by protocol commit `be9a565` and the
first import correction remains unchanged.

Only the targeted corrected verifier may be run.  No full suite is
authorized.
