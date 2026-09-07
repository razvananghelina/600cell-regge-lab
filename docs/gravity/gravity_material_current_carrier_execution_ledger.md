# Finite current carrier: execution ledger

Date: 2026-09-07.

The primary source `d6b0be1` completed its first run at 121/121; artifact
`10f1a20` was preserved before interpretation. No primary rerun.

The first execution of the independent source `18d39a0` exited 1 at Python
parse time, before any scientific assertion or artifact writer could run:

```text
File "reproducible/verify_gravity_material_current_carrier_adversarial.py", line 189
SyntaxError: '(' was never closed
```

The malformed nested map/generator in the flux comparison is replaced by
an equivalent list comprehension. No scientific formula, input, boundary
condition, expected outcome or tolerance is changed. This is not a
scientific disagreement and is not counted as a passing run. The corrected
source must be committed before execution; subsequent outcomes will be
appended below before consolidated acceptance.

Corrected source `bc8b6d5` completed 112/112. Artifact `ec2be04` was
committed before interpretation. The independent cycle basis and physical
current reconstruction agree with all primary fluxes, actions and
transported reduced derivatives. No primary rerun, scientific tolerance
change, full-suite run or live process remains.
