# Execution protocol: bounded BLAS threading for the corrected rerun

Date: 2026-08-24

Status: **PREREGISTERED AFTER AN EXTERNAL SESSION INTERRUPTION AND BEFORE THE
NEXT COMPLETE RERUN.**

## Context

The first corrected rerun was externally terminated when the interactive
session was interrupted.  It had reconstructed the frozen carrier, completed
the first seven cells and entered `even_odd, sector 0`; it printed no final
classification and wrote no JSON artifact.  This is not a verifier or
scientific failure.

The default numerical runtime opened approximately sixteen BLAS threads for
each small dense SVD.  A target-free timing control using a seeded random
complex `90 x 90` matrix and exactly `512` calls to `scipy.linalg.svdvals`
returned:

```text
threads=1   elapsed=2.50 s
threads=4   elapsed=0.81 s
threads=16  elapsed=1.25 s
```

The benchmark contains no Regge coefficient, root, target sector or
classification.

## Frozen rerun command

Run exactly:

```bash
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 \
  /home/razvan/science/.venv/bin/python \
  reproducible/verify_gravity_600cell_current_full_qep_replication.py
```

No source change is licensed.  The corrected verifier source must retain
SHA-256

```text
a40de54d9b312a191b87125b0e761af38e7587d380adb406c4de21529073a2e8
```

Thread count is an execution-performance choice, not an error or
classification parameter.  The complete calculation must still start from
the frozen inputs, enumerate all `28` cells and pass every original control.
No full suite is authorized.

