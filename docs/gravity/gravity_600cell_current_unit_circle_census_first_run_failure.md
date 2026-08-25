# Preserved first-run failure: missing geometry-helper import

Date: 2026-08-25

The first execution of the preregistered adaptive unit-circle verifier stopped
before reconstructing the 600-cell carrier and before evaluating any theory
polynomial on `|z|=1`.

The run passed the first four controls:

```text
frozen hashes                         PASS
unique registry / no duplicates      PASS
upstream outcomes and disclosure     PASS
target firewall and attempt counts   PASS
```

It then raised

```text
NameError: name 'combinations' is not defined
```

inside the explicitly loaded `construct_model` helper.  That audited helper
uses `itertools.combinations`; the new harness had not imported the name into
its execution namespace.

No carrier, quotient, `Q(z)`, contour interval, root count, synthetic control
or artifact was produced.  Therefore this run supplies no scientific label.
The licensed correction is only

```text
from itertools import combinations
```

and may not change an input, operator, uncertainty, adaptive subdivision,
depth, outcome rule or interpretation.
