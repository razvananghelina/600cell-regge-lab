# Preserved adversarial first-run failure: `mp.matrix` data were silently zero

Date: 2026-08-23

## Preserved outcome

The first target-disclosed adversarial execution returned

```text
ADVERSARIAL_H3_JACOBI_INTERTWINING_CONTROL_FAILED
11/12 PASS.
```

Artifact SHA-256:

```text
7a2ffc71399b22fb5e874aab5bdc1cbb0308c3be28e35096c078ef9e212e6f9f
```

Registered source SHA-256:

```text
59f0f84b7459b2abab0af673e2e28449bbbe45ae1c3ae27a8b55b718526b55ea
```

The provisional `56/56 ENTRYWISE_COMMUTES_CONSISTENT` multiset is invalid
and is not scientific evidence.

## Exact harness defect

The implementation used calls of the form

```python
mp.matrix(rows, columns, flat_values)
```

assuming that `mpmath` would fill the matrix from `flat_values`.  In the
installed version the third positional argument is ignored; the call creates
an all-zero matrix.  A direct API diagnostic reproduced this for both `3 x 1`
and `2 x 2` examples.

Consequently the first adversarial run zeroed:

- every reconstructed minimal group basis;
- every converted `Gamma/Omega` midpoint and component radius;
- every constant radius matrix;
- every integer orbit block passed to multiprecision compression;
- the trivial-sector scale vector.

This explains all anomalous diagnostics at once:

```text
trivial candidates = [4,5,6] instead of [6],
restored quotient dimension = 717 instead of 719,
every projected B block reported no off-diagonal entry,
every commutator ratio = 0.
```

The preregistered dimension/projector control failed and prevented the false
positive from being accepted.

## Only permitted correction

Replace every three-argument `mp.matrix` data construction by a helper which
creates the matrix and fills each entry explicitly in row-major order.  This
applies only to:

1. binary midpoint conversion;
2. component-radius conversion;
3. constant-radius matrices;
4. minimal group-basis conversion;
5. exact integer orbit-block conversion;
6. the constant scale vector.

No source hash, physical matrix, precision, componentwise formula,
projector, `10/100` threshold, schedule rule, control or outcome hierarchy may
change.  The corrected source must require this failure note and failed
artifact hashes before rerun.
