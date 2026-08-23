# Preserved third pre-scientific failure: omitted sector-basis precision context

Date: 2026-08-23

## Verdict

After restoring both observed helper globals, carrier reconstruction entered
the frozen high-precision sector routine but ran it at `mpmath`'s default
precision.  It stopped before identifying the trivial sector and before any
scientific polynomial or contour.  This is a third **HARNESS CONTROL
FAILURE**, not a scientific outcome.

## Frozen provenance

```text
second failure preserved       7000f89
second correction protocol     cb383ac
second corrected source        733af1b

third-run source SHA-256
  707357641221e0b411d04bac3691f39b0b3b422b42d2b15a276eb37ece12526a
```

No output JSON was written.

## Exact observed exception

```text
RuntimeError: central eigenspace is not a square isotypic block
```

The frozen sector source declares

```python
DPS = 100
mp.mp.dps = DPS
```

before calling the extracted helper.  The new verifier inherited the
function but not this module-level precision context, so its `1e-70`
clustering rule was executed at the default approximately 15 decimal digits.

## Scientific firewall

As in the preceding two failures, only provenance and target-firewall
controls printed.  There was no schedule/sector cell line and no contour,
QZ, winding or scientific label.

## Licensed next correction

A separate protocol must freeze the restoration of exactly

```python
mp.mp.dps = 100
```

before the already restored imaginary unit and before carrier reconstruction.
No scientific classifier or threshold may change.
