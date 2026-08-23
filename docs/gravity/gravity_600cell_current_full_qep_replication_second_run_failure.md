# Preserved second pre-scientific failure: omitted sector-basis imaginary unit

Date: 2026-08-23

## Verdict

After the separately preregistered `combinations` import correction, the
targeted verifier again terminated before identifying the trivial sector and
before evaluating any scientific quotient polynomial or contour.  This is a
second **HARNESS CONTROL FAILURE**, not a scientific result.

## Frozen provenance

```text
first failure preserved       583c650
first correction protocol     d7de257
first corrected source        cdef616

second-run source SHA-256
  7bdbce010ca0447c666783995570e8c89182987a65ffeae9045691a7cf9b4ccd
```

No output JSON was written.

## Exact observed exception

The carrier reconstruction reached the frozen high-precision sector-basis
helper and stopped at

```text
mp.sqrt(2) * (central - central.H) / (2 * I)
```

with

```text
NameError: name 'I' is not defined
```

The original sector source defines `I=mp.mpc(0,1)` as a module global.  The
new AST extraction copied the named function but not that global.

## Scientific firewall

The output contained only the same two passing provenance/firewall controls
as the first run.  It printed no `[schedule] sector=...` line and hence no
direct polynomial, contour margin, QZ count, winding count or classification.

## Licensed next correction

A new correction protocol must freeze exactly the module-level definition

```python
I = mp.mpc(0, 1)
```

after importing `mpmath`.  No other scientific or numerical line may change
before the next targeted run.
