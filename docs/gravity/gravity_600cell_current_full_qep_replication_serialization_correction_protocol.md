# Correction protocol: native JSON scalar normalization

Date: 2026-08-23

Status: **PREREGISTERED AFTER THE PRESERVED COMPLETE CENSUS AND BEFORE THE
OUTPUT CORRECTION OR ANY RERUN.**

## Frozen failure

```text
fourth-failure preservation commit  8665909

failed source SHA-256
  ef453fa60adf250d49b3bc0bbe1e26530d9a3438039012a0421dea4747ad039e
```

The scientific census completed, printed `28/28
STRONG_EXPANSION_RESOLVED` and passed every scientific control.  The process
then raised `TypeError: Object of type bool is not JSON serializable` because
the final report retained at least one NumPy scalar boolean.

## Exact correction

Add one recursive function with exactly these rules:

1. `dict`: normalize every value and retain each key unchanged;
2. `list` or `tuple`: normalize every element and return a JSON list;
3. `numpy.bool_`: convert with `bool(value)`;
4. `numpy.integer`: convert with `int(value)`;
5. `numpy.floating`: convert with `float(value)`;
6. `numpy.complexfloating`: raise `TypeError`;
7. every other object: return unchanged.

Replace only

```python
json.dumps(report, indent=2, sort_keys=True)
```

with

```python
json.dumps(json_native(report), indent=2, sort_keys=True)
```

## Frozen scientific content

The following must remain byte-for-byte unchanged apart from line-number
movement caused by the helper insertion:

- `RADIUS=23/20` and all grid sizes;
- quotient construction and all coefficient/error bounds;
- contour, QZ, winding, unitary-shadow, reversed and scaling controls;
- all `28` mandatory cells and their enumeration order;
- the target firewall and disclosed comparison set;
- the outcome hierarchy and every physical non-interpretation label.

No cached or manually reconstructed scientific record may be inserted.  The
complete targeted verifier must be rerun from its frozen inputs.  No full
suite is authorized.

