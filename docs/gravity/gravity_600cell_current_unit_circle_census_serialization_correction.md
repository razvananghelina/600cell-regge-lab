# Post-result serialization correction: compact the scalar overlap control

Date: 2026-08-25

Status: **POST-RESULT, SERIALIZATION ONLY.**  The targeted verifier had
already exited successfully with `14/14 PASS` and outcome
`CURRENT_QEP_UNIT_CIRCLE_PARTIAL_OR_OPEN` before this correction was written.

## Preserved result

The first complete JSON artifact had SHA-256

```text
93b1489c2e8f2495ff76311af913c439791583e8024bc3b9ad43e2558e567c80
```

and contained the following unchanged scientific summary:

```text
certified-empty cells       24
open cells                   4
total scientific SVDs    19056
outcome  CURRENT_QEP_UNIT_CIRCLE_PARTIAL_OR_OPEN
```

All four open cells are sector `0`, one in each schedule pair.  The other
six sectors are certified empty in all four schedules.

## Serialization defect

The scientific records occupy only about `56 kB` in compact JSON.  The
pretty-printed artifact nevertheless occupied `218 MB` because the synthetic
coefficient-overlap scalar control retained `607063` merged open intervals
after `9032428` scalar SVD evaluations.  That exhaustive interval list is not
used by any outcome gate; the gate uses only the control label
`CIRCLE_OPEN`, the unlicensed count and the recorded cardinalities.

The original byte-for-byte artifact is retained as deterministic gzip at

```text
reproducible/archive/
  gravity_600cell_current_unit_circle_census.raw.json.gz
```

with gzip SHA-256

```text
3676f4ff8ebdc2a918ef015dadee1ac5d38a8cd389b9274ad3cd4d2cf065a16e
```

Decompression must reproduce the original JSON SHA-256 above.

## Licensed correction

The verifier now serializes each synthetic contour through a deterministic
summary.  If an open-interval list has more than sixteen entries, it retains

- the complete list length;
- SHA-256 of the compact canonical JSON encoding of the complete list;
- the first and last eight entries.

The complete scientific `records` array is not compacted.  No coefficient,
interval classifier, target, tolerance, control outcome, cell outcome or
scientific summary changes.  The already completed calculation is not rerun.

