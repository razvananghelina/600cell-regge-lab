# Preserved fourth failure: post-census JSON scalar serialization

Date: 2026-08-23

## Verdict

The target-disclosed direct-polynomial replication completed all `28/28`
mandatory schedule/sector cells and every preregistered scientific control,
then failed while serializing the final report.  This is a **POST-SCIENTIFIC
HARNESS FAILURE**: the complete console census is preserved in the Codex
session log, but no registered JSON artifact was written and the verifier
exited with code `1`.

The console result is therefore retained as **STRUCTURAL / PROVISIONAL**
until an output-only correction is preregistered and the unchanged scientific
calculation is rerun successfully.

## Frozen provenance

```text
third failure preserved       ceed3e5
third correction protocol     28342f4
third corrected source        27a1bbb

fourth-run source SHA-256
  ef453fa60adf250d49b3bc0bbe1e26530d9a3438039012a0421dea4747ad039e
```

No output JSON was written.

## Complete observed census before the exception

The frozen console log printed:

```text
[PASS] all 28 mandatory quotient polynomials are present exactly once
       Counter({'STRONG_EXPANSION_RESOLVED': 28})
[PASS] all resolved cells pass QZ, winding, residual and scaling controls
[PASS] all labels/counts are schedule-stable and enumeration-invariant
       {}
[PASS] the post-census comparison uses only the eight disclosed primary cells
       intersection=[('even_even', 4), ('even_even', 5),
                     ('even_odd', 4), ('even_odd', 5),
                     ('odd_even', 4), ('odd_even', 5),
                     ('odd_odd', 4), ('odd_odd', 5)]
[PASS] the preregistered hierarchy assigns exactly one outcome
       CURRENT_FULL_QEP_UNIVERSAL_NONEXPANSION_BOUNDED_NO_GO
```

This log is evidence that the scientific table existed in process memory,
but it is not a substitute for the required reproducible artifact.

## Exact observed exception

```text
Traceback (most recent call last):
  File ".../verify_gravity_600cell_current_full_qep_replication.py",
       line 893, in <module>
    OUTPUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
TypeError: Object of type bool is not JSON serializable
```

The apparently paradoxical message refers to `numpy.bool_`, whose displayed
class name is `bool` but which Python's standard JSON encoder does not accept
as the native built-in `bool` type.  The computation and the hierarchy had
already completed.

## Licensed next correction

A separate protocol may license only a recursive output conversion with the
following type map:

```text
numpy.bool_     -> bool
numpy.integer   -> int
numpy.floating  -> float
numpy.complexfloating -> forbidden (raise, rather than silently encode)
```

The conversion may be applied only to the final report immediately before
`json.dumps`.  No matrix, contour, grid, radius, error bound, root count,
classification, target comparison or outcome rule may change.

