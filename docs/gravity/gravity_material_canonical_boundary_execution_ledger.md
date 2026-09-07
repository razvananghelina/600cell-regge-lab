# Material boundary reduction: execution ledger

Date: 2026-09-07.

## First primary attempt: exact-elimination performance interruption

Protocol `41af098`, registered source `c485052`. The first run used session
75955 / PID 413626. It completed the generic analytic assertions and all
nine forward-order assertions, including exact transverse ranks
(108,85,108). The reverse order completed its boundary lift, independent
mass traces, 131-dimensional coordinate basis and rest-current checks.
No assertion reported FAIL.

The reverse transverse rank call then remained CPU-active without further
output. At the last recorded process check it had used over seven minutes
of CPU; the default registry timeout is only 300 seconds. Inspection of
the INSTALLED SymPy implementation shows Matrix.rank uses the generic
unnormalized row reducer, whereas DomainMatrix.rref offers exact rational
Gauss--Jordan division. The selected implementation is unnecessarily
exposing this sparse rational problem to intermediate coefficient growth.

The agent deliberately interrupts this one identified process before
changing the implementation. This is a PERFORMANCE INTERRUPTION, not a
scientific failed rank or a completed passing execution. No final artifact
was written by the first source; the partial console observations above
are not being promoted to an accepted result.

The correction will use the exact QQ DomainMatrix Gauss--Jordan routine
and preserve an incremental checkpoint after every assertion. No matrix,
hypothesis, kernel space, rank target or tolerance changes. The first
run did not use a numerical rank threshold and neither will the correction.
The corrected registered source must be committed before execution.
Re-execution is confined to this new interrupted verifier; no predecessor
science, flat controls or full suite is rerun.

The exact process was interrupted with SIGINT and returned exit 130.
Its traceback located the active work at the reverse internal block
`spatial[:, 46:].rank()`, specifically integer multiplication inside
SymPy's generic `cross_cancel`. The full reverse rank had therefore
returned already, but no combined rank assertion or final artifact was
completed. The interruption was explicit, not inferred from a poll timeout.

## Corrected primary and independent completion

Source correction `247deed` uses exact QQ Gauss--Jordan for the unchanged
rank matrices and checkpoints every assertion. Session 52643 completed
with exit 0, **33/33**; the final artifact and identical checkpoint were
preserved at `8493f80` before interpretation. No old science was rerun.

The independent source registered at `8912896` was finalized at `55f7488`,
freezing the completed primary artifact and adding affine-Stokes
stationarity before its first execution. It uses temporal normals,
dual-tree flows and proper-time Taylor expansion, not the primary
transverse-rank computation. Session 96244 completed with exit 0,
**30/30**, preserved at `3d040b4`.

Both executions are terminal. See the
[conditional theorem and joint-system limits](gravity_material_canonical_boundary_result.md).

Consolidation governance only: map **17/17**, 45 routes / 49 hard edges;
documentation layout **7/7**; actual registry-only coverage and duplicate
guard **295 unique entries**. No scientific rerun, full suite or PDF.
