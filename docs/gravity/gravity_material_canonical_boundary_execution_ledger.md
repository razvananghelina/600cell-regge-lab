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
