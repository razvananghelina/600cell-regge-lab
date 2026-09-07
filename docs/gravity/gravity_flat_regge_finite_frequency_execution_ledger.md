# Finite-frequency control: execution ledger

## First execution, source 0dacb55

Status: **OPEN / failed execution**, not a physical result. The committed
source was executed once. The scalar known-answer assertion failed; all
other assertions reached through the gauge-section check passed (11/12).
The first determinant checkpoint raised
`TypeError: Object of type Integer is not JSON serializable`; the exception
handler encountered the same serialization error. The last intact JSON
checkpoint is `chart determinant before gauge restriction`, with 10/11
assertions recorded because the section check occurred after that save.

This ledger and the intact checkpoint are preserved before diagnosis or
source correction. No temporal-root result was saved or accepted.

## Diagnosis and prospective implementation correction

The symbols were declared `nonzero=True`. In SymPy this implies **real**
nonzero, so `solve` correctly discarded the known complex scalar roots.
Use unrestricted symbolic z,w and state the nonzero Laurent domain
explicitly. This is a convention bug detected by the known-answer control,
not permission to change the action, phases, or root acceptance criterion.

The factorization returned a SymPy Integer multiplicity. Add an explicit
JSON encoder for symbolic integers (integer output) and other symbolic
expressions (strings), including exception checkpoints. Commit these source
corrections before the next execution. The failed checkpoint remains in
the preceding Git commit.

## Second execution, source e73833d

All 14 reached assertions pass, including the repaired scalar control. The
complete symbolic determinant and both exact temporal roots are saved.
The execution then fails while calculating the first root's full curvature
rank: SymPy's expression-domain row reduction enters number-field
simplification and ends with `OverflowError: int too large to convert to
float`. The traceback and intact determinant/root checkpoint are preserved
in the JSON before diagnosis. No root-kernel verdict is accepted yet.
