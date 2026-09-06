# Preserved adversarial failure: integer input leaked binary64 arithmetic

Date: 2026-09-06. First adversarial source `561762e`; the complete 14/15
OPEN artifact was preserved at `5930a4a` before diagnosis or correction.

The direct-action roots and native-mass comparison agree. The independent
ADM volume bounds and growth bound also agree. Only the published mass
conversion in the numerical witness differs, by about 2.4e-16 to 2.2e-15
in the three Q values. Both requested precisions reproduce this defect.

Cause: `fn(0)` supplies a Python integer to a SymPy-lambdified expression.
Pure integer subexpressions can divide in Python before reaching mpmath,
turning the angle argument 1/3 into a binary64 float. The finite roots use
mpmath arguments throughout and are unaffected; the rigorous all-domain
Arb evaluation is likewise unaffected.

## Prospective correction before rerun

Replace only that zero argument with `mp.mpf(0)`. Keep all physical inputs,
seeds, equations, comparison tolerances, domains and outcome definitions
unchanged. Add a control that the old integer path demonstrably disagrees
with the exact-input path and that the corrected static coefficient agrees
with a separately evaluated mpmath formula to 1e-60. Do not widen a
comparison tolerance or recenter any primary interval.

This is a useful precision-control failure, not a failed physical bound.
It illustrates why matching two requested precisions does not by itself
prove that all intermediate arithmetic used those precisions. The result
remains unaccepted until the corrected independent comparison passes.
