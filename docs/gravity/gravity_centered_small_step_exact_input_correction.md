# Frozen correction: exact center-rate identity input

Date: 2026-09-06. First complete primary artifact: `e0e816f`, **77/78 OPEN**.

Every finite slab, original reduced equation, precision, symmetry and rate
control passed. The single failing check was the symbolic center position
and time derivative assertion. The source evaluated `(1+1)/2-1` in Python
before SymPy received it, producing Float(0.0), whose structural equality
with Integer(0) is false. A read-only diagnostic confirmed this after the
failure was committed. No numerical root or physics equation failed.

Prospective correction: replace that constant arithmetic by differentiating
the actual second-center and center-time expressions, using the previously
computed q2'(0) and h2'(0). Keep all arithmetic symbolic. Add a regression
check that these derivative expressions contain no Float and reject an
exact nonzero perturbation. Do not relax the equality helper or any
tolerance, change any state, root seed, equation, or acceptance criterion.

Commit the corrected source before rerunning this targeted verifier. The
new artifact must have exactly the same saved numerical rows as e0e816f.
This is a test-expression defect, not evidence for or against continuum
physics. The independent corroboration remains required.
