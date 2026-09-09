# Preserved first audit failure and symbolic-semantics correction

Date: 2026-09-09. Protocol/source `11f13e5`. First run exited 1 with
20/22 checks; its complete artifact was preserved at `8d2ea7f` BEFORE
diagnosis or modification. SHA256:
`b04499fec1d2cecadcb80991d435f9d5ede68d6ec3afc795fce06c41fce7ca67`.
The original `gravity_material_global_convexity.json` remains the failed
first record; the corrected run uses a separate `_corrected.json` path.

Two implementation errors, not changed hypotheses:

1. The transmitting-facet check used Python structural equality between
   an expanded and a factored SymPy expression. For arbitrary F,a,b,
   `expand(a*F-b*F)==F*(a-b)` is False, but their simplified difference is
   exactly zero. Correct it to the same exact-zero algebra test used in
   the other identities. No flux value or support pattern is selected.
2. `diff(m,y,2).subs(diff(m,y),0)` produces `Derivative(0,y)`: that
   substitution treats m_y as an identically zero function, not a first
   derivative vanishing at a single stationary point. The theorem uses
   arbitrary second derivatives at that point. Correctly replace the
   value, first derivative and second derivative by independent jet
   symbols BEFORE setting only the first-derivative symbol to zero.

These exact diagnostics were printed after preservation. The anticipated
Hessian identity, acceptance threshold (exact zero), protocol and scientific
scope are unchanged. The correction is committed before the corrected
execution. No older carrier or gravity test is rerun. The independent
audit will use coefficient matching and a weighted-Stokes certificate,
not either flawed substitution or the component proof.
