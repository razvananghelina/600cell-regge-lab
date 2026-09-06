# Prospective positive-radical representation correction

Date: 2026-09-06. First artifact `123a818` is preserved: **20/22 OPEN**.
All inherited sign decisions passed. The two raw symbolic derivative
comparisons did not simplify to exact zero. No physical conclusion is
accepted on those incomplete checks.

A read-only diagnostic after preservation displays the unresolved radical

```text
sqrt(3*v^4+20*v^2+32)
=sqrt((v^2+4)*(3*v^2+8))
=sqrt(v^2+4)*sqrt(3*v^2+8), for real v.
```

Both factors are strictly positive for every real v. Therefore this
factorization, also for rational half-integer powers of that same positive
base, is an exact real-domain identity. It is not a forced complex branch
choice, a numerical tolerance, or a changed derivative formula.

Before rerunning, add a scoped normal-form conversion only to the two
derivative differences: simplify first, split half-integer powers of this
exact quartic into the two proven positive factors, and then demand exact
zero. Verify the polynomial identity and factor positivity independently,
and require an added nonzero rational corruption to remain nonzero.
Do not alter the global zero helper, F, K, the sign bounds, data, or any
numerical gate. Commit the corrected source before execution. The final
direct-path corroboration remains required regardless of this correction.

Pre-implementation refinement: the second-derivative diagnostic also
contains `(v^2+3)*(3*v^2+8)` and the square of the first quartic in
unfactored form. The same conversion will therefore factor each polynomial
base of a rational half-integer power and split it ONLY if every resulting
factor has provable strict positivity. Check equality of the factored
polynomial to the original base before each conversion and retain the
conversion ledger. No sign-undecidable or nonpositive factor is split.

Second preserved run `eaa6945`: **23/24 OPEN**. Concavity is now exact;
the energy derivative still contains positive RATIONAL radical bases,
`1+v^2/(8*(v^2+3))` and
`1-(v^2+2)^2/(4*(v^2+3)^2)`. Their factorizations are respectively
`3*(3*v^2+8)/(8*(v^2+3))` and
`(v^2+4)*(3*v^2+8)/(4*(v^2+3)^2)`.
The converter will include rational functions, not just polynomials, with
the same strict factor-positivity gate and an exact rational-difference
identity check. Every denominator is nonzero for real v. No branch is
forced and no sign or numerical criterion changes.
