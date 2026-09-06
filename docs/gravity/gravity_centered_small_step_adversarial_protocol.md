# Independent protocol: coupled blowup and direct endpoint equations

Date: 2026-09-06. Primary artifact `92b54e6`, 79/79, SHA-256
`10008882aa995fa9b55df81b9125016bf080b46f6df8146d07b851ab1f8a3bab`.
Its first 77/78 artifact and exact-input correction remain in Git.

Keep every action, seed, clock, source and scope from the primary protocol.
Do not import the primary verifier or its scalar equation, divided
difference, quadrature or root routine. Read the primary JSON only after
all independent symbolic and numerical construction.

## Mechanically different local proof

Start with the sum of TWO unexpanded actions in independent endpoints
(l0,l1,l2), durations (h,k), and the same source. Differentiate for the
second lapse and the shared-slice Euler--Lagrange equation before inserting
the centered seed. Use a generic Taylor jet of F only to evaluate the
limiting coupled system, not to obtain the primary scalar deflation.

Set k=h*r and q2=v+h*a. Examine J/h and (C+v*J)/h^2, proving removal of
their lower powers before taking h=0. Solve the two limiting equations
for ALL finite (a,r) under B>0, E(v)>0, F''(v)!=0. Compute the coupled
Jacobian at each root, and use its nonzero determinant for the implicit
function theorem. Distinguish r>0 from the signed reverse solution. Check
the E=0 and F''=0 excluded strata directly, not by a singular formula.
This proof concerns finite scaled duration ratio; the primary exact
divided-difference proof supplies its separate wider local exclusion.

## Direct Regge replication

At 80 and 120 digits use B=1, v in {-1,-1/2,0,1/2,1}, and
h in {1/100,1/200,1/400,1/800}. Reconstruct the full original frustum
acos/asinh action including the boundary and unchanged mass terms.
Compute the first outgoing ordinary momentum by direct lower/upper
endpoint differentiation. Solve directly in (l2,k):

```text
partial_k S2=0,
partial_l1(S1+S2)=0,
```

holding endpoints fixed in the lapse derivative. No primary scalar
elimination is evaluated. Obtain the leading acceleration for seeds by
differentiating the same continuous-time action. Each case must converge
from BOTH factors s=9/10,11/10 with initial

```text
k=s*h, q2=v+s*h*acceleration, l2=l1+k*q2.
```

Use the primary positivity/locality bounds. Normalize action-gradient
residuals with a unit floor and source/momentum scale; allowances are
1e-55 at 80 digits and 1e-90 at 120 digits. Both seeds must agree to
1e-50 at 80 digits, 1e-85 at 120 digits with a unit floor. Compare final
stored values to the primary 60-digit values at 1e-50, not beyond stored
precision. No seed fallback, changed mass or deleted root is permitted.

Check both first/second lapse equations and the seam in original action
variables, equivalence with logarithmic momentum factors, and source and
momentum-sign corruptions. A quadratic action has an exact rational
positive successor control; the time-reversed signed root is not counted
as forward evolution. Retain every frozen case if any control fails.

## Acceptance and limits

The candidate theorem is local homogeneous evolution from an explicitly
centered representation of data, not a unique physical prescription,
fixed-time long-history convergence, spatial GR, particle free fall,
stability of tensor modes or a derived absolute tick. Preserve any
disagreement before diagnosis. No full suite or large matrices.
