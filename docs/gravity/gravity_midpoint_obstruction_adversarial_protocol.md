# Independent protocol: unexpanded action and tangent remainder

Date: 2026-09-06. Primary: `MIDPOINT_OBSTRUCTION_PRIMARY_CONFIRMED`, 23/23.

The primary was a universal formal Taylor-jet calculation. This route must
not import it or reuse its coefficient construction. Its decisive proof is
an exact elimination and local convexity/concavity, not another jet.

## Exact route

Retain the primary's complete midpoint-action hypotheses. Introduce an
unevaluated real smooth function F. Differentiate

```text
S=h*(l0+l1)/2*F((l1-l0)/h)-m*h
```

in its independent endpoint/duration variables BEFORE setting l0=1 and
l1=1+h*q. Check C and P, including the half-momentum convention.
For E(q)=F(q)-q*F'(q)!=0, solve P=0 for h algebraically and substitute
in C. Test the disclosed candidate

```text
T_v(q)=F(q)-F(v)-F'(v)*(q-v).
```

Because m=E(v)!=0, division is legitimate in a neighbourhood of v. For
C2 F and F''(v)!=0 the integral remainder

```text
T_v(q)=(q-v)^2 * integral_0^1 (1-s)*F''(v+s*(q-v)) ds
```

has a fixed nonzero sign for q!=v sufficiently near v. Therefore only
q=v is a local zero, giving h=0. This is an exact local exclusion, not a
finite grid and not a global claim about remote roots. Check the identity
through the fundamental theorem of calculus and a polynomial control.

Use F=A-B*q^2 with A,B>0 as an exact global nongeometric exclusion.
Independently eliminate h from its two equations at A=B=v=1 by a
polynomial resultant, preserving any denominators. Also use the exact
parametrized free-particle principal function as a positive variable-time
control, with ordinary momentum; wrong energy sign is negative control.

## Unexpanded 600-cell controls and precision attack

Reconstruct the already-frozen full frustum action directly in
(l0,l1,h,M), with its acos and asinh and all boundary terms. No old
verifier runs. At each velocity v in {-7/5, 2/3, 3}, use the old exact
mu(v),p(v) and keep that mass fixed. At 80 and 120 decimal digits:

1. For h in {1/1000,1/2000,1/4000,1/8000}, solve only the direct lapse
   equation near q=v. Seed with v; require |q-v|<1/10 and l1>0. This is a
   local diagnostic, not a complete branch census. There is no fallback
   to a remote root.
2. Evaluate the incoming momentum by differentiating the original action
   with respect to its lower endpoint while holding the upper endpoint,
   duration and mass fixed. Compare the actual defect against h^2 times
   the disclosed coefficient m^2/(16*v*F''(v)), m=8*pi*mu(v).
   Obtain F'' by differentiating the unexpanded zero-duration momentum
   p(v), independently of the primary's jet coefficients.
3. The normalized coefficient error must decrease at each halving, with
   consecutive error ratios in [1.8,2.2], and final relative error below
   1/100. These are finite-order controls, not an existence proof.
4. At the exact state (l0=1,l1=1+h*v), compare the direct derivatives with
   the reduced action formulas. Relative derivative residual allowance
   is 1e-55 at 80 digits and 1e-90 at 120 digits. The local lapse root
   residual uses the same normalized allowances. Cross-precision agreement
   is 1e-50 relative with a unit floor.
5. An intentionally reversed incoming-momentum sign must disagree, not
   silently change the source convention.

Only AFTER this independent computation may the primary JSON be read to
check its frozen provenance and its accepted general identities. Failure
of any check leaves the audit OPEN; preserve the full artifact first.
No tolerance, velocity or branch is changed retroactively.

## Interpretation limits

Success does not show that changing discrete initial momentum is an
authorized physical-state identification, prove refinement convergence,
identify a scalar resultant with a Hessian gauge eigenvalue, or establish
all refined actions have the midpoint form. It specifically tests the
proposed explanation of an already-known obstruction. No physical wave,
absolute tick, new matter prescription or full suite is claimed.
