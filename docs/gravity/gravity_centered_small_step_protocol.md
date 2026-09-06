# Protocol: centered same-mass local two-slab family

Date: 2026-09-06. Gate: `8266f8b`.

This verifies disclosed analytical candidates; no blinded discovery is
claimed. Register and commit source before execution. Preserve failures
before correction. No old census, refined mesh, full suite or PDF.

## Frozen action and data dictionary

Use the accepted scalar frustum action `S=h*b*F(q)-m*h`, with
`m=8*pi*M`, the existing even Regge F, zero Lambda and conserved vertex
dust. No replacement by central dust or an improved action. The general
proof may use arbitrary real C4 F near v, with F''(v)!=0, B>0 and
E(v)=F(v)-v*F'(v)>0. The exact Regge function is analytic at the test data.

Fix center geometry/rate/source, not boundary data at different times:

```text
l0=B-h*v/2, l1=B+h*v/2,
first midpoint B, first slope v, source m=B*E(v).
```

The geometric center volume and log-volume rate are independent of h.
Check that the first lapse equation holds, and derive ordinary endpoint
momenta Pi_pre=-partial_l0 S, Pi_post=partial_l1 S. Old logarithmic
momenta are `(l_endpoint/2)*Pi`. Both conventions must give the same seam
equation; do not use the l0=1 simplification at another endpoint.

The second slab starts at the actual l1. It has unknown h2,q2, endpoint
l2=l1+h2*q2, midpoint b2=l1+h2*q2/2, and the SAME m. It must satisfy

```text
C2=b2*E(q2)-m=0,
J2=Pi_pre,2-Pi_post,1=0.
```

No new initial momentum is chosen. h is a resolution parameter of this
seed family; the equations, not h2=h, must determine the second duration.
Physical candidates require h2>0 and all endpoint scales positive.

## Exact primary route and proof obligations

1. Derive the seed lapse, both momenta, and the scalar elimination R(q;h)
   directly from the arbitrary-F action. The reverse algebraic root q=v
   has signed h2=-h. This is a root of a signed analytical extension, NOT
   a negative duration admitted to the physical action.
2. Divide R by q-v using a smooth integral divided difference, not a
   numerical division near cancellation. Compute its q and h derivatives
   at (v,0). Apply the implicit-function theorem only if its q derivative
   is nonzero, with complete regularity and domain assumptions stated.
3. Derive q2'(0) and h2'(0). Determine whether a distinct positive small
   successor exists and is locally unique; keep the reversed and any
   remote branches separate. No finite grid proves the local theorem.
4. Compute the exact Jacobian of (C2,J2) in (h2,q2). Keep any vanishing
   factors; a regularity statement at h2>0 is not exact gauge freedom.
5. Derive the continuous-time scalar equations from `L=b*F(b_dot)-m`,
   including its lapse constraint. Check consistency of both center
   position and velocity increments using center separation (h+h2)/2.
   This is the same action's temporal limit, not full Einstein--dust GR.
6. A quadratic control F(q)=1-q^2 must be solved exactly. The constant
   velocity reverse root must not be mistaken for forward evolution.

## Finite Regge diagnostics, frozen before any new roots

B=1; v in {-1,-1/2,0,1/2,1}; h in {1/100,1/200,1/400,1/800};
precisions 80 and 120 decimal digits. All these tests are mandatory.

Solve the analytically deflated scalar equation near its disclosed leading
seed, then reconstruct h2 from its momentum equation (do not divide by q2
at the turning point). Require |q2-v|<1/4, 1/2<h2/h<3/2 and l0,l1,l2>0.
These are fixed finite diagnostic bounds, not the entire theorem domain.

Check both lapse equations and the seam, ordinary/logarithmic momentum
equivalence, source conservation, global scale covariance at factor 3/2,
and reversal of the completed pair. Normalized residuals use a unit floor
and allowance 1e-55 at 80 digits, 1e-90 at 120 digits. Cross-precision
agreement must exceed 50 digits with a unit floor; store 60 digits.

For the two center finite-difference rates, compare with the independently
derived continuous-time scalar vector field. The maximum absolute rate
error must decrease at every halving and be below 1/10 at h=1/800. Also
record h2/h rather than reading a preferred number into it. This finite
check is not a global convergence theorem or a claim of exact second order.

Check a mass-reset corruption by adding m/10 in the second constraint and
a reversed incoming-momentum sign; each must fail distinctly. No control
allows deleting other algebraic branches or fitting normalization.

## Independent acceptance gate

Before consolidation, a mechanically different implementation must solve
the two unexpanded endpoint/duration equations without the primary scalar
root routine. Freeze a separate coupled-blowup or direct variational proof
and independent numerical/geometry controls. Until then, primary success
is pending corroboration.

Acceptance is local homogeneous stationary continuation from declared
centered data and consistency with the same action's temporal limit.
It is NOT a universal initial-state selector, a spatial refinement result,
complete particle free fall, physical waves, an absolute tick or empirical
validation. First-order anisotropic/internal stationarity and physical
correspondence are subsequent gates before using this as a full wave
background. The old fixed-boundary-state no-go and branch-B negative remain.
