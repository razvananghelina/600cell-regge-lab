# Protocol: universal midpoint fixed-state obstruction

Date: 2026-09-06. Prior-art/repository gate: `b6cd5ea`.

## Disclosure and purpose

This verifies the candidate identities disclosed in the gate. It is not a
target-blind search or a preregistration of their discovery. No refinement,
new 600-cell root census, finite-frequency spectrum or physics acceptance
is authorized by a successful scalar identity. Source and registry are
committed before execution. Failures are preserved before correction.

## Frozen object and hypotheses

```text
S(l0,l1,h)=h*(l0+l1)/2*F(q)-m*h, q=(l1-l0)/h,
l0=1, h>0, l1>0,
F real C4 near real v, m=F(v)-v*F'(v)!=0,
p0=F'(v)/2, both m and p0 exactly fixed,
C=partial_h S at fixed endpoints,
P=-partial_l0 S/2-p0 at l0=1.
```

F''(v)!=0 for the generic jet. The old log-squared-length momentum agrees
with this definition at l0=1. No claim that the plain-half derivative is
that momentum at arbitrary l0. The other strata are explicitly checked,
not inferred by division. No incoming momentum is tuned.

After chain rule, the proposed exact reduced residuals are

```text
E(q)=F(q)-q*F'(q),
C=(1+h*q/2)*E(q)-m,
P=(F'(q)-F'(v))/2-h*E(q)/4.
```

## Primary symbolic route

Use independent formal Taylor coefficients f0,...,f4 for F at v, never a
fitted polynomial approximation. A fourth-order jet suffices for the
coefficients requested. Set q=v+u*h+w*h^2; this represents every C3
endpoint jet l1=1+v*h+u*h^2+w*h^3+o(h^3).

1. Verify zeroth-order consistency, both first-order residuals and their
   shared root u=(f0-v*f1)/(2*f2).
2. Obtain the complete h^2 coefficients C2=Cc*w+C0 and P2=Pc*w+P0.
   Test the disclosed candidate `C0*Pc-P0*Cc=m^2/16`.
3. Check the combination C2+2*v*P2; this must not depend on w. Track the
   v=0 limit separately. At f2=0 check the first-order momentum obstruction
   directly, without using u. At m=0 do not infer the nonzero-m no-go.
4. Check invariance of common solvability under w=c+v*a+v^3/6 and
   u=a+v^2/2, the old exponential endpoint convention.
5. Rescale residuals by independent nonzero alpha,beta. The cross-resultant
   must scale by alpha*beta, not remain a physical scalar. An overall
   action normalization must likewise be tracked. Deliberately wrong
   normalization and a deleted midpoint momentum term must be rejected.
6. For v!=0, derive the h^2 incoming-momentum defect on the unique lapse
   jet. Test the candidate coefficient m^2/(16*v*F''(v)). This is a
   diagnostic of the discrete Legendre dictionary, not permission to alter
   the fixed-state test. The required O(h^2) shift vanishes in a limit but
   is a different discrete incoming state at every nonzero h.
7. Check the identity between the old compact Delta and 4*pi^2*mu^2
   using both frozen cubic artifacts, without rerunning their verifiers.
8. A nongeometric F=A-B*q^2, A,B>0, is a hostile control against attributing
   every such obstruction to the 600-cell. The exact parametrized free
   particle S_free=(l1-l0)^2/(2*h)+E_free*h, with E_free=v^2/2,
   p_free=v and l1=l0+v*h, must pass lapse and momentum for every h>0.
   Its ordinary momentum convention is stated separately. Wrong energy
   sign must fail for v!=0. A zero-m static F=q^2 control must also survive.

Inputs: accepted homogeneous action SHA
`c0226a47607113930a31259d0cbee8ea33df2f7b0ba9416f9dbe5d647cede52d`,
primary cubic SHA
`1d35b46cd4db20df0af3ed3e6b5de676d69753cf5059e0eb607d1eec949b9103`,
adversarial cubic SHA
`b5167d597a927f8b441a096c31034aa04efa435883284dc2d9bfbd3b9cb3ff0d`.

## Acceptance, corroboration and limits

Any exact mismatch leaves the claim OPEN. Primary success remains pending
a mechanically different route: differentiate the unexpanded arbitrary-F
action and eliminate h before doing any jet expansion; prove the local
tangent-remainder exclusion and use unexpanded 600-cell derivatives at
two precisions. That separate protocol is frozen after the primary result.

The theorem, if corroborated, will concern the stated midpoint action and
the exact leading constraint state. It cannot by itself exclude convergent
discrete histories whose momenta approach the continuum data, all matter
placements, all spatial refinements, physical waves, or a different exact
discrete action. It does not identify a normalized constraint norm or
select a universal tick. The single active route remains P-WAVES, with this
audit informing its physical-background choice.
