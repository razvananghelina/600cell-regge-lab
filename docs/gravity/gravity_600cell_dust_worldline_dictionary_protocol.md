# Protocol: exact dust-worldline and lapse dictionary

Date: 2026-09-06. Prior-art gate: `31b808f`.

This is prospective verification of disclosed algebraic expectations and
published controls, not a blind target search. The two matter placements
and all domains are fixed before implementation. No branch finder, spatial
Hessian, spectrum or full-suite execution is authorized by this protocol.

## Variables, domains and hypotheses

Use the existing exact homogeneous cellular gravitational action, zero
Lambda, positive L0,L1,M, and positive vertex proper time tau. Define

```text
b=(L0+L1)/2, delta=L1-L0,
T=sqrt(tau^2+3*delta^2/8),
w=delta/T, z=w^2, r=sqrt(1-3*z/8), q=delta/tau=w/r.
```

The common domain is `0<=z<8/3`. The central-axis comparator has domain
`0<=z<8`, corresponding to timelike lateral trapezoids, and uses the real
analytic branch continued from z=0. Its extension is not part of the old
vertex-dust model. Endpoints remain positive. Both matter prescriptions
have the same conserved total rest mass M; no slice-dependent mass reset.

## Primary route, fixed tasks

1. Pin the existing homogeneous action artifact by SHA-256
   `c0226a47607113930a31259d0cbee8ea33df2f7b0ba9416f9dbe5d647cede52d`.
2. Recover the tetrahedron's radius squared `3/8` from an exact edge Gram
   matrix and derive the relation between T and tau. Check both causal
   domains separately. The common change of variables is invertible.
3. Rewrite the inherited action as `S_grav=b*T*g(w)`. Prove equality of the
   angle, boost and area primitives with the published continuous-time
   expression (44), with counts ne=720, ntetra=600. Branch signs are fixed
   by positive roots and the static anchor, not by numerical fitting.
4. Differentiate the finite midpoint action at fixed delta and b. Keep the
   two dust terms separate:

   ```text
   S_vertex=b*T*g(w)-8*pi*M*T*r(w),
   S_central=b*T*g(w)-8*pi*M*T.
   ```

   Verify the T and delta derivatives, including every chain-rule term.
   Compare the central gravitational constraint with published equation
   (62). Do not equate rest mass with normal-frame energy by definition.
5. Test the static equality and the first nonzero term of
   `S_vertex-S_central` at small w, through w^4. Test scale covariance and
   time reflection. Changing the dust term must be reported as changing
   the dynamics, not as reparametrizing time.
6. Derive the central constraint's monotonicity analytically on `0<=z<8`:
   prove the angle range, derivative signs and endpoints. If it supplies
   a bound on b for fixed M, state the corresponding endpoint bound using
   L0,L1>0. A midpoint bound is not an exact continuum trajectory or a
   selected finite tick. Do not count or solve any central finite roots.
7. Take the continuous-time limit of the same finite expression and extract
   the two gravitational coefficients at small w. Compare with equations
   (46)--(47); using the equal-volume radius a=kappa*l, Table 3 prints
   1.020 and 1.027. Require rounding to those values at three decimals.
   Recovering these published coefficients is CONTROL, not novelty.

## Controls and numerical budget

Exact identities carry the claims; numerical values are implementation
controls. Use mpmath at 80 and 120 digits, with exact rational input, and
relative/absolute combined tolerance `1e-60` for direct-expression checks.
Freeze `(L0,L1,tau,M)` controls:

```text
(1,1,1/4,2), (1,5/4,1/3,2), (2,3/2,1/2,3).
```

Check both endpoint derivatives and the lapse derivative of the literal
untransformed action, not only the simplified formula. Deliberately omit
the time/length chain-rule term, swap the vertex and central dust
derivatives, and flip the Minkowski sign: these must fail at the nonstatic
controls while static equivalence survives. Test a central velocity w=2
which is causally permitted for central dust but not for vertex dust.

No existing branch-B root is recalculated or changed. The previous
correspondence no-go remains in force. No new observed cosmological value
or particle target is inspected. Exact mathematical coefficients and the
disclosed paper controls are the only targets.

## Acceptance and interpretation ceilings

- DERIVED CONDITIONAL if both actions and all matter derivatives have the
  stated dictionary on their declared domains and independent replication
  corroborates the result.
- OPEN if any exact identity, domain control or independent route disagrees.
- STRUCTURAL for attributing the branch-B failure to this distinction:
  algebra alone cannot isolate a unique causal explanation among matter
  placement, coarse discretization, incoming data and branch choice.
- No claim that central dust is more fundamental, uniquely selected,
  or automatically gives a valid finite-step GR cosmology.
- No identification with the Barrett truncated-equation branches.
- No derived local gravitational wave, physical tick, c, G or Planck scale.

A separately preregistered adversarial route must use explicit Minkowski
worldlines and their particle four-momenta, plus the published constraint
as an independent starting object. It must not merely rerun the primary
change-of-variables calculation.
