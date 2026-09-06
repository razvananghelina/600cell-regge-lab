# Frozen protocol: free-particle crossing points, not geometry momenta

Date: 2026-09-06. Prior-art gate: `c043bf3`.

## Hypotheses and target disclosure

All hypotheses and exclusions in the prior-art note apply. Fix the
tetrahedron with vertices (1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1), each
divided by 2 sqrt(2). It has unit edges and squared circumradius 3/8.
Glue successive cell interiors in future-oriented Minkowski coordinates
with metric (-,+,+,+); the common tetrahedron is at t=T0.

This is an audit of the proper-time action at fixed geometry. The old
canonical Regge momenta are not particle momenta. The regular-interior
prediction and possible vertex-cone exception were disclosed before this
protocol. No root selection or physical target is blind.

## Primary derivation

With X0=L0*u, X2=L2*u and variable crossing point y, differentiate

```text
S(y)=-m*[sqrt(T0^2-|y-X0|^2)+sqrt(T1^2-|X2-y|^2)].
```

1. Derive its full gradient and Hessian; prove strict convexity on the
   convex timelike domain. Verify the matrix expression exactly.
2. At y=L1*u derive the residual and prove that, for m>0 and strictly
   interior u, it vanishes exactly when u=0 or w0=w1. Use monotonicity of
   w/sqrt(1-|u|^2*w^2) on the declared timelike interval.
3. At vertex u=v_a, derive the derivative along every cone generator
   v_b-v_a. Establish the conditional criterion for a minimum over the
   shared tetrahedron. The proof must cover the entire cone, not a sampled
   direction. State why this is not a theorem about all singular paths.
4. Check nonstatic equal-velocity and central controls. Reject the claim
   that every noncentral path fails and the claim that any nonzero formal
   gradient refutes a vertex path. Check that a decelerating vertex path
   has a proper-time-increasing inward variation.

Exact controls: L0=1, L1=5/4, T0=T1=1/2, m=1, and
L2=7/4 (increasing velocity), 11/8 (decreasing velocity), 3/2 (equal
velocity), 1 (turnaround). Use u=0, v_0/2 and v_0. Derive admissible
neighborhoods; do not extend the interior test to the vertex by continuity.
Test consistent spatial relabeling and reversal of the entire two-step
history, not just a change of sign on one segment.

## Existing data: no new root solve

Read `gravity_600cell_finite_height_composition.json`, SHA-256
`d4e36141863bd2ae515b96eeeff4f50eb087016cca8cfb6f4b1e3355d6fba447`.
Use ALL its positive-height physical second roots for v=1.5 and v=3.0;
the third incoming state has none. Report the count actually read.

For each, transform the frozen slopes using

```text
w=q/sqrt(1+3*q^2/8).
```

Report the interior noncentral mismatch and the vertex-cone verdict
separately. Evaluate at 80 and 120 decimal digits. Comparison tolerance
1e-45 accommodates the 60-digit stored input; it is not a root enclosure
or a fresh proof that those geometries solve the Regge equations. No root
finding, integration, new matter model or alteration of the input artifact.

## Acceptance and independent corroboration

Output `gravity_600cell_particle_junction.json`; register the verifier
before executing it. Preserve an unexpected failure before diagnosis.

The result is provisional until a separate protocol and mechanically
different calculation checks the geometric gluing and the decisive
one-sided claim. That check must not import the primary source or use
its gradient as its decisive test. An unfolded straight-line/proper-time
comparison is available. A negative result closes only the explicitly
tested class. A pass does not certify a complete Einstein--dust solution.

Run only this mission and affected map/layout/registration guards. No full
suite, no PDF, no heavy paused P-WAVES census. The objective of real local
physics remains open regardless of this control's outcome.
