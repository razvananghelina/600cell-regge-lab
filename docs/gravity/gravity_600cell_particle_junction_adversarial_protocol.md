# Independent protocol: unfolded paths and proper-time inequalities

Date: 2026-09-06. Primary protocol: `41665ba`; primary source: `543634a`.

## Independence and hypotheses

Retain the primary protocol's fixed geometry, future time orientation,
timelike segment domain and cell-confined path class. Do not import the
primary verifier, its symbolic gradient or Hessian. Construct explicit
four-vector endpoints and compute Minkowski intervals instead.

Primary outcome is already known: the vertex-cone condition differs from
regular stationarity. This audit is adversarial corroboration, not blind
rediscovery. No root solving or expansion of the physical claim is allowed.

## Decisive alternative route

1. Unfold the two frusta through their common spacelike tetrahedron. Its
   face isometry and future unit normal fix the local gluing. Verify this
   using an independent rational boost of the outgoing coordinates and
   metric-sign reversal with consistent proper-time convention.
2. Reconstruct the straight crossing point from the weighted endpoints,
   y_star=(T1*X0+T0*X2)/(T0+T1). Check the reverse-triangle equality for
   that path, without particle-action differentiation. The comoving point
   equals y_star at the center or at equal unfolded velocity. If the point
   is interior but differs, a sufficiently small move toward y_star stays
   inside the tetrahedron and increases proper time.
3. For a vertex, encode every crossing displacement as
   d=sum_{b!=a} alpha_b*(v_b-v_a), alpha_b>=0, sum alpha_b<=L1.
   Reconstruct both interval squares from four-vectors. Use the exact
   identity

   ```text
   sqrt(a+x)-sqrt(a)-x/(2*sqrt(a))
       = -x^2/[2*sqrt(a)*(sqrt(a+x)+sqrt(a))^2]
   ```

   for a>0, a+x>0, to bound the proper-time sum on the entire admissible
   cone. No numerical minimizer or sampled cone substitutes for this
   bound. Test whether the sign reverses when acceleration reverses.

## Frozen controls and inherited examples

Reuse the four exact geometries in the primary protocol but measure
durations, not its gradient. At u=0, v_0/2 and v_0:

- verify the timelike domain and all barycentric containment conditions;
- compare the comoving point with a displacement of size eta=1/1000
  toward the center or toward the unfolded straight point, as applicable;
- increasing vertex velocity must not be mislabeled a regular stationary
  interior point, and the equal nonstatic case must not be rejected;
- use a rational Lorentz boost with cosh=5/3 and sinh=4/3 in the time/x
  plane, and its exact inverse, as a convention attack.

Read the same immutable composition artifact and all four positive-height
physical second roots. Recover L0=1, L1, L2=L1*scale_ratio,
tau0=h1, tau1=L1*h2 and then T_i from Minkowski geometry. Compare a vertex
crossing displaced inward by eta*L1*v_0, eta=1e-8. Also compare the
strictly interior u=v_0/2 point with an eta-fraction displacement toward
y_star. Test barycentric containment and timelikeness before comparing
durations. Execute at 90 and 140 decimal digits, tolerance 1e-40 for
identities involving the stored 60-digit geometry; require nonzero
proper-time gaps to exceed this tolerance. No gap is a root certificate.

Only after these calculations read the primary JSON and compare the four
qualitative decisions. Any discrepancy remains OPEN; preserve the artifact
before diagnosis. Output a separately registered adversarial JSON. A pass
still does not establish all-path singular geodesics, self-force, matter
selection, or a Friedmann interpretation of branch B.
