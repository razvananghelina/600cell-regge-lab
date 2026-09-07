# Fine static-product 4D action and boundary audit: prospective protocol

Date: 2026-09-07. Starting state `05c6105`.

## Repository and primary-literature gate

The preceding fine initial solve (`54bcfb3`, primary `ef2a7e4`, independent
`6f2ed7c`) solves endpoint-half SPATIAL constraints, not all 4D equations.
The map identifies its direct full-action check as the next open data gate
under P-WAVES. Existing K0 static mass and boundary-cotangent results are
reusable formulas, not certificates on this finer, differently shaped
carrier. No old root, Hessian, wave census or initial solve is rerun.

**KNOWN:** [Hartle--Sorkin](https://web.physics.ucsb.edu/~quniverse/papers/boundary_terms_regge84-wSorkin.pdf),
(8), (12)--(14), supplies Schlaefli cancellation, the fixed-boundary action
and additivity; that paper presents its detailed derivation in Euclidean
signature. [Borissova--Dittrich](https://arxiv.org/pdf/2303.07367), section II
and appendix A4--A6, supplies the complex Lorentzian angles/action and
Schlaefli identity used by the already frozen repository primitives.
[Barrett et al.](https://arxiv.org/pdf/gr-qc/9411008), sections 2 and 6,
distinguishes internal/constraint-type equations from equations spanning
three slices; its restricted dust paths are not a general free-fall proof.
**CONTROL:** product-hinge Heron derivatives and old K0 identities.
**OPEN:** all internal and boundary equations on the new fine metric.
No claim of new continuum theory or external mathematical novelty.

## Complete carrier, action, inputs and fixed boundaries

- Spatial Kfine=sd(K0), K0=sd(K600), with the actual reference face poset;
  f=(62880,408480,691200,345600). Fifteen nonempty old-rank subsets label
  vertex orbits, 50 nested pairs label edges, and 24 complete chains label
  child tetrahedra per old chamber. H4 acts transitively on every labelled
  spatial flag type. The same labels on two time layers define the product.
- Read the committed 80/120-digit fine initial candidates, without solving
  or changing them. M=1 is supplied. The per-vertex masses are the frozen
  reference-material P1 weights, not re-uniformized physical densities.
- For each child tetrahedron use each of TWO fixed schedules: increasing
  barycentric cardinality and its reverse. Triangulate its product prism
  into four 4-simplices. These are two numerical schedules, not a census of
  all 24 cardinality permutations or arbitrary staircase choices.
- The two supplied durations are tau=1/1000 and tau=1/2000 in reference
  units. They are resolution controls, not selected ticks. Form
  q_old=q_new=l^2, q_cross=l^2-tau^2, rho_S=tau^2 with signed vertical
  interval -rho_S. Keep all 100 old/new boundary edge-type coordinates
  fixed for the internal-stationarity test. Independently vary each of the
  50 cross and 15 vertical coordinates when evaluating derivatives.
- The unchanged action convention is
  S=-i*sum_h N_h A_h*(c_h+sum_sigma theta_sigma,h)
    -8*pi*sum_S N_S*m_S*sqrt(rho_S),
  where c_h is pi for the two temporal boundaries and 2*pi for bulk hinges.
  Do not replace it with the restricted spatial potential. Retain all
  complex angle branches, all boundary terms and every edge equation.
- This source action has graph-vertex proper lengths. The earlier P1
  material interpretation specifies the weights, not equivalence to a
  freely varying dust current. This audit does NOT vary particle paths or
  establish free fall, nor does it solve the spatial-edge equations at a
  junction between two slabs.

## Exact finite incidence, no huge global mesh

Generate all 96 local 4-simplices from the 24 spatial child chains. For
each face type, the largest spatial subset T fixes its global population
N_T. Every occurrence in one old chamber is repeated 14400 times globally;
divide by N_T for an individual face's incidence signature. Record the
complete simplex and triangular-hinge signatures, not just a total count.

Why this is legitimate: a face of a given subset chain has identical
rank-labelled extensions inside each incident old chamber; H4 transitivity
maps the complete star, including the fixed schedule. A type aggregate
therefore does not hide distinct local gradients. Check integral signature
multiplicities, agreement of all local and weighted incidence sums, and
tetrahedral face degree one on temporal boundaries / two internally.
The product counts must agree with
f_k(Kfine x I)=(k+2)*f_k(Kfine)+k*f_(k-1)(Kfine), with absent ranks zero.
All 165 edge types (100 boundary, 65 internal) must occur. No assertion is
based on a guessed count of unrepresented equations.

## Frozen numerical tests

At both 80 and 120 decimal digits, for both durations and both schedules:

1. require every 4-simplex Gram matrix to have signature (3,1), all signed
   face volume squares nonzero, and all cross coordinates positive;
2. evaluate every complex dihedral and triangular curvature with the
   original hash-frozen primitives; require angle identity and real
   curvature residuals below 1e-50 / 1e-90 respectively;
3. assemble the actual complete action and all 165 log-coordinate
   derivatives through Schlaefli cancellation; output every derivative;
4. test every internal derivative and the action against zero with those
   gates, and report per-orbit and per-edge residuals (normalizing by tau
   and the corresponding source/edge scale where used);
5. compare all 15 vertical derivatives with tau*(K_S-8*pi*M_S)/2 using the
   spatial data only as an independent comparator, not as the evaluator;
6. retain all 100 boundary derivatives; compare increasing/reversed
   schedules. Form the seam gradient G_new+G_old of two identical copies.
   A nonzero seam is NOT a failure of fixed-boundary internal stationarity,
   and is NOT evidence of expansion or a selected successor;
7. a fixed total-mass-preserving transfer of 1/10000 between singleton
   types {0} and {1} must break the local vertical equations. Do not solve
   for the changed mass or select it afterward.

Before the new evaluations, calibrate signed Heron area and log derivatives
on a right timelike triangle (spatial side 3/10, duration 1/100). At
80 digits, increasing schedule and tau=1/1000, compare the full action's
analytic directional derivative with Richardson differences at h=1e-10,
h/2, gate 1e-25. The direction gives every existing coordinate the fixed
nonzero coefficient (-1)^j/(j+1) in lexicographic variable order. This is
a control of the derivative assembly, not proof from a single direction.
Keep these checks even if the action happens to vanish at the base point.

No new root, Hessian, automatic refinement tower, source fitting, old
scientific rerun, full suite, PDF or external push.

## Mechanically different adversary and interpretation

Register and commit each source before its execution, and preserve every
primary output or failure before diagnosis/comparison. The adversary imports
no primary incidence or action function. Generate prism simplices instead
as maximal paths in the product of the rank chain with {0<1}; independently
rebuild global incidence and compare complete signatures.

Use Cartesian spatial tetrahedra and parallel time extrusion. In this
product, true curvature sheets are spatial edges times the interval; their
two timelike triangles carry the spatial deficit. Artificial internal
triangles and temporal-boundary extrinsic hinges have zero curvature.
Check that classification against every primary 4D hinge, not just totals.
Symbolically differentiate the timelike Heron polynomial before imposing
the product identities to obtain every vertical, cross and boundary
derivative. Compare with every saved 4D derivative at 80/120 digits; gates
1e-45 / 1e-85 normalized as above. Include an erroneous factor-two gradient
as a negative control, and verify time reversal exchanges the boundaries.

If the two routes agree, the allowed claim is DERIVED NUMERICAL
fixed-boundary internal 4D stationarity on this candidate and tested
schedules/durations. Analytic product identities may have a wider stated
scope but must not be confused with a numerical all-schedule census.
Zero action alone does not prove stationarity. Positive internal results
do not prove the boundary momenta are continuum extrinsic curvature, that
two copies glue on shell, or that dust is freely falling. A nonzero seam
closes identical-copy repetition only, not dynamical evolution. P-WAVES
remains OPEN until physical background, source and observable gates hold.
