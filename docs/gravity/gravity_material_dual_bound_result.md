# Material objective bounds on the two frozen failed geometries

Date: 2026-09-09. Status: DERIVED, fixed-input exact-rational and outward
interval certificate, independently corroborated. Not new physics.

## Outcome

The saved material currents are globally close in OBJECTIVE VALUE to the
unique causal minimum at their respective fixed metrics. The largest
possible further decrease of the matter action, relative to its current
absolute value, is bounded above by:

| Frozen direct endpoint | Maximum possible relative decrease |
|---|---:|
| forward, iteration 24 | **less than 0.016522%** |
| reverse, iteration 24 | **less than 0.000073820%** |

These are upper bounds on improvement, not measured distances to the
minimizing current or claims that this much improvement is attained.
Neither minimizer was computed. Whether it has zero-current cells remains
OPEN. Neither endpoint is a coupled solution; the earlier **0/2 histories
found** verdict remains unchanged.

The primary passes **24/24** in **5.226 s**; the mechanically different
audit passes **27/27** in **2.738 s**. No primal current or geometry was
changed. No nonlinear solver, old science verifier or full suite ran.

## Full hypotheses and exact-input semantics

The carrier is the existing intrinsic sd(K0) 600-cell in the full H4
reflection sector, both opposite staircase orders, with 24 spatial
children and 96 four-simplices per representative chamber. The metric is
fixed, Lorentzian and nondegenerate, with positive definite reference-time
spatial sections; reference t is affine from 0 to 1 and dt is positive on
the future causal cone. Currents are the SAME closed RT0 vector densities,
with matching normal traces and the reflection-derived zero lateral wall
traces. Every incoming child mass is individually fixed to 1/24, not only
their total. All 85 internal and 23 outgoing redistribution variables are
retained. The potential/irrotational matter action and its normalization
are unchanged. This is not general vortical dust or a newly selected fluid.

The TWO input states are exactly the final iteration-24 states of the
original 60-digit direct preparation, not later loaded-continuation nodes.
All stored decimals are interpreted as exact rationals: free squared
lengths are exp(saved log q), old lengths are the stored reference lengths
squared times exp(2a), and saved current coordinates are rational. Thus
the metric is an explicitly defined real-valued metric enclosed by interval
arithmetic, NOT a box claimed to contain an unknown exact gravitational
root. The full original Regge branch/angle audit is reused, not rerun;
the present proof separately certifies every metric/current cone hypothesis
it actually uses. All 192 saved cell currents are strictly future timelike,
so the accepted global-minimum theorem's strict-feasibility hypothesis is
nonvacuously satisfied at these two metrics.

The closed causal domain, including zero, remains a mathematical
relaxation. It is not permission to accept empty cells in the original
physical boundary-value problem.

## What the certificate proves

With geometry held fixed, remove the common factor 8*pi and write

    f(j) = S_m/(8*pi) = -sum V_c rho_c,
    rho_c = sqrt(-j_c^T G_c j_c),
    j_c = 6 e_t + B_c y,  y in R^108.

A covector field p is a valid bound certificate if

    sum V_c B_c^T p_c = 0,
    -p_c^T G_c^-1 p_c >= 1,
    p_c is positive on the chosen future cone.

For any feasible future causal current, reverse Lorentzian
Cauchy-Schwarz gives p_c.j_c >= rho_c. The exact annihilator condition
removes ALL 108 y-dependencies after summing. Therefore

    d(p) = -sum 6 V_c p_c,t <= min f <= f(j_saved).

No strong-duality assumption, optimizer convergence or local-gradient
threshold enters this bound. The same relative bound applies to S_m
because its prefactor 8*pi is positive and common.

Rounded display values only (the artifact stores exact bound endpoints):

| Order | Dual lower bound d(p) | Saved f(j) | Enclosing gap |
|---|---:|---:|---:|
| forward | -0.001000216634 | -0.001000051413 | 1.652207549e-7 |
| reverse | -0.001000015725 | -0.001000014987 | 7.382072447e-10 |

The certificate was constructed by the preregistered rational projection
of the saved current's unit covector into the annihilator, then ONE
explicit common dt shift. It was not optimized. Its coefficients serve
only to prove an inequality; they are not a fitted physical operator,
current, parameter or law. Both orders were mandatory, with no gap-size
success threshold or choice of the more favorable one after inspection.

## Independent attack

The primary uses the accepted omitted-vertex RT0 reconstruction, a
reference-simplex Gram metric, inverse-metric cone inequalities and
100-digit outward intervals. Its first artifact was committed BEFORE the
independent source was bound.

The audit imports neither the primary nor its reconstruction helpers:

1. It integrates the current three-form on four facets using signed 3x3
   minors, solves for the four-vector and checks the fifth facet. All
   saved currents, incoming/wall conditions and all 108 annihilator
   equations match exactly.
2. It solves the ten edge-length equations for the ten metric entries,
   rather than conjugating a vertex Gram matrix.
3. At 140 interval digits it checks G+p p^T positive definite by LDL
   elimination and the correct pairing sign. It does not evaluate the
   inverse-metric norm, projection or common-shift formula. Positive
   definiteness is equivalent to strict steepness here by the determinant
   lemma and the positive spatial block.
4. Every independently computed norm and objective enclosure lies inside
   its committed primary enclosure. The rational dual sums agree exactly.

Flat exact equality is calibrated first. Reversed sign, insufficient dual
norm and a steep but nonannihilating covector are rejected. A rational
nonorthogonal coordinate change preserves the control. Negating every
target covector fails orientation in all cells; single-coordinate
certificate tampering fails an exact annihilator equation in both orders.
There was no discrepancy or corrective rerun.

## What this does NOT establish

- Small objective gap does not imply small current-coordinate error:
  the prior strict-convexity theorem gives no uniform quantitative
  coercivity bound on this whole domain.
- It does not exclude a zero cell at the unique causal minimizer. Strict
  dual norm alone would force a dry cell only with EXACT complementary
  optimality; these deliberately shifted certificates have positive gaps.
- It does not prove that the remaining obstruction is purely geometric.
  A small change of material action need not imply small mixed derivatives
  or small changes in the gravitational equations.
- No coupled stationary slab, new canonical history, wave dispersion,
  limiting speed, Newton constant or physical clock is obtained.
- This is not an external novelty claim. The bounding principles are known.

## Literature gate and post-result check

KNOWN: the local covector inequality is exactly the steepness/reverse
Cauchy-Schwarz condition in [Minguzzi, Theorems 1.2 and 1.23](https://link.springer.com/article/10.1007/s41114-019-0019-x).
Weak dual lower bounds are standard; see [Boyd's lower-bound derivation](https://see.stanford.edu/materials/lsocoee364a/transcripts/ConvexOptimizationI-Lecture08.html).
[Headrick--Hubeny, section 2.2.1](https://arxiv.org/pdf/1710.09516)
is a related primary account of weak duality; their equation (4.10) is a
different Lorentzian flow problem, not an identification of our dust model.

Post-result queries included `Lorentzian steep covector Raviart Thomas
duality gap dust proper time finite element flux`, `Lorentzian G positive
definite steep`, and `dust Raviart duality`. They also led to
[Minguzzi (2023), introduction and steep temporal functions](https://link.springer.com/article/10.1007/s11005-023-01692-w),
which reinforces the established status of the geometric inequality, not
a new dynamical interpretation. Search nonmatches are not evidence that
the present application is externally novel. External novelty stays OPEN.

## Status ledger and provenance

| Item | Status |
|---|---|
| Fixed-geometry unique causal minimizer | DERIVED previously, under full hypotheses |
| Strict feasibility at both frozen final metrics | DERIVED by current interval audit |
| Global matter objective enclosures above | DERIVED, independently corroborated |
| Exact minimizer / absence of zero-current cells | OPEN |
| Same boundary target's geometric critical point | OPEN; both old bounded methods remain 0/2 |
| New physical dynamics or externally novel law | NOT established |

Commit ordering:

- `1c6359a`: primary protocol/source/registration BEFORE computation.
- `1f6f3ae`: first primary 24/24 artifact preserved.
- `1fa7ffa`: independent protocol/source/registration AFTER preservation.
- `3097f52`: first independent 27/27 artifact preserved.

Primary artifact SHA256:
`d7ed98e91a63cbabf24449ff58c9d112acadba71b73bf515252be795bf0e4691`.
Independent artifact SHA256:
`4aeeb82db7cd62e4b1d228b7f24be1106fd61c1a58ff0dfef15e77690a10a9c1`.
Each artifact records its executed source, protocol and frozen input hashes.

Next: close the actual material support/stationarity question on these
SAME two metrics, using a justified quantitative error bound or a validated
material-only existence test. Do not replace it with more certificate
precision, new favorable geometries or a third coupled root search.
Even a positive material-existence result would leave the 115 geometric
critical-point equations and physical correspondence unsolved.
