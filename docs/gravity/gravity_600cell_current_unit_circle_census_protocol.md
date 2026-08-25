# Preregistered protocol: unit-circle exclusion census of the current full QEP

Date: 2026-08-25

Prior-art gate commits: `8d46ce9`, framing correction `90cc2cc`.

This protocol is committed before evaluating the current polynomial on
`|z|=1`.  The previous companion-root labels are disclosed inputs and are not
acceptance evidence.  The primary question is contour nonsingularity, not
closeness of displayed root moduli to one.

## Frozen provenance

| input | SHA-256 |
|---|---|
| `gravity_600cell_current_unit_circle_census_prior_art.md` | `4fe6e577f4c889cfbe384cbb55b2b1e2d0aa3f44a1f16ce125502e9644362e6b` |
| `gravity_600cell_finite_height_jacobi.json` | `3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036` |
| `gravity_600cell_finite_height_jacobi.npz` | `64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a` |
| `verify_gravity_600cell_finite_height_jacobi.py` | `c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290` |
| `gravity_600cell_current_intrinsic_curvature_carrier.json` | `4b16e97efbd1cb5acfbe19ed838e6c9d1173cd2b1c8fc0995286364d2c79326b` |
| `verify_gravity_600cell_current_intrinsic_curvature_carrier.py` | `cefe048d0aca8ae2538d85eb0b54f3dfa8ece1a722e467dea511d93beb5534c0` |
| `gravity_600cell_current_full_qep_replication.json` | `2008d88e6aab510cf9c60aeddefd298340ca392b3651851b64fbf4adf1fb448d` |
| `verify_gravity_600cell_current_full_qep_replication.py` | `a40de54d9b312a191b87125b0e761af38e7587d380adb406c4de21529073a2e8` |
| disclosed `gravity_600cell_finite_height_shape_recurrence.json` | `4fe7467fef4674e7ce78e05fa2fc82287a1dcbbbcf89b1aaade821bd2f410ae5` |
| disclosed `verify_gravity_600cell_finite_height_shape_recurrence.py` | `b993895109eab3161dced9a76422c5cd944ebb1b2b520ce0d1d0b4751a80f396` |
| `verify_gravity_global_regge_orbits.py` | `ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf` |
| `verify_gravity_600cell_dust_full_boundary_tangent.py` | `c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571` |
| `commons/cell600.py` | `840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7` |

The verifier must reject any hash mismatch, a nonunique registry entry, a
duplicate registry name, or an upstream outcome different from the committed
accepted outcomes.

## 1. Exact carrier and polynomial

Independently reconstruct the seven minimal binary-tetrahedral bases and the
unique trivial sector.  Use the same fixed difference coordinates as the
accepted full-QEP replication:

```text
direct quotient dimensions  [90,60,60,60,30,30,29],
direct total                 359,
irrep-weighted total         719.
```

For each of the four schedule pairs and seven sectors load only the central
`K12` `Gamma,Omega` matrices and their already-certified complete errors.
Form

```text
A2 = I + Gamma,
A1 = -2 I + Omega,
A0 = I - Gamma,
Q(z) = A2 z^2 + A1 z + A0.
```

Propagate the source errors through the left/right quotient maps exactly as
in the accepted direct-polynomial replication, including the dimension-scaled
binary64 floor.  The scale leakage must remain zero-consistent.  There are
exactly `28` cells, `2872` direct roots and `5752` irrep-weighted roots.

## 2. Adaptive whole-circle certificate

The decisive calculation never declares a root unit-modulus from an
eigenvalue tolerance.  It tries to prove instead that `Q(z)` is nonsingular
for every `|z|=1`.

Partition `[0,2*pi]` initially into `256` closed angular intervals.  For an
interval centered at `theta_0` with half-width `h`, compute

```text
s = sigma_min(Q(exp(i theta_0))),
arc = 2 sin(h) ||A2||_2 + 2 sin(h/2) ||A1||_2,
coefficient = epsilon_A2 + epsilon_A1 + epsilon_A0,
roundoff = 4000 eps_machine n
           max(1, ||A2||_2 + ||A1||_2 + ||A0||_2),
lower = s - arc - coefficient - roundoff.
```

The arc term follows directly from

```text
|exp(2 i theta)-exp(2 i theta_0)| <= 2 sin(h),
|exp(  i theta)-exp(  i theta_0)| <= 2 sin(h/2).
```

If `lower>0`, Weyl's singular-value bound certifies the entire interval
nonsingular.  Otherwise bisect it deterministically, left child before right
child.  Stop an unresolved branch only when either:

```text
depth = 36,
```

or its arc term is already below the sum of coefficient and roundoff errors.
Record every surviving open interval, merge only exactly adjacent siblings,
and record the number of SVD evaluations.  There is no target-dependent grid
increase and no deletion of an open arc.

A cell is `CIRCLE_NONSINGULAR_CERTIFIED` only when every initial interval is
certified.  Any surviving interval gives `CIRCLE_OPEN`, not evidence that a
root exists on the circle.

## 3. Root counts when the contour is certified

Only for a certified nonsingular contour, count roots strictly inside the
unit disk by four generalized-pencil constructions:

1. direct homogeneous QZ;
2. coefficient-balanced QZ;
3. the reversed polynomial followed by reciprocal roots;
4. a fixed unitary similarity with phases `exp(i(j+1)/37)`.

All roots must be finite, all four counts must agree, the smallest generalized
`beta` must exceed the inherited numerical floor, and the maximum direct
polynomial relative residual must be below `1e-10`.

Independently compute the argument-principle winding of `det Q(exp(i theta))`
on uniform grids `2^12,2^13,...,2^18`.  Accept the first adjacent grid pair
for which:

```text
both winding values are within 1e-6 of the same integer,
both equal the four-way QZ count,
maximum wrapped phase step < pi/2.
```

If no pair passes, the count is `COUNT_OPEN` even though circle
nonsingularity may remain certified.  Multiplying all three coefficients by
exactly `7` must leave the counts and the contour separation ratio unchanged
within the propagated binary floor.

For a `CIRCLE_OPEN` cell, QZ roots may be printed only as diagnostics used to
associate candidate angles with open arcs.  No inside/outside or exact-unit
count is certified for those candidate roots.

## 4. Schedule and enumeration controls

For each of the seven sectors compare the four schedule-pair labels and, when
available, their inside/outside counts.  A physical conclusion requiring all
schedule choices is unavailable if any label or certified count differs.

Repeat the complete logical aggregation with reversed pair and sector order.
The multiset of records and the final outcome must be identical.  This tests
enumeration dependence without rerunning the SVDs.

The artifact must report:

- `N=28` and all `28` records;
- certified/open cell counts;
- direct and irrep-weighted inside/outside totals only when all required
  counts are certified;
- the complete open-arc ledger otherwise;
- minimum positive contour lower bound;
- maximum QEP residual and minimum generalized `beta`;
- schedule disagreements;
- disclosed earlier counts, separately labelled and never merged with the
  new census.

## 5. Curvature implication, without a redundant calculation

Verify from the frozen intrinsic-curvature artifact that

```text
rank(F)=719, kernel(F)=span{global scale},
```

and from the quotient construction that scale is removed.  Then record the
logical consequence

```text
every nonzero quotient root vector has nonzero intrinsic-deficit response.
```

Do not recompute `F q` root by root.  This statement does not classify a root
as tensor, Weyl or physical.

## 6. Synthetic controls

Apply the identical adaptive contour and counting code to:

1. `Q(z)=z^2-z+1`: the contour must remain open near its two exact unit roots;
   certifying it empty is a fatal false positive.
2. `Q(z)=z^2-3z+1`: the contour must be certified nonsingular with one root
   inside and one outside.
3. `Q(z)=z^2-(2+10^-4)z+1` with coefficient error `10^-12`: the two real
   nonunit roots must be resolved by the contour and count controls.
4. `Q(z)=z^2-(2+10^-14)z+1` with coefficient error `10^-12`: the overlap with
   the unit threshold must remain open.
5. Replace `A1` in control 2 by `-A1`: the resulting changed root count or
   phase ledger must be detected, preventing a silent recurrence-sign error.

## 7. Frozen outcome hierarchy

Apply the first matching outcome:

1. `CURRENT_QEP_UNIT_CIRCLE_CONTROL_FAILED` if provenance, carrier, quotient,
   scale leakage, synthetic controls, finite arithmetic or enumeration
   controls fail.
2. `CURRENT_QEP_UNIT_CIRCLE_SCHEDULE_DEPENDENT` if mandatory schedule labels
   or certified counts disagree.
3. `CURRENT_QEP_UNIT_CIRCLE_CERTIFIED_EMPTY` if all `28/28` contours are
   nonsingular-certified and all `28/28` counts pass.
4. `CURRENT_QEP_UNIT_CIRCLE_EMPTY_COUNT_OPEN` if all contours are certified
   empty but at least one inside/outside count remains open.
5. `CURRENT_QEP_UNIT_CIRCLE_PARTIAL_OR_OPEN` for every mixture containing at
   least one unresolved contour.

Outcome 3 is a **DERIVED COMPUTATIONAL BOUNDED NO-GO** only for exact
unit-modulus roots of the frozen raw quotient recurrence.  Outcome 4 proves
absence on the circle but leaves the inside/outside census open.  Outcome 5
is an honest numerical open result; it does not prove that a unit root exists.

No positive exact-unit outcome is licensed by this protocol because it does
not include an algebraic involution plus isolated ball-root proof.  If an open
arc survives, that proof must be preregistered as a localized follow-up.

## Interpretation and acceptance firewall

Even outcome 3 does not refute cosmological gravitational waves.  Raw tensor
amplitudes on an expanding background can be damped, and the corresponding
canonical rescaling has not been derived for this lattice carrier.  The
licensed statement is only:

```text
the frozen current raw-q recurrence has no exactly undamped periodic root.
```

No outcome derives or refutes a spatial wavenumber, `omega(k)`, two physical
polarizations, a limiting speed, a Lyapunov exponent, a ghost, an absolute
tick, `G`, Planck units or particle physics.

Before consolidation, any certified-empty result must receive a mechanically
different adversarial replication, preferably through a Cayley transform of
the unit circle or a ball-arithmetic determinant/winding construction that
does not reuse the singular-value interval cover.  Repeating this verifier is
reproducibility, not independent replication.

Only the new targeted verifier is to be run.  No full-suite run is part of
this protocol.
