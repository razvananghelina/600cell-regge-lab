# Prior-art and framing gate: unit-circle census of the current full QEP

Date: 2026-08-25

Status: **TARGET-DISCLOSED ADVERSARIAL FOLLOW-UP.**  A previous full-carrier
companion calculation already printed a coarse modulus census.  This mission
may sharpen or refute that census, but it is not a blind prediction.

## Exact object, carrier and complete hypotheses

The fixed input is the certified current-branch finite-height Jacobi equation
on the regular 600-cell edge carrier,

```text
(I-Gamma) q[j-1] + (-2I+Omega) q[j]
                     + (I+Gamma) q[j+1] = 0.
```

It was derived from the first two accepted positive-height branch-B slabs at
`v=3/2`, with conserved homogeneous total dust, zero cosmological constant,
the Lorentzian Regge boundary term, and the literal adjacent-slice edge
identification.  All four staircase-schedule pairs and all seven frozen
minimal binary-tetrahedral sectors are mandatory.

The global scale line is already proved invariant.  It is removed only by the
fixed difference-coordinate quotient certified in the full-QEP replication.
The resulting minimal dimensions are

```text
[90, 60, 60, 60, 30, 30, 29],
```

or `359` direct and `719` after irrep multiplicities.  In each of the `28`
mandatory cells the quadratic matrix polynomial is

```text
Q(z) = (I+Gamma) z^2 + (-2I+Omega) z + (I-Gamma).
```

There are therefore exactly `2872` direct roots and `5752` irrep-weighted
roots over the four schedule pairs.  No root, eigenvector, continuum harmonic,
spatial eigenvalue or desired count is used to select the quotient or the
polynomial.

The new question is deliberately narrow:

> Which roots can be certified strictly inside or strictly outside the unit
> circle, which roots can be certified exactly on it by an algebraic
> involution plus an isolated root enclosure, and which remain in a calibrated
> unresolved annulus?

This is a frozen local temporal question.  It is not yet a dispersion
relation.

## Repository gate and disclosed information

Searches used the aliases `unit circle`, `QEP modulus`, `quadratic
recurrence`, `local oscillatory root`, `symplectic root`, `reciprocal root`,
`finite-height Jacobi`, `lattice wave` and `dispersion`.

The repository already establishes:

1. **DERIVED COMPUTATIONAL:** the complete current `M,N,V,Gamma,Omega`
   recurrence exists in all `84` three-level cells and is schedule-robust.
2. **DERIVED:** the intrinsic raw-deficit response has rank `719` with only
   global scale in its kernel, and the intrinsic Regge Hessian has rank `720`.
3. **DERIVED BOUNDED NO-GO:** the intrinsic `H3` eigenspaces do not
   simultaneously diagonalize every mandatory current `Gamma/Omega` cell.
4. **DERIVED BOUNDED NO-GO:** every mandatory full-QEP cell has at least one
   root outside `|z|=23/20`; universal frozen strong nonexpansion is false.
5. **DISCLOSED STRUCTURAL:** the earlier standard-companion diagnostic, before
   the exact scale quotient, reported `2236 UNIT_CONSISTENT`, `572
   MODULUS_OPEN` and `72 EXPANDING_RESOLVED` direct roots.  Those labels used
   condition-number propagation and did not certify exact membership of the
   unit circle.

Consequently this mission has a disclosed target and a look-elsewhere count
of `N=28` cells.  It must use the direct quadratic polynomial rather than
re-advertise the earlier companion table.

## Framing attack: curvature does not add another filter here

Let `F` be the already-certified intrinsic deficit response on the spatial
edge carrier.  Its exact kernel is the global scale line.  Therefore the
induced map

```text
F_bar : E / span{scale} -> im(F)
```

is injective.  Every nonzero QEP root vector in the current quotient has a
nonzero intrinsic-curvature response as an immediate linear-algebraic
consequence.  Computing `F_bar q` separately for each root would add no
selection and no evidence.

This does **not** make every root a graviton.  Intrinsic deficit response does
not separate scalar, vector, tensor, Ricci, Weyl, matter-frozen or
discretization modes.  It only rules out the claim that a quotient root is
the removed global-scale direction or an intrinsic-curvature-null direction.

## Primary literature

### KNOWN

1. A regular discrete variational principle generates canonical/symplectic
   evolution.  Marsden and West give the general discrete Euler--Lagrange and
   Legendre-transform framework in [*Discrete mechanics and variational
   integrators*](https://doi.org/10.1017/S096249290100006X).
2. Dittrich and Hoehn derive action-generated canonical simplicial evolution
   and its pre/post-constraint structure in [*Canonical simplicial
   gravity*](https://arxiv.org/abs/1108.1974).  This licenses the current
   action-to-recurrence construction, not a wave interpretation of every
   recurrence root.
3. On a flat Regge background, Hoehn identifies gauge-invariant lattice
   gravitons with effective deficit-angle curvature variables after internal
   edges have been eliminated; see Sections 8--10 of [*Canonical linearized
   Regge Calculus: counting lattice gravitons with Pachner
   moves*](https://arxiv.org/abs/1411.5672).  The paper explicitly limits the
   construction to linearization around flat backgrounds.
4. Curved Regge solutions generically lose exact vertex-displacement gauge
   symmetry and acquire pseudo-constraints.  See Bahr and Dittrich,
   [*(Broken) Gauge Symmetries and Constraints in Regge
   Calculus*](https://arxiv.org/abs/0905.1670), and Dittrich and Hoehn,
   [*From covariant to canonical formulations of discrete
   gravity*](https://arxiv.org/abs/0912.1817).
5. A root `z=exp(i theta)` of a genuinely repeated constant-coefficient
   recurrence gives a bounded oscillatory solution and a dimensionless phase
   per step.  This elementary statement does not turn the present frozen
   recurrence on an evolving background into an infinite-time evolution.
6. Continuum tensor modes on an expanding FLRW background are not generally
   undamped in the raw metric amplitude.  The standard equation contains a
   Hubble-friction term, while a scale-factor-rescaled canonical variable has
   a different oscillator equation.  See Brandenberger, Feldman and Mukhanov,
   [*Classical and Quantum Theory of Perturbations in Inflationary Universe
   Models*](https://arxiv.org/abs/astro-ph/9307016).  Therefore unit modulus
   is not a necessary condition for a cosmological gravitational wave before
   the corresponding discrete canonical normalization has been derived.

### CONTROL

- The already-certified scalar polynomial `z^2-z+1` has the exact unit roots
  `exp(+/- i*pi/3)` and must be recognized by any exact-unit mechanism.
- The scalar polynomial `z^2-3z+1` has one root inside and one outside the
  unit circle and must be resolved as nonunit.
- A deliberately perturbed near-unit scalar polynomial must remain open when
  its coefficient ball overlaps the unit threshold; a tolerance must not
  manufacture exact equality.
- Direct, reversed and norm-balanced generalized pencils must agree on root
  counts and pairings.

### OPEN

- how many of the `2872/5752` roots can be resolved relative to `|z|=1`;
- whether the current coefficient identities provide an exact reciprocal or
  conjugate-reciprocal involution in every cell;
- whether any isolated roots can thereby be proved exactly unit-modulus;
- the phase distribution of any certified unit roots;
- external novelty of this exact census;
- any physical tensor classification, spatial wavenumber, polarization
  multiplicity, continuum stability or speed.

No located primary source computes this exact current 600-cell dust QEP.
Search failure is not proof of novelty; external novelty remains **OPEN**.

## Why numerical closeness is not equality

No finite floating-point tolerance can prove `|z|=1`.  A root may receive an
exact-unit label only if both conditions are met:

1. an exact coefficient identity maps every root to its reciprocal conjugate
   (or another explicitly derived unit-circle involution); and
2. certified, disjoint root enclosures show that a root and its image occupy
   the same unique enclosure.

Without both conditions the strongest licensed label is
`UNIT_ANNULUS_OPEN`, regardless of how many displayed digits of `|z|` equal
one.  This firewall is load-bearing because the earlier table contains many
near-unit roots.

## Interpretation ceiling

A certified exact-unit root would be a **DERIVED COMPUTATIONAL / STRUCTURAL
frozen oscillatory mode** under the complete hypotheses above.  It would not
be a graviton, a propagating tensor polarization, a long-time stable mode or
evidence for a limiting speed.

A complete absence of exact or unresolved unit roots would be a bounded
negative only for **undamped periodic solutions in the present raw quotient
coordinate of this one frozen coarse QEP**.  Because cosmological tensor
amplitudes can carry expansion friction, it would not by itself exclude
physical waves.  It also would not close a derived canonical rescaling,
later-slab nonautonomous products, refinement, a different on-shell
background or a perfect-action limit.

Only after a spatial operator and physical tensor/observable classification
are selected on the same carrier can a phase be paired with `k` to form
`omega(k)`.  The long-wavelength slope and polarization count remain separate
gates.
