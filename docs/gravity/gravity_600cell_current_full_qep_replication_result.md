# Current full quadratic-recurrence replication: universal strong nonexpansion is false

Date: 2026-08-24

## Verdict

**DERIVED BOUNDED NO-GO.**  On the fixed current branch-B first-two-slab
background, the complete noncommuting quadratic recurrence on the exact
global-scale quotient is not strongly nonexpanding.  A mechanically different
direct-polynomial replication resolves roots outside `|z|=23/20` in every one
of the `28/28` mandatory schedule/sector cells.

The registered verifier passes `12/12`.  The result refutes only universal
frozen local nonexpansion under the complete hypotheses below.  It does **not**
establish a physical instability, ghost, graviton, Lyapunov exponent,
dispersion relation or limiting speed.

## Complete hypotheses

The claim is conditional on all of the following:

1. the fixed regular 600-cell spatial carrier and the frozen zero-`Lambda`
   Lorentzian Regge-plus-conserved-dust action;
2. the accepted branch-B first and second finite-height slabs used by the
   current `M,N,V` Jacobi construction;
3. the four frozen staircase schedules `even_even`, `even_odd`, `odd_even`
   and `odd_odd`;
4. the seven complete minimal group sectors with irrep dimensions
   `(3,2,2,2,1,1,1)`;
5. the exact quotient by only the unique global-scale line, giving direct
   sector dimensions `(90,60,60,60,30,30,29)`, direct total `359` and
   irrep-weighted total `719`;
6. the direct quadratic matrix polynomial

   ```text
   Q(z) = (I + Gamma) z^2 + (-2 I + Omega) z + (I - Gamma);
   ```

7. the target-disclosed, preregistered strong-expansion radius
   `r*=23/20=1.15`;
8. the inherited interval/error bounds from the certified Jacobi archive and
   the frozen contour, generalized-Schur, winding, residual and scaling
   classifiers;
9. no `H3` eigenvector selection, companion inversion of `I+Gamma`, spatial
   frequency, tensor/polarization label, continuum harmonic, fitted graph
   weight, measured speed, Planck scale or particle input.

Changing the background, retaining the global scale, adding an independently
derived physical constraint/observable carrier, using later nonautonomous
slabs or taking a controlled refinement limit lies outside this no-go.

## Preregistration and correction ledger

```text
prior-art audit commit                 b4f37ee
direct-polynomial protocol commit      be9a565
registered verifier commit             5b0fe11

pre-scientific helper corrections       cdef616, 733af1b, 27a1bbb
complete-census serialization failure   8665909
serialization correction protocol       66f3a89
serialization-only source correction    ddaf9d0
bounded-thread execution protocol        69a4168
artifact preservation commit             afbb769
```

The first three harness failures stopped before a scientific cell.  The
fourth run completed the census and then failed on `numpy.bool_` JSON
serialization; its full console result was preserved as provisional.  A
separately preregistered recursive native-scalar conversion changed no
scientific line.  One corrected rerun was externally interrupted without an
artifact.  The final run started from frozen inputs, enumerated all cells and
exited successfully.

The four-thread BLAS setting was preregistered from a seeded random-matrix
runtime benchmark containing no theory coefficient or target.  It changed
only runtime, not source or thresholds.

## Mechanically different replication

The failed primary route formed a standard doubled companion after inverting
`I+Gamma`, classified individual roots and retained the unreduced scale line.
This replication instead:

- uses fixed nonorthogonal difference coordinates for the exact scale
  quotient;
- evaluates `Q(z)` directly on a certified contour;
- obtains root counts from generalized Schur pencils without inverting
  `I+Gamma`;
- repeats the count under radius scaling, polynomial reversal and a fixed
  unitary similarity;
- confirms the count with determinant winding at the accepted grid and its
  doubled shadow;
- checks direct polynomial eigenvector residuals;
- repeats the complete calculation after multiplying every coefficient by
  seven;
- calibrates the classifier on unit and hyperbolic scalar polynomials.

Thus the agreement is not a second invocation of the primary companion
classifier.

## Exact census

Every schedule gives the same counts:

| Sector | Irrep dimension | Quotient dimension | Roots inside `r*` | Roots outside `r*` |
|---:|---:|---:|---:|---:|
| 0 | 3 | 90 | 150 | 30 |
| 1 | 2 | 60 | 100 | 20 |
| 2 | 2 | 60 | 100 | 20 |
| 3 | 2 | 60 | 98 | 22 |
| 4 | 1 | 30 | 51 | 9 |
| 5 | 1 | 30 | 51 | 9 |
| 6 | 1 | 29 | 50 | 8 |

Across all four schedules:

```text
mandatory cells                         28
STRONG_EXPANSION_RESOLVED               28
CONTOUR_OPEN                             0
COUNT_OPEN                               0

direct roots inside / outside       2400 / 472
irrep-weighted inside / outside      4792 / 960
```

The schedule-disagreement dictionary is empty.  The post-census intersection
with the eight sectors disclosed by the failed primary companion diagnostic
is `8/8`, but the direct method is strictly stronger: it resolves expansion
in all twenty additional cells as well.

## Certification margins

Across the complete census:

```text
contour grids                         2048, 4096 or 8192
minimum positive contour lower bound 1.5730981104803725e-4
maximum positive contour lower bound 3.2096939903985371e-3
minimum separation ratio             1.0802898183209682
maximum separation ratio             1.5542226072978413
maximum relative QEP residual        1.8055956329714130e-15
minimum generalized beta magnitude   9.6516843592386200e-1
```

All direct, radius-scaled, reversed-reciprocal and unitary-shadow Schur counts
agree.  Both winding grids agree with those counts.  All inherited source
errors dominate the archived radii and quotient roundoff, the scale line has
zero-consistent leakage, and multiplication of all coefficients by seven
leaves every resolved count unchanged.

## What is killed

The universal statement

> Every root of every mandatory frozen current recurrence cell lies within
> `|z|<1.15`.

is false.  One certified outside root would suffice; the census finds outside
roots in all `28/28` cells.  Repeating the same companion or direct contour
census on this frozen background cannot reopen the statement.

## What remains open

The roots are eigenvalues of a frozen one-step local recurrence.  They are
not yet eigenvalues of the later-slab nonautonomous cocycle and have not been
restricted to physical gauge-invariant/tensor degrees of freedom.  Therefore:

- **OPEN:** whether the expanding directions survive a derived physical
  constraint or observable quotient;
- **OPEN:** whether they persist under the product of distinct later-slab
  transfer maps and define a positive Lyapunov exponent;
- **OPEN:** which roots lie on or near the unit circle in physical sectors;
- **OPEN:** a spatial wavenumber on the same physical carrier;
- **OPEN:** a long-wavelength relation `omega(k)` and polarization count;
- **OPEN:** refinement stability, continuum propagation and an effective
  limiting speed.

In continuum 3+1 general relativity there are two local graviton
polarizations per physical wavevector after constraint/gauge reduction.  A
finite 600-cell carrier need not contain only two global modes.  The honest
test is a two-dimensional physical polarization fiber per long-wavelength
mode in a controlled continuum comparison, not a raw degeneracy of two in
this census.

## Next falsifiable gate

Do not fit a spatial operator to these roots.  The next physical `P-WAVES`
gate must first derive, on one common carrier:

1. a physical constraint quotient or gauge-invariant observable carrier;
2. an action-derived spatial operator whose eigenvalue defines a candidate
   `k^2` without post-result mode selection;
3. the corresponding temporal roots `z=exp(+- i omega Delta t)` and a
   target-free unit-circle classifier;
4. the long-wavelength behavior of `omega(k)`, schedule/refinement stability
   of its slope and the physical polarization multiplicity.

Only then can a lattice speed candidate be defined.  Independently, a
later-slab cocycle calculation can test whether the currently resolved
expansion is persistent or is a frozen-coordinate/constraint artifact.

## Reproduction

Run only:

```bash
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 \
  /home/razvan/science/.venv/bin/python \
  reproducible/verify_gravity_600cell_current_full_qep_replication.py
```

Observed result:

```text
CURRENT_FULL_QEP_UNIVERSAL_NONEXPANSION_BOUNDED_NO_GO
RESULT: 12/12 tests passed
```

Frozen hashes:

```text
verifier SHA-256
  a40de54d9b312a191b87125b0e761af38e7587d380adb406c4de21529073a2e8

artifact SHA-256
  2008d88e6aab510cf9c60aeddefd298340ca392b3651851b64fbf4adf1fb448d
```

