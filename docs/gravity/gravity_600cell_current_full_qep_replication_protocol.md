# Protocol: direct-polynomial replication of the current full recurrence

Date: 2026-08-23

Status: **TARGET DISCLOSED AND PREREGISTERED BEFORE ANY DIRECT `Q(z)`
CONTOUR SEPARATION, GENERALIZED-SCHUR COUNT OR QUOTIENT ROOT CENSUS WAS
EVALUATED.**

Prior-art commit: `b4f37ee`.

## Frozen provenance and disclosed target

Require the exact files

```text
prior-art note
  [hash fixed by this protocol's commit]

accepted Jacobi JSON
  3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036

accepted Jacobi matrix archive
  64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a

accepted Jacobi source
  c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290

disclosed failed primary artifact
  4fe7467fef4674e7ce78e05fa2fc82287a1dcbbbcf89b1aaade821bd2f410ae5

disclosed failed primary source
  b993895109eab3161dced9a76422c5cd944ebb1b2b520ce0d1d0b4751a80f396

exact scale-quotient control artifact
  4b16e97efbd1cb5acfbe19ed838e6c9d1173cd2b1c8fc0995286364d2c79326b

exact scale-quotient source
  cefe048d0aca8ae2538d85eb0b54f3dfa8ece1a722e467dea511d93beb5534c0

geometry source
  ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf

sector source
  c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571

commons carrier source
  840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7
```

Require the inherited accepted outcomes

```text
CURRENT_BRANCH_JACOBI_CERTIFIED, 12/12,
CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY, 15/15.
```

The failed primary artifact is target disclosure only.  Require its printed
outcome and count

```text
CURRENT_SHAPE_RECURRENCE_CONTROL_FAILED, 7/9,

UNIT_CONSISTENT      2236
MODULUS_OPEN          572
EXPANDING_RESOLVED      72.
```

Do not read any primary companion root value until after every new quotient
cell has been classified.  The only pre-disclosed cell target is that all
`72` primary expanding labels occurred in sectors `4,5`, nine per sector and
schedule.

## Complete census and target firewall

The mandatory census is

```text
4 schedule pairs x 7 minimal sectors = N=28 cells.
```

Every cell must be reported.  No schedule, sector or quotient coordinate may
be removed after a contour residual is seen.

The fixed strong-expansion contour is

```text
r_star = 23/20 = 1.15.                                (1)
```

This radius is explicitly target-disclosed and has no physical meaning.  No
continuum harmonic, spatial operator, `H_3` eigenvalue, desired degeneracy,
polarization count, fitted graph weight, speed, `G`, Planck or particle input
may be loaded.

## 1. Reconstruct the unique scale sector

Rebuild the regular 600-cell and the seven common order-24 minimal sector
bases from the frozen geometry and sector sources.  Require

```text
(V,E,F,T)=(120,720,1200,600),
sector irrep dimensions=(3,2,2,2,1,1,1),
minimal position dimensions=(90,60,60,60,30,30,30),
incidence rank=120 modulo 101 and 1000003.
```

Identify the trivial group sector without a curvature eigenvalue: it is the
unique one-dimensional group basis whose normalized column is constant within
`1e-70`.  Require index `6` only after this reconstruction.  This fixes the
single 30-orbit global-scale vector and must agree with the inherited exact
scale-quotient control.

## 2. Fixed nonorthogonal quotient coordinates

In the unique trivial sector define the real `30 x 29` difference matrix

```text
D[:,i] = e_i - e_29,        i=0,...,28.
```

Its Gram matrix and exact left inverse are

```text
G = D* D = I_29 + J_29,
G^(-1) = I_29 - J_29/30,
L = G^(-1) D*.                                        (2)
```

Require, within a frozen binary floor,

```text
L D=I_29,
L 1=0,
P=D L,
P^2=P,
ker L=span{1}.
```

In every other sector use `D=L=I`.  For each archived midpoint `X` define

```text
Xbar = L X D,        X in {Gamma,Omega}.              (3)
```

If `epsilon_X` is the inherited complete operator-norm source error, use

```text
epsilon_Xbar = ||L|| epsilon_X ||D||
             + 2000 eps n max(1,||L|| ||X|| ||D||).   (4)
```

Require the archived component radii plus source binary floor to be dominated
by `epsilon_X` before (4).  Also require the quotient leakage of the scale
line, `||L X 1||`, to be within the correspondingly propagated source error
for both operators and all four schedules.

The quotient dimensions must be

```text
(90,60,60,60,30,30,29),
```

with direct total `359` and irrep-weighted total `719`.

## 3. Direct polynomial and coefficient balls

For each quotient cell form only

```text
A2 = I + Gammabar,
A1 = -2I + Omegabar,
A0 = I - Gammabar,
Q(z) = A2 z^2 + A1 z + A0.                            (5)
```

The coefficient radii are

```text
e2=e0=epsilon_Gammabar,
e1=epsilon_Omegabar.
```

On `|z|=r_star`, every admissible coefficient perturbation is bounded by

```text
e_Q = e2 r_star^2 + e1 r_star + e0.                   (6)
```

Never solve with `A2`, never form the primary standard companion and never
use a right-eigenvector condition number.

## 4. Whole-contour separation

Use midpoint angles

```text
theta_j = 2 pi (j+1/2)/m,
m in {256,512,...,65536}.                             (7)
```

At each midpoint compute `s_j=sigma_min Q(r_star exp(i theta_j))` with the
deterministic SVD driver.  Every point in its angular half-cell differs from
the midpoint polynomial by at most

```text
e_arc = 2 r_star^2 sin(pi/m) ||A2||
      + 2 r_star sin(pi/(2m)) ||A1||.                 (8)
```

Add the evaluation/SVD floor

```text
e_num = 4000 eps n max(1,
          ||A2|| r_star^2 + ||A1|| r_star + ||A0||).  (9)
```

Define

```text
g_m = min_j s_j - e_arc - e_Q - e_num.               (10)
```

Use the first `m` for which `g_m>0`.  Then every admissible polynomial is
nonsingular on the complete circle, so coefficient uncertainty cannot change
the number of roots inside it.  If no `m<=65536` gives `g_m>0`, label that
cell `CONTOUR_OPEN`; do not infer stability.

Record `m`, all four error terms, `g_m`, and the scale-free separation ratio

```text
(min_j s_j)/(e_arc+e_Q+e_num).
```

## 5. Midpoint root count without the primary companion

For every contour-resolved cell compute the midpoint inside count by the
generalized-Schur pencil

```text
A = [[0,I],[-A0,-A1]],
B = [[I,0],[0,A2]],
A y = z B y.                                          (11)
```

Use homogeneous generalized eigenvalues `(alpha,beta)` and require all `2n`
roots finite.  Repeat the count independently with:

1. the radius-scaled polynomial
   `Q(r_star w)=r_star^2 A2 w^2+r_star A1 w+A0`;
2. the reversed polynomial
   `A0 w^2+A1 w+A2`, mapping finite nonzero roots by `z=1/w`;
3. a deterministic unitary diagonal similarity of all three coefficients.

All four counts must agree.  For each returned finite pair require the direct
polynomial residual, normalized by

```text
(||A2|| |z|^2 + ||A1|| |z| + ||A0||) ||x||,
```

to be below `1e-10`.

As a nondecisive independent control, compute the winding of
`det Q(r_star exp(i theta))` on the final grid using LU log-determinant phases.
Require:

- the wrapped total divided by `2 pi` lies within `1e-6` of an integer;
- the count agrees at grids `m` and `2m` whenever `2m<=65536`;
- both winding counts equal the generalized-Schur inside count.

If the generalized-Schur, reversed, scaled, similarity or winding counts
disagree, label the cell `COUNT_OPEN` even when the contour itself is
separated.

For a resolved cell report

```text
inside_count,
outside_count = 2n-inside_count,
STRONG_EXPANSION_RESOLVED iff outside_count>0,
STRONG_NONEXPANSION_CONSISTENT otherwise.              (12)
```

No individual primary root matching is part of the classifier.

## 6. Controls and disclosed comparison

Require all of the following:

1. frozen hashes, accepted inherited outcomes, exact target disclosure and
   unique verifier registration;
2. carrier, sector, unique trivial-sector and quotient algebra controls;
3. exact direct/weighted quotient dimensions `359/719`;
4. source-error domination and scale-line quotient leakage controls;
5. exact scalar controls at the same radius:

   ```text
   Gamma=0, Omega=1:   z^2-z+1, both roots inside 23/20;
   Gamma=0, Omega=-1:  z^2-3z+1, exactly one root outside 23/20;
   ```

6. multiplying all three midpoint coefficients and all radii by the same
   positive scalar leaves every count and contour ratio unchanged within the
   numerical floor;
7. reversing schedule and sector enumeration leaves the complete multiset
   unchanged;
8. the new calculation never reads a primary companion root value before
   constructing its own complete cell table.

Only after all `28` new cells exist, compare their resolved-strong-expansion
cell set with the disclosed primary set

```text
{all four schedules} x {sectors 4,5}.
```

Report:

- the full `N=28` count and label multiset;
- the number and fraction of resolved strong-expansion cells;
- direct and irrep-weighted inside/outside totals over resolved cells;
- the complete intersection with the eight disclosed primary cells;
- schedule disagreements, if any.

## 7. Outcome hierarchy

Apply the first applicable outcome:

1. `CURRENT_FULL_QEP_REPLICATION_CONTROL_FAILED` for any provenance,
   carrier, quotient, source-error, scale-leakage, synthetic, scaling,
   permutation or target-firewall failure.
2. `CURRENT_FULL_QEP_UNIVERSAL_NONEXPANSION_BOUNDED_NO_GO` if at least one
   mandatory cell is `STRONG_EXPANSION_RESOLVED`, even if other cells remain
   open.  A universal conjunction is false after one resolved counterexample.
3. `CURRENT_FULL_QEP_STRONG_NONEXPANSION_CANDIDATE` if all `28` cells are
   resolved and all have zero outside count.
4. `CURRENT_FULL_QEP_REPLICATION_OPEN` otherwise.

Outcome 2 is only a **DERIVED COMPUTATIONAL / ADVERSARIALLY CORROBORATED
STRUCTURAL BOUNDED NO-GO** against universal frozen local nonexpansion in the
declared quotient coordinates.  It is not a Lyapunov theorem, physical
instability, graviton, dispersion relation or speed.

Outcome 3 would also be only structural and would not exclude roots in the
annulus `1<|z|<=23/20`.

Only the new targeted verifier may be run.  No full suite is authorized.
