# Preregistered protocol: current intrinsic-Hessian/Jacobi intertwining

Date: 2026-08-23

Status: **PREREGISTERED BEFORE ANY CURRENT `B/H_3`--`Gamma/Omega`
COMMUTATOR, SPECTRAL-PROJECTOR LEAKAGE OR SIMULTANEOUS-MODE CENSUS WAS
EVALUATED.**

Prior-art commit: `19cb719`.

## Frozen provenance

```text
docs/gravity/gravity_600cell_current_h3_jacobi_intertwining_prior_art.md
  c9057458c1cf074c4c59df2d121dde883bb850e03ef0563ae840ea6379fbf116

docs/gravity/gravity_600cell_current_intrinsic_curvature_carrier_result.md
  aa9f4a28e5050983360fe614e0d296902fb5c1d42d7ca81b44742582808cd4b0

reproducible/gravity_600cell_current_intrinsic_curvature_carrier.json
  4b16e97efbd1cb5acfbe19ed838e6c9d1173cd2b1c8fc0995286364d2c79326b

reproducible/verify_gravity_600cell_current_intrinsic_curvature_carrier.py
  cefe048d0aca8ae2538d85eb0b54f3dfa8ece1a722e467dea511d93beb5534c0

reproducible/gravity_600cell_finite_height_jacobi.json
  3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036

reproducible/gravity_600cell_finite_height_jacobi.npz
  64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a

reproducible/verify_gravity_600cell_finite_height_jacobi.py
  c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290

reproducible/verify_gravity_global_regge_orbits.py
  ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf

reproducible/verify_gravity_600cell_dust_full_boundary_tangent.py
  c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571

commons/cell600.py
  840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7
```

Require the inherited outcomes

```text
CURRENT_BRANCH_JACOBI_CERTIFIED,
CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY,
```

the exact `280`-array Jacobi archive, all four schedule pairs, all seven
minimal sectors with irrep dimensions `(3,2,2,2,1,1,1)`, exact
`rank(B)=719`, and the unique invariant global-scale kernel.  The new
verifier may extract only named geometry and sector helpers from the frozen
sources; it may not execute another verifier.

## Target firewall and look-elsewhere count

No recurrence eigenvalue, continuum harmonic, desired degeneracy,
polarization count, fitted graph weight, speed, `G`, Planck or particle input
may be loaded.

The complete census is frozen at

```text
4 schedule pairs x 7 minimal sectors x 2 operators = N=56 cells,
operators = {Gamma,Omega}.
```

Every cell must be printed and classified.  No schedule, irrep sector,
curvature eigenspace or operator may be removed after a residual is seen.
Report the full multiset and the number of distinct three-way labels.

## 1. Reconstruct the exact spatial operator

Rebuild the regular 600-cell and common order-24 sector bases exactly as in
the frozen curvature verifier.  Require

```text
(V,E,F,T)=(120,720,1200,600),
edge orbits=30,
sector minimal dimensions=(90,60,60,60,30,30,30).
```

Assemble the exact integer matrix

```text
B_ee=-5,
B_ef=+2  for distinct edges in one triangle,
B_ef=-3  for opposite edges in one tetrahedron,
B_ef=0   otherwise.
```

Require exact symmetry, the row census `(1,10,5)`, `B 1=0`, and inherited
modular ranks `719` modulo both `101` and `1000003`.  Compress `B` to every
minimal sector using the common high-precision group basis.  The
irrep-weighted ranks must reproduce `719`, with the unique null direction in
the unique constant one-dimensional group sector.

## 2. Construct the quotient without a fitted eigenspace

For every nontrivial sector use the identity quotient basis.  In the unique
trivial sector use the deterministic `30 x 29` Helmert basis `U`, whose
column `j=0,...,28` has

```text
U[0:j+1,j] =  1/sqrt((j+1)(j+2)),
U[j+1,j]   = -(j+1)/sqrt((j+1)(j+2)),
U[j+2:,j]  =  0.
```

Require `U*U=I` and `U*1=0` within the frozen roundoff envelope.  This basis
is fixed by coordinate order before any curvature eigenvalue and is not a
spectral selection.

For a minimal block `B_d` and archived temporal midpoint `X_d`, define

```text
Bbar = U* B_d U,
Xbar = U* X_d U,                    X in {Gamma,Omega},       (1)
```

with `U=I` outside the trivial sector.  Require the quotient dimensions

```text
(90,60,60,60,30,30,29)
```

up to the actual position of the uniquely identified trivial sector, and
require the irrep-weighted sum to equal `719`.

## 3. Complete commutator classifier

For every one of the `56` cells compute

```text
C = Bbar Xbar - Xbar Bbar,
r = ||C||_2.                                                   (2)
```

The exact identity

```text
[H_3bar,Xbar] = sqrt(2)/12 [Bbar,Xbar]                         (3)
```

must be verified as an algebraic/numerical control; no value of
`epsilon_0` affects the classification.

With `eta_basis` the frozen common-sector basis residual plus its binary
conversion floor, define the curvature-block error explicitly by

```text
e_B = 1000 eps (30d) max(1,||B_d||_2)
      + 4 eta_basis max(1,||B||_2).
```

Let `e_X` be the complete source error stored for the current Jacobi block.
After deterministic quotient compression inflate them by

```text
e_Bbar = e_B + 1000 eps n max(1,||Bbar||_2),
e_Xbar = e_X + 1000 eps n max(1,||Xbar||_2),
```

where `n=dim Bbar`.  Require `e_X` to dominate the Frobenius norm of the
archived component radii plus the same binary floor.

The complete operator-norm commutator envelope is frozen as

```text
e_C = 2 ( ||Bbar|| e_Xbar + ||Xbar|| e_Bbar
          + e_Bbar e_Xbar )
      + 2000 eps n max(1,||Bbar|| ||Xbar||).                    (4)
```

Classify by

```text
r <= 10 e_C        COMMUTES_CONSISTENT,
r > 100 e_C        MIXING_RESOLVED,
otherwise           INTERTWINING_OPEN.                         (5)
```

Also print the scale-free margin `r/e_C`.  Thresholds and the operator norm
are frozen before the first cell.

For each fixed `(sector,operator)`, the four schedule pairs must receive the
same label.  Any schedule disagreement is `SCHEDULE_OPEN`; the favorable
schedule may not be selected.

## 4. Controls

The verifier must require:

1. the source hashes and both inherited outcomes;
2. exact carrier, `B`, rank and sector reconstruction;
3. the deterministic quotient has total restored dimension `719`;
4. every archived source error dominates its component radii and roundoff;
5. exact `2 x 2` controls classify

   ```text
   Bc=diag(0,1), Xc=I                  as COMMUTES_CONSISTENT,
   Bc=diag(0,1), Xm=[[0,1],[1,0]]      as MIXING_RESOLVED;
   ```

6. an exact full-carrier polynomial `I+B+B^2` commutes with `B`, while the
   deterministic diagonal `diag(0,1,...,719)` is detected as noncommuting;
7. replacing `B` by `B+lambda I` for frozen `lambda in {-3,2,11}` leaves
   every commutator midpoint unchanged within propagated roundoff and every
   classification unchanged under its recomputed envelope;
8. reversing the seven sector enumeration order and multiplying every group
   basis by deterministic unit phases leaves the complete classification
   multiset unchanged.

The affine-shift and convention checks are controls against accidentally
classifying the identity term of `H_3` or a basis phase.

## 5. Outcome hierarchy

Apply the first applicable outcome:

1. `CURRENT_H3_JACOBI_INTERTWINING_CONTROL_FAILED` if provenance, carrier,
   exact rank, quotient, source-error, algebraic identity, synthetic,
   affine-shift or convention controls fail.
2. `CURRENT_H3_JACOBI_INTERTWINING_OPEN` if any cell is
   `INTERTWINING_OPEN` or any fixed sector/operator receives different labels
   across schedules.
3. `CURRENT_H3_JACOBI_SIMULTANEOUS_MODE_CANDIDATE` if all `56` cells are
   `COMMUTES_CONSISTENT`.
4. `CURRENT_H3_JACOBI_GLOBAL_INTERTWINING_BOUNDED_NO_GO` if the complete
   census is resolved and at least one mandatory cell is `MIXING_RESOLVED`.

Outcome 3 is only **STRUCTURAL** and requires a mechanically different
registered replication before consolidation.  It does not establish a wave,
graviton, physical polarization, stability, dispersion relation or speed.

Outcome 4 closes only the universal shortcut in which intrinsic `H_3`
eigenspaces diagonalize the complete current recurrence.  The full cell
multiset must still be reported, but favorable sectors found after inspection
cannot reopen this route without an independently derived physical selector.
It does not close oriented tensor/cochain fields, an exact constraint carrier
or coherent refinement.

Any scientifically nontrivial outcome requires a separately preregistered,
mechanically different adversarial verifier before the theory map is changed.

Only the new targeted verifier may be run.  No full suite is authorized.
