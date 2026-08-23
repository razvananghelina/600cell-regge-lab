# Adversarial protocol: entrywise current `H_3`/Jacobi intertwining

Date: 2026-08-23

Status: **TARGET DISCLOSED AND PREREGISTERED BEFORE ANY ADVERSARIAL
COMPONENTWISE COMMUTATOR INTERVAL WAS EVALUATED.**

## Disclosed primary result

The corrected primary route returned

```text
CURRENT_H3_JACOBI_INTERTWINING_OPEN
15/15 PASS,

8  COMMUTES_CONSISTENT,
24 INTERTWINING_OPEN,
24 MIXING_RESOLVED.
```

The labels are schedule-independent.  The open primary margins lie between
about `13.06` and `72.26`, while the resolved mixing margins extend to about
`1592.55`.

Frozen inputs:

```text
primary corrected artifact
  1e5a01b8bb2892a5518f717b7a7667a1a4ce834a5361183da55392504d7dd388

corrected registered source
  5494c4b86a6be73b93b168b1fff0a928a0b01189d5806f432b6fa48aac9063b3

primary-result commit
  616050a

main protocol commit
  fbe6c62

affine-correction protocol commit
  a547de8
```

The adversarial route may not alter the source `B`, `Gamma`, `Omega`, the
four schedules, seven sectors or the `N=56` census.

## Mechanically different decisive step

The primary route used:

- binary64 sector matrices;
- a deterministic Helmert quotient basis;
- spectral/operator norms;
- one scalar error per complete matrix;
- a `10/100` operator-norm classifier.

The adversarial route must use none of those decisive steps.  Instead it
must:

1. reconstruct the minimal group bases at their original `100` decimal
   digits and compress the exact integer `B` directly in `mpmath`;
2. represent the trivial-sector quotient by the orthogonal projector

   ```text
   P=I-u u*,       u=(1,...,1)/sqrt(30),
   ```

   while using `P=I` in every other sector; no Helmert basis or quotient SVD
   is allowed;
3. propagate the archived component radii entry by entry through
   `P X P` and through both products in

   ```text
   P(BX-XB)P;
   ```

4. perform each midpoint product independently at `100` and `160` decimal
   working precision and add their entrywise difference to the radius;
5. classify from the largest entrywise exclusion ratio, without an operator
   norm or singular value.

The use of the same frozen physical matrices is required replication, not
method reuse.  The interval propagation and quotient representation are the
decisive independent mechanics.

## Componentwise interval

Let `Q_d` be the original `24 x d` minimal group basis reconstructed at
`100` decimal digits and

```text
B_d=(I_30 tensor Q_d)* B (I_30 tensor Q_d).
```

Compute this block by its `30 x 30` array of `24 x 24` integer orbit blocks;
do not form a binary64 `720 x 720` compression.  Let `eta_Q` be the maximum
reported orthonormal, center, splitter, right-leakage and conjugate-pair
residual.  Give every entry of `B_d` the conservative radius

```text
R_B = 8 eta_Q ||B||_infinity + 1e-90.               (1)
```

Use exact multiprecision entries for `P`.  For archived midpoint/radius
matrices `(X_0,R_X)`, propagate

```text
Xbar_0 = P X_0 P,
R_Xbar = |P| R_X |P| + 1e-90,

Bbar_0 = P B_d P,
R_Bbar = |P| R_B |P| + 1e-90.                       (2)
```

For each product use the standard componentwise enclosure

```text
R(A B) = |A_0| R_B + R_A |B_0| + R_A R_B.           (3)
```

Add the radii of the two products and the componentwise absolute difference
between the `100`- and `160`-digit midpoint commutators.  Add a final
`1e-90` to every entry.

For every cell define

```text
z = max_ij |C_ij|/R_C,ij.
```

Classify with the same preregistered safety bands but different metric:

```text
z <= 10       ENTRYWISE_COMMUTES_CONSISTENT,
z > 100       ENTRYWISE_MIXING_RESOLVED,
otherwise     ENTRYWISE_OPEN.                       (4)
```

Print all `56` cells, their maximum-ratio entry, `z`, label, and the full
multiset.  The four schedule labels for each fixed `(sector,operator)` must
agree.

## Controls

Require all of the following:

1. every frozen hash and the exact disclosed primary counts;
2. the exact carrier, integer `B`, modular rank `719`, group sectors and
   total projected restored dimension `719`;
3. the multiprecision `B_d` blocks agree with independently assembled orbit
   blocks and the primary blocks within the declared input errors;
4. `P^2=P`, `P*=P`, and `Pu=0` in the trivial sector;
5. every archived `X` midpoint lies inside its own component ball and all
   propagated radii are finite and strictly positive;
6. exact `2 x 2` commuting and mixing matrices receive the two resolved
   labels in (4);
7. `X=I+B` commutes entrywise, while adding
   `0.1 diag(0,1,...,n-1)` is resolved mixing whenever the projected `B`
   block has a nonzero off-diagonal entry;
8. multiplying all input radii by `10^12` cannot create a resolved-mixing
   label which was absent at the original radius;
9. sector reversal, conjugation and deterministic unit phases preserve the
   label multiset.

## Outcome hierarchy

Apply the first applicable outcome:

1. `ADVERSARIAL_H3_JACOBI_INTERTWINING_CONTROL_FAILED` for any provenance,
   reconstruction, projector, interval, synthetic, inflation or convention
   failure.
2. `ADVERSARIAL_H3_JACOBI_INTERTWINING_OPEN` if any cell is
   `ENTRYWISE_OPEN` or schedule labels disagree.
3. `ADVERSARIAL_H3_JACOBI_SIMULTANEOUS_MODE_CORROBORATED` if all `56` cells
   are `ENTRYWISE_COMMUTES_CONSISTENT`.
4. `ADVERSARIAL_H3_JACOBI_GLOBAL_INTERTWINING_BOUNDED_NO_GO` if the complete
   census is resolved and at least one cell is
   `ENTRYWISE_MIXING_RESOLVED`.

Outcome 4 closes only complete simultaneous diagonalization by intrinsic
`H_3`.  It does not turn any surviving zero cell into a physical mode and
does not close a separately derived tensor/constraint carrier or refinement.
Outcome 3 remains only **STRUCTURAL**, not a wave or graviton.

Only the new adversarial verifier may be run.  No full suite is authorized.
