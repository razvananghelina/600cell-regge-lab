# Preregistered correction: affine-shift commutator envelope

Date: 2026-08-23

Status: **PREREGISTERED AFTER THE PRESERVED `13/14` CONTROL FAILURE AND
BEFORE ITS FIRST CORRECTED RERUN.**

## Frozen failed inputs

```text
main protocol commit
  fbe6c62

preserved failure commit
  97d7ca2

docs/gravity/gravity_600cell_current_h3_jacobi_intertwining_protocol.md
  837beb273fa745ff4dd3b804bb5afd78291e683d9f790e350c3c9a907aec437d

docs/gravity/gravity_600cell_current_h3_jacobi_intertwining_first_run_failure.md
  f449db6fef800da9e089b636f22e2036ef38251e05b2d5e730568fd38fad411c

failed artifact
  c8026d3063d3dbf6b80389376aed98aaf237ec7b2131b6fa76df97dec4ca46be

failed registered source
  3944a9f84b82eff7d868afd92d552145c9537aff1329e8641542d673a3896d35
```

The failed artifact contains the provisional raw multiset

```text
8 COMMUTES_CONSISTENT,
24 INTERTWINING_OPEN,
24 MIXING_RESOLVED.
```

This correction may not alter those `56` unshifted cells.

## Error in the failed control

For exact scalar `lambda`,

```text
[B+lambda I,X+dX]=[B,X+dX].                         (1)
```

The first implementation nevertheless passed `B+lambda I` through a generic
two-product bound.  That bound depends on `||B+lambda I||` and discards the
exact cancellation in (1).  It can therefore change a three-way label while
the mathematical commutator and its true propagated uncertainty are
unchanged.

## Only permitted code change

For each frozen `lambda in {-3,2,11}`:

1. compute the shifted midpoint literally and require

   ```text
   ||[Bbar+lambda I,Xbar]-[Bbar,Xbar]||
      <= 4000 eps n max(1,||Bbar+lambda I|| ||Xbar||);
   ```

2. classify that shifted midpoint using the original unshifted `e_C` from
   equation (4) of the main protocol, because (1) proves that the exact error
   set is the same;
3. require the resulting label to equal the original label.

No hash, source matrix, quotient, `B` block, scientific residual, unshifted
error, `10/100` threshold, schedule comparison, target firewall or outcome
rule may change.  The correction source must additionally require the failed
artifact and failure note hashes above.

## Corrected outcomes

If this exact-cancellation control still fails, return

```text
CURRENT_H3_JACOBI_INTERTWINING_CONTROL_FAILED.
```

If it passes, apply the original hierarchy unchanged.  In particular the
provisional `24` open cells, if reproduced, force

```text
CURRENT_H3_JACOBI_INTERTWINING_OPEN.
```

They may not be promoted to resolved cells by this correction.

Only the corrected targeted verifier may be run.  No full suite is
authorized.
