# Preserved first-run failure: affine-shift control used a non-invariant envelope

Date: 2026-08-23

## Preserved outcome

The first execution of the preregistered current `H_3`/Jacobi intertwining
verifier stopped at

```text
CURRENT_H3_JACOBI_INTERTWINING_CONTROL_FAILED
13/14 PASS.
```

Artifact SHA-256:

```text
c8026d3063d3dbf6b80389376aed98aaf237ec7b2131b6fa76df97dec4ca46be
```

Registered source SHA-256:

```text
3944a9f84b82eff7d868afd92d552145c9537aff1329e8641542d673a3896d35
```

No scientific outcome is accepted from this run.

## Exact failure

The protocol correctly required the affine identity

```text
[B+lambda I,X]=[B,X].
```

Every shifted midpoint agreed with the original commutator by about
`1.1e-16` to `3.7e-16`, far below the frozen binary floors near `6.8e-11`.
The algebraic control therefore behaved correctly.

The implementation also required the three-way label to survive a newly
computed generic product envelope based on `||B+lambda I||`.  In the four
schedule copies of `(sector 3,Gamma)`, the unshifted label was
`COMMUTES_CONSISTENT`, while shifts `lambda=2,11` enlarged that unrelated
generic envelope enough to produce `INTERTWINING_OPEN`.

This label change does not measure a changed commutator.  The scalar term
cancels before multiplication, including against the uncertain part of `X`:

```text
(B+lambda I)(X+dX)-(X+dX)(B+lambda I)
  = B(X+dX)-(X+dX)B.
```

Recomputing two independent product bounds discards this exact cancellation
and is not affine-shift invariant.  The failed requirement was therefore a
control-envelope defect, not evidence for or against simultaneous modes.

## Scope of the permitted correction

A separate correction protocol must be committed before rerun.  It may only:

1. compare each shifted midpoint with the unshifted midpoint under the frozen
   binary multiplication floor;
2. classify the shifted identity with the original unshifted commutator
   envelope, which is the exact propagated envelope after cancelling
   `lambda I` symbolically;
3. leave all `56` scientific midpoints, source errors, quotient matrices,
   `10/100` thresholds, schedule rule and outcome hierarchy unchanged.

The provisional raw multiset

```text
8 COMMUTES_CONSISTENT,
24 INTERTWINING_OPEN,
24 MIXING_RESOLVED
```

is recorded only to make later changes detectable.  It is not a verdict
until the control passes, and open cells may not be reclassified by altering
the frozen scientific envelope.
