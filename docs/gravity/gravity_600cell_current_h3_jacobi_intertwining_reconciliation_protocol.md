# Preregistered reconciliation: universal `H_3` intertwining claim

Date: 2026-08-23

Status: **TARGET DISCLOSED AND PREREGISTERED BEFORE THE PRIMARY/ADVERSARIAL
RESOLVED-WITNESS INTERSECTION WAS COMPUTED BY A REGISTERED VERIFIER.**

## Frozen inputs

```text
primary artifact commit
  616050a

primary corrected artifact
  1e5a01b8bb2892a5518f717b7a7667a1a4ce834a5361183da55392504d7dd388

primary corrected source
  5494c4b86a6be73b93b168b1fff0a928a0b01189d5806f432b6fa48aac9063b3

adversarial artifact commit
  18af998

adversarial corrected artifact
  7187d5bae031a524c6cef09977947f9a48a2b743f48085cf76c5f4293a85987d

adversarial corrected source
  707d010206ecedb38341b8e82d39a60c8533530ed952d6857c9ad6cb23374bee
```

Disclosed outcomes:

```text
primary:      8 commute-consistent, 24 open, 24 mixing-resolved;
adversarial:  0 commute-consistent,  4 open, 52 mixing-resolved.
```

Both complete protocols returned `OPEN` because their frozen hierarchies
required every one of the `56` cells to be resolved before assigning their
global no-go outcome.  Those outcomes remain unchanged.

## Logical claim being adjudicated

The active shortcut asserts

```text
U: every one of the 56 mandatory induced Gamma/Omega blocks
   commutes with the corresponding intrinsic B/H_3 block.       (1)
```

This is a conjunction.  Its negation requires only one mandatory cell with a
resolved nonzero commutator.  Project-wide adversarial acceptance additionally
requires that the same cell be resolved by the mechanically different
operator-norm and entrywise routes.

Therefore define, without reading any matrix again,

```text
P = keys labelled MIXING_RESOLVED by the primary artifact,
A = keys labelled ENTRYWISE_MIXING_RESOLVED by the adversarial artifact,
W = P intersect A.                                             (2)
```

The cell key is exactly

```text
(schedule pair, sector index, operator).
```

The verifier must enumerate the complete `W`; it may not select a preferred
witness or desired cardinality.

## Why this does not rewrite the frozen protocols

The two `OPEN` outcomes answer the stronger question:

> Is the complete 56-cell multiset fully classified under this route's own
> uncertainty metric?

This reconciliation answers only:

> Is the universal all-cells-commute claim (1) still logically possible?

An unresolved cell prevents a complete classification but cannot restore a
universal conjunction after a different mandatory cell has been proved
nonzero.  The reconciliation neither changes a residual nor promotes an open
cell.

## Controls and outcome hierarchy

Require:

1. all six frozen hashes above;
2. both input verifiers passed every control and returned their disclosed
   `OPEN` outcomes;
3. each artifact contains exactly `56` unique cell keys and the disclosed
   label counts;
4. each fixed `(sector,operator)` has one schedule label in each route;
5. every member of `W` has primary margin `>100` and adversarial maximum
   entry ratio `>100`;
6. neither route used a physics target, desired degeneracy, polarization,
   speed or continuum harmonic;
7. the full intersection is invariant under record reversal and key sorting.

Apply the first applicable outcome:

1. `H3_JACOBI_INTERTWINING_RECONCILIATION_CONTROL_FAILED` for any failed
   hash, input, key, margin, firewall or permutation control.
2. `H3_JACOBI_UNIVERSAL_INTERTWINING_BOUNDED_NO_GO` if `W` is nonempty.
3. `H3_JACOBI_UNIVERSAL_INTERTWINING_NOT_CORROBORATED` if `W` is empty.

Outcome 2 is a **DERIVED COMPUTATIONAL / ADVERSARIALLY CORROBORATED BOUNDED
NO-GO** only for complete simultaneous diagonalization of the current
recurrence by intrinsic `H_3`.  It does not classify the four remaining
adversarial-open cells, and it does not close a separately derived physical
tensor/constraint carrier, a noncommuting matrix-pencil analysis or coherent
refinement.

The reconciliation performs no new scientific matrix calculation.  Only its
targeted registered verifier may be run; no full suite is authorized.
