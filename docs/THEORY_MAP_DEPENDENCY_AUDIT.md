# Hard-dependency audit

Date: 2026-08-23

## Purpose

This is a governance audit, not a new physical result.  It applies one test
to every solid arrow in the authoritative theory map:

> What concrete object in the target becomes impossible to define if the
> source is removed?

An arrow is hard only when that question has a concrete answer.  A result
which merely motivated, preceded, obstructed or calibrated another route is
represented as a dotted control edge or omitted from `depends_on`.

The complete machine-readable answer is the `dependency_edges` array in
[`theory_map.json`](theory_map.json).  Every one of its `37` records now
contains both:

- `provides`: the object supplied by the source;
- `target_undefined_without`: the part of the target which cannot be defined
  without that object.

The registered governance verifier requires a one-to-one correspondence
between those records and every route's `depends_on` list.  This cannot prove
that a sentence is scientifically correct, but it prevents an unexamined
edge or a bare chronology edge from entering the machine graph.

## Corrections found by the audit

Three former solid arrows failed the missing-object test.

| Former arrow | Verdict | Correction |
|---|---|---|
| `H-EXTENDIBILITY -> H-UNIVERSAL-LIMIT` | chronology/context | The compactified fixed family is defined by the homogeneous canonical relation, whether or not branch B was selected.  The hard source is now `F-ACTION`; branch extendibility is only finite-history context. |
| `P-CONSTRAINT-QUOTIENT -> P-REFINEMENT-CONSTRAINT` | obstruction/control | The coarse no-go does not create a refined Hessian or a common carrier.  The hard sources are now `F-ACTION` and `CTRL-NESTED-TANGENTIAL-CARRIER`; the coarse result remains a dotted comparator. |
| `R-FRIEDMANN -> P-CONTINUUM-LIMIT` | finite pattern control | Three homogeneous acceleration values do not define a local physical continuum observable.  The hard source is the coherent physical refinement route; `R-FRIEDMANN` remains dotted `PATTERN` evidence. |

These changes remove false support as well as false serialization.  In
particular, neither the refinement alignment route nor its coarse no-go is a
hard prerequisite for the current `P-WAVES` calculation.

## Surviving dependency classes

The other `35` previously declared arrows survived, and the two corrected
direct action arrows give `37` hard dependencies in the revised graph.  Their
missing objects fall into the following explicit classes:

| Class | Hard object which would be absent |
|---|---|
| carrier to action/operator | labelled simplices, hinges, incidence matrices or a declared tangent domain |
| action to solution/control | Euler--Lagrange, Legendre, Hessian or scaling equations |
| state to next-step problem | the frozen incoming canonical state or selected on-shell branch |
| one tangent factor to two-step response | one of the two factors in the canonical composition |
| invariant region to infinite/basin question | a certified infinite finite-step sequence or the meaning of the `ENTERED_D` terminal label |
| current temporal response to mode tests | the `M,N,V` or induced `Gamma,Omega` operators |
| intrinsic curvature to `P-WAVES` | the exact scale quotient and action-derived spatial `H_3` operator |
| physical wave sectors to `P-C` | a common temporal/spatial coefficient ratio |
| coherent refinement to continuum | a common physical carrier and constraint/observable classifier across levels |
| scale, speed and continuum to Planck physics | absolute quantum units, causal conversion and continuum Newton-coupling normalization |

The exact statement for each arrow is intentionally kept in JSON rather than
duplicated in prose, so the verifier can detect missing, extra and duplicate
records.

## Active-route consequence

`P-WAVES` has exactly two hard inputs:

1. `NH-SECOND-TANGENT` supplies the current temporal Jacobi operators;
2. `P-INTRINSIC-CURVATURE-CARRIER` supplies the intrinsic spatial operator
   and the common global-scale quotient.

Therefore the preregistered temporal/spatial commutator/intertwiner census is
attackable now.  `P-REFINEMENT-CONSTRAINT` remains independently open and is
needed later for a physical continuum interpretation, not for defining the
finite intertwining test.

This distinction is **STRUCTURAL governance**, not evidence that propagating
gravitons exist.
