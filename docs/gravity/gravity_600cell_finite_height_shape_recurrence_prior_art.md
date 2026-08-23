# Prior-art gate: current finite-height action-relative shape recurrence

Date: 2026-08-23

## Exact object, carrier and complete hypotheses

The input is the already committed current-branch centered Jacobi equation on
the fixed regular 600-cell boundary carrier

```text
E = C^720,

(I-Gamma) q[j-1] + (-2I+Omega) q[j]
                   + (I+Gamma) q[j+1] = 0.
```

It was derived from the first two accepted positive-height branch-B slabs at
`v=3/2`, with conserved homogeneous total dust, zero cosmological constant,
the Lorentzian Regge boundary term and the literal adjacent-slice edge
identification.  The present audit retains all four staircase-schedule pairs
and all seven frozen minimal binary-tetrahedral sectors.  It uses the central
`K12` matrices together with the complete three-level error already frozen in
the Jacobi result.  It does not choose among derivative levels.

Let `C` be the literal unsigned vertex--edge incidence map

```text
C : C^120 -> E,       (C sigma)_uv = sigma_u + sigma_v,
```

and let

```text
H_M = (M+M*)/2,
K   = im C,
S_H = ker(C* H_M).
```

The hypotheses do **not** include an exact constraint quotient, independent
dust perturbations, a transverse--traceless field dictionary, a spatial
Laplacian, refinement, a proper-time unit, a continuum harmonic target or a
desired stability count.

The target-free questions are:

1. does the action-relative direct sum `E=K direct-sum S_H` exist with
   resolved rank and conditioning in every current cell;
2. do both `Gamma` and `Omega` preserve `S_H`;
3. is `I+Gamma` regular on the full carrier and, only when item 2 holds, on
   `S_H`;
4. what are the complete roots and singular values of the corresponding
   doubled one-step recurrence maps;
5. are the classifications robust across all four schedule pairs?

The full carrier recurrence remains definable even if `S_H` is not invariant.
In that case a projected shape recurrence is forbidden rather than fitted.

## Dependency audit

Apply the repository arrow test literally: remove the proposed source and ask
which target object becomes undefined.

| proposed source | object lost from this audit | verdict |
|---|---|---|
| current Jacobi artifact | `M,Gamma,Omega` and hence every recurrence map | hard dependency |
| exact 600-cell incidence and common minimal-sector coordinates | `K=im C` and `S_H` | hard dependency |
| old near-static shape calculation | nothing; it supplies formulas and hostile controls only | method control, not dependency |
| refinement alignment | nothing in the local current recurrence | independent route |
| ordinary edge line-Laplacian | nothing in the temporal recurrence | independent bounded no-go |
| continuum harmonics or a measured speed | nothing mathematically defined here | forbidden target |

Thus this calculation is not serialized behind refinement or a spatial
comparator.  Conversely, it cannot define a physical dispersion relation by
itself: that later object genuinely loses its spatial-frequency coefficient
when an action- or dictionary-selected spatial operator is removed.

## Primary literature

### KNOWN

1. A discrete action supplies a generating function for canonical evolution,
   and a regular discrete Euler--Lagrange equation supplies a finite update.
   This is general variational-integrator theory; see Marsden--West,
   [*Discrete mechanics and variational
   integrators*](https://doi.org/10.1017/S096249290100006X), especially the
   discrete Euler--Lagrange and discrete Legendre-transform construction.
2. Dittrich--Hoehn derive canonical simplicial evolution from Hamilton's
   principal function and the covariant Regge action in
   [*Canonical simplicial gravity*](https://arxiv.org/abs/1108.1974),
   as stated in the abstract and developed in the paper.  This licenses the action-to-recurrence route,
   not a physical-mode label for an arbitrary invariant subspace.
3. On curved discrete backgrounds, exact vertex-displacement symmetry can be
   broken and the resulting relations become background-dependent
   pseudo-constraints.  See Dittrich--Hoehn,
   [*From covariant to canonical formulations of discrete
   gravity*](https://arxiv.org/abs/0912.1817), abstract and the paper's
   perturbative canonical construction.
4. Hoehn identifies lattice gravitons only after separating gauge and
   curvature data in linearized Regge calculus; see
   [*Canonical linearized Regge Calculus: counting lattice gravitons with
   Pachner moves*](https://arxiv.org/abs/1411.5672), Sections 7--10.  A raw
   edge-length recurrence root is therefore not a graviton.
5. Closed Regge lattice universes and symmetry-breaking mass perturbations
   have been studied by Liu--Williams,
   [*Regge calculus models of closed lattice
   universes*](https://arxiv.org/abs/1502.03000).  Their construction is a
   useful qualitative control, not the present 720-coordinate Jacobi
   spectrum.
6. Companion matrices, invariant-subspace residuals and unit-circle tests are
   standard finite-dimensional linear algebra.  Their use is not externally
   novel.

### REPOSITORY CONTROLS

- The current Jacobi census certified all `84` three-level cells and all
  `126` schedule comparisons before this audit.  Its central archive has
  SHA-256
  `64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a`.
- The same literal conformal incidence and action-relative complement were
  audited on an older near-static background.  That is a mechanically useful
  control but not evidence for the current branch.
- The current complete pre-Legendre maps are regular; no exact finite-carrier
  constraint quotient is available.  Deleting weak directions by threshold
  remains forbidden.
- The ordinary unweighted edge line-Laplacian is already a bounded no-go on
  the 600-dimensional unsigned incidence complement.  It is not loaded here.

### OPEN BEFORE EXECUTION

- current-cell conformal and shape ranks and direct-sum conditioning;
- current-cell invariance or leakage of `S_H` under `Gamma,Omega`;
- regularity of the full and admissible restricted recurrence twists;
- complete local recurrence-root modulus counts and non-normal amplification;
- schedule robustness of those root and singular-value multisets;
- external novelty of the exact current 600-cell census;
- any continuum, gauge-invariant or gravitational-wave interpretation.

Search failure is not evidence of novelty.  No located primary source reports
this exact current-branch carrier, action-relative leakage census and complete
schedule-controlled recurrence spectrum, but external novelty remains
**OPEN** pending dedicated expert review.

## Framing attack and licensed claims

The label `shape` means only the `H_M`-orthogonal complement of literal vertex
conformal changes.  It may contain scalar, vector, longitudinal,
constraint-violating, matter-frozen and discretization directions.  It is not
declared transverse--traceless.

Eigenvalues of one doubled update on an evolving background are not Lyapunov
exponents.  A resolved root outside the unit circle is **STRUCTURAL local
hyperbolicity in the declared coordinates**, not a continuum instability or
ghost.  Unit-consistency is also not a proof of long-time stability.

If the shape carrier is not invariant, projecting `Gamma` or `Omega` back
onto it would choose a point after seeing the dynamics.  The correct outcome
is a bounded no-go for the shape-only shortcut.  If it is invariant, the
complete restricted companion is selected by the action and incidence, but a
wave interpretation still requires an independently selected spatial
frequency operator and a physical observable/constraint carrier.

The licensed calculation is therefore a local temporal stability diagnostic
only.  It can advance or close that half of `P-WAVES`; it cannot derive a
graviton, dispersion law, `c`, an absolute tick, `G` or Planck units.
