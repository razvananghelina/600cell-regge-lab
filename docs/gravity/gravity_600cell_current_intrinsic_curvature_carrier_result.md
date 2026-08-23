# Result: intrinsic curvature removes only the global scale direction

Date: 2026-08-23

## Headline

The two complete intrinsic-curvature operators selected before calculation
do not isolate a local physical mode carrier.  They give exactly

```text
raw deficit response F:       rank 719, kernel = global scale,
intrinsic Regge Hessian H_3:  rank 720, kernel = 0.
```

The unique raw-deficit kernel is preserved by both current Jacobi operators
in all four schedule pairs.  Therefore the current recurrence descends
canonically to

```text
E / span{global scale},       dim = 719,
```

but no further scalar/vector/tensor or gauge reduction is selected.

This is **DERIVED EXACT / COMPUTATIONAL** for the finite operators and
**STRUCTURAL** as physics.  It is a **BOUNDED NO-GO** for the proposal that
the kernel of complete intrinsic hinge curvature supplies a nontrivial local
graviton carrier.  It is simultaneously useful infrastructure: the action's
own spatial Hessian and the temporal Jacobi operators are now defined on the
same exact scale quotient.

## Complete hypotheses

The result assumes:

1. the fixed regular 600-cell spatial complex with
   `f=(120,720,1200,600)`;
2. logarithmic squared spatial-edge coordinates;
3. Euclidean intrinsic tetrahedra on each homothetic spatial slice;
4. the complete raw edge-deficit response and intrinsic spatial Regge
   scalar-curvature Hessian, with no vertex or dual-volume localization;
5. the accepted first two positive-height branch-B dust slabs at `v=3/2`;
6. conserved homogeneous total dust, zero cosmological constant and the
   frozen Lorentzian Regge action with boundary term;
7. the literal adjacent-slice edge identification, all four schedule pairs
   and all seven binary-tetrahedral minimal sectors;
8. no exact constraint quotient, independent dust perturbations, refinement,
   continuum harmonic, desired mode count or fitted spatial operator.

## Provenance ledger

| stage | commit |
|---|---|
| prior-art and canonicity census | `1e9e5ac` |
| primary protocol | `9039c0b` |
| registered primary implementation | `ec3d975` |
| first missing-helper-import failure | `30b0e4f` |
| import-only correction | `2d42556` |
| second missing-helper-constant failure | `b0170bc` |
| constant-only correction | `4592949` |
| completed mathematics / JSON serialization failure | `2cb908e` |
| scalar-serialization-only correction | `d6dc4aa` |
| passing primary artifact | `80fa483` |
| target-disclosed adversarial protocol | `9a3407d` |
| registered adversarial implementation | `a9f24fb` |
| passing adversarial artifact | `285c229` |

The primary and adversarial artifact SHA-256 values are

```text
4b16e97efbd1cb5acfbe19ed838e6c9d1173cd2b1c8fc0995286364d2c79326b
77896a1e8549072fcb92402cca065490ac88d7788b34052a7b0be326afbe695a
```

Both targeted verifiers were rerun after their artifacts were committed and
reproduced these hashes byte for byte.  No full suite was run.

## Exact local and global curvature operator

For one regular tetrahedron, in the local edge order

```text
(01,02,03,12,13,23),
```

the logarithmic derivative of the dihedral angle at edge `01` is exactly

```text
D theta_01 = sqrt(2)/6 * (1,-1,-1,-1,-1,3).
```

Relabelling and assembling all `600` tetrahedra gives

```text
F = sqrt(2)/6 B,
```

where the exact integer matrix `B` has

```text
B_ee = -5,
B_ef = +2  for two edges in a common triangle,
B_ef = -3  for opposite edges in a common tetrahedron,
B_ef =  0  otherwise.
```

Every row has the exact census `(1,10,5)` of these three nonzero types and
sums to zero.  The matrix is symmetric.  Independent modular elimination
gave

```text
rank_101(B)     = 719,
rank_1000003(B) = 719.
```

Since `B*1=0`, the upper and lower bounds coincide over the rationals:

```text
rank(B)=719,       ker(B)=span{1}.
```

This is an exact finite statement, not a numerical nullity guess.  The
kernel has a simple geometric origin: angles and deficits are invariant
under a common rescaling of all lengths.

The Schlaefli first-variation identity gives, at unit edge length,

```text
epsilon_0 = 2*pi-5*acos(1/3),
H_3       = epsilon_0 I/4 + F/2.
```

Two independently evaluated symmetric spectra classified all `720`
eigenvalues of `H_3` as nonzero-resolved, with a complete eigenvalue error
`4.388e-10`.  Thus the integrated-curvature action sees the scale variation
through the hinge-length factor even though raw angles do not.

## Complete current dynamic test

Only the trivial group sector contains the raw-deficit kernel.  In its frozen
minimal coordinates the kernel is the literal vector

```text
u=(1,...,1)/sqrt(30).
```

The primary verifier tested both

```text
F X u = 0,
(I-u u*) X u = 0,             X in {Gamma,Omega},
```

for all four schedule pairs.  Both formulations agreed in every cell:

```text
8/8 INVARIANT_CONSISTENT.
```

It also constructed the unique descended operators on `im F` and verified
the intertwining equation without choosing a fitted right inverse.

The mechanically different adversarial route did not use `B`, modular rank,
the primary tetrahedron formula, sector bases, `Gamma`, `Omega` or the
primary quotient projector.  It instead:

- reconstructed every local angle with a Cayley--Menger inverse and
  high-precision finite differences;
- recovered the complete numerical spectra
  `F:719+1` and `H_3:720+0`;
- identified the zero vector with the literal all-edge scale vector;
- tested directly

  ```text
  N u parallel M u,       V u parallel M u,
  ```

  which is equivalent to scale-line invariance because `M` is certified
  invertible;
- reproduced all eight invariant labels under orbit reversal and complex
  rephasing;
- classified an explicit orthogonal `0.1` corruption as mixing in every
  cell.

It returned

```text
ADVERSARIAL_INTRINSIC_CURVATURE_SCALE_QUOTIENT_CORROBORATED
12/12 PASS.
```

## Canonicity and look-elsewhere accounting

The operator list was fixed at `N=2` before the first rank:

1. the complete edge-deficit response `F`;
2. the complete intrinsic action Hessian `H_3`.

Exactly one of two has a proper kernel, and that kernel contains exactly the
already understood global scale direction.  The other is invertible.  Thus
the hit fraction for a nontrivial local carrier is

```text
0/2.
```

Endpoint-half vertex curvature and deficit/dual-volume densities were not
silently tried and discarded.  They require extra localization or dual-cell
conventions and were excluded in the prior-art commit.  They can be studied
only as separately declared **STRUCTURAL** constructions, not as post-result
replacements selected to obtain a preferred dimension.

## Physical meaning and kill scope

What is established:

- **DERIVED EXACT:** raw intrinsic deficits determine all `720` edge-metric
  perturbations modulo one common scale;
- **DERIVED COMPUTATIONAL / ADVERSARIALLY CORROBORATED:** the intrinsic Regge
  Hessian is invertible on the complete finite carrier;
- **DERIVED COMPUTATIONAL / ADVERSARIALLY CORROBORATED:** the current temporal
  recurrence preserves the raw-deficit scale kernel;
- **STRUCTURAL:** the temporal recurrence and spatial action Hessian descend
  to one common `719`-dimensional curvature quotient.

What is not established:

- `719` is not a graviton count or a number of physical degrees of freedom;
- no Hamiltonian/momentum constraint removes scalar or longitudinal modes;
- frozen dust has no independent perturbations;
- no scalar/vector/tensor split, dispersion relation, limiting speed,
  continuum limit, `G` or Planck scale is derived.

**Kill scope:** complete intrinsic hinge curvature, by kernel or image alone,
does not select a nontrivial local physical carrier beyond removing global
scale.  The route cannot be reopened by selecting attractive eigenvectors of
`F`, `H_3`, `Gamma` or `Omega` after inspection.

**Reopening condition:** a carrier must be selected independently by an
exact constraint/observable construction, an oriented tensor/cochain field
dictionary, a declared dual geometry with independent motivation, or a
controlled refined limit.

## Literature reconciliation

Hinge curvature and the Regge action are standard.  Glickenstein derives
curvature variations in piecewise-flat three-manifolds
(<https://arxiv.org/abs/0906.1560>), and Christiansen relates the
three-dimensional linearized Regge quadratic form to `curl^T curl` around a
Euclidean metric (<https://arxiv.org/abs/1106.4266>).  The fundamental
linearized Regge theorem identifies metric perturbations modulo vertex
translations with curvature data on a flat topologically trivial region
(<https://doi.org/10.1016/0370-2693(87)90853-7>).

Those flat-background results do not predict the present single global-scale
kernel on a closed positively curved 600-cell.  Hoehn's lattice gravitons are
curvature variables only after a flat-background constraint analysis
(<https://arxiv.org/abs/1411.5672>), while curved Regge backgrounds can break
the exact gauge symmetry
(<https://arxiv.org/abs/0905.1670>,
<https://arxiv.org/abs/0912.1817>).

A post-result search using `600-cell deficit Jacobian`, `intrinsic Regge
Hessian spectrum`, `curvature carrier scale mode` and `linearized deficit
kernel` found no primary source printing this exact integer operator, rank or
current recurrence-compatibility census.  Search absence is not proof;
external novelty remains **OPEN**.

## Next falsifiable gate

The action now supplies both halves of the first honest structural wave test
on the same exact quotient:

```text
temporal:  induced Gamma, Omega,
spatial:   induced intrinsic H_3.
```

Before reading any dispersion spectrum, test whether the induced current
operators preserve the eigenspaces of `H_3`, equivalently whether their
commutators/intertwiners vanish under a preregistered complete error census.
If they commute, simultaneous finite spatial-frequency modes exist
structurally.  If they mix resolved `H_3` eigenspaces, the simple scalar
dispersion route is a bounded no-go on the current carrier.  Either outcome
still needs a later physical constraint/tensor interpretation and refinement
before the word graviton is licensed.

## Reproduce

Run only:

```bash
/home/razvan/science/.venv/bin/python \
  reproducible/verify_gravity_600cell_current_intrinsic_curvature_carrier.py

/home/razvan/science/.venv/bin/python \
  reproducible/verify_gravity_600cell_current_intrinsic_curvature_carrier_adversarial.py
```
