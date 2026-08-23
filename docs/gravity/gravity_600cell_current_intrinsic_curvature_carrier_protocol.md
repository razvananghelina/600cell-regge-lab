# Preregistered protocol: current intrinsic-curvature carrier

Date: 2026-08-23

Status: **PREREGISTERED BEFORE ANY COMPLETE CURVATURE-MATRIX RANK,
KERNEL, CURRENT-JACOBI CROSS RESIDUAL OR INDUCED OPERATOR WAS EVALUATED.**

Prior-art and canonicity commit: `1e9e5ac`.

## Frozen provenance

```text
docs/gravity/gravity_600cell_current_intrinsic_curvature_carrier_prior_art.md
  fa669499f9e3f046cc5eef96b14a412e3aa163e56f313539ae3ab63d4d3356ac

reproducible/gravity_600cell_finite_height_jacobi.json
  3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036

reproducible/gravity_600cell_finite_height_jacobi.npz
  64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a

reproducible/verify_gravity_600cell_finite_height_jacobi.py
  c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290

reproducible/verify_gravity_global_regge_orbits.py
  ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf

commons/cell600.py
  840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7

reproducible/verify_gravity_600cell_dust_full_boundary_tangent.py
  c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571
```

Require the inherited outcome `CURRENT_BRANCH_JACOBI_CERTIFIED`, `12/12`,
the exact `280`-array schema, all four schedule pairs and all seven sector
dimensions `(3,2,2,2,1,1,1)`.  The implementation may extract only named
geometry and high-precision sector-basis helpers from the frozen sources; it
may not execute another verifier.

## Target firewall and complete enumeration

The admitted operator list was fixed at `N=2` in the prior-art commit:

```text
F   = D_q epsilon,
H_3 = Hess_q sum_e l_e epsilon_e.
```

No endpoint-half vertex localization, dual volume, graph weight, current
eigenspace, continuum harmonic, desired kernel dimension, polarization,
dispersion, speed, `G`, Planck or particle input may be loaded.

All seven sector restrictions of both operators must be printed.  Every
nonzero kernel sector must be compared with both `Gamma` and `Omega` in all
four schedule pairs.  No sector, operator or schedule may be removed after a
rank or residual is seen.

## 1. Exact carrier and combinatorial curvature assembly

Reconstruct the regular 600-cell independently from `commons/cell600.py` and
the frozen tetrahedron builder.  Require exactly

```text
(V,E,F,T) = (120,720,1200,600),
five tetrahedra around every edge,
two tetrahedra around every triangular face.
```

Fix the lexicographic edge order.  In one regular tetrahedron order the six
edges as

```text
(01,02,03,12,13,23).
```

For the dihedral angle at edge `01`, exact differentiation in
`q_f=log(l_f^2)` gives

```text
D theta_01 = (sqrt(2)/6) * (1,-1,-1,-1,-1,3).       (1)
```

Every other row is obtained only by relabelling the tetrahedron.  Assemble
the complete raw-deficit response by subtracting every incident local angle
row.  Equivalently define the exact integer matrix `B` by

```text
F = (sqrt(2)/6) B,

B_ee = -5,
B_ef = +2  if e and f are distinct edges of a common triangle,
B_ef = -3  if e and f are opposite edges of a common tetrahedron,
B_ef =  0  otherwise.                              (2)
```

Require the local and global assemblies to agree entrywise, `B=B^T`, and
`B*1=0` exactly.  Require every row to contain one diagonal `-5`, ten
triangle-adjacent `+2` entries and five tetrahedron-opposite `-3` entries.

At unit edge length put

```text
epsilon_0 = 2*pi - 5*acos(1/3),
H_3       = (epsilon_0/4) I + F/2.                 (3)
```

Equation (3) must also follow by differentiating
`g_e=l_e epsilon_e/2`; it may not be altered after seeing a rank.

## 2. Mechanically distinct local derivative control

The exact coefficient pattern (1) is the primary assembly.  Independently,
construct a tetrahedron from its six squared lengths through its `3x3` Gram
matrix.  For an edge `ab`, project the other two edge vectors orthogonally to
`ab` and compute the interior dihedral cosine from their normalized scalar
product.  At 100 decimal digits use centered logarithmic steps

```text
h in {1e-18, 5e-19, 2.5e-19, 1.25e-19}
```

and fourth-order Richardson extrapolation.  Require all 36 derivatives to
agree with the relabelled exact matrix (1).  The maximum extrapolation drift
plus `1e-80` is the independent local error; it is a control and is not used
to loosen an exact combinatorial rank.

A hostile matrix with the opposite-edge coefficient sign reversed must fail
at least the scale row-sum identity and the exact-versus-numeric comparison.

## 3. Exact and calibrated rank census

Clear the harmless factor `sqrt(2)/6`.  Compute `rank(B)` independently
modulo `101` and `1000003`.  Since `B*1=0`, agreement at rank `719` proves
over the rationals that

```text
ker F = span{1}.
```

If the modular ranks disagree or are below `719`, classify the complete
kernel as `RANK_OPEN` and do not manufacture a floating null basis under this
protocol.

For `H_3`, evaluate `epsilon_0` independently at 100 and 160 decimal digits,
convert the two complete symmetric matrices separately to binary64 and use
`eigvalsh`.  For each precision define

```text
e_H = 1000*eps_machine*720*max(1,||H_3||_2) + 1e-70.
```

An eigenvalue magnitude greater than `100 e_H` is nonzero-resolved; one at
most `10 e_H` is zero-consistent; the middle band is open.  The two sorted
spectra must agree within the sum of their bounds.  Full rank is certified
only if all 720 values are nonzero-resolved in both constructions.

Reconstruct the common order-24 action and seven high-precision minimal
sector bases.  Compress `B` and `H_3` into every `30d` block.  Use the same
`10/100` symmetric singular/eigenvalue bands with a basis and binary
arithmetic bound

```text
e_R,d = 1000*eps_machine*(30d)*max(1,||R_d||_2)
        + 4*eta_basis*max(1,||R||_2).
```

The full multiplicity-restored sector ranks/nullities must reproduce the
complete rank/nullity.  Identify the trivial one-dimensional group sector by
constancy of its `24x1` group basis before loading any Jacobi matrix.  If
`ker F=span{1}`, require its only sector kernel to occur there and require the
reconstructed kernel vector to overlap the literal all-edge vector within
the frozen basis bound.

## 4. Dynamic kernel-invariance test

For every admitted nonzero kernel basis `K_R` in a minimal block and each
`X` in `{Gamma,Omega}`, compute both

```text
r_R = ||R_d X K_R||_2,
r_P = ||(I-K_R K_R*) X K_R||_2.                  (4)
```

Use the source's already frozen complete matrix error `e_X`.  With `eta_K`
the kernel-basis error, propagate

```text
e_Rinv = e_R,d (||X||+e_X)
       + ||R_d|| e_X
       + (||R_d||+e_R,d)(||X||+e_X) eta_K
       + 1000*eps_machine*(30d)*max(1,||R_d||*||X||),

e_Pinv = e_X
       + 2 eta_K (||X||+e_X)
       + 1000*eps_machine*(30d)*max(1,||X||).     (5)
```

Classify each residual by the frozen rules

```text
r <= 10 e       INVARIANT_CONSISTENT,
r > 100 e       MIXING_RESOLVED,
otherwise       INVARIANCE_OPEN.
```

The two formulations in (4) must receive the same three-way label.  A
disagreement is a control failure, not permission to choose the favorable
formula.  One resolved mixing cell refutes universal recurrence compatibility
for that kernel.  Every one of the four schedule pairs and both operators is
mandatory.

When all cells are invariant-consistent, form the unique induced operator on
`im R` using any deterministic orthonormal image basis `U_R`:

```text
A_X = U_R* R X R^+ U_R,
```

and require `U_R A_X U_R* R = R X` within the same propagated envelope.  No
eigenvalue of `A_X` is evaluated in this mission.  This is only an algebraic
descent control; the induced map is independent of the displayed
pseudoinverse when `ker R` is invariant.

Exact scalar controls must classify an invariant kernel and an explicitly
mixed kernel correctly under both formulations.

## 5. Outcome hierarchy

Apply the first applicable outcome:

1. `CURRENT_INTRINSIC_CURVATURE_CONTROL_FAILED` if provenance, geometry,
   exact assembly, finite-difference, sector reconstruction, hostile or
   synthetic controls fail, or the two invariance formulations disagree.
2. `CURRENT_INTRINSIC_CURVATURE_RANK_OPEN` if a decisive rank or kernel is
   open under the frozen rules.
3. `CURRENT_INTRINSIC_CURVATURE_CARRIER_BOUNDED_NO_GO` if every proper
   admitted kernel has at least one resolved dynamic mixing cell.
4. `CURRENT_INTRINSIC_CURVATURE_NONTRIVIAL_CANDIDATE` if an invariant proper
   kernel contains more than only the literal global scale direction.  This
   remains unaccepted until a mechanically different registered verifier
   reproduces it.
5. `CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY` if the only proper
   dynamically compatible quotient is exactly `E/span{1}` and every other
   admitted map is invertible or supplies no larger kernel.
6. `CURRENT_INTRINSIC_CURVATURE_NO_REDUCTION` if both admitted maps are
   invertible.

Outcomes 5 and 6 are **STRUCTURAL**, not physical-mode discoveries.  In
particular a `719`-dimensional scale quotient contains no derived
scalar/vector/tensor split and supplies no graviton count.

Only the new targeted verifier may be run.  No full suite is authorized.
