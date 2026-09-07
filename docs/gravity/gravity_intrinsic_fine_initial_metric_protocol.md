# Prospective fine initial-constraint solve with conserved material

Date: 2026-09-07. Starting state: `dd32305`.

## Repository and primary-literature gate

The current active gate is P-WAVES. Searches for intrinsic refinement,
conformal initial data, fixed material, coarse geometric constraints and
fine stationarity identify the accepted prescribed initial seed, the exact
intrinsic weak-constraint obstruction, and the material/coarse-data control.
None solves the new nodal equations on sd(K0). Do not rerun those controls,
the old curved root census, or the completed flat wave calibration.

**KNOWN:** [Gentle](https://arxiv.org/pdf/gr-qc/9901071), section 3,
constructs time-symmetric Regge initial data by solving for conformal metric
variables. Its vacuum axisymmetric problem is not this closed dust carrier.
[Glickenstein](https://arxiv.org/pdf/0906.1560), section 5.3, Definition 37,
supplies the multiplicative vertex-scaling family. Theorem 24 / Corollary 25
gives the endpoint-half curvature as its EHR conformal gradient. Neither
reference selects this family as fundamental physics.

[Bahr--Dittrich](https://arxiv.org/pdf/0907.4323), (4.1)--(4.2), fixes sums
of fine lengths using multipliers in three dimensions; section 5 uses hinge
(D-2)-volumes in higher dimensions. This calculation is NOT that constrained
improved-action problem, nor its four-dimensional extension. No claim of
external novelty is made. **OPEN:** existence of an admissible numerical
fine metric supporting the unchanged material weights in the stated family.

## Complete hypotheses: what is fixed and what is solved

- K0=sd(K600) is the accepted closed material carrier, with f-vector
  (2640,17040,28800,14400). The reference metric is the committed corrected
  initial seed in `gravity_prescribed_dust_initial_geometry.json`, SHA256
  `9a76e48a042a7d3e0c7e2c17f62e2249727fd5d22c6d55bfdd4f3db9c3d377f1`.
  Use its 120-digit selected six lengths, not a new solve or fitted radius.
- Kfine is its INTRINSIC barycentric subdivision, not projected K1. Its
  f-vector is (62880,408480,691200,345600). Every old chamber contributes
  24 child tetrahedra. Nonempty subsets S of the four old ranks give 15
  vertex types; proper nested pairs S<T give 50 edge types. Keep full
  subset labels, not just their cardinalities.
- Preserve the reference material measure with total mass M=1, an external
  unit. Each old chamber has mass 1/14400 and each child mass 1/345600.
  Its fine P1 mass weights are fixed throughout the solve:
  m_S=1/[4*binomial(4,|S|)*N_S] per vertex. Physical child density changes
  as fixed child mass divided by current child volume. No re-uniformizing,
  source refitting, moving worldline or free-fall assumption is allowed.
- This is a comoving, zero-extrinsic-curvature INITIAL spatial constraint
  problem, using the repository's declared endpoint-half localization
  K_v=(1/2) sum_(e incident v) l_e epsilon_e and C_v=K_v-8*pi*m_v.
  The factor 8*pi uses the unchanged source convention. This localization
  is not proved unique on arbitrary irregular meshes. A solution of these
  equations is not yet a solution of all four-dimensional edge or particle
  equations. The previous 4D check on K0 is not silently transferred here.
- The reference intrinsic lengths lbar_ST are determined by old-face
  barycenters. The disclosed STRUCTURAL family is
  l_ST=lbar_ST*exp((u_S+u_T)/2). All 15 real u_S are unknown, including the
  four old-node factors. Do not substitute the old arithmetic-psi family.
- There is no spatial boundary, no fixed coarse-length constraint and no
  multiplier. The old six marked edge lengths are OUTPUTS, each measured
  as the sum of its two child half-edges. This is a new initial state in a
  reference conformal family, not exact preservation of the old numerical
  geometry, a solved coarse effective action or a level-matched history.
- H4 is transitive on the old rank-ordered chambers and preserves their
  common reference metric and material. Consequently each subset type is
  a vertex orbit with identical local residuals. Vanishing of all 15 type
  totals is equivalent to all 62880 nodal equations WITHIN this invariant
  family. It is not a claim of 15 physical degrees of freedom, stability
  under symmetry breaking or completeness of unrestricted metrics.

## Frozen assembly and solver, before any new root

For a fine edge of type e=(S,T), its population is N_e=N_T. Compute its
global angle sum from the 24 child tetrahedra in one old chamber, each
repeated 14400 times. Then

```text
E_e = l_e * (2*pi*N_e - 14400*sum_child theta_(child,e)),
K_S = (1/2)*sum_(edge types incident S) E_e,
target_S = 8*pi/[4*binomial(4,|S|)].
```

All child Gram matrices must be positive definite, all edges real positive,
and all interior dihedral cosines strictly between -1 and 1. No clamping,
deleting equations or positivity threshold is allowed. Negative individual
deficits are not excluded by fiat. Compute the complete analytic Jacobian
by differentiating Gram inverses and conormal dihedral angles. Check its
unweighted curvature symmetry and the common-scaling derivative identity.

At each of 80 and 120 decimal digits run ONLY two predetermined seeds:
all u=0, then u_S=(-1)^|S|/1000. At most 40 Newton updates, each permitting
30 halvings, maintaining the Gram domain and strictly decreasing the
maximum normalized residual. Gates: 1e-60 and 1e-100, respectively. Record
every outcome and residual history; a failed seed is not erased. The first
valid seed in this order supplies the displayed root. Agreement is not
uniqueness. Disagreement is not resolved using desired radii or spectra.

Before new roots, calibrate regular-tetrahedron angles/volume and verify
that u=0 reproduces the already derived aggregate rank residual fractions
(1/4,1/4,-1/4,-1/4) in units 8*pi*M. These are necessary assembly controls,
not reruns of the old verifiers. Use a fixed alternating rational direction
and centered difference h=1e-15 to check the analytic derivative (gate
1e-20 relative). The common scaling and symmetry gates are 1e-60/1e-100.

Report all 15 u, masses, local and type residuals; 50 lengths and deficits;
24 child volumes; positivity margins; Jacobian singular values; six coarse
length drifts; total volume; and physical density range. Diagnostics do not
select the root. A solved positive mass constraint does not require every
hinge deficit positive. No continuum target or desired spectrum is used.

## Independent corroboration and interpretation boundary

Register and commit the primary source before execution; preserve its
artifact, including failures, before changes or comparison. Then register
and commit a mechanically different adversary. It imports no primary
geometry, assembly or derivative function: reconstruct Cartesian child
tetrahedra from saved lengths, use cross-product outward normals, and
independently count chains/stars and local mass quadrature. Check at both
precisions all fine constraint types, all edge deficits and volumes.
Agreement gates are 1e-55 / 1e-95 relative to the declared normalizations.
Reversal of Cartesian orientation must leave the result unchanged. Fixed
total-mass redistribution must break the local equations, while unchanged
reference geometry must fail the fine constraints. These controls are not
new searches. Independent finite differences of the spatial EHR functional
check the curvature gradient, not a Lorentzian dust action.

If corroborated, the allowed claim is DERIVED NUMERICAL fine INITIAL
constraint compatibility in a STRUCTURAL family. It is not interval-certified
existence, uniqueness, convergence under refinement, full 4D stationarity,
canonical data, freely falling matter, wave propagation or a derived clock.
If the two routes disagree, acceptance remains OPEN. Solver failure is a
bounded numerical outcome, not a global nonexistence theorem.

The next physical gate after spatial agreement is a direct unchanged 4D
action/source audit on the new geometry and a coherent finite-height and
particle/current problem. Do not construct wave matrices on assumed free
dust. No full suite, PDF, old branch rerun or external push.
