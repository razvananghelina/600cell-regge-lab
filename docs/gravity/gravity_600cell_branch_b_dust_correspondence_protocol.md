# Protocol: branch-B closed-dust correspondence, not a new branch search

Date: 2026-09-06. Prior-art gate: `23ff02a`.

## Fixed hypotheses and dictionaries

Use only the action, dust, branch and invariant-domain hypotheses in the
prior-art note. The comparison theory is closed FLRW Einstein gravity,
Lambda=0, positive conserved pressureless dust, G=c=1, real proper time.
An admissible endpoint must admit some real a_dot; passing this necessary
test is not sufficient for a trajectory to solve FLRW.

The equal-volume dictionary is fixed by intrinsic spatial volume:

    V(L)=600*(sqrt(2)/12)*L^3=50*sqrt(2)*L^3,
    a=kappa*L,   kappa=(25*sqrt(2)/pi^2)^(1/3).

The dust action is -8*pi*M*tau in the repository normalization. M is
therefore the conserved sum of the 120 rest masses, not a mass rescaled anew
on every slice. Test both of these previously motivated conventions:

1. native rest-mass identification: M_star=M;
2. the published turning-point matching: M_star=beta*M, with
   mu0=90*[2*pi-5*acos(1/3)]/pi and
   beta=3*pi*kappa/(4*mu0).

The second is an explicitly disclosed external calibration, not a derived
rest-mass identity. Neither beta nor kappa can depend on step or velocity.
No alternative radius or matter content may be selected after comparison.

## Inputs, provenance, and finite witnesses

Freeze these existing inputs:

- `gravity_600cell_finite_height_composition.json`, SHA-256
  `d4e36141863bd2ae515b96eeeff4f50eb087016cca8cfb6f4b1e3355d6fba447`;
- `gravity_600cell_finite_height_invariant_region_adversarial_resolution.json`,
  SHA-256 `813e05bd66b47cc3ae1cd35d0a2eddb9c645a850d84abeaad37d15b14a6a380f`.

Use exactly L0, L1 and L2 on the already selected v=3/2 branch B; identify
the latter by the previously classified q2 in (30,32), not by its outcome.
Do not integrate new slabs. Enclose each serialized scalar in a declared
radius 1e-50 for reporting. These are numerical witness envelopes, not new
root-existence certificates; existence is inherited from the original
classification. The all-domain argument below does not depend on their
last digits or on a finite history.

## Primary calculation, fixed before execution

Use SymPy for identities and Arb at 80 and 120 decimal digits for bounds.

1. Verify hashes, input outcomes and the declared invariant domain.
2. Reconstruct V and kappa; differentiate the dust action to verify its
   conserved mass convention. Verify the published static normalization.
3. Derive a_dot^2=4*M_star/(3*pi*a)-1 by substituting
   density=M_star/(2*pi^2*a^3) in the Friedmann constraint.
4. Compute Q=a/[4*M_star/(3*pi)] at the three saved slices under both
   mass conventions. Report Q and 1-1/Q; do not use a fitted clock. Q>1
   excludes every real a_dot. Q<=1 is only NOT EXCLUDED by this test.
5. Bound Q on the entire existing domain 0<m<=2/5, using Q proportional
   to 1/m. Report a uniform lower bound for the minimum dimensionless
   Friedmann residual, 1-1/Q, if it is positive.
6. Read the prior rigorous lower bound on 1-U and use r=2/U-1 to test
   r>3. If true, induction implies L_n>3^n*L_entry at fixed positive M.
   State the consequence for *every fixed finite positive* mass and radius
   rescaling. This does not assert infinite proper duration.
7. Check the documented mu(0)=30 against the formula, without using the
   wrong number in the proof. Record whether mu(0)>2/5 still holds.

Controls are mandatory: the cycloidal closed-dust solution must satisfy the
constraint exactly; a chosen endpoint with Q=2 must be excluded; the
published statically calibrated endpoint has Q=1; global unit scaling must
leave Q unchanged. An explicit positive-Lambda case must show that extending
the upper bound beyond Lambda=0 is invalid. No claim covers negative dust,
other spatial curvature, changed matter content or a quantum correction.

## Outcomes and stop boundary

- If no Q>1 is resolved, report INCONCLUSIVE for this necessary test.
- If numerical witnesses fail but an all-domain bound is unresolved, report
  a finite numerical counterexample only.
- If a positive all-domain margin and the independent replication both
  pass, accept a **DERIVED BOUNDED NO-GO** for identifying the invariant
  branch with closed FLRW conserved dust under the stated dictionaries.

This does not close other Regge branches, coherent refinements, an improved
action, or the 600-cell programme. It also does not prove that this branch
can never arise as a finite-resolution artefact of a convergent scheme.
Raw-wave spectral tests are paused, not overwritten or marked completed.

## Adversarial gate and reporting

Before acceptance, freeze a mechanically distinct verification: reconstruct
tetrahedron volume by a Cayley--Menger determinant; use the homogeneous ADM
constraint and cubed volume bounds rather than the primary radius division;
reconstruct the first two updates by differentiating the complete midpoint
action rather than reading their roots. Compare primary numbers only after
the independent computations finish. The detailed replication protocol is
a separate preregistration, not a retrofit of these outcomes.

Register each verifier before its first execution. Preserve any failure;
run only these verifiers and directly affected documentation/registry
checks. Update both authoritative maps with the consolidated result. The
review already knew the qualitative concern: commit ordering does not
establish blindness, independence of researchers, or external novelty.
