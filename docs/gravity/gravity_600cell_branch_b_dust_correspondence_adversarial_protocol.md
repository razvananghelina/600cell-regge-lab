# Adversarial protocol: ADM volume bound and direct midpoint-action updates

Date: 2026-09-06. Primary protocol `7fa4a08`; primary artifact commit
`de9f6b2`, SHA-256
`8039f37711c1cb3d75ec51b977755366c55da8e8cdf8ff9af1f2d8e0a83f95a7`.

The primary outcome is already known: it reports an invariant-domain
incompatibility and the first excluded saved slice is L2. The aim is to
attack that statement, not to claim a second blind prediction. All physical
hypotheses, both mass dictionaries and interpretation ceilings are unchanged.

## Mechanically different decisive routes

1. Construct the regular tetrahedron Cayley--Menger determinant symbolically.
   Derive its volume and the full 600-cell spatial volume; do not import the
   primary geometry expression or code.
2. Contract K_ij=H*g_ij with the inverse spatial metric. Substitute in the
   Einstein Hamiltonian constraint R3+K^2-K_ij*K^ij=16*pi*density,
   with R3=6/a^2, density=M_star/V and V=2*pi^2*a^3.
   Because H is real, derive V<=128*M_star^3/(27*pi). Test this cubed
   volume inequality directly, not the primary radius division.
3. Prove the all-domain bound from m<=2/5 at both 80 and 120 decimal
   digits using Arb. Recover the published static mass calibration from
   the zero-velocity action coefficient, not from a primary numeric value.
4. Independently bound U=z*Mfun(m^2*z^2) on z in [0,1/125],
   m^2*z^2 in [0,4/390625] by direct interval evaluation of the primitive
   function. This domain is small and has no divided differences. If U<1/2
   is not resolved, retain the finite-volume no-go but do not claim a new
   independent growth certificate. The already accepted invariance theorem
   itself is inherited, not rerun.

## Reconstruct the finite witness without reading its serialized roots

Rewrite the complete unchanged action in midpoint coordinates:

    b=(l0+l1)/2, delta=l1-l0, q=delta/tau,
    S=b*tau*f(q)-8*pi*M*tau,

where f is reconstructed from the spatial and boost terms in the published
cellular action. Symbolically check equality with that action. Differentiate
it in b, delta and tau to form the lapse constraint and pre/post momenta.
Do not import the primary verifier or the old elimination function E.

Derive the incoming datum at v=3/2 from the tau->0 action coefficients:
M=(f-v*f')/(8*pi), p=f'/2. Solve the complete first and second normalized
two-equation systems at 80 and 120 decimal digits using mpmath, with
maxsteps=50, tolerance 10^(-dps+15), residual acceptance 1e-60. Use fixed
seeds (lplus,tau)=(2.9,0.2) and (3.17,0.07), and retain only the previously
classified root intervals q1 in (9,10), q2 in (30,32). This is replication of
known roots, not another all-root census or an independent existence proof.
Transport M/L and p_post/L^2, never reset total M on the next slice.

Controls: reversing the post-momentum sign and resetting the normalized
mass to its incoming-curve value must spoil the same reconstructed junction;
the exact zero-H ADM configuration must saturate the volume bound; an
overlarge volume must fail; reversed Cayley--Menger sign must not produce a
positive real tetrahedron volume. The zero-Lambda hypothesis must remain
explicit. Precision agreement and residuals are numerical corroboration,
not interval root certificates.

## Disclosure after independent computation

Only after all independent records exist, read the primary artifact and
check its hash. Compare first-three-slice Q values (the cube root of the
independent volume ratios) to the primary enclosures, tolerance 1e-45;
compare the all-domain bounds by overlapping enclosures and verify the
symbolic radius/volume equivalence. Disagreement is the headline and leaves
acceptance OPEN. Use no primary midpoints to correct the reconstructed data.

Record the verifier result, both routes, controls, approximation caveats and
the precise no-go scope. Register before execution. Run no full suite.
