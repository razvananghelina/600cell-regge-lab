# Exact fixed-clock scale elimination: prospective algebra audit

Date: 2026-09-09. Starting repository commit: `6010c95`.
This is an algebra audit, NOT another nonlinear search.

## Repository and primary-literature gate

The map's active `P-WAVES` route requires boundary mathematics after two
bounded failures, not a third solver. The restricted postmomentum image in
[the existing review](gravity_joint_turning_boundary_compatibility_prior_art.md)
is still unknown. The [older scale-covariance note](gravity_600cell_tick_scale_covariance_prior_art.md)
already distinguishes simultaneous mass/length scaling from fixed mass.
That distinction is KNOWN here and is not being rediscovered numerically.
The wider repository search for clock/scale elimination, squared matter
action and integrating factors found no prior version of this reduction.
Search absence is not evidence of external novelty.

**KNOWN:** [Hartle--Sorkin, equations (12)--(14)](https://web.physics.ucsb.edu/~quniverse/papers/boundary_terms_regge84-wSorkin.pdf)
gives the bulk/boundary area-angle structure. Their presentation uses
positive-definite signature and allows a boundary-only function C; it is
not a proof of our Lorentzian implementation. Here the signed branch and
area-angle boundary convention are fixed, with no added C. Arbitrary C
need not preserve the homogeneity used below.

**KNOWN:** [Brown, section 6, equations (6.11), (6.15)](https://arxiv.org/pdf/gr-qc/9304026)
contains the conserved-current norm for dust, with different boundary and
potential formulations. We use only that established norm structure;
our frozen RT0 potential-current discretization, with no advected labels,
is not asserted to equal all of Brown's fluid models.

Primary-literature searches before this protocol used "Regge action fixed
proper time dust homogeneous global scale elimination variational integrating
factor" and "fixed time action homogeneous gravity matter squared action
critical point scale elimination". No external existence theorem or claim
of novelty is imported. The proposed identity is checked directly below.
Its relation to Routh/Jacobi--Maupertuis reduction is OPEN; those names do
not replace a proof for this boundary problem.

## Complete hypotheses and source anchor

Retain the original turning-pair protocol, not an easier target:

- intrinsic fine sd(K0) 600-cell carrier, full H4 reflection sector (14400
  original chambers), 24 spatial children / 96 four-simplices per chamber,
  either of the two opposite staircase orders;
- unchanged real-branch Lorentzian Regge area-angle action with its fixed
  boundary terms, plus `S_m=-8*pi*sum V_ref*sqrt(-j^T G_metric j)`;
- fixed positive total M (the frozen engine uses M=1), old child masses
  M/24, metric-independent conserved-current reference basis, no added
  labels, cosmological constant, counterterm, mass rule or fitted coefficient;
- positive edge quantities and child masses, spacelike constant-time
  sections, nondegenerate Lorentzian four-Grams, original nonnull causal
  subsimplex signs, strictly future-timelike currents;
- old 50 spatial edge squares fixed to a saved shape times exp(2a);
  unknowns are 65 internal and 50 new logarithmic edge squares, 85 internal
  currents and 23 new fixed-total mass coordinates, hence 223, plus a;
- all 223 action equations, including zero new geometric and relative-mass
  momenta, and `T_m=-S_m/(8*pi*M)=T0>0` (the experiment uses T0=0.001);
- a is an outer shooting datum, NOT a separately varied action variable.
  No equation S_a=0 is allowed. All 15 individual durations remain free.

Frozen implementation: `reproducible/gravity_joint_nonlinear.py`, SHA256
`bbf38dce48dc5fd97449524c77a5f7cd99e93503715307d7a9b25b5c33688888`.
The audit reads/checks this anchor without importing or executing its solver.
The general mathematical theorem assumes C2 real functions on the stated
open branch. It does not certify floating-point branch evaluation globally.

## Candidate theorem, disclosed before execution

Let L=exp(a)>0 and factor EVERY geometric edge square as q=L^2*qhat.
The old qhat is fixed. The 223 normalized variables xi consist of the
115 free log(qhat) coordinates and 108 unchanged current coordinates.
At fixed L this change leaves the 223 action derivatives unchanged.

Every metric Gram scales as L^2. Areas scale as L^2, dihedral angles stay
fixed on the positive scaling ray, and current norms scale as L. Reference
volumes/bases and M do not scale. All stated domain inequalities preserve
their signs. Thus, writing g and m for normalized gravitational and matter
actions (m<0),

    S(xi,L) = L^2*g(xi) + L*m(xi),
    kappa = 8*pi*M*T0 > 0.

The clock uniquely eliminates L=-kappa/m. Define

    Phi(xi) = g(xi) - m(xi)^2/(2*kappa).

For arbitrary coordinate i, the ORIGINAL fixed-L action row on the clock
surface is

    R_i = L^2*g_i + L*m_i = L^2*Phi_i.

Hence the 224 equations are equivalent to a critical point of Phi in
223 normalized coordinates, with L reconstructed. This is a global
coordinate equivalence on the declared open domain, not existence of
a critical point or a globally well-conditioned numerical map.

For arbitrary i,j,

    Phi_ij = g_ij - (m_i*m_j + m*m_ij)/kappa,
    d_j R_i = L^2*(Phi_ij - 2*m_j*Phi_i/m).

The latter is symmetric only at a root in general. The normalized clock
`C=-exp(a)*m/kappa-1` has C_a=1 on C=0. Eliminating this unit pivot from
the full residual derivative leaves L^2*Hess(Phi) at a critical point.
Consequently full-root regularity is equivalent to nonsingularity of that
Hessian. This does not assert either property anywhere on the actual carrier.

The uniform-scale vector in original 224 coordinates is 2 on the 115
geometric unknowns, 0 on the 108 current unknowns, and 1 on a. Through a
it also scales all 50 old edges. This is not a gauge vector.

## Explicitly forbidden conclusions and negative controls

Substituting the clock directly in the action gives

    S_sub = kappa^2*g/m^2 - kappa,

NOT Phi. Differentiating S_sub includes a variation of the shooting datum
which is not an imposed action equation. These are generally different
stationarity problems. Phi is an auxiliary functional for this preparation,
not a new gravitational action, evolution generator or physical wave Hessian.
Compute physical boundary momenta/gluing from S after lifting, never Phi.

Frozen exact algebra controls, all on x>0 and kappa=1, are:

1. g=x^2+2, m=-(x+1): original root x=1, L=1/2 must pass.
   S_a there is 1/2, so wrongly imposing S_a=0 must reject a valid solution.
2. Same control: S_sub has stationary x=2, L=1/3, but original R=1/9.
   A naive substituted-action solution must be rejected.
3. g=x, m=-(x+1): Phi'=-x has no root on x>0. Thus the scaling
   hypotheses and clock alone cannot imply existence. This is a theorem
   counterexample to a GENERAL inference, not a 600-cell no-go.

These examples are calibration/falsification controls, not a search space
used as evidence for a theorem about arbitrary actions.

## Frozen verification scope and stopping rule

Primary: exact SymPy differentiation of arbitrary smooth g,m in two
formal coordinates, representing arbitrary equal/distinct indices in
the written all-index proof; clock, gradient, diagonal/mixed Hessian,
Schur correction, root block determinant, local homogeneous factors and
the three controls. No floating tolerances, sample fits or root search.

Independent: a separately written square-zero two-parameter jet algebra,
using coefficient convolution and reciprocal multiplication, NOT symbolic
differentiation or the primary helper functions. All values, first and
mixed derivatives remain independent symbols. Any tangent pair can be
used, including equal directions; this checks arbitrary two-jets, not
selected finite polynomial witnesses. Independently substitute the exact
positive/negative controls into original equations. Explicitly test the
clock-sign error, missing rank-one Hessian term and naive S_sub reduction.

Register both verifiers exactly once. Commit primary source and this
protocol before execution. Preserve the first primary JSON and commit it
before binding/executing the independent audit. A shared author is not
human-independent or blind replication; the decisive mechanisms differ.
Any implementation failure is preserved and explained before correction.
Acceptance requires agreement of these paths and the complete analytic
hypotheses. No science run beyond these cheap algebra controls is authorized.

**OPEN irrespective of a pass:** existence, coercivity, minima, uniqueness,
an actual turning pair, nonhomogeneous history, waves, c, G or a derived tick.
M and T0 remain input. A mere rewriting is not a reason to restart solvers.
After this audit, examine whether Phi yields a useful compatibility bound;
otherwise the reduction is only a method result and the physics gate stays open.
