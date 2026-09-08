# Boundary compatibility: the question after a bounded solver failure

Date: 2026-09-08. Literature review while the preregistered load procedure
is still running, not a verdict on its final outcome or a new experiment.

## Repository gate and unchanged scope

The map already records the distinction between a local canonical inverse
and an admissible outgoing state. The original 24-step preparation found
0/2 pairs; the off-static diagnostic was corroborated. The
[fixed-clock load procedure](gravity_joint_turning_load_continuation_protocol.md)
now tests the SAME 224-equation target. This review does not change its
source, shape, clock, momenta, load path, tolerances or budgets.

Retain the intrinsic fine 600-cell, both 96-cell product orders, H4
reflection sector, full mixed Regge/RT0 potential-current action, fixed
M=1, old child masses 1/24, old spatial shape with only a common free
shooting scale, positive nonnull Lorentzian/future-current domain and
mean duration T0=0.001. No equation is dropped as gauge. The sought new
geometric and relative-mass momenta are all zero. This is a specified
boundary preparation, not a general Cauchy-data prescription.

## What primary literature does and does not supply

**KNOWN -- initial-data freedom is not arbitrary.**
[Gentle--Miller, section 4](https://arxiv.org/pdf/gr-qc/9706034) constructs
a York-type two-surface prescription. Their QPL/Kasner example leaves
lower-surface conformal factors among the variables to be solved, rather
than fixing the whole lower physical metric. Section 3 explicitly notes
that the finite-rotation contracted Bianchi relations are approximate.
Their lapse/shift prescription therefore cannot be imported as an exact
permission to discard four equations per vertex in our curved finite
model. Nor does their vacuum calculation establish existence for our
fixed old-shape, variable potential-current problem.

**KNOWN -- a turning surface is outside a commonly cited positivity
hypothesis, not ruled out by it.**
[Bartnik--Fodor, equations (3), (9) and Theorem 1](https://arxiv.org/pdf/gr-qc/9304004)
gives a conditional, perturbative continuum thin-sandwich result. We do
NOT invoke its existence theorem here. One required condition already
prevents an automatic application to its time-symmetric analogue:

    2 epsilon = R - K_ij K^ij + (tr K)^2,
    required by (9): 2 epsilon - R > 0.

Under the explicit hypotheses of the continuum Hamiltonian constraint
and K_ij=0, the first equation instead gives 2 epsilon-R=0. Failure of a
theorem's sufficient hypotheses is NOT a no-go. Moreover, identifying
our discrete zero canonical momenta with a particular smooth K_ij field
requires its own dictionary and limit; we have not established that map.
This observation neither proves a discrete gauge mode nor explains a
particular Newton failure.

**KNOWN -- local pieces need not assemble automatically.**
[Dittrich--Hohn, section 5.5 and Tables 1--2](https://arxiv.org/pdf/1108.1974)
exhibits a symmetry-reduced tent-move example in which solving some move
equations does not satisfy the remaining pre-constraints. This supports
checking the actual complete junction equations, not merely a square
unknown/equation count. It is not a theorem that our new 224-by-224 map is
singular or has no root. The previously corroborated static canonical
matrix and the current turning-residual matrix are different maps.

## The actual unresolved mathematical object

Write X for all 150 internal geometry/current variables and N for the
73 new geometric/mass variables. The old data are O(a): fixed spatial
shape times exp(a), old relative masses zero. On the declared open domain
define the restricted stationary set

    C = {(X,N,a): S_X=0, T_m=T0, O=O(a)}.

Its postmomentum image is

    I = {S_N(X,N,O(a)) : (X,N,a) in C}.

The question is exactly whether **0 belongs to I**, separately for the
two frozen orders, with a direct reflected-pair check at any candidate.
If the 151 defining equations of C have full derivative rank, C is
locally 73-dimensional. This is a CONDITIONAL coordinate count, not a
physical DOF count or a rank result proved by this review. Neither this
count nor local regularity near the static postmomentum proves that 0
belongs to the image.

The running artificial load path samples the particular targets
`(1-lambda)*S_N(static)`; it does not characterize all of I. Its failure
would not exclude another path or component. A genuine exclusion would
need a bound on this whole declared stationary set (or on an explicitly
specified component), not a list of failed solvers. A positive claim
still needs a complete candidate and the independent action equations.

## Bulk stationarity is not the full boundary preparation

**STRUCTURAL -- variational distinction, not a new acceptance claim.**
For the unchanged differentiable action in the stated physical domain,
the artificial linear term is supported only on the 50 new geometric
boundary coordinates. At an EXACT loaded root all 150 original internal
equations and the 23 new relative-mass momentum equations still hold.
Only the 50 new geometric momenta take the prescribed nonzero loaded
values instead of the required zero values. Thus such a root is an
interior-stationary slab with different canonical boundary data; it is
not a solution of the original turning boundary-value problem.

The phrase "not an original on-shell slab" in the running protocol is
understood relative to that FULL boundary preparation. It must not be
read as saying that the load modifies the bulk gravitational or material
equations. Conversely, interior stationarity is insufficient to promote
a loaded node to a two-slab history: the actual 73 junction equations
still have to hold. Lambda does not supply that gluing or a time map.
The fraction of load removed is not a fraction of physics established.

This algebraic distinction does not accept the observed finite-precision
nodes before their frozen independent audit, change any acceptance gate,
or authorize replacing the failed target with an easier boundary target.

## Action boundary

**OPEN:** characterize the restricted image or derive a necessary
compatibility condition strong enough to decide the target. This review
has NOT done so. It identifies the mathematical question to pursue if
the current bounded algorithm fails, without authorizing another seed
census or numerical-method sequence.

Relaxing the old spatial shape, moving the matter, replacing zero
postmomentum or fixing future durations would define a DIFFERENT problem.
Such a change cannot be presented as success of the running protocol.
Any later initial-data construction must first justify which data are
freely specifiable and which the complete equations determine. The
current run and independent acceptance gate must finish unchanged.

No new science was executed for this review. These papers establish
prior art and limits on imported arguments, not novelty or new physics.
