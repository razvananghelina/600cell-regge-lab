# Fixed-geometry current uniqueness and the vacuum boundary: prospective proof audit

Date: 2026-09-09. Baseline `5de68f9`. No nonlinear solve is authorized.

## Repository and literature gate

The preceding turn made authoritative progress: the exact fixed-clock
reduction and its two audits are committed. That reduction does not prove
existence. The active map asks for a useful boundary-compatibility argument.

**CONTROL, already established:**
[material boundary regularity](gravity_material_canonical_boundary_result.md)
proved the fixed-incoming transverse rank 108, the static first variation,
global H4 wall gluing and every-cell affine Stokes identity. Its stated
existence theorem is local near rest and eliminates 85 internal currents
with both boundary mass distributions prescribed. Do not rerun these
controls or mistake their static rank for an off-static global theorem.

The wider repository search for strict convexity, global current uniqueness,
nonzero-flux components, quadratic Stokes certificates and closed causal
minimizers found no theorem below. Absence is not novelty evidence.

**KNOWN:** [Minguzzi, Theorems 1.2--1.3](https://link.springer.com/article/10.1007/s41114-019-0019-x)
states the reverse Cauchy--Schwarz and triangle inequalities for a single
future Lorentz cone, with equality only for proportional nonzero vectors.
Zero vectors are included below by continuity, with equality also when
one vector is zero. Local concavity of proper norm is not our discovery.

**KNOWN, different problem:** [Headrick--Hubeny, sections 2.1 and 4.1--4.2,
especially (4.10)](https://arxiv.org/pdf/1710.09516) applies convex optimization
to divergenceless timelike flows with norm bounded BELOW by one and a
boundary-flux objective. We instead fix incoming mass flux and optimize
a SUM of proper norms, allowing the causal closure for a mathematical
existence argument. Their flow-cut or Slater claims are not imported as
existence or uniqueness of our discrete matter, much less gravity.

**KNOWN:** the current-norm dust term is Brown's established structure;
see [section 6, (6.11)](https://arxiv.org/pdf/gr-qc/9304026).
Our finite potential-current space is a chosen discretization, not general
vortical dust. Literature searches used "Lorentzian optimal transport
conserved current convex proper time Beckmann formulation", "Lorentzian
flows timelike vector field convex optimization reverse triangle inequality
maximum proper time current", and "Raviart Thomas divergence free transport
uniqueness positive definite timelike current dust Hessian". External
novelty remains OPEN. No continuum theorem is used to bypass the finite proof.

## Full hypotheses

1. Freeze ANY one admissible geometry of the SAME intrinsic sd(K0) 600-cell
   slab, either opposite staircase order, full H4 reflection sector,
   14400 parent chambers, 24 spatial children / 96 four-cells per parent.
   Every four-cell is nondegenerate Lorentzian; the reference t from 0 to 1
   has spacelike level planes. Thus dt is strictly positive on each nonzero
   future causal vector. Retain the original signed nonnull-face branch.
2. Use the unchanged closed RT0 vector-density current. Closure makes it
   constant in each reference cell. Facet normal traces are single-valued;
   all mirror-wall traces vanish by the accepted H4 reflection argument.
   Use the complete fixed space, not a selected subspace.
3. Fix every incoming child flux individually to M/24, M>0 (M=1 in the
   engine), not merely the total. The top flux distribution is free, its
   total being M by closure. This leaves the existing 108 coordinates:
   85 internal plus 23 outgoing redistributions. The affine coordinate
   map is faithful. All material geometry and reference volumes are fixed.
4. The action is `m(j)=-8*pi*sum_c V_c*sqrt(-G_c(j_c,j_c))`, V_c>0,
   with the same reference/global normalization as before. No density
   penalty, lower norm bound, new boundary term, advected labels or fitting.
5. The physical material domain D is the intersection of that affine
   flux space with the OPEN future timelike cone in every cell. Assume
   D is nonempty; this is conditional feasibility, not a solved geometric
   constraint. Positive temporal-face masses then follow from future
   timelikeness. Geometry itself is not varied in this theorem.
6. For a MATHEMATICAL relaxation only, let K use the CLOSED future causal
   cones, including zero. No point outside D is accepted as a solution of
   the existing physical protocol. No vacuum/null branch is silently added.

The global normalization can equivalently be represented in one chamber,
as already proved by degree-one current homogeneity. The reference identity
`sum V_c*j_c^t = M` uses t_top=1, t_bottom=0. It is not the physical clock.

## Candidate claims and full proof outline, before execution

### A. Strict Hessian on all of D, not just rest

Let r=sqrt(-G(j,j))>0. For any current variation v in a cell,

    delta^2(-r) = G(v,v)/r + G(j,v)^2/r^3
                = G(v_perp,v_perp)/r >= 0,
    v_perp = v + G(j,v)*j/r^2.

The j-orthogonal metric is positive definite. Equality is precisely
v=alpha*j, not v=0 in an isolated cell. Thus local norm convexity alone
does NOT prove a strict global Hessian.

To exclude a GLOBAL radial variation, join cells across any facet with
nonzero base current flux. Trace continuity for both j and v forces the
same alpha on each such component. On a component C, all exterior lateral
and cut-facet fluxes vanish. Closure says outgoing top flux equals incoming
bottom flux. Affine Stokes for t says

    sum_(c in C) V_c*j_c^t = outgoing_top(C).

The left side is positive, hence this component reaches the bottom with
nonzero flux. Since every bottom variation is zero, alpha there is zero,
and therefore throughout C. This applies to every component, including
arbitrary zero/nonzero internal flux patterns. It assumes neither a fixed
component count nor an acyclic directed cell graph.

Consequently the 108-by-108 material Hessian is positive definite at every
point of D. D is convex (fixed affine fluxes intersect future cones), so
m is strictly convex there: at most one material stationary point for
this geometry. This is not a uniform lower bound on Hessian eigenvalues.

### B. Unique minimum on the compact causal closure

Affine Stokes and global closure give `sum V_c*j_c^t=M` throughout K.
Each nonnegative j_c^t is bounded by M/V_c. Because dt is timelike as a
covector, the section of each future cone with j^t=1 is compact. In block
metric coordinates `(v,u)`, h>0, G=[[h,b],[b^T,c]], this is explicit:

    G(j,j) = (v+h^-1*b*u)^T*h*(v+h^-1*b*u)
             - (b^T*h^-1*b-c)*u^2,
    b^T*h^-1*b-c > 0.

There are finitely many cells. Thus K is closed and bounded in the faithful
finite current coordinates, and nonempty by hypothesis. Its continuous
action attains a minimum. Mixing with one strictly feasible j0 shows
K is the closure of D.

For distinct currents in K, equality in convexity of m would require
their two vectors in EVERY cell to lie on one nonnegative ray (zeros
allowed). Let j be their midpoint and v their difference. On active cells
v=alpha*j; on cells where j=0, both vectors and v vanish. The component
argument above applies to the support of j because every nonzero future
causal vector still has j^t>0. It forces v=0, a contradiction. Therefore
m is strictly convex on K as well: its minimum j_* is unique.

This is a finite-geometry result. It does not prove uniqueness of continuum
optimal transport, a gravity history or the geometry being held fixed.

### C. The only remaining material boundary obstruction is zero current

Suppose j_* has a NONZERO null vector n in a cell. Perturb toward the
fixed strictly feasible j0: j(e)=(1-e)j_*+e*j0. In that cell,

    -G((1-e)n+e*j0, (1-e)n+e*j0)
      = 2*e*(1-e)*[-G(n,j0)] + e^2*[-G(j0,j0)].

Both bracketed quantities are positive. Its negative-norm action decreases
by a positive constant times sqrt(e). Changes in timelike cells are O(e);
zero cells contribute O(e); any other nonzero null cell also decreases at
order sqrt(e). Finite sums cannot cancel that strict improvement. This
contradicts minimality. Every cell of j_* is therefore either timelike
future or exactly zero.

It follows: under the stated strict-feasibility hypothesis, the ORIGINAL
open-domain material equations have a solution IF AND ONLY IF the unique
closed-cone minimizer has no zero-current cell. If it does, the original
material solution does not exist on this fixed geometry. No claim about
which case occurs on the currently sought geometry is made.

### D. Consequence for the exact clock functional

Gravity is independent of current coordinates y. With m<0, kappa>0,

    Phi_y = -(m/kappa)*m_y.

Thus the current rows of Phi vanish exactly at that unique interior
material minimizer, when it exists. There its y-Hessian is
`Phi_yy=-(m/kappa)*m_yy`, positive definite. Smooth local elimination follows
from the finite-dimensional implicit-function theorem, retaining ALL mixed
terms. No matter-only branch ambiguity is left at fixed geometry.

The accepted static reference supplies an existing interior material
stationary point, so this elimination is available near that reference,
not just conditional on an undiscovered coupled root. It reduces the
remaining local critical-point question to 115 geometric coordinates:

    mbar(qhat) = m(qhat,y_*(qhat)),
    Psi(qhat) = g(qhat) - mbar(qhat)^2/(2*kappa),
    mbar_ab = m_ab - m_ay*m_yy^-1*m_yb.

This neither proves a critical point of Psi nor makes its Hessian positive.
No algorithm or numerical solve is authorized by these identities alone.

## Mechanically different adversarial proof

Do not reuse the component graph as the decisive independent step.
Instead, for a putative radial null variation v_c=alpha_c*j_c, construct
the cellwise current `k_c=alpha_c^2*j_c`. Cell closure is immediate.
Across a shared facet, base/variation matching imply

    (alpha_c^2-alpha_d^2)*F
      = (alpha_c+alpha_d)*(alpha_c-alpha_d)*F = 0.

The bottom trace vanishes because alpha*F=0 there; lateral traces vanish.
Apply Stokes directly to `(1-t)k`:

    sum_c V_c*alpha_c^2*j_c^t = incoming_bottom(k) = 0.

Every active term is nonnegative and j_c^t>0, forcing all active alpha=0.
This is an all-facet positive certificate, not enumeration of support
patterns. Local second variation will independently be recovered by
matching coefficients after squaring a proper-norm Taylor polynomial,
not by reusing symbolic differentiation.

## Frozen controls, verifier scope and stopping boundary

Primary exact audit: generic local norm differentiation and transverse
square; arbitrary component flux/Stokes elimination; shifted-cone boundedness
identity; null-to-timelike perturbation order; fixed-clock material rows and
mixed elimination identity. Reuse old all-cell Stokes and faithful-space
certificates by checking their frozen hashes/recorded passes, not rerunning
their carrier/rank experiments. The general theorem rests on the proof
above, not on finite examples or a sampled graph search.

Independent exact audit: proper-norm square/Taylor coefficient matching,
the quadratic weighted-Stokes certificate on a generic interior/bottom
facet, rest-frame/causal equality cases, and separately coded controls.
All unknown coefficients remain symbols; no threshold or precision choice.

Controls fixed BEFORE execution:

- Known pass: flat norm `-sqrt(1-x^2)`, |x|<1, has its minimum at x=0.
- Necessary-hypothesis failure: two disconnected rest pipes with only total
  rho1+rho2 fixed have constant action -tau*(rho1+rho2). Distinct density
  splits give identical action and a radial null. Fixing total mass alone
  does not justify our theorem; individual incoming traces matter.
- Interior-existence warning: the abstract causal-norm program
  `f(x)=-sqrt(1-x^2)-x-2*(1-x)` on 0<=x<=1 has a strictly feasible x=1/2
  but unique minimum x=0. It represents a router norm and two positive-lapse
  rest-pipe norms, one of which vanishes at the optimum. It is NOT asserted
  to be an embedded Regge/RT0 mesh. It falsifies "convexity and strict
  feasibility alone imply an interior optimum", not a stronger mesh theorem.
- Nonzero null comparator: (t,x)=(1,1) improves toward (1,0), with norm
  sqrt(2e-e^2); accepting a nonzero-null minimizer must fail.

Commit this protocol and registered primary source before execution.
Preserve the first complete primary artifact before binding/executing the
independent verifier. Preserve any failure before fixing it. First artifacts
must not be overwritten by later runs. Acceptance requires both mechanisms
and the full analytic hypotheses, not just green controls.

**OPEN regardless of a pass:** the minimizer's support on the sought
geometry; existence/uniqueness of coupled geometric stationarity; a glued
history, wave observables, c, G, selected dimensional scale or external novelty.
The cone closure is a proof tool only. A zero-current minimizer cannot be
relabeled a pass of the frozen strictly positive physical model.
