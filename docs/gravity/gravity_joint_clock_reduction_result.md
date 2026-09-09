# Fixed-clock scale reduction: exact equivalence, not a history

Date: 2026-09-09.

**DERIVED, conditional algebra theorem:** the unchanged fixed-M, fixed-clock,
zero-postmomentum preparation is equivalent to stationarity of one explicit
functional in 223 normalized coordinates. The clock eliminates the 224th
shooting coordinate exactly. Primary differentiation passes **22/22**;
the independently implemented arbitrary-jet audit passes **20/20**.
Neither path computes a physical state or proves that a stationary point exists.

## Hypotheses, in full

Use the intrinsic sd(K0) fine 600-cell, the full H4 reflection sector of
14400 original chambers, 24 spatial children / 96 four-simplices per
chamber and either frozen opposite staircase order. The action is the
unchanged real-branch Lorentzian Regge area-angle sum including fixed
boundary terms, plus the conserved potential-current RT0 action
`S_m=-8*pi*sum V_ref*sqrt(-j^T G_metric j)`. No advected labels, Lambda,
new boundary function, geometry-dependent mass rule or fitted coefficient
is present. Reference volumes and current basis are metric-independent.

M>0 is fixed (M=1 in the frozen engine); old child masses are M/24.
Old 50 spatial edge squares are a fixed reference shape times exp(2a).
The free action variables are 65 internal plus 50 new logarithmic edge
squares, 85 internal currents and 23 new fixed-total relative masses.
All 223 action derivatives vanish, including both sets of new momenta.
One additional condition is `T_m=-S_m/(8*pi*M)=T0>0`, T0=0.001 in the
experiment. The outer scale a is a shooting datum, not an extra action
variation. All 15 individual strut durations remain free.

The real C2 open domain requires positive edge quantities and boundary
child masses, spacelike constant-time sections, nondegenerate Lorentzian
four-Grams, original nonnull subsimplex causal signs and strictly future
timelike currents. Positive global scaling preserves these conditions.
The theorem is about this analytic model, not a global numerical
branch certificate. The inspected/frozen engine hash is in the
[prospective protocol](gravity_joint_clock_reduction_protocol.md).

## Proof in arbitrary dimension

Write L=exp(a)>0 and q=L^2*qhat for ALL geometry. Old qhat is fixed;
xi comprises 115 free log(qhat) and 108 unchanged current coordinates.
This is an invertible coordinate change: free log(q)=xi_geo+2a and
current coordinates are unchanged. At fixed a its free-variable
derivative is the identity. No action equation is lost.

Every metric Gram scales by L^2. A p-dimensional signed squared volume
scales by L^(2p); hinge areas scale by L^2. Normalized angle arguments
are invariant. Their already fixed continuous branch stays fixed along
the positive scaling ray. Hence the complete gravitational action,
including the specified boundary terms, has degree two. The reference
current is fixed, so each positive norm sqrt(-j^T G_metric j) has degree
one. For normalized actions g(xi), m(xi), with m<0, this gives

    S(xi,L) = L^2*g(xi) + L*m(xi).
    kappa = 8*pi*M*T0 > 0.

The clock is exactly `-L*m/kappa=1`; therefore every normalized admissible
configuration has one and only one clock-satisfying lift,

    L = -kappa/m,                 a = log(-kappa/m).

Conversely, normalizing any original clock-satisfying configuration gives
that lift. This bijection is not an existence theorem for action stationarity.
For arbitrary i from 1 through 223, differentiate the original action
with L fixed, then restrict to the clock:

    R_i = L^2*g_i + L*m_i
        = L^2*(g_i - m*m_i/kappa)
        = L^2*Phi_i,

where

    Phi = g - m^2/(2*kappa).

Since L^2>0, all original action rows vanish if and only if grad(Phi)=0.
The original residual's additional positive normalization by kappa does
not change this zero set. This proves equivalence for arbitrary coordinate
count, not by extrapolating a small matrix calculation.

For arbitrary i,j,

    Phi_ij = g_ij - (m_i*m_j + m*m_ij)/kappa,
    d_j R_i = L^2*(Phi_ij - 2*m_j*Phi_i/m).

The off-shell second term generally destroys symmetry of the unrescaled
clock-restricted rows. At a critical point it vanishes. The clock's
derivative in a at fixed xi is 1 on its surface. Block Gaussian
elimination of this unit pivot in the full 224-row derivative gives
exactly L^2*Hess(Phi) at a root. Thus root nonsingularity is equivalent
to nonsingularity of this Hessian. Neither is established on the actual
carrier by this result; there is no numerical rank threshold here.

The uniform-scaling vector in original unknown coordinates is 2 on the
115 free geometry coordinates, 0 on the 108 currents and 1 on a.
Through a, the other 50 old geometric coordinates scale too. Its clock
derivative is 1, not zero: this elimination is NOT removal of gauge.

## Adversarial findings and limits

The obvious substitution shortcut is wrong. Direct substitution gives

    S_sub = kappa^2*g/m^2 - kappa,

whose stationary points generally differ from the required ones.
Differentiating S_sub also varies the shooting datum; the preparation
does not impose that additional action variation.

Exact known-answer controls on x>0, kappa=1 demonstrate the difference:

| Actions | Calculation | Exact result |
|---|---|---|
| g=x^2+2, m=-(x+1) | Original action row plus clock | x=1, L=1/2 |
| Same | Incorrectly impose scale stationarity too | S_a=1/2 at the valid root: incorrectly rejected |
| Same | Extremize naively substituted S_sub | x=2, L=1/3, but original row R=1/9: false root |
| g=x, m=-(x+1) | Test whether homogeneity implies existence | Phi'=-x<0 everywhere on the domain: no root |

The last line refutes a general inference of existence from these
scaling hypotheses. It does NOT refute the particular 600-cell problem.
These controls were fixed before execution and are not sampled evidence
for the general theorem. The two-jet implementation keeps independent
values and arbitrary directional derivatives; a repeated tangent pair
also represents diagonal Hessian entries. It uses convolution and
reciprocal recursion, no symbolic differentiation or primary functions.
It explicitly detects a clock-sign error and deletion of the outer-product
matter Hessian term. Both implementations use exact arithmetic, so there
is no adjustable numerical tolerance or precision-dependent verdict.

Phi is an auxiliary functional of this boundary preparation, NOT a new
fundamental action, symplectic generator or wave energy. Physical momenta
and any later gluing still come from S after reconstruction. In particular,
the theorem does not license a wave calculation on a failed/loaded iterate.

## Provenance and execution ledger

The prior goal turn yielded an unexecuted algebra candidate. This turn
changes authoritative evidence with a proof, preregistration and two
different completed checks. No prior nonlinear process was restarted.

| Commit | Event |
|---|---|
| `6010c95` | Clean inherited baseline; both numerical searches and audits terminal |
| `5a0a8df` | Full hypotheses, prior-art gate, protocol, primary source and registration before execution |
| `2712b45` | First primary artifact preserved, 22/22, exit 0 |
| `bd79a0c` | Independent source registered and bound AFTER primary preservation |
| `63efecd` | First independent artifact preserved, 20/20, exit 0 |
| `606d2e2` | Proof recorded; output-preservation-only source update, before write-guard validation |

Primary artifact SHA256:
`67493eaa71bd329f901d5fb02bad3a75e653fb73f7fe66cedb53b02fef9e8ee5`.
Independent artifact SHA256:
`5e2bce943e2ebca88515a87b33a44143e9ec3c2ed500d39e431effe6153c47c4`.
Protocol SHA256:
`44137d3cc948fb338ea5c5f9ab7f6aece2815f1994cb8c2eba2ea614545c6069`.
Each artifact records its actual execution source hash and commit.
There was no scientific execution failure. Shared authorship and disclosed
formula mean this is mechanically different auditing, not blind human replication.

An operational follow-up makes both runners retain an existing first
artifact rather than overwrite it during later suite runs. It changes no
algebra/check or acceptance threshold; the independent current-source
anchor is updated explicitly. The original execution sources remain in
the listed commits and the immutable JSON records. Validation of this
write guard is recorded in the consolidation, not counted as another
independent scientific result.

That focused validation is now complete: session 51563 exited 0 with
22/22 and 20/20 again, and the two first-artifact SHA256 values above
remained unchanged. The algebra was not modified and no earlier physical
experiment was rerun. These are operational repeat checks, not an added
replication claim.

The post-result literature search used "Regge fixed clock scale action",
"dust integrating factor action gravity" and "variational principle
eliminate parameter homogeneous action fixed duration matter squared".
It did not supply an equation-level existence theorem for this model.
The primary-source attributions and their limits remain those in the
protocol; external novelty is **OPEN**, not inferred from search absence.

## Status ledger and next mathematical boundary

| Item | Status |
|---|---|
| Exact fixed-clock/scale equivalence under all stated hypotheses | DERIVED |
| Zero original roots found by the two earlier bounded methods | Unchanged; not nonexistence |
| Time-reflection-symmetric boundary family physically selected | STRUCTURAL family, not selection |
| Critical point of Phi on the actual normalized causal domain | OPEN |
| Coercivity, useful global bound, uniqueness or existence theorem | OPEN |
| Coupled nonhomogeneous history and observable wave sector | OPEN |
| Duration T0 and mass M | Supplied inputs, not derived constants |
| External novelty or new physics | OPEN; none claimed |

This is a method result. Eliminating one variable does not itself make a
223-variable problem easy. It gives an exact object on which to test a
compatibility argument, and eliminates the false notion that the clock
must be solved by numerical hunting. The next question is whether the
matter stationarity and remaining geometric variations of Phi yield a
useful necessary bound or a justified existence construction. The known
near-static material regularity theorem is a control, not a global
existence theorem. Do not immediately minimize Phi or start a third
Newton search: stationary points need not be minima, and none is proved.

The physical goal is unchanged and unachieved. No full suite, PDF, external
push, new carrier evaluation, root search, cap extension or parameter scan
is part of this result.

Consolidation checks: map **17/17** (46 routes, 51 hard edges), layout
**7/7**, actual registry-only coverage guard **305 entries, 305 unique**.
Session 22174 is terminal, exit 0. These are targeted governance checks,
not a full-suite pass count. Both map files and the Mermaid source are
updated with this consolidation; rendered PDF/SVG snapshots remain stale.
