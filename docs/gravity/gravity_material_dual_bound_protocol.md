# Frozen-endpoint material dual bounds: prospective protocol

Date: 2026-09-09. Starting state: `37c7ba5`. Status: OPEN pending execution
and a separately bound, mechanically different audit. No target bound has
been computed when this protocol is written.

## Object and complete scope

Use the SAME intrinsic sd(K0) 600-cell, full H4 reflection sector, both
opposite staircase orders, 24 spatial children and 96 four-simplices per
representative chamber. The metric is fixed, Lorentzian, with positive
definite constant-reference-time spatial sections. Reference t runs from
0 to 1 and dt is positive on nonzero future causal vectors. Currents are
closed RT0 vector densities, constant in each cell, with matching normal
traces, zero lateral wall traces, and each incoming child flux fixed to
M/24, M=1. All 85 internal and 23 outgoing redistribution coordinates
remain free. Incoming redistribution is zero. The potential-dust action
is unchanged; no pressure, labels, counterterms or new matter law.

At this FIXED metric write j_c=j0_c+B_c y, j0_c=6 e_t, y in R^108, and

    f(j) = S_m/(8*pi) = -sum_c V_c sqrt(-j_c^T G_c j_c),  V_c>0.

The causal closure, including zero currents, is a mathematical relaxation
only. Under strict feasibility its unique minimizer exists by the accepted
[global theorem](gravity_material_global_convexity_result.md). The original
physical domain still requires every current strictly future timelike.

Only TWO already saved input states are allowed: iteration 24 of the
60-digit direct turning preparation, forward and reverse, in
`gravity_joint_turning_pair.json`. These are FAILED coupled solutions.
Do not change their geometry or current, optimize a primal variable,
evaluate a new Newton step, rerun a root search, or substitute the later
loaded-continuation states. No inference about a physical history follows.

## Repository and external prior-art gates

Map aliases checked: material dual/support certificate, weak duality,
annihilator, primal-dual gap, global matter convexity, zero-current cells.
The current map explicitly leaves this gate OPEN after the unique-minimum
theorem. Existing carrier/Stokes/boundary data are reusable inputs, not new
experiments. Old coupled searches remain completed bounded negatives.

KNOWN: reverse Lorentzian Cauchy-Schwarz, and the equivalent steep-covector
inequality, are [Minguzzi, Theorems 1.2 and 1.23](https://link.springer.com/article/10.1007/s41114-019-0019-x).
Weak dual lower bounds are standard optimization; see
[Boyd, lecture 8, lower-bound derivation](https://see.stanford.edu/materials/lsocoee364a/transcripts/ConvexOptimizationI-Lecture08.html).
[Headrick and Hubeny, section 2.2.1, (2.18)-(2.19)](https://arxiv.org/pdf/1710.09516)
also derives weak duality. Their Lorentzian flow problem (4.10) minimizes
boundary flux with a lower norm constraint; it is NOT our fixed-incoming
volume proper-norm problem. No strong-duality or continuum GR theorem is
imported. The proposed difference is a checkable certificate for these
specific frozen finite currents. External novelty remains OPEN.

## Certificate and interpretation

Find rational cell covectors p satisfying

    A p = 0,       A = [V_1 B_1^T | ... | V_96 B_96^T],
    -p_c^T G_c^-1 p_c >= 1,
    p_c is positive on the chosen future cone.

Then for EVERY feasible causal current, p_c.j_c >= sqrt(-j_c^T G_c j_c),
and exact annihilation removes y from its weighted sum. Consequently

    d(p) = -sum V_c p_c.j0_c <= f_min <= f(j_saved),
    gap = f(j_saved)-d(p) >= 0.

This is weak duality alone. A zero gap plus a strictly feasible saved
current would certify that current as the unique material minimizer.
A finite gap is ONLY an objective-value enclosure: it does not bound
current error without further coercivity information, prove no dry cells,
solve geometric equations, or derive a tick. A strictly oversized dual
norm forces a zero primal cell only at EXACT complementary optimality,
not from this arbitrary feasible certificate. No gap-size acceptance
threshold or preferred physical answer is prescribed.

## Deterministic construction (no optimizer)

1. Read all saved decimals as exact rationals. For non-old geometric
   variables use exp(saved log q); for old ones use the saved reference
   edge-length decimal squared times exp(2a). These define exact REAL input
   geometries, not intervals of unknown true roots. No geometry is rounded
   into a different problem. Rebuild G from reference-simplex Gram data.
2. Use mpmath interval arithmetic at 100 decimal digits for exp, square
   root, metric and inequality enclosures. Store endpoints as exact
   rational dyadics, not rounded display strings. Validate spatial
   Sylvester minors, det G<0, saved j^t>0 and -jGj>0 in every cell. The full
   Regge angle/causal-subsimplex audit is not repeated or newly claimed.
3. Form p_raw=-G j/sqrt(-jGj) using midpoint metric at 120 working digits;
   round ONLY these certificate entries to 90 significant decimal digits
   and interpret the result as exact rationals.
4. RREF the exact 108x384 A over Q, keeping its first-column pivot order.
   Keep every nonpivot p entry and solve the 108 pivot entries exactly.
   This selects a certificate, NOT a physical operator or matter current.
5. The uniform time covector n_c=dt lies in ker A by Stokes; check this
   exactly. Set p=p0+lambda*n. With H=G^-1 define

       a=-H_tt>0, b=-(H p0)_t, c=-p0^T H p0,
       lambda_c=(-b+sqrt(b*b+a*(1-c)))/a.

   Above this upper root the norm is at least one and the covector has
   the required time orientation. Let U be max(0, all upper interval
   endpoints of lambda_c). Fix lambda=(ceil(10^40 U)+1)/10^40, exactly.
   There is one deterministic common shift, no line search or tuning.
6. Recheck A p=0 exactly, and all dual norm/orientation inequalities by
   outward enclosures. Save p, lambda, pivot indices, primal and dual
   bounds, gap, relative gap/abs(f_saved), input and source hashes. Report
   both orders whether the bounds are narrow or poor.

## Controls, failure and adversarial gate

Before the target inputs: flat rest metric diag(1,1,1,-4), current e_t,
and p=2 dt must give exact equality; p=-2 dt must FAIL orientation despite
the same norm; p=dt must FAIL the norm bound and would give an invalid
lower bound. A spatially nonannihilating steep covector must be rejected,
even when its local cone inequalities pass. Interval sqrt/exp are checked
against exact elementary enclosing inequalities. These are controls, not
new physical evidence.

Any failed certificate/domain/implementation gate is preserved as the
FIRST artifact and has nonzero exit status; no precision or pivot change
without a separately recorded correction. A valid but poor bound is a
legitimate completed negative about this certificate's usefulness, not a
failure of matter existence. Never overwrite the first artifact on rerun.

Commit source, protocol and registration BEFORE executing. Preserve the
first primary artifact in a separate commit BEFORE binding the adversarial
source. Independent test: rebuild currents from facet-flux integration,
rebuild metric in a different basis, use 140-digit intervals, and test
G+p p^T positive definite plus positive pairing with a future vector
instead of repeating the inverse-metric upper-root construction. Verify
every exact annihilator equation and bound. Include sign, undernorm and
nonannihilator rejection controls. It need not reproduce how p was found;
its job is to test whether p certifies the claimed bound. Any disagreement
remains OPEN until explained. Then repeat the primary-literature search,
consolidate both maps together and run only relevant governance checks.
No full suite, PDF, push, solver installation or additional geometries.
