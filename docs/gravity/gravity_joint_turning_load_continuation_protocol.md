# Fixed-clock boundary-load continuation of the same turning preparation

Date: 2026-09-08. Starting consolidated checkpoint: `0e152f4`.

## Repository and primary-literature gate

The [completed off-static diagnostic](gravity_joint_turning_linearization_result.md)
corroborates every Hessian/Jacobian entry at the two failed endpoints and
their large finite-step nonlinear remainders. The original frozen Newton
procedure remains 0/2; it is not restarted. The active map explicitly
permits assessing another globalization method for the SAME problem.
Search aliases included boundary load, homotopy, predictor-corrector,
turning preparation, momentum envelope and duration collapse.

The old [static sign-flip identity](gravity_600cell_dust_regular_lapse_identity_result.md)
has `tau=(1-2*lambda)*tau0`; it cannot solve this fixed-clock problem.
The older [homothetic target homotopy](gravity_600cell_dust_second_tick_homotopy_first_result.md)
also failed within a fixed budget. Its different carrier, constrained
source and inherited incoming-momentum target do not settle this full
current, free-shape, zero-postmomentum boundary problem. Its warning against
an endless solver-tuning sequence is retained: this is one bounded new
algorithm, not a license to keep changing algorithms until something passes.

**KNOWN:** Euler-predictor/Newton-corrector continuation is standard;
see [Rheinboldt, abstract, DOI 10.1137/0717020](https://epubs.siam.org/doi/10.1137/0717020).
The accessible abstract, not a full-text theorem, is used only for method
attribution. The [PETSc continuation manual](https://petsc.org/main/manual/snes/#newton-with-arc-length-continuation)
gives the tangent equation and distinguishes a load path from time
stepping. We implement a simpler natural-parameter method, NOT PETSc's
arc-length algorithm; no convergence theorem for this problem is imported.
**CONTROL:** analytic curved solution and an analytically impossible target.
**OPEN:** whether this bounded path reaches the original physical target.
No external novelty claim is made.

## Unchanged physical problem and auxiliary load

Retain every hypothesis of the
[turning-pair protocol](gravity_joint_turning_pair_protocol.md): intrinsic
fine 600-cell carrier, full H4 reflection sector, both opposite 96-cell
product orders, unchanged Lorentzian Regge plus potential/irrotational RT0
current action, no advected labels, fixed global M=1 and positive
future-timelike branch. The old spatial shape is the saved 120-digit root
times one unknown common scale exp(a). Old child masses are 1/24.
All 65 internal geometric, 85 internal-current, 50 new geometric and 23
new relative-mass equations remain, plus the action-defined material
duration `T_m=0.001`. All 15 strut durations remain free variables. No
equation is deleted and no coefficient, clock, old shape or mass is tuned.

Let F(x) be the unchanged normalized 224-component residual and A its full
derivative as defined in the off-static protocol. The sole seed x0 is the
original static preparation, a=0, b=c=z=0, tau=0.001. From the committed
static full gradient define the CONSTANT numerical vector B: its entries
on the 50 new-geometric residual rows are the saved gradients divided by
`8*pi*0.001`; ALL other entries, including the clock, are exactly zero.
Use its literal committed decimal data; no re-estimation from failed
endpoints or observed path states is allowed.

    F_lambda(x) = F(x) - (1-lambda)*B,       0 <= lambda <= 1.
    A(x) dx/dlambda = -B.

The initial loaded residual must already meet the declared node tolerance.
At lambda=1 the load is exactly zero and F_lambda is exactly F. In between,
the added term is equivalently a linear new-boundary potential in log-edge
coordinates. It changes no internal equation or Hessian. It is an
ARTIFICIAL numerical boundary load, not a proposed physical source,
external force in our universe, or an extra time coordinate. Only its
zero-load endpoint can enter the original reflection-pair test.

The fixed positive clock excludes the old static tau-collapse solution.
It does not guarantee that a different branch exists. No intermediate
loaded configuration counts as an original on-shell slab or a history.

## Frozen finite algorithm

Run forward then reverse, with no extra seeds and no choice of preferred
order. At 60 digits:

1. Verify the loaded seed norm is below 1e-38. This strengthens rather
   than relaxes the old 1e-28 low-precision target and gives margin for
   conditioning. Evaluate its Jacobian as the required predictor input,
   not as another rank/derivative mission.
2. Start `h=1/8`, also the maximum increment. From the last corrected node
   solve `A*v=-B` and predict `x+h*v`, clipping h only to hit lambda=1.
3. At this new fixed lambda, make at most EIGHT full-Jacobian Newton
   corrections. Each uses the existing arbitrary-precision equilibrated
   LU, retaining all mixed terms, with linear residual below 1e-40.
   Backtracking uses exactly `1,1/2,...,1/4096`; only domain-admissible
   strict decreases of the LOADED max residual are accepted. A ninth
   residual evaluation may certify the eighth correction. Require the
   full loaded residual below 1e-38, never just small coordinate change.
4. On success, append the corrected node. If at most four corrections
   were needed and every accepted correction was full, double h up to
   1/8. If seven or eight were needed, halve h, with floor 1/1024.
   Otherwise keep h. On a failed node, restore the last corrected node
   and halve h. A retry below 1/1024 ends the order with a bounded failure.
5. At most 64 attempted load nodes and 96 Newton corrections TOTAL per
   order, including failed attempts. Predictor linear solves are counted
   separately and bounded by the 64 attempts. A failed predictor solve
   ends that order. No pseudo-arclength switch or branch hopping if a
   fold is encountered. Retain every failure and attempt.

All powers, tolerances, budgets and adaptation rules are algorithmic
choices, not geometry-selected constants. The path is chosen after seeing
the failed direct solve and diagnosis; it is not a blind physical
prediction. Preregistration prevents undisclosed subsequent changes, not
all selection bias or proof of uniqueness.

If lambda=1 is reached, refine that same candidate at 90 digits with at
most eight Newton corrections and the same backtracking, requiring F norm
below 1e-55 and unit-floor coordinate agreement with the 60-digit root
below 1e-24. No load remains. Preserve full unknowns, gradients, residuals,
domain diagnostics and mean duration at every evaluated corrector state;
checkpoint every accepted correction immediately and each load node.

Calibrate the SAME path driver before geometry on
`F(u,v)=(u^2-1, v-u^2)`, B=(3,0), seed (2,4), domain u>0. Its exact
loaded path is `u=sqrt(4-3*lambda), v=4-3*lambda`, target (1,1).
Require every corrected control node to match this curve below 1e-35.
The deliberate no-root comparator is `F(u)=u^2+1`, B=2, seed u=1,
domain u>0: a real lambda=1 root is impossible. The driver must NOT
return a target; its bounded failure is the expected control outcome.

## Acceptance, independent audit and stopping rule

Keep the original direct time-reflection checks: actual opposite-order
action, future currents, exact flux involution, all 300 internal and 73
interface equations below 1e-55, positive masses with total M=1 on all
three slices, and a nonstatic spatial change above 1e-24. Report volumes,
durations and both kinds of canonical momentum, without a preferred
expansion sign. A primary pair remains provisional pending an independent
full first-gradient/normal-flux evaluation of BOTH halves and the seam.

Preserve the primary artifact BEFORE binding/executing that audit. Its
scope is frozen here: independently recompute all 224 residual components
at every corrected nonzero-lambda node, and the last fully evaluated
state of any failed order, at 100 digits. Reconstruct currents from exact
facet normals, not the primary arbitrary-current derivative assembly.
Compare every stored first-gradient/residual component with a 1e-35
unit-floor gate for 60-digit states. Check corrected loaded node residuals
below 1e-28 independently. Any 90-digit target must satisfy the original
1e-55 unmodified equations and the reflected-pair equations independently.
Use a known Minkowski norm derivative and a past-current rejection control.
No repeated all-column Hessian audit is required. No failure endpoint or
intermediate load is accepted as physical.

A path reaching lambda<1, a failed corrector, an unresolved matrix or a
failed precision/gluing check is a bounded algorithmic outcome, NOT a
nonexistence theorem. Report corrected progress and the first terminal
reason for each order separately from test PASS counts. Do not restart
this procedure or add another solver after a negative without new
mathematical evidence about the boundary problem itself.

After a corroborated pair, the next actual physics gate is an UNREFLECTED
third slab with inherited geometric and material canonical data and free
duration. The initial external clock condition must NOT be reimposed.
Neither preparation nor a numerical load path is waves, a derived tick,
indefinite evolution or a successful theory of nature.

Commit protocol and registered source before any new execution. Preserve
earlier artifacts byte-for-byte. No full suite, old science rerun, PDF,
source retuning, external push or new physical claim from solver controls.
