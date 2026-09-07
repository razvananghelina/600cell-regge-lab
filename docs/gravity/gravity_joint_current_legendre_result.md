# Joint Regge-current local regularity

Date: 2026-09-07. **DERIVED NUMERICAL, LOCAL.**

The full coupled canonical derivative is numerically regular at the saved
fine static reference in both opposite product orders. Primary **28/28**
and independent first-gradient finite-difference **13/13** agree on every
Hessian entry and the complete matter Schur reduction. This closes the
unknown joint local-rank gate, not nonlinear evolution or interval-certified
existence. The outgoing state is not automatically an admissible incoming
state for another positive-height slab.

## Complete hypotheses and matrix

Retain all hypotheses of the
[matter boundary theorem](gravity_material_canonical_boundary_result.md):
rank-labelled K0 intrinsic subdivision, full 14400-chamber H4 reflection
sector, 24 spatial children / 96 four-simplices per chamber, closed RT0
vector-density current, orientation-character gluing, positive fixed
global mass M=1, and potential-dust action with unchanged 8*pi and no
advected labels. This is a chosen discretization, not general vortical dust.

Use the SAVED 120-digit fine spatial root, not a new solve. The boundary
geometries coincide; tau=0.001 is the declared external resolution and
j=6*e_time. Vary all 165 positive geometric quantities logarithmically and
all 131 linear current coefficients (b[23],c[23],z[85]). Keep every mixed
term and negative deficit. The reference and local derivatives are on the
nondegenerate Lorentzian, future-timelike branch. No geometric equation or
boundary momentum is discarded.

H is the full 296-coordinate Hessian. Set X=(q_internal,z), size 150,
O=(q_old,b), N=(q_new,c), sizes 73. The canonical derivative is

    J = [[H_XX,H_XN],[-H_OX,-H_ON]],       size 223.

Stationary elimination of z gives Hbar=H_aa-H_az*H_zz^{-1}*H_za, size
211, and Jbar of size 138. H_zz is positive definite by the conditional
static matter theorem. Thus Jbar regularity implies J regularity at this
reference. These are coefficient counts, not physical degrees of freedom.

## Independent evidence

Primary: analytic inverse-Gram angle derivatives on the existing signed
branch and analytic joint current/metric derivatives, including the
log-coordinate diagonal gradient term. All 100 local angle derivatives
were calibrated on a generic Minkowski simplex before target analysis;
regular and singular small-matrix controls were included. Full H was
assembled at 60 and 90 digits with identical saved input.

Independent: first-gradient centered differences and Richardson at 90
digits, steps 1e-16 and 5e-17. Each simplex's ten raw geometric and four
current directions are scattered through the exact fixed linear current
map into ALL 296 global directions. Hinge base angles are differentiated
separately. The current map is rebuilt by facet-normal inversion. No
primary angle-derivative or Hessian formula is used. A polynomial mixed
gradient control precedes target comparison.

| Quantity | Forward | Reverse |
|---|---:|---:|
| Full H, 60/90 relative Frobenius difference | 5.47e-59 | 2.42e-60 |
| Independent worst-entry relative H difference | 8.91e-54 | 8.91e-54 |
| Independent worst-entry relative Jbar difference | 8.91e-54 | 8.91e-54 |
| Equilibrated smallest singular value, binary64 diagnostic | 1.99e-8 | 2.68e-8 |
| Largest singular value, same convention | 13.35 | 13.35 |
| Stored inverse residual evaluated at 90 digits | 6.991e-5 | 3.825e-4 |

All-column errors and the whole diagnostic spectrum are saved. Entry
errors divide by max(1,abs(entry)); inverse-weighted independent
disagreement is below 7.2e-46. Row-maximum then column-maximum scaling was
preregistered. These singular values are not masses, frequencies or gauge
counts. For stored A, ||I-R*A||_F<1/10 supports its inverse via the
Neumann argument, well beyond the observed derivative disagreement. This
is not a rigorous bound on all analytic rounding/discretization error;
the seed itself is numerical. A strict interval certificate is absent.

## Duration tangent and successor limitation

The log-tau tangent is -2*tau^2/q_cross on cross variables, 2 on rho, zero
on boundary/current coordinates. Its H image equals the stored gradient:
internal/matter rows vanish, geometric boundary rows do not. Errors are
below 6.9e-86. This formula and the saved H/gradient specify the vector
and image without a rank threshold.

The internally degenerate static family is therefore not a canonical
gauge direction at fixed premomenta. Static pre=-tau*E/4 and
post=+tau*E/4 still differ. The known sign-flip homotopy following
tau(lambda)=(1-2*lambda)*tau_0 into zero is not a physical successor and
was not repeated. Regularity of one incoming image does not establish
extendibility of that solution's outgoing data.

## Provenance and status

| Item | Commit | Outcome |
|---|---|---|
| Protocol and registered primary | `058b000` | Before execution |
| First primary artifact | `b3aea55` | 28/28, exit 0 |
| Independent scope / source | `ff2442f` / `ca22366` | Before execution |
| First independent artifact | `8e2ec28` | 13/13, exit 0 |

Primary SHA256: `1190f37b5238a5c3d3b730e66668b5c31f35dd8515eb65cbee277efb89421467`.
Independent SHA256: `45bf35067e74fbc0e7dbbf166bb5644929d335d9ce87ca3362d2d3f71a783fbe`.
Both runs are terminal. See the [ledger](gravity_joint_current_legendre_execution_ledger.md).
No old science, full suite, PDF or push was run.

Canonical generating functions are **KNOWN**:
[Dittrich--Hohn](https://arxiv.org/pdf/1108.1974), (2.2)--(2.5), section 6.
Fluid boundary/initial data are **KNOWN**:
[Brown](https://arxiv.org/pdf/gr-qc/9304026), section 3. The post-result
Regge/current/Legendre search recovered standard canonical work, not a
novelty certificate. External novelty is OPEN.

**STRUCTURAL:** the carrier and potential-dust model are not selected by
self-reference. **OPEN:** nonlinear positive-duration history with inherited
material/geometric momenta, stability, physical correspondence, refinement,
waves, c and G. Next: the history, not another Hessian census or preliminary
current control.
