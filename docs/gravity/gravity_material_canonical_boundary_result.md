# Conserved matter: global reflection lift and local canonical reduction

Date: 2026-09-07. **DERIVED, conditional finite-dimensional theorem.**

The specified potential-dust current has a locally unique stationary
internal solution near rest, with both boundary mass distributions and
geometry prescribed. Its mass boundary Legendre block is regular. This
does **not** establish regularity or a positive-height successor of the
coupled Regge-matter system. The existing static geometric seam survives.

Exact primary **33/33** and mechanically different audit **30/30** agree.
The first primary attempt was deliberately interrupted for exact-arithmetic
performance, not counted as a completed pass. See the
[execution ledger](gravity_material_canonical_boundary_execution_ledger.md).

## Complete hypotheses

1. Use the accepted rank-labelled K0 chambers, their intrinsic spatial
   barycentric subdivision, and both fixed opposite staircase orders.
   H4 acts simply transitively on 14400 old chambers, preserving rank/type
   lengths. Each has 24 spatial children and 96 four-simplices. No flat
   ambient realization of the curved metric is assumed.
2. Use the accepted closed RT0 vector-density current and volume proper-time
   action with unchanged coefficient 8*pi, in its **full H4-invariant
   reflection sector**. Potential/irrotational matter without advected
   labels is an explicitly chosen model, not general vortical dust.
3. Fixed global mass M is positive. Representative-chamber fluxes are
   multiplied by 14400, so its stored 24 child masses sum to M; physical
   parent mass is M/14400. Keep the nonzero mass class on closed S3 rather
   than imposing global exactness of the current form.
4. The reference is a static product G_c=diag(h_c,-tau^2), with compatible
   positive definite child metrics h_c, common tau>0, and positive
   child-constant reference densities rho_c. Nearby variations remain in
   the open future-timelike, nondegenerate Lorentzian domain.
5. Retain all 165 geometric edge-square types and all allowed current
   variables. Only matter is eliminated below; no geometric equation is
   solved or quotiented. The saved fine geometric root is numerical, not
   interval-certified. The conditional matter theorem holds for any static
   metric satisfying hypothesis 4, independently of that root certificate.

The [protocol](gravity_material_canonical_boundary_protocol.md) precedes
execution. Original carrier controls were reused, not rerun.

## Global lift and full fixed-space stationarity

A wall reflection fixes its facet pointwise and reverses normal
vector-density flux. Invariance forces that trace to zero. All 72 lateral
facets are accounted for, 18 on each old wall. All other 228 facet
coefficients remain allowed before closure: the chamber stabilizer is
trivial. This is not a silently imposed impermeable-wall matter model.

Copy currents with the vector-density rule. The associated ordinary
oriented three-form acquires the orientation character under reflection;
both implementations reject the untwisted-form comparator. Chamber and
facet-order signs preserve closure, and zero wall traces glue
distributionally. Coxeter word parity is well defined because every
defining relator has even length. This is an abstract gluing argument,
not a full global mesh enumeration or zero-curvature holonomy assertion.

Degree-one positive density homogeneity gives
14400*S_m(F/14400)=S_m(F), preserving global action and initial P1 type
masses without changing 8*pi.

For a differentiable finite-group invariant action at an invariant point
on an invariant affine constraint space,

    dS(v) = dS(average_g g*v).

Thus ALL fixed-space equations imply full stationarity for that invariant
boundary problem. This requires the entire fixed tangent space and
invariant boundary data. It says nothing about stability or generic waves.

## Boundary coordinates and independent rank proof

Order the 24 children identically on bottom and top; P=[I_23;-1...-1].

    m_minus = M/24 + P b,       m_plus = M/24 + P c,
    F = F0 + L_minus b + L_plus c + Z z.

Here b,c each have 23 coordinates and Z is the saved 300-by-85 internal
basis. All closure, lateral and temporal trace equations hold exactly.
Replacing a lift L by L+ZC is an internal coordinate change, not a new law.

| Exact quantity | Forward | Reverse |
|---|---:|---:|
| Fixed-M current coordinates | 131 | 131 |
| Rank of spatial-current map | 108 | 108 |
| Rank on 85 internal coordinates | 85 | 85 |
| Rank with incoming masses fixed (108 columns) | 108 | 108 |
| Full zero-spatial-current kernel | 23 | 23 |

The kernel is exactly equal bottom/top density changes with fixed total.
These are coefficient counts, **not physical gravitational DOFs**.

Primary: rational incidence lifts, exact transverse ranks, explicit density
kernel. Independent: facet temporal normals connect the cells into exactly
24 four-cell components, each reaching its corresponding bottom/top through
nonzero traces. A pure temporal conserved current has one density per
component. Fixed total removes one; fixed incoming masses remove them all.
Unequal densities across a transmitting facet fail explicitly. Independent
dual-tree lifts agree modulo Z without reusing the decisive rank test.

## Stationarity and the local matter theorem

Positivity alone is not enough for an implicit-function argument. The
independent audit checks the affine Stokes identity in every cell: mean
reference time times outward facet flux sums to V_c*j_time. Internal
facets cancel globally; zero lateral flux leaves total top mass. Hence
the static first variation -tau*integral(delta j_time) vanishes at fixed M.

Both direct differentiation and independent proper-time Taylor expansion give

    delta^2 S_m/(8*pi)
      = sum_c V_c/(rho_c*tau) * delta j_space^T h_c delta j_space.

Positive weights and exact ranks make the internal 85-by-85 Hessian
positive definite for every hypothesized reference. The smooth finite
implicit function theorem gives a **locally unique stationary** z(q,b,c).
This is not z=0 off static geometry, global existence, no caustics, or
refinement convergence.

After eliminating z, the 46-by-46 boundary Hessian is positive semidefinite
with kernel b=c, hence has blocks [[K,-K],[-K,K]], K positive definite
of size 23. Its mixed block is invertible: local **matter** Legendre
regularity on prescribed nearby geometry, not coupled regularity.

## Canonical signs and the actual joint equations

Exchanging Brown's potential and density changes the boundary term by an
exact differential. In mass coordinates pi=-8*pi*P^T*phi; constant phi is
removed at fixed M. With pre=-partial_old S and post=partial_new S, a
two-action interface variation is post_1-pre_2. Both masses and their
conjugates must match; mass conservation alone is insufficient.

    W(q,b,c) = S_Regge(q) + S_m(q,F(z(q,b,c),b,c)).

There are 50 old, 50 new and 65 internal geometric coordinates, 23 old and
23 new masses, and 85 internal currents: 296=2*73+150. Given incoming
geometry, mass and their conjugate momenta, the full successor consists of
65 internal geometric, 85 internal current, 50 geometric premomentum and
23 mass premomentum equations: **223 unknowns and equations**. Eliminating
only z leaves **138**, including EVERY mixed geometry/current Schur term.
A square count is not solvability or a physical mode count.

## Evidence and status ledger

| Item | Commit / evidence | Status |
|---|---|---|
| Protocol | `41af098` | Preregistered |
| Primary source | `c485052` | Initial implementation |
| Performance interruption ledger | `733f17d` | SIGINT, exit 130; incomplete |
| Exact QQ/checkpoint correction | `247deed` | Unchanged matrices, targets, tolerances |
| Complete primary | `8493f80`, 33/33 | DERIVED exact identities/ranks |
| Independent initial / final source | `8912896` / `55f7488` | Before execution |
| Independent artifact | `3d040b4`, 30/30 | Mechanically different corroboration |
| Global lift and conditional local matter theorem | Proof above | DERIVED under all hypotheses |
| Potential-dust carrier choice | Declared model | STRUCTURAL, not selected |
| Joint regularity and positive-height successor | Not yet computed | OPEN |
| Waves, physical tick, c, G, external novelty | Not established | OPEN |

Primary SHA256: `26f3cee4f2516fc961087b696785f748f5789d2d9a23b81aed5589a84e779de9`.
Independent SHA256: `a09b922c2d3c10d299888698d34f7cbcf5a413f4858fe2a87bed25bb039a6bd3`.

Canonical dust variables are **KNOWN**:
[Brown](https://arxiv.org/pdf/gr-qc/9304026), (3.5), (3.7), (3.10),
(3.13), section 3. Elimination and pre/post matching are **KNOWN**:
[Dittrich--Hohn](https://arxiv.org/pdf/1108.1974), (2.1)--(2.5).
[Fels--Torre](https://arxiv.org/pdf/gr-qc/0108033) discusses symmetric
criticality; only the finite averaging proof above is used here.
The post-result RT/dust/mixed-Schur search does not establish novelty.

## Next action: joint system, not another preliminary control

Use the 223 equations or their complete 138-equation reduction to test
coupled regularity and admissible evolution on the saved fine seed. No
new static refinement or finite-current control is needed.

Do not repeat the old static momentum sign-flip homotopy: since
pre=-tau*E/4 and post=+tau*E/4, it can follow
tau(lambda)=(1-2*lambda)*tau_0 into zero height at lambda=1/2. The material
completion preserves that static source and seam. This collapse neither
discovers a clock nor excludes another nonstatic branch. Examine
incoming-state admissibility and the full mixed derivatives explicitly.

No predecessor scientific verifier, full suite, PDF or external push was
run for consolidation. Both new scientific verifiers are registered.
