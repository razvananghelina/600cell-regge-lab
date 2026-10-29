# Authoritative theory map

Updated: 2026-10-29

This is the navigation and duplication-control map for the active public
600-cell Regge programme.  It is not a promotional summary.  Every route has
a complete scope in [`theory_map.json`](theory_map.json), including its
hypotheses, evidence, dependencies, search aliases and, for a bounded no-go,
the condition required to reopen it.

Read this file, [`gravity/CURRENT_STATUS.md`](gravity/CURRENT_STATUS.md) and
the binding [`../CLAUDE.md`](../CLAUDE.md) before starting a calculation.
The systematic missing-object test for every solid arrow is recorded in
[`THEORY_MAP_DEPENDENCY_AUDIT.md`](THEORY_MAP_DEPENDENCY_AUDIT.md).

Rendered snapshot: [current theory-map PDF](diagrams/theory_map_current.pdf)
([SVG](diagrams/theory_map_current.svg),
[Mermaid source](diagrams/theory_map_current.mmd)).  The JSON registry and
this Markdown file remain authoritative if a rendered snapshot becomes stale.
The PDF/SVG snapshot predates the 2026-09-06 correspondence result; only the
Markdown/JSON and Mermaid source are current. No PDF was rebuilt.

## How to use the map

Before a new calculation:

1. formulate the proposed object, carrier, operator and hypotheses;
2. search `theory_map.json` using all technical aliases of that object;
3. search the referenced result notes and verifier names before treating the
   route as new;
4. classify the proposal as an existing result, a reusable control, a
   genuinely open gate or a route already closed under the same hypotheses;
5. only then perform the literature gate and preregister a new test;
6. keep exactly one route marked `ACTIVE_GATE`;
7. when the result is consolidated, update this map and the JSON registry in
   the same commit.

Absence from this map is not evidence of novelty.  It means the repository
search must be widened before a new route is authorized.

The scientific label and route state answer different questions:

- `DERIVED`, `STRUCTURAL`, `PATTERN`, `OPEN` say how strong the evidence is;
- `ACCEPTED`, `BOUNDED_NO_GO`, `OPEN_GATE`, `BLOCKED_GATE`, `ACTIVE_GATE`,
  `METHOD_CONTROL` and `PATTERN_CONTROL` say what to do with the route next.

A solid arrow is a hard mathematical dependency.  For every such arrow the
machine registry records the concrete object supplied by the source without
which the target cannot be formulated.  A dotted arrow is only a method
control, obstruction or interpretation gate; it must never be read as an
enabling dependency or as chronology disguised as logic.

A `BOUNDED_NO_GO` is never an unrestricted impossibility claim.  Its exact
kill scope and reopening condition are in the JSON registry.

## Main map

```mermaid
flowchart TB
    F0["F-CARRIER<br/>600-cell spatial S3 carrier"]
    F1["F-ACTION<br/>Lorentzian Regge + conserved dust"]

    subgraph H["Homogeneous finite-height dynamics"]
        H1["H-ONE-SLAB<br/>classified finite-height slabs"]
        H2["H-NONUNIQUE<br/>two physical second branches"]
        H3["H-LOCAL-SELECTORS<br/>standard local selectors fail"]
        H4["H-EXTENDIBILITY<br/>branch B survives"]
        H5["H-INVARIANT-REGION<br/>unique successor at every finite step"]
        H6["H-INFINITE-LIMIT<br/>convergence / total duration open"]
        H7["H-UNIVERSAL-LIMIT<br/>continuous fixed family"]
        H8["H-GENERIC-BASIN<br/>generic incoming basin open"]
        H9["H-DUST-CORRESPONDENCE<br/>branch B fails closed-dust bound"]
    end

    subgraph NH["Nonhomogeneous canonical response"]
        N1["NH-CARRIER<br/>rank-240 geometry-selected carrier"]
        N2["NH-INTERNAL-RANK<br/>rank 239; one homogeneous line"]
        N3["NH-FREE-TICK<br/>line is not a free tick"]
        N4["NH-FIRST-TANGENT<br/>first 1440D symplectic response"]
        N5["NH-SECOND-TANGENT<br/>accepted two-step response"]
        N6["P-CONSTRAINT-QUOTIENT<br/>no exact coarse quotient"]
        N6R["P-REFINEMENT-CONSTRAINT<br/>matched on-shell refinement levels open"]
        NL["P-EDGE-LINE-LAPLACIAN<br/>flat 600D complement: bounded no-go"]
        NS["P-ACTION-SHAPE-RECURRENCE<br/>literal shape split mixes: bounded no-go"]
        NC["P-INTRINSIC-CURVATURE-CARRIER<br/>only global scale removed: bounded no-go"]
        NH3["P-H3-JACOBI-INTERTWINING<br/>simultaneous H3 modes: bounded no-go"]
        NQ["P-FULL-QEP-NONEXPANSION<br/>28/28 cells expand: bounded no-go"]
        NV["P-CENTERED-VERTEX-DUST<br/>temporal refinement alone fails"]
        NFR["P-FROZEN-SHAPE-RAYS<br/>matter + common scale cannot repair either shape"]
        N7["P-WAVES<br/>validated matter; constructive geometry OPEN"]
        N8["P-C<br/>limiting speed open"]
    end

    subgraph CTRL["Repository controls: do not rediscover"]
        C1["CTRL-OLD-TWO-STEP<br/>old near-static two-step cocycle"]
        C2["CTRL-OLD-JACOBI<br/>old acceleration-drift-stiffness form"]
        C3["R-FRIEDMANN<br/>three-level refinement pattern"]
        C4["CTRL-REFINED-H4-CONSTRAINT<br/>single refined constrained control"]
        C5["CTRL-NESTED-TANGENTIAL-CARRIER<br/>complete K600/K0/K1 displacement chain"]
        C6["CTRL-DUST-WORLDLINES<br/>matter differs; vertex free-fall test is one-sided"]
        C7["CTRL-FLAT-REGGE<br/>finite axial tensor waves calibrated"]
        C8["CTRL-MIDPOINT-OBSTRUCTION<br/>fixed-state obstruction is not a refinement norm"]
        C9["CTRL-CENTERED-SMALL-STEP<br/>positive local geometric successor"]
        C10["CTRL-PRESCRIBED-DUST-METRIC<br/>two internal 4D fills, not a history"]
        C11["CTRL-INTRINSIC-WEAK-REFINEMENT<br/>weak consistency, not fine stationarity"]
        C12["CTRL-MATERIAL-COARSE-DATA<br/>conserved mass; nonlinear spatial map"]
        C13["CTRL-MATERIAL-FLOW-COMPLETION<br/>old source embedded; free-flow equations explicit"]
        C14["CTRL-MATERIAL-CURRENT-CARRIER<br/>both unique material roots interval validated"]
        C15["CTRL-JOINT-CANONICAL<br/>coupled local numerical regularity; history open"]
    end

    subgraph SCALE["Scale and downstream physics"]
        S1["S-SCALE-NOGO<br/>no absolute classical tick"]
        D0["P-DIMENSIONAL-SOURCE<br/>non-fitted scale / quantum input absent"]
        CL["P-CONTINUUM-LIMIT<br/>local physical continuum open"]
        S2["P-G-PLANCK<br/>BLOCKED: prerequisites absent"]
        S3["P-MATTER-SM<br/>independent matter construction open"]
    end

    F0 --> F1 --> H1 --> H2
    H2 --> H3
    H2 --> H4 --> H5
    H3 -. local-selector firewall .-> H4
    H5 --> H6
    F1 --> H9
    H5 --> H9
    H9 -. background-interpretation obstruction .-> N7
    F1 --> H7
    H5 --> H8

    H1 --> N1 --> N2 --> N3
    H1 --> N4 --> N5
    N3 -. internal-kernel firewall .-> N4
    N5 --> N6
    F1 --> N6R
    N6 -. coarse no-go comparator .-> N6R
    N5 --> N7 --> N8
    F0 --> NL
    F0 --> NS
    N5 --> NS
    F0 --> NC
    N5 --> NC
    N5 --> NH3
    NC --> NH3
    N5 --> NQ
    NQ -. frozen-expansion no-go .-> N7
    NH3 -. simultaneous-mode no-go .-> N7
    NL -. comparator no-go .-> N7
    NS -. shape-carrier no-go .-> N7
    N6R -. physical-carrier / refinement test .-> N7
    H4 --> N5

    F1 --> C1 --> C2
    C1 -. method control .-> N5
    C2 -. operator-form control .-> N7
    F1 --> C3
    F1 --> C4
    F0 --> C5
    F1 --> C6
    C6 -. matter-model comparison .-> N7
    C7 -. external known-wave calibration .-> N7
    C8 -. initial-data interpretation .-> N7
    C8 -. scalar is not a refinement norm .-> N6R
    C9 -. candidate background, not free dust .-> N7
    F0 --> C10
    F1 --> C10
    C10 -. initial compatibility, not evolution .-> N7
    C10 -. corrected single-level seed .-> N6R
    C11 -. same-measure dictionary / fine obstruction .-> N6R
    C11 -. not an evolving background .-> N7
    C12 -. conditional data, not fine equations .-> N6R
    C12 -. material conservation is not free fall .-> N7
    F1 --> C13
    C12 --> C13
    C13 -. matter equations, not a coupled history .-> N7
    C13 --> C14
    C14 -. finite matter, not joint evolution .-> N7
    C10 --> C15
    C14 --> C15
    C14 --> NFR
    NFR -. two shape rays excluded .-> N7
    C15 -. local inverse, not a history .-> N7
    C9 --> NV
    C6 --> NV
    NV -. bounded matter interpretation failure .-> N7
    C3 -. refinement pattern .-> N6R
    C4 -. singular control .-> N6R
    C5 --> N6R

    F1 --> S1
    S1 -->|exact scale lift| N5
    S1 -. proves source is missing .-> D0
    C3 -. finite homogeneous pattern .-> CL
    N6R --> CL
    D0 --> S2
    N8 --> S2
    CL --> S2
    CL -. coupling interpretation .-> S3

    classDef foundation fill:#d9edf7,stroke:#31708f,color:#111;
    classDef accepted fill:#dff0d8,stroke:#3c763d,color:#111;
    classDef noGo fill:#f2dede,stroke:#a94442,color:#111;
    classDef open fill:#fcf8e3,stroke:#8a6d3b,color:#111;
    classDef blocked fill:#ffe0b2,stroke:#c25b00,stroke-width:3px,color:#111;
    classDef active fill:#eadcff,stroke:#6f42c1,stroke-width:4px,color:#111;
    classDef control fill:#eeeeee,stroke:#666,color:#111;
    classDef pattern fill:#fff1b8,stroke:#9a7b00,color:#111;

    class F0,F1 foundation;
    class H1,H4,H5,N1,N2,N4,N5 accepted;
    class H2,H3,H7,H9,N3,N6,NL,NS,NC,NH3,NQ,NV,NFR,S1 noGo;
    class H6,H8,N6R,N8,D0,CL,S3 open;
    class S2 blocked;
    class N7 active;
    class C1,C2,C4,C5,C6,C7,C8,C9,C10,C11,C12,C13,C14,C15 control;
    class C3 pattern;
```

The red nodes are bounded negatives, not failed projects.  They tell us
which exact argument must not be rerun under unchanged hypotheses.  The
orange node is unreachable until its displayed prerequisites exist.  The
purple node is the only active calculation.

## Route ledger

| Route ID | Evidence label | Route state | Current statement | Primary evidence |
|---|---|---|---|---|
| `F-CARRIER` | STRUCTURAL | FOUNDATION | Fixed regular 600-cell spatial `S^3` carrier, f-vector `(120,720,1200,600)` | [face-poset result](gravity/gravity_600cell_overlay_face_poset_result.md) |
| `F-ACTION` | DERIVED | FOUNDATION | Reproducible zero-`Lambda` Lorentzian Regge-plus-dust slab action | [published-action control](gravity/gravity_600cell_published_dust_control_result.md) |
| `H-ONE-SLAB` | DERIVED | ACCEPTED | Nonzero positive-height one-slab roots are exactly classified in the homogeneous sector | [classification](gravity/gravity_600cell_finite_height_classification_result.md) |
| `H-NONUNIQUE` | DERIVED | BOUNDED_NO_GO | At `v=3/2`, the action alone gives two physical second slabs | [composition result](gravity/gravity_600cell_finite_height_composition_result.md) |
| `H-LOCAL-SELECTORS` | DERIVED | BOUNDED_NO_GO | Causality, orientation, real branch and local regularity do not select between them | [selector audit](gravity/gravity_600cell_finite_height_selector_result.md) |
| `H-EXTENDIBILITY` | STRUCTURAL | ACCEPTED | Branch A dies; branch B has the accepted third, fourth and fifth continuations | [third-slab result](gravity/gravity_600cell_finite_height_third_slab_result.md) |
| `H-INVARIANT-REGION` | DERIVED | ACCEPTED | The accepted branch has one successor at every prescribed finite step | [invariant-region theorem](gravity/gravity_600cell_finite_height_invariant_region_result.md) |
| `H-DUST-CORRESPONDENCE` | DERIVED | BOUNDED_NO_GO | The branch-B equal-volume radius violates the closed-dust mass bound at L2 and throughout D; no clock-only or fixed-calibration rescue of the complete history | [correspondence result](gravity/gravity_600cell_branch_b_dust_correspondence_result.md) |
| `H-INFINITE-LIMIT` | OPEN | OPEN_GATE | Convergence, infinite total proper duration and completeness are not proved | [invariant-region limits](gravity/gravity_600cell_finite_height_invariant_region_result.md) |
| `H-UNIVERSAL-LIMIT` | DERIVED | BOUNDED_NO_GO | The compactified boundary contains a continuous fixed family, not one universal endpoint | [asymptotic map](gravity/gravity_600cell_finite_height_asymptotic_map_result.md) |
| `H-GENERIC-BASIN` | OPEN | OPEN_GATE | The finite census has 36 signatures; only a local neighbourhood of the representative tree is certified | [basin census](gravity/gravity_600cell_finite_height_incoming_basin_discovery_result.md) |
| `NH-CARRIER` | STRUCTURAL | ACCEPTED | A geometry-selected rank-240 scale-plus-strut tangent carrier survives the canonicity audit | [quadratic carrier](gravity/gravity_600cell_finite_height_carrier_quadratic_result.md) |
| `NH-INTERNAL-RANK` | DERIVED | ACCEPTED | Internal stationarity has rank 239 and kills every nonhomogeneous carrier direction | [rank result](gravity/gravity_600cell_finite_height_internal_carrier_rank_result.md) |
| `NH-FREE-TICK` | DERIVED | BOUNDED_NO_GO | The survivor is the lapse-constraint tangent and fixed incoming momentum removes it | [kernel reconciliation](gravity/gravity_600cell_finite_height_internal_kernel_canonical_reconciliation_result.md) |
| `NH-FIRST-TANGENT` | DERIVED | ACCEPTED | The first accepted slab has an adversarially replicated regular symplectic 1440D forced response | [first full tangent](gravity/gravity_600cell_finite_height_full_boundary_tangent_result.md) |
| `NH-SECOND-TANGENT` | DERIVED | ACCEPTED | Both complete routes establish a regular canonical two-slab response, exact physical scale lift and schedule-robust four-way composition on the unreduced carrier | [consolidated result](gravity/gravity_600cell_second_full_boundary_tangent_result.md); [preserved adversarial failure](gravity/gravity_600cell_second_full_boundary_tangent_adversarial_first_run_failure.md) |
| `CTRL-OLD-TWO-STEP` | DERIVED | METHOD_CONTROL | Two-step tangent machinery already exists on the old near-static `tau=0.0102` background | [old two-step result](gravity/gravity_600cell_dust_two_step_full_tangent_result.md) |
| `CTRL-OLD-JACOBI` | DERIVED | METHOD_CONTROL | Three-slice acceleration-drift-stiffness machinery already exists on that old background | [old Jacobi result](gravity/gravity_600cell_dust_three_slice_jacobi_result.md) |
| `CTRL-REFINED-H4-CONSTRAINT` | DERIVED | METHOD_CONTROL | A different stationary barycentric `H4` sector has one exact internal null, a compatibility hyperplane and a schedule-independent constrained response | [null coupling](gravity/gravity_600cell_refined_h4_null_coupling_result.md); [constrained response](gravity/gravity_600cell_refined_h4_constrained_response_result.md) |
| `CTRL-NESTED-TANGENTIAL-CARRIER` | DERIVED | METHOD_CONTROL | The complete `K600 -> K0 -> K1` chain transports the 360 source tangential directions with exact left inverses; the full `K0 -> K1` map also transports all 7920 K0 tangential directions | [complete chain](gravity/gravity_600cell_complete_nested_displacement_result.md) |
| `CTRL-DUST-WORLDLINES` | DERIVED | METHOD_CONTROL | Matter placement changes the action. The regular-interior free-fall criterion cannot be imported onto singular vertices; branch B passes only the restricted vertex test. No replacement or complete free-fall theorem is selected | [action dictionary](gravity/gravity_600cell_dust_worldline_dictionary_result.md); [particle junction theorem and limits](gravity/gravity_600cell_particle_junction_result.md) |
| `CTRL-FLAT-REGGE` | DERIVED | METHOD_CONTROL | External flat Regge control has the exact axial finite-spacing characteristic and two transverse curvature modes at the frozen phase; full-edge Smith and both chart exceptions agree. Accidental null and physical 600-cell waves remain open | [finite-frequency calibration and limits](gravity/gravity_flat_regge_finite_frequency_result.md) |
| `CTRL-MIDPOINT-OBSTRUCTION` | DERIVED | METHOD_CONTROL | The exact leading-state obstruction is universal for the scalar midpoint class; its deficit-square form is not a unique 600-cell fingerprint or a refinement norm | [tangent theorem and momentum offset](gravity/gravity_midpoint_obstruction_result.md) |
| `CTRL-CENTERED-SMALL-STEP` | DERIVED | METHOD_CONTROL | Centered data admit a local positive successor preserving mass/momentum; exact free vertex dust fails the separate test | [two proofs and limits](gravity/gravity_centered_small_step_result.md) |
| `CTRL-PRESCRIBED-DUST-METRIC` | DERIVED | METHOD_CONTROL | Fixed material weights admit initial metrics and internal 4D fills on K0 and its intrinsic subdivision. Fine full-action 66/66 and independent 85/85 agree; static-copy junctions remain nonstationary. No free matter or fine history | [fine 4D corroboration and limits](gravity/gravity_intrinsic_fine_product_action_result.md); [older K0](gravity/gravity_prescribed_dust_initial_geometry_result.md) |
| `CTRL-INTRINSIC-WEAK-REFINEMENT` | DERIVED | METHOD_CONTROL | Intrinsic same-metric subdivision preserves all coarse P1 constraint tests, but not fine stationarity; weak consistency alone does not select dynamics | [exact dictionary and limits](gravity/gravity_intrinsic_refinement_weak_constraint_result.md) |
| `CTRL-MATERIAL-COARSE-DATA` | DERIVED | METHOD_CONTROL | Material mass survives metric changes; marked-edge preservation needs a nonlinear lift. Five declared-family geometric parameters remain, not five physical modes | [conditional data and non-selection](gravity/gravity_material_coarse_data_result.md) |
| `CTRL-MATERIAL-FLOW-COMPLETION` | DERIVED | METHOD_CONTROL | The old source is exactly a restricted volume-flow action; releasing paths adds regular facet momentum equations. 53/53 plus independent 68/68. Finite coupled flow and history are not solved | [extension and missing equations](gravity/gravity_material_prism_completion_result.md) |
| `CTRL-MATERIAL-CURRENT-CARRIER` | DERIVED | METHOD_CONTROL | Both unique material roots are now constructed in rational 108-dimensional boxes of radius 1e-60; primary 13/13 and independent 22/22 certify contraction and strict future currents. Geometry remains unsolved | [validated roots](gravity/gravity_material_validated_minimizer_result.md); [global theorem](gravity/gravity_material_global_convexity_result.md) |
| `CTRL-JOINT-CANONICAL` | DERIVED | METHOD_CONTROL | NUMERICAL LOCAL: the full coupled derivative is regular at the saved fine static seed in both orders, primary 28/28 and independent 13/13. Not an interval certificate or a positive-height history | [complete joint derivative and limits](gravity/gravity_joint_current_legendre_result.md) |
| `R-FRIEDMANN` | PATTERN | PATTERN_CONTROL | Three refinement levels approach the homogeneous Friedmann acceleration; no convergence theorem | [refinement comparison](gravity/gravity_600cell_projected_refinement_acceleration_comparison_result.md) |
| `S-SCALE-NOGO` | DERIVED | BOUNDED_NO_GO | The scale-covariant classical action cannot select an absolute nonzero tick | [scale-covariance theorem](gravity/gravity_600cell_tick_scale_covariance_result.md) |
| `P-CONSTRAINT-QUOTIENT` | DERIVED | BOUNDED_NO_GO | The regular two-slab map has open pre/post images and no exact local quotient selected by coarse Legendre degeneracy | [bounded no-go](gravity/gravity_600cell_finite_height_constraint_quotient_result.md) |
| `P-REFINEMENT-CONSTRAINT` | OPEN | OPEN_GATE | Projected tangential alignment and a separate intrinsic weak dictionary exist; fine on-shell states and effective dynamics remain open | [weak dictionary](gravity/gravity_intrinsic_refinement_weak_constraint_result.md) |
| `P-EDGE-LINE-LAPLACIAN` | DERIVED | BOUNDED_NO_GO | The ordinary edge line-Laplacian is exactly flat on the 600-dimensional unsigned incidence complement and is not uniquely selected as physical stiffness | [exact comparator no-go](gravity/gravity_600cell_edge_line_laplacian_result.md) |
| `P-ACTION-SHAPE-RECURRENCE` | DERIVED | BOUNDED_NO_GO | The literal `H_M`-orthogonal conformal/shape split is not dynamically invariant; an oblique replication resolves mixing in 32/56 complete cells | [shape-recurrence no-go](gravity/gravity_600cell_finite_height_shape_recurrence_result.md) |
| `P-INTRINSIC-CURVATURE-CARRIER` | DERIVED | BOUNDED_NO_GO | The complete raw deficit response has exact rank 719 with only the global-scale kernel; the intrinsic Regge Hessian has rank 720, so neither selects a nontrivial local carrier | [intrinsic-curvature result](gravity/gravity_600cell_current_intrinsic_curvature_carrier_result.md) |
| `P-H3-JACOBI-INTERTWINING` | DERIVED | BOUNDED_NO_GO | Complete simultaneous diagonalization of the current recurrence by intrinsic `H_3` is false; the two independent routes have 24 common resolved-mixing cells | [intertwining result](gravity/gravity_600cell_current_h3_jacobi_intertwining_result.md) |
| `P-FULL-QEP-NONEXPANSION` | DERIVED | BOUNDED_NO_GO | The direct quadratic-polynomial route resolves roots outside `|z|=23/20` in all 28 mandatory cells; universal frozen strong nonexpansion is false | [full-QEP result](gravity/gravity_600cell_current_full_qep_replication_result.md) |
| `P-CENTERED-VERTEX-DUST` | DERIVED | BOUNDED_NO_GO | The small concave-sector centered successor fails the free-particle criterion and its signed variation per unit time stays nonzero; temporal refinement alone cannot repair it | [finite-step test](gravity/gravity_centered_vertex_test_result.md); [temporal limit](gravity/gravity_vertex_temporal_residual_result.md) |
| `P-FROZEN-SHAPE-RAYS` | DERIVED | BOUNDED_NO_GO | All 115 free geometric rows exclude zero after validated material elimination and the exact clock lift at each frozen shape. No current redistribution or common scale repairs either ray; other shapes remain open | [interval exclusion and scope](gravity/gravity_material_validated_minimizer_result.md) |
| `P-WAVES` | OPEN | ACTIVE_GATE | Both coupled methods remain 0/2. Material roots are validated and both frozen shape rays excluded (13/13; independent 22/22). Seek a constructive geometric correction or existence condition with all material Schur terms. History and waves remain open | [validated elimination and geometric next gate](gravity/gravity_material_validated_minimizer_result.md) |
| `P-C` | OPEN | OPEN_GATE | No effective limiting speed is derived | [scale and Jacobi limits](gravity/gravity_600cell_tick_scale_covariance_result.md) |
| `P-DIMENSIONAL-SOURCE` | OPEN | OPEN_GATE | No non-fitted dimensional and quantum normalization exists in the current scale-covariant classical theory | [scale no-go](gravity/gravity_600cell_tick_scale_covariance_result.md) |
| `P-CONTINUUM-LIMIT` | OPEN | OPEN_GATE | The homogeneous three-level trend is only finite PATTERN evidence; no local physical continuum limit is derived | [refinement comparison](gravity/gravity_600cell_projected_refinement_acceleration_comparison_result.md) |
| `P-G-PLANCK` | OPEN | BLOCKED_GATE | `G` and Planck units are unreachable until a dimensional/quantum source, physical causal speed and continuum action normalization all exist | [scale no-go](gravity/gravity_600cell_tick_scale_covariance_result.md) |
| `P-MATTER-SM` | OPEN | OPEN_GATE | Matter construction is an independent open branch, not an output of gravity refinement; no particles, masses, gauge algebra or Standard-Model sector are derived | [repository scope](../README.md) |

## No-go ledger and reopening rules

`CTRL-INTRINSIC-WEAK-REFINEMENT` passes exact `17/17` and independent
integral/dihedral `31/31`. Intrinsic subdivision of an unchanged metric
preserves mass and curvature under every coarse P1 test, but the fine
equations have nonzero residuals on new face/tetrahedron centers with
positive volume-density mass. This closes only same-metric strong
prolongation, not refinement. Reopen with fine geometric relaxation,
an independently justified effective action/matter prescription, or a
controlled weak limit. Coarse projection is not permission to omit a fine
equation. See the [proof and dictionary](gravity/gravity_intrinsic_refinement_weak_constraint_result.md).
This generic control needs neither the old projected chain nor a solved
600-cell root; its arrows are methodological, not chronological dependencies.

`P-CENTERED-VERTEX-DUST` is corroborated, exact `24/24` and direct-path
`20/20`, now extended by normalized temporal-limit `77/77` and independent
four-vector/continuous-variation `34/34`. In the centered |v|<=1 sector, sufficiently small positive
successors have q_next<q_previous. Admissible inward paths improve proper
time; they therefore fail even a necessary free-particle test. This is
not a contradiction of the original graph-pinned source action. Reopening
requires a controlled spatial/weak continuum interpretation or independently justified
matter completion, not moving particles to a preferred location after
seeing the failure. The signed inward variation per unit time tends to a
strictly negative nonzero limit: temporal refinement alone is now closed.
The prescribed-matter initial solve now passes, but does not itself
restore free particle motion. No new large
Hessian or old root census is authorized by this interpretation gate.

`CTRL-PRESCRIBED-DUST-METRIC` passes primary `27/27` and full-4D-action
corroboration `62/62`. Four frozen seeds at two precisions find the same
positive metric supporting fixed rank masses M/4. P1 density stays
uniform throughout the declared congruent-chamber family. The conformal
ansatz is STRUCTURAL, not selected, and no formal interval or uniqueness
theorem is claimed. Its solid inputs supply the carrier and action; its
outgoing arrows to waves and refinement are only method/seed controls.
Physical canonical/particle data and on-shell refinement remain open;
the intrinsic control above now supplies a bounded spatial mass dictionary.
Do not mistake a static internal fill for an evolving
closed cosmology or repeat the completed small solve.

The new fine full-action audit is now corroborated (`66/66`, independent
`85/85`). For the same corrected spatial metric, fixed positive material
and admissible static products, the two-slab junction has scale pullback
`4*pi*M*(tau1+tau2)>0`. Changing positive durations cannot repair it. This
is a bounded obstruction to repeated static geometry, not to evolution;
varying spatial geometry/canonical data or an independently justified
matter/action completion changes its hypotheses. All 50 seam components
are retained, not projected away. See the
[product result](gravity/gravity_intrinsic_fine_product_action_result.md).

`CTRL-CENTERED-SMALL-STEP` passes primary `79/79` and independent `77/77`.
Its declared center data do not retune the old fixed-boundary problem. The
first duration is external resolution. Before large full-edge calculations,
test the existing vertex free-fall criterion against the new slope change.
No free dust or wave acceptance follows from homogeneous stationarity.
This general-F method control adds no hard dependency.

`CTRL-MIDPOINT-OBSTRUCTION` is corroborated at `23/23` and `40/40`.
The old scalar `Delta=4*pi^2*mu^2` is a universal midpoint fixed-state
effect, not a gauge eigenvalue. A squared-deficit appearance alone does
not predict refinement decay. The actual constraint-restoration route is
still OPEN. The next background audit must derive a physical initial-data
dictionary before constructing a small-height multi-slab family. Derived
O(h^2) momentum offsets cannot simply be fitted into the old fixed-state
theorem. The new control has only dotted interpretation edges.

`CTRL-FLAT-REGGE` is accepted as an external known-answer control:
the leading-symbol audit is `24/24` plus `31/31`; the new exact finite-frequency
audit is `24/24`, independent full-edge Smith `22/22`, complete chart
exceptions `6/6`. Two transverse modes are distinguished from gauge and
the curvature-carrying accidental null. Even unit-circle roots can be chart
artifacts. The declared calibration is complete; return to the physically
justified background. No 600-cell raw-root census is resumed. This control
has no hard dependency on the homogeneous background
or matter selection; its dotted arrow is methodological, not a claim of
physical inheritance.

`CTRL-DUST-WORLDLINES` fixes the matter dictionary (`23/23`, `18/18`) and
now the bounded particle junction theorem (`61/61`, `26/26`). An interior
comoving path is stationary exactly at the center or equal unfolded
velocity. Singular vertices have one-sided cones: increasing vertex
velocity passes this restricted test, including branch B. The interior
failure therefore cannot select central dust. Full singular free fall is
still open. The independent flat tensor control and its finite-frequency
extension now pass; raw branch-B spectra remain paused. No existing matter
action or closed-dust no-go is replaced.

`H-DUST-CORRESPONDENCE` closes the declared branch-B/closed-FLRW-dust
identification. Reopening requires a different physically justified
background or controlled refinement with matched data. A new clock or
constant conversion factor cannot repair the complete fixed history.
It is not a no-go for Regge gravity or physical waves.

| Route | Closed claim under the stated hypotheses | What would legitimately reopen it |
|---|---|---|
| `H-NONUNIQUE` | The frozen homogeneous action plus its existing physical inequalities defines a unique second tick | An independently motivated selector, or a proof that nonhomogeneous/refined equations remove the ambiguity |
| `H-LOCAL-SELECTORS` | The four tested local conditions select branch A or B | A different preregistered physical selector; do not rerun the same four tests |
| `H-UNIVERSAL-LIMIT` | The current compactified map selects one universal scale ratio | A separately derived condition that breaks the continuous fixed family |
| `NH-FREE-TICK` | The rank-239 internal kernel line is a free mode or a tick | A different, derived physical carrier or boundary-data problem; not a relabelling of this line |
| `S-SCALE-NOGO` | The current scale-free classical action derives seconds, a Planck length or an absolute tick | An independently derived dimensionful scale-breaking input; inserting a measured target after inspection is fitting |
| `P-CONSTRAINT-QUOTIENT` | The fixed coarse branch-B first/second slabs select a nontrivial exact local pre/post-constraint quotient through Legendre degeneracy | A later singular move with a propagated constraint, an exact continuous symmetry of an enlarged action, a coherent refinement limit to an exact kernel, or a different/perfect action |
| `P-EDGE-LINE-LAPLACIAN` | The ordinary unweighted edge line-Laplacian orders the full 600-dimensional unsigned incidence complement by spatial frequency and is uniquely selected as physical stiffness by current symmetry/locality/positivity hypotheses | An action-derived physical carrier/operator, an oriented-cochain field dictionary, or a separately selected refined tensor operator fixed before spectrum comparison |
| `P-ACTION-SHAPE-RECURRENCE` | The literal unsigned vertex-conformal image and its `H_M`-orthogonal complement form an autonomous current recurrence after compression | A different carrier selected before spectrum inspection by an action-derived curvature observable, exact physical constraint/observable construction, oriented-cochain dictionary or controlled refined limit |
| `P-INTRINSIC-CURVATURE-CARRIER` | The kernel or image of the complete raw-deficit response or intrinsic Regge Hessian selects a nontrivial local physical carrier beyond global scale | An independently selected exact constraint/observable carrier, oriented tensor/cochain dictionary, separately motivated dual geometry or controlled refined limit |
| `P-H3-JACOBI-INTERTWINING` | Intrinsic `H_3` eigenspaces simultaneously diagonalize every mandatory current `Gamma/Omega` block on the exact scale quotient | An independently selected physical tensor/constraint carrier or different spatial operator, a full noncommuting pencil analysis, or a coherent refinement limit with a new exact intertwiner; selecting favorable cells does not reopen it |
| `P-FULL-QEP-NONEXPANSION` | Every root of every mandatory frozen current recurrence cell lies inside `|z|<23/20` | A different on-shell background, physical gauge-invariant/tensor observable carrier, later-slab nonautonomous product or controlled refinement limit; repeating this frozen census does not reopen it |

## Current decision path

The additional bounded no-go `P-FROZEN-SHAPE-RAYS` excludes exactly the
two original iteration-24 normalized shapes at every positive common
scale and every admissible current, with the original masses and clock.
Its reopening condition is a separately justified change of dimensionless
internal/new geometry preserving the old boundary family and action.
Changing only currents, common scale or tolerances cannot reopen it.
It excludes neither a shape neighbourhood nor the full boundary problem.

**2026-10-29 current priority -- constructive geometry after two certified exclusions:**
the [validated material construction](gravity/gravity_material_validated_minimizer_result.md)
passes primary **13/13** and independent **22/22**, both first runs. Each
unique material root has a rational 108-coordinate box of radius 1e-60.
The only clock lift leaves all **115/115** free geometric rows nonzero
at each normalized shape. The new bounded no-go P-FROZEN-SHAPE-RAYS
therefore excludes those two rays under every admissible current and
positive common scale, not other shapes or the full boundary problem.
Next derive a constructive correction/existence condition in normalized
geometry, retaining all mixed material terms. No old solver or material
certificate is repeated. Evidence: `7b558d1`, `51f132f`, `4b895cd`, `e12464f`.

**2026-10-29 preceding diagnostic -- necessary stress conditions:**
the [stress-compatibility diagnostic](gravity/gravity_geometric_stress_compatibility_result.md)
derives necessary inequalities from positive dust metric variation and
the fixed clock. Primary **24/24** and corrected direct hinge-Gram audit
**26/26** agree on both matrices, each numerically negative definite.
Uniform, four-rank and rational boundary-mass witnesses supply no violation.
These are necessary tests, not existence or a global absence of obstructions.
The first audit failed in symbolic-index conversion and is preserved.
Next construct the unique material minimizer with error control on the
same frozen metrics, then assess all 115 reduced geometric derivatives.
No coupled solve, changed data or physical history is authorized by this
diagnostic. Evidence: `8cf2dd8`, `095409f`, `b74db8d`, failure `3872931`,
correction `2928efa`, audit `9c38131`. The overall goal remains OPEN.

**2026-10-29 preceding result -- geometric stationarity after material existence:**
the [spacelike support theorem](gravity/gravity_material_spacelike_support_result.md)
passes primary **21/21** and corrected independent **28/28** on both exact
iteration-24 metrics. Each of 24 incoming masses anchors a four-cell chain
through three strictly spacelike internal facets. All 96 cells are nonzero
for every feasible causal current. The accepted global theorem then proves
a unique strictly timelike solution of all 108 material equations.
No minimizer coordinates or geometric root were computed. The first
independent indexing failure is preserved and corrected without changing
the problem. Local current elimination is justified here with all mixed
Schur terms; a useful compatibility/existence condition for the remaining
115 geometric equations is the next question. Both old coupled searches
remain 0/2 and are not restarted. Evidence: `0d969ca`, `5ab997d`,
`7670941`, preserved failure `3383edc`, correction `8b4c40c`, audit `7dc70ab`.

**2026-09-09 preceding conditional material theorem:**
the [global fixed-geometry matter theorem](gravity/gravity_material_global_convexity_result.md)
passes corrected **22/22** and a distinct positive weighted-Stokes **24/24**.
The first 20/22 implementation failure remains preserved. Under all stated
hypotheses, including one feasible timelike current and individually fixed
incoming masses, matter has a unique minimizer on the compact causal
relaxation. It cannot contain a nonzero null current. It solves the ORIGINAL
open-domain material equations exactly when no cell has zero current.
No actual minimizer on a new geometry or physical history was computed.
Near an interior material solution, all 108 material variables can be
eliminated with every mixed term, leaving 115 geometric critical-point
conditions. That does not make the geometric functional convex or solve it.
The subsequent objective and spacelike certificates close the frozen-metric
support question; the geometric problem remains open. Evidence: protocol
`11f13e5`, failure `8d2ea7f`,
correction `3510da3`, primary `dd91d82`, binding `a4b60db`, audit `5f72b89`.

**2026-09-09 preceding clock reduction, retained:**
the [fixed-clock scale reduction](gravity/gravity_joint_clock_reduction_result.md)
passes exact **22/22** and a mechanically distinct arbitrary-jet **20/20**.
Under the unchanged fixed-M, fixed-old-shape, zero-postmomentum hypotheses,
all 224 equations are equivalent to `grad(Phi)=0` in 223 normalized
coordinates, with `Phi=g-m^2/(2*kappa)` and `L=-kappa/m`.
Here `kappa=8*pi*M*T0`; M and T0 remain supplied. This is a DERIVED
conditional algebra result, not an emergent clock or an existing history.
The naive clock-substituted action gives different, incorrect equations;
an exact control detects its false root. No critical point on the actual
carrier, geometric minimum, coercive geometric bound or physical mode is established.
Next examine the matter/geometric stationarity conditions for a useful
compatibility bound or justified construction. This rewriting alone does
not authorize another root search. First evidence: protocol/source
`5a0a8df`, primary `2712b45`, independent binding `bd79a0c`, audit `63efecd`.
Both algebra executions are terminal; no numerical search was started.

**2026-09-08 preceding bounded searches, CLOSED:**
the [load-path experiment](gravity/gravity_joint_turning_load_continuation_result.md)
is COMPLETE and independently corroborated: **6/6 controls, 33/33 audit,
0/2 original targets**. Both orders stopped at the frozen minimum-step
boundary after correcting lambda=3/1024. Primary artifact `aebee15`
preceded independent binding `ebb69b3` and audit artifact `900c8be`.
Sessions 58812 and 48734 are terminal. Do not restart either or introduce
another solver without new mathematical evidence about the same boundary
problem. Read the [execution ledger](gravity/gravity_joint_turning_load_continuation_execution_ledger.md)
before another action. No root search is running.
The accompanying [boundary-compatibility review](gravity/gravity_joint_turning_boundary_compatibility_prior_art.md)
states the unresolved image question and the limits of the relevant
initial-data literature; it neither changes this run nor claims a no-go.
It also distinguishes original bulk stationarity from the full zero-
postmomentum boundary preparation: a boundary-loaded node supplies
neither the required target nor the actual junction equations. The
two load orders have terminated at their frozen minimum-step limit.
Neither order has an accepted zero-load pair. The six-state independent
audit confirms the residuals, not absence of other solutions. The next
question is whether zero belongs to the restricted postmomentum image,
or which boundary data may legitimately be specified freely. This remains
OPEN; no compatibility theorem has been proved by the failed searches.

**2026-09-08 preceding diagnostic, CLOSED:** the off-static residual diagnostic is now
CLOSED, primary **9/9**, independent **51/51**. All H/A entries and 18 ray
residuals agree; the large nonlinear step remainders are corroborated.
This accepts no new iterate and leaves the first nonlinear preparation at
**0/2 pairs found**, not a family no-go. The resulting bounded
boundary-load method has ALREADY completed both executions
as recorded above; do not start another copy. Keep the clock and all
internal/material equations and require the original zero-momentum target.
No unexplained cap extension, source/clock/shape retuning, repeated Hessian
or static controls, or waves on off-shell states. The
[diagnostic result](gravity/gravity_joint_turning_linearization_result.md)
and [original negative](gravity/gravity_joint_turning_pair_result.md) retain
their exact limits. Earlier dated next-step paragraphs below are historical;
the current bookmark takes precedence.

**2026-09-07 current priority:** the material-flow extension is now exact
and independently corroborated (`53/53`, `68/68`). It preserves the old
source when flow is fixed, and supplies the regular material equations
omitted by that restriction. A static-product norm bound preserves the
fine interior candidate as a starting point, not as a glued history.
The next finite problem must represent variable conserved matter and
its boundary data; a facet-flux/Whitney current carrier is proposed, not
validated or uniquely selected. Check its full variational meaning,
timelikeness, nonzero mass class and possible irrotational restriction
before a coupled successor solve. Do not repeat static fills or old
evolution theorems. See the [new specification](gravity/gravity_material_prism_completion_result.md).

**Completed fine-data stage:** the fine spatial solve (`21/21`, `27/27`)
now has its own direct full-action (`66/66`) and mechanically independent
product (`85/85`) certificate, not an assumed transfer from K0. All internal
equations hold for the frozen cases; the full boundary seam is nonzero.
Close this audit. Next define canonical/extrinsic and particle/current data
for a physically justified finite history. Existing homogeneous successor
theorems and the old two-step tangent are reusable conditional results;
do not restart them or say that no evolution has ever been constructed.
Neither a new static level nor conserved mass alone supplies free matter.
Repeated barycentric refinement needs shape-quality control before any
convergence claim. Physical waves remain open. The flat finite-frequency
control is complete; do not rerun it. The dated background/spectral review
below is historical; completed controls must not be restarted from its
old next-step wording. See [CURRENT_STATUS](gravity/CURRENT_STATUS.md).

**2026-09-06 physical correction:** the [correspondence audit](gravity/gravity_600cell_branch_b_dust_correspondence_result.md)
passed its primary `15/15` and independent `16/16` checks. Branch B fails
the declared closed Einstein--dust correspondence. Its exact discrete
existence and response matrices remain mathematical results, not validated
cosmological wave backgrounds. The next active `P-WAVES` task is a
known-answer tensor-wave calibration with action-derived observables and
normalization. This is a priority change, not a hard dependency on the
failure for defining waves. The pending sector-zero replication remains
unexecuted and unaccepted. All following dated spectral conclusions retain
only their explicitly bounded structural interpretation.

The post-result primary-source search also found an explicit non-Friedmann
unbounded-expansion root pair in Barrett et al., arXiv:gr-qc/9411008,
section 6. An equation-level comparison with our action and canonical data
is the next cheap background check; qualitative resemblance does not prove
branch identity. It does not block an independent known-answer tensor test.

The only active route is `P-WAVES`.  The earlier coarse gate,
`P-CONSTRAINT-QUOTIENT`, is now a bounded no-go: all accepted first/second
pre-Legendre systems are regular by strict margins, and two independent
finite-dimensional proofs give zero local pre/post-constraint codimension.
Resolved nonzero pseudo-constraint directions cannot be removed by a chosen
threshold without changing the finite theory.

The `CTRL-NESTED-TANGENTIAL-CARRIER` gate has passed completely.  The
normalized projected-face and midpoint derivatives give a canonical
`K600 -> K0 -> K1` chain.  Exact singleton restrictions prove rank `360` for
the original source carrier at both refinement levels, while the accepted
second link separately transports all `7920` K0 tangential directions.  This
removes post-hoc eigenvector matching and closes the former carrier-alignment
gap, but it does not transport momenta or the normal/lapse component.

The existing `CTRL-REFINED-H4-CONSTRAINT` result remains a different
stationary, homogeneous, single-level control.  The active route is now the
level-matched on-shell background normalization.  Existing static constraints
already warn that exact finite-level radius, conserved mass and stationarity
cannot simply be assumed simultaneously.  Only after this gate may the route
preregister scaling toward an exact kernel; comparing unmatched Hessians or
post-hoc mode overlaps is forbidden.

`P-WAVES` is not logically serialized behind the refinement gate.  Its first
half has now passed: the current finite-height `M,N,V` operators are derived
from all `84` Jacobi cells, all `126` schedule comparisons are robust, the
centered kinetic form is definite on the unreduced carrier and the normalized
coefficient spectra are real-consistent.  A blind first run also exposed an
omitted binary-product roundoff term; the failure is preserved and the
separately preregistered correction passes all `84` products.

The first obvious comparator has now failed exactly.  For unsigned incidence
`C`, the ordinary edge line-Laplacian is `24I-C C^T`; rank `C=120` makes it
the constant eigenvalue `24` on the full 600-dimensional complement.  It
cannot provide a nontrivial spatial-frequency ordering there, and the earlier
47/4/3 commutant counts show it is not uniquely selected by symmetry,
locality and positivity.

The temporal follow-up is now also bounded.  The blind primary run correctly
refused to build a shape companion after two equivalent numerical envelopes
disagreed in eight threshold cases.  A preregistered, mechanically different
action-metric oblique projector then classified `32/56` complete operator
cells as resolved mixing, with margins from `114` to `699` error units.  Thus
the literal `H_M`-orthogonal complement is not invariant and cannot be made
autonomous by deleting its off-block couplings.

The complete intrinsic-curvature audit is now also closed.  The exact raw
deficit response has rank `719` and kernel equal to the single global-scale
line; the intrinsic spatial Regge Hessian has rank `720`.  Both the primary
`15/15` route and a mechanically different `12/12` route agree, and all eight
dynamic tests preserve that scale line.  Hence complete hinge curvature does
not select a nontrivial local physical carrier, but the current temporal
Jacobi operators and action-derived spatial `H_3` do descend to one common
`719`-dimensional quotient.

The complete `H_3` intertwining shortcut is now closed.  The corrected
primary census retained its own `OPEN` classification with `8` commuting-
consistent, `24` open and `24` resolved-mixing cells.  The mechanically
different multiprecision entrywise route retained `4` open and resolved
mixing in `52` cells.  A target-disclosed registered reconciliation returned
`10/10`: all `24` primary resolved cells are also independently resolved,
so the universal all-cells-commute conjunction is false.  The two inherited
`OPEN` outcomes remain correct as incomplete full classifications; their
open cells cannot restore a universal conjunction after other mandatory
cells exclude zero by both methods.

The full noncommuting quadratic recurrence has now been replicated directly.
The target-disclosed generalized-Schur/contour route returned `12/12` and
classified all `28/28` mandatory cells as `STRONG_EXPANSION_RESOLVED` outside
`|z|=23/20`.  Counts are identical across schedules: `2400/472` direct roots
inside/outside and `4792/960` after irrep weighting.  The minimum positive
contour lower bound is `1.57e-4` and the maximum QEP residual is `1.81e-15`.
This closes universal frozen strong nonexpansion, not physical stability.

`P-WAVES` remains active but depends hard only on the accepted two-step
response which supplies its temporal polynomial.  The failed `H_3` shortcut
and full-QEP expansion result are dotted obstructions, not constructors.  The
next physical target must first derive a physical constraint quotient or
gauge-invariant tensor/curvature observable carrier and an action-selected
spatial operator on that same carrier.  Only then are spatial `k`,
unit-circle roots, long-wavelength `omega(k)`, polarization multiplicity and
a candidate lattice speed definable.  A later-slab cocycle may independently
test persistence of the frozen expanding roots, but cannot by itself supply a
graviton or dispersion law.

`P-G-PLANCK` is now explicitly `BLOCKED_GATE`, not merely an ordinary open
descendant.  `S-SCALE-NOGO` proves that the present classical theory supplies
no absolute unit, while neither the Friedmann pattern nor a candidate wave
sector creates one.  The map therefore exposes the missing independent
`P-DIMENSIONAL-SOURCE`; its physical nature is **OPEN** and unspecified.
Even such a source would not suffice by itself: a physical causal speed and a
local continuum action normalization are separate hard prerequisites.

The systematic dependency audit is recorded in
[`THEORY_MAP_DEPENDENCY_AUDIT.md`](THEORY_MAP_DEPENDENCY_AUDIT.md).  It
requires every hard edge to name both the supplied object and what becomes
undefined without it.  It corrected three false dependencies: the universal
limit now depends directly on the action rather than branch-B extendibility;
refined constraint restoration depends on the action and nested carrier,
while the coarse no-go is only a comparator; and the finite homogeneous
Friedmann trend is a dotted pattern control rather than a constructor of a
local continuum limit.  The `H_3` and full-QEP results are represented by
their own bounded-no-go subroutes: their genuine temporal/spatial inputs
remain solid, while both edges to `P-WAVES` are dotted because obstructions do
not construct the missing physical carrier or dispersion relation.

The earlier edge audit also removed two chronology arrows.  Failure of the
tested local selectors is a firewall, not the object that generates branch-B
extendibility.  Likewise the rank-239 internal-kernel analysis is a firewall,
not the construction of the complete 1440-dimensional forced tangent.  The
matter/Standard-Model branch is independent and is no longer drawn as an
automatic consequence of gravity refinement.

## Update invariant

The machine verifier requires:

- unique route IDs and exactly one `ACTIVE_GATE`;
- valid evidence labels and route states;
- existing evidence files and valid dependency IDs;
- no dependency cycle;
- one concrete supplied object and one explicitly undefined target object for
  every hard dependency, with no extra edge;
- hypotheses, scope and duplicate-search terms for every route;
- kill scopes and reopening conditions for every bounded no-go;
- a next test for every open or active gate;
- every route ID to occur in this Markdown map;
- links to this map from the curated repository indexes and binding rules;
- exactly one registry entry for the map verifier.

Run only:

```bash
/home/razvan/science/.venv/bin/python reproducible/verify_theory_map.py
```

This governance verifier does not run any scientific calculation.
