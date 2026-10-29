# Celestial holography and the current Regge programme

Date: 2026-10-29. Status: literature relevance review; no new scientific result or calculation protocol.

Follow-up: a separate [spacelike support certificate](gravity_material_spacelike_support_result.md)
now closes material existence on both frozen metrics (21/21 and corrected
independent 28/28). The historical immediate-priority statements below
describe the checkpoint reviewed before that calculation. The useful
connection came through causal flux geometry; celestial holography itself
is not an input to the new proof.

Sabrina Pasterski's work offers useful future controls for gravitational radiation and boundary observables. The sources examined do not supply the missing material existence certificate or a coupled solution for the current closed 600-cell preparation. The closest methodological bridge is effective boundary actions in Regge calculus, a connection already present in this repository.

The practical priority remains the material support question on the same two frozen metrics. Celestial observables become useful once an appropriate radiative problem and its boundary conditions are established. This assessment concerns the applicability of the cited results, not the eventual prospects of either programme.

## The checkpoint being assessed

The [current bookmark](CURRENT_STATUS.md) records the September 9 checkpoint. The latest committed scientific artifact is the independent material dual-bound audit at `3097f52`, following the primary artifact at `1f6f3ae`. Their saved counts are 27/27 and 24/24, respectively; their SHA256 hashes match the [result note](gravity_material_dual_bound_result.md).

At fixed geometry, the [global material theorem](gravity_material_global_convexity_result.md) establishes a unique minimizer on the closed causal domain, under its full feasibility and boundary hypotheses. Original material stationarity holds exactly when this minimizer has no zero-current cell. The latest certificates bound possible objective improvement by less than 0.016522% and 0.000073820%, but do not determine that support. The two bounded coupled search methods still found 0/2 original targets. Conditional material elimination leaves 115 geometric stationarity equations.

At review time, the dual-bound result note was untracked and six summary/map files already contained uncommitted consolidation edits. Those edits are the prior checkpoint, not changes made by this review. The sole active route remains `P-WAVES`, with the immediate material-existence subproblem specified in [the registry](../theory_map.json).

## The mathematical settings differ

| Feature | Current repository problem | Celestial scattering framework |
|---|---|---|
| Geometry | Closed spatial 600-cell triangulation and refinements, finite Lorentzian slabs | Asymptotically flat scattering spacetime with specified asymptotic data |
| Boundary | Incoming/outgoing spatial data; chamber walls glued by reflection | Null infinity and its celestial sphere, with additional treatment of massive states |
| Dynamics | Classical Regge action and a chosen conserved potential-dust discretization | Scattering amplitudes, asymptotic charges and radiative observables; a proposed quantum dual description |
| Immediate unknown | Interior material minimizer and coupled geometric stationarity | Dictionary between bulk scattering and boundary operators |

Pasterski's [chapter on celestial holography](https://arxiv.org/html/2310.04932v2), introduction and equation (29), explains the asymptotic setting and the massless Mellin-transform dictionary. This reorganizes scattering data whose dynamics must already be supplied or independently constrained. It is not an existence theorem for our nonlinear boundary problem. Zero cosmological constant and locally flat simplices do not by themselves make the closed model asymptotically flat. These applicability judgments follow from comparing the paper's assumptions with the repository's carrier.

## Primary sources and their usable content

**KNOWN: the celestial amplitude dictionary.** Pasterski, [A Chapter on Celestial Holography](https://arxiv.org/html/2310.04932v2), especially equation (29) and the sections on soft charges and collinear limits, connects scattering amplitudes, asymptotic symmetry identities and celestial operators. For this project it is an interpretation framework after a scattering sector exists. A basis transformation alone supplies neither a physical wave sector nor a dimensional constant.

**CONTROL CANDIDATE: a detector observable for spin memory.** Pasterski, Strominger and Zhiboedov, [New Gravitational Memories](https://arxiv.org/pdf/1502.06120), sections 4-6, derive a relative timing effect for oppositely circulating light rays and relate it to angular momentum flux and the subleading soft theorem. Equations (4.3)-(4.5) define the observable; (4.4) gives a vacuum zero control. Footnote 3 explicitly distinguishes finite-radius geodesic detectors from the asymptotic detector prescription. A discrete implementation would require a justified detector and asymptotic dictionary, not merely a loop of lattice edges. Agreement would test a known gravitational effect; it would not establish the full celestial duality.

**CONTROL CANDIDATE: distinguish radiation from static curvature.** Ciambelli, Pasterski and Tabor, [Radiation in Holography](https://arxiv.org/html/2404.02146v2), sections 2.1, 3.1-3.2 and appendix A, use boundary Cotton and stress tensors and examine their radiative flat limit. Nonzero Cotton alone is insufficient: their exact controls distinguish radiative Robinson-Trautmann from nonradiative Taub-NUT geometries. Equations (67)-(68) identify limiting radiative tensors. These are asymptotic constructions; applying a Cotton operator to an arbitrary finite spatial slice would not implement their criterion.

**KNOWN: memory from observable correlation functions.** Moult, Narayanan and Pasterski, [Memory Correlators and Ward Identities in the in-in Formalism](https://arxiv.org/html/2512.02825v1), sections 3-5, translate supertranslation identities into relations between soft-charge, averaged null-energy and memory correlators. This is relevant to a future quantum observable sector. Our current deterministic current variables and action Hessian do not provide the quantum states and correlators required by that calculation.

**KNOWN: massive particles in asymptotic charge bookkeeping.** Moult, Oertel and Pasterski, [Asymptotic charges as detectors and the memory effect in massive QED and perturbative quantum gravity](https://arxiv.org/html/2604.19866v1), sections 4-5, treat charges, hard gravitons and dressed scattering states. It sharpens future matter/radiation flux accounting. Its massive scalar scattering states are not the repository's finite RT0 dust currents; it gives no criterion excluding zero-current cells here.

**OPEN TRANSFER: entanglement in a flat cavity.** Jorstad, Myers and Pasterski, [Flat Space Entanglement: A Coulomb Branch Perspective](https://arxiv.org/html/2606.13889v1), introduction and section 6, study flat regions inside spherical D-brane shell geometries using an existing holographic construction. The reduction of entanglement is a result within those models. Their discussion explicitly leaves the connection to celestial and Carrollian holography open: the bubble has a timelike cutoff rather than past/future null infinities. Importing this construction would introduce quantum boundary data and string-theory ingredients absent from our classical model. It does not derive entanglement or Newton's constant from the 600-cell.

**KNOWN AND ALREADY CITED: effective Regge boundary dynamics.** Asante, Dittrich and Haggard, [Holographic description of boundary gravitons in (3+1) dimensions](https://arxiv.org/html/1811.11744v1), sections VIII, XI and XIV, provide the nearest technical bridge. Their setting is linearized Regge calculus around a flat Euclidean solid hyper-torus. Section XIV, equation (135), imposes boundary compatibility when bulk null vectors are not full gauge vectors. The repository already cites this paper in [the dust perturbation prior-art note, section 6](gravity_600cell_dust_perturbation_prior_art.md). Its methods inform elimination and compatibility checks; its particular boundary equation does not transfer to the curved Lorentzian dust problem without a derivation.

Two additional papers help delimit the scope. Kulp and Pasterski's [Multiparticle States for the Flat Hologram](https://arxiv.org/abs/2501.00462) extends the operator dictionary to multiparticle states. Lima, Pasterski and Waddell's [On sufficient conditions for holographic scattering](https://arxiv.org/html/2509.26264v1), sections 3-4, proves implications about entanglement wedges and supplies counterexamples to a stronger conjecture. Neither is an interior-current existence theorem.

## Consequences for the project

**Immediate use:** retain the existing distinction between an effective boundary action and a demonstrated solution. Eliminating internal variables requires their stationarity and the relevant regularity or compatibility conditions. The [material theorem](gravity_material_global_convexity_result.md) already retains the mixed Schur terms. Rebranding that reduction as holography does not settle whether its minimizer is interior or whether the remaining geometric equations have a root.

**Future use:** construct physical observables for radiation. The [flat wave calibration](gravity_flat_regge_wave_control_result.md) and [finite-frequency result](gravity_flat_regge_finite_frequency_result.md) already provide useful controls, including a separate accidental curvature-carrying null. They do not provide a localized scattering process, a memory observable, a quantum S-matrix or waves on the curved 600-cell. The proposed progression below is therefore a research dependency list, not a new protocol:

1. Define an appropriate Lorentzian radiative domain, boundary conditions and detector worldlines, with a controlled relation to asymptotic observables. The current closed spatial slice cannot simply be relabelled as the celestial sphere.
2. Establish a discrete observable for an independently known continuum memory example. If the continuum field is supplied as input, classify the exercise as measurement calibration only.
3. Obtain the required radiation from the Regge equations themselves, distinguishing physical curvature from coordinate changes and accidental nulls. A monochromatic dispersion check does not establish a memory pulse. Spin memory additionally requires angular momentum flux at the appropriate perturbative order.
4. Compare detector and flux evaluations, with a zero control, a nonzero known example, and independently justified finite-radius and refinement errors. Fix these before inspecting the target result.

The [bounded coarse constraint-quotient no-go](gravity_600cell_finite_height_constraint_quotient_result.md) remains valid on its exact frozen branch and carrier. Celestial symmetries do not license discarding weak nonzero directions there. A different asymptotic or refinement construction would require its own explicit hypotheses and repository/prior-art gates.

For the current checkpoint, pursue the justified material error bound or validated material-only existence test already recorded in the bookmark. These sources motivate later observable controls, not a third coupled solver search or a change of action to fit a result. They do not establish a fundamental tick, a value of G or a Planck scale for this model.

## Source scope and terminology

The user supplied a [New Scientist feature](https://www.newscientist.com/article/2594010-does-sabrina-pasterskis-holographic-theory-make-her-the-next-einstein/). Its complete original text was not retrievable through the research tool. Technical conclusions above rest on the linked primary works; this review does not claim to verify every sentence of the feature. Recent papers were cross-checked against [Pasterski's institutional publication list](https://perimeterinstitute.ca/people/sabrina-pasterski).

Searches included Pasterski, celestial holography, spin memory, BMS, soft theorems, asymptotic symmetries, Regge calculus, boundary compatibility, dust and 600-cell. A useful terminology distinction is that Casali and Pozzi's [Celestial Regge theory](https://arxiv.org/abs/2602.03573) concerns the Regge limit of scattering amplitudes, not simplicial Regge calculus. Search nonmatches establish neither external novelty nor impossibility.

No scientific verifier or solver was run for this review. The note adds a literature assessment without changing the authoritative route, earlier results, protocols or saved artifacts.
