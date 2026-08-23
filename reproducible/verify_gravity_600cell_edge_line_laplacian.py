#!/usr/bin/env python3
"""Exact bounded no-go for the naive 600-cell edge line-Laplacian comparator.

Prior-art commit: eaa4af4.
Preregistered protocol commit: 2f61995.
No Jacobi coefficient or physical spectral target is loaded.
"""

from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

from commons.cell600 import build_600cell  # noqa: E402


COMMONS = ROOT / "commons" / "cell600.py"
PHASE_JSON = HERE / "gravity_metric_phase_space_canonicity.json"
PHASE_SOURCE = HERE / "verify_gravity_metric_phase_space_canonicity.py"
SHIFT_JSON = HERE / "gravity_600cell_prism_shift_action.json"
SHIFT_SOURCE = HERE / "verify_gravity_600cell_prism_shift_action.py"
SHIFT_ADV_JSON = HERE / "gravity_600cell_prism_shift_action_adversarial.json"
SHIFT_ADV_SOURCE = HERE / "verify_gravity_600cell_prism_shift_action_adversarial.py"
DYNAMIC_JSON = HERE / "gravity_600cell_prism_shift_dynamic_extension.json"
DYNAMIC_SOURCE = HERE / "verify_gravity_600cell_prism_shift_dynamic_extension.py"
OUTPUT = HERE / "gravity_600cell_edge_line_laplacian.json"

PRIOR_ART_COMMIT = "eaa4af4"
PROTOCOL_COMMIT = "2f61995"
EXPECTED_HASHES = {
    "commons": "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
    "phase_json": "f41d1db3d3e0453c7d8c9fa75d6ea5649f340474fba0eea780cbeaffea52ce1a",
    "phase_source": "2c9bb28ab6ab0b0a445d2610b80f49bb40353f5e44b41f44ad59108318c52037",
    "shift_json": "63c9fe41ea4b4de2457f1308a91689786e3871d09ffe8be9008912300e6a4260",
    "shift_source": "cd07a8e381854e5af3d6aba92b062d65a407bb3ddc2e8643132f60959dc08452",
    "shift_adversarial_json": "d806e2011e288d411dadf9c14d0d5ee92253206c1fdc29df4fd9c187a52206fb",
    "shift_adversarial_source": "be7c34e32ac01a64ad3a2b8c3add7004e807b9945cf4b5af4e5475b58dac7dbe",
    "dynamic_json": "32d5269b27756a4c6fec4603855db643106e571007d3f3dd1a0a6c69d33a0095",
    "dynamic_source": "14f2c98e17ca43b32c4f90d2a59cc2b892d801b3ca63d3a8189e4c925592f9ea",
}
PRIMES = (101, 1000003)
tests = passed = 0


def check(label, condition, detail=""):
    global tests, passed
    tests += 1
    ok = bool(condition)
    passed += int(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}")
    if detail:
        print(f"       {detail}")
    return ok


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_mod(matrix, prime):
    work = np.asarray(matrix, dtype=np.int64) % prime
    rows, columns = work.shape
    rank = 0
    for column in range(columns):
        candidates = np.nonzero(work[rank:, column])[0]
        if not len(candidates):
            continue
        pivot = rank + int(candidates[0])
        if pivot != rank:
            work[[rank, pivot]] = work[[pivot, rank]]
        inverse = pow(int(work[rank, column]), prime - 2, prime)
        work[rank] = (work[rank] * inverse) % prime
        targets = np.nonzero(work[:, column])[0]
        targets = targets[targets != rank]
        if len(targets):
            factors = work[targets, column].copy()
            work[targets] = (
                work[targets] - factors[:, None] * work[rank][None, :]
            ) % prime
        rank += 1
        if rank == rows:
            break
    return rank


print("=" * 78)
print("EXACT 600-CELL EDGE LINE-LAPLACIAN COMPARATOR AUDIT")
print("=" * 78)

paths = {
    "commons": COMMONS,
    "phase_json": PHASE_JSON,
    "phase_source": PHASE_SOURCE,
    "shift_json": SHIFT_JSON,
    "shift_source": SHIFT_SOURCE,
    "shift_adversarial_json": SHIFT_ADV_JSON,
    "shift_adversarial_source": SHIFT_ADV_SOURCE,
    "dynamic_json": DYNAMIC_JSON,
    "dynamic_source": DYNAMIC_SOURCE,
}
hashes = {name: sha256(path) for name, path in paths.items()}
phase = json.loads(PHASE_JSON.read_text())
shift = json.loads(SHIFT_JSON.read_text())
shift_adversarial = json.loads(SHIFT_ADV_JSON.read_text())
dynamic = json.loads(DYNAMIC_JSON.read_text())

provenance_ok = hashes == EXPECTED_HASHES
upstream_ok = bool(
    phase.get("verdict") == "DERIVED H4 KINETIC CANONICITY OBSTRUCTION"
    and phase.get("passed") == phase.get("tests") == 16
    and phase["commutant"]["symmetric_dimension"] == 47
    and phase["locality"]["nearest_neighbour_dimension"] == 4
    and phase["locality"]["common_tetrahedron_dimension"] == 3
    and shift.get("verdict") == "SHIFT_HESSIAN_IS_GRAPH_LAPLACIAN"
    and shift.get("passed") == shift.get("tests") == 13
    and shift["hessian"]["rank_on_vertex_space"] == 119
    and shift["hessian"]["nullity"] == 1
    and shift_adversarial.get("verdict") == "SHIFT_LAPLACIAN_HESSIAN_CORROBORATED"
    and shift_adversarial.get("passed") == shift_adversarial.get("tests") == 15
    and dynamic.get("verdict") == "DYNAMIC_SHIFT_EXTENSION_OBSTRUCTED"
    and dynamic.get("passed") == dynamic.get("tests") == 13
    and dynamic["global_600cell"]["equal_scale_shift_dimension_mod_constants"] == 119
    and dynamic["global_600cell"]["unequal_scale_common_strut_shift_dimension"] == 0
)
check("all frozen inputs have exact provenance", provenance_ok, str(hashes))
check("the three upstream canonicity and shift controls retain their exact verdicts", upstream_ok)

vertices, adjacency_float, _ = build_600cell()
adjacency = np.asarray(np.rint(adjacency_float), dtype=np.int64)
edges = tuple(
    (left, right)
    for left in range(len(vertices))
    for right in range(left + 1, len(vertices))
    if adjacency[left, right] == 1
)
vertex_degrees = np.sum(adjacency, axis=1)
geometry_ok = bool(
    vertices.shape == (120, 4)
    and adjacency.shape == (120, 120)
    and np.array_equal(adjacency, adjacency.T)
    and np.all(np.diag(adjacency) == 0)
    and len(edges) == 720
    and np.all(vertex_degrees == 12)
    and np.max(np.abs(np.sum(vertices * vertices, axis=1) - 1)) < 1e-9
)
check(
    "the frozen utility reconstructs the 120-vertex 720-edge degree-12 graph",
    geometry_ok,
)

edge_index = {edge: index for index, edge in enumerate(edges)}
incidence = np.zeros((len(edges), len(vertices)), dtype=np.int64)
incident_edges = defaultdict(list)
for edge_id, (left, right) in enumerate(edges):
    incidence[edge_id, left] = 1
    incidence[edge_id, right] = 1
    incident_edges[left].append(edge_id)
    incident_edges[right].append(edge_id)

line_adjacency = np.zeros((len(edges), len(edges)), dtype=np.int64)
for edge_ids in incident_edges.values():
    for left in edge_ids:
        for right in edge_ids:
            if left != right:
                line_adjacency[left, right] = 1
line_degrees = np.sum(line_adjacency, axis=1)
line_geometry_ok = bool(
    len(edge_index) == 720
    and np.all(np.sum(incidence, axis=1) == 2)
    and np.all(np.sum(incidence, axis=0) == 12)
    and np.array_equal(line_adjacency, line_adjacency.T)
    and np.all(np.diag(line_adjacency) == 0)
    and np.all(line_degrees == 22)
)
check("the independently assembled line graph is regular of degree 22", line_geometry_ok)

identity_edges = np.eye(len(edges), dtype=np.int64)
gram = incidence @ incidence.T
line_identity = gram - 2 * identity_edges
line_laplacian = 22 * identity_edges - line_adjacency
complement_form = 24 * identity_edges - gram
adjacency_identity_ok = np.array_equal(line_adjacency, line_identity)
laplacian_identity_ok = np.array_equal(line_laplacian, complement_form)
check("A_line = C C^T - 2I holds exactly entrywise", adjacency_identity_ok)
check("L_line = 24I - C C^T holds exactly entrywise", laplacian_identity_ok)

modular_ranks = {str(prime): rank_mod(incidence, prime) for prime in PRIMES}
rank_ok = all(rank == 120 for rank in modular_ranks.values())
rational_rank = 120 if rank_ok else min(modular_ranks.values())
complement_dimension = len(edges) - rational_rank
check(
    "unsigned incidence has exact rational rank 120",
    rank_ok and complement_dimension == 600,
    f"modular_ranks={modular_ranks}, complement={complement_dimension}",
)

checksums = {
    "trace_L": int(np.trace(line_laplacian)),
    "trace_L2": int(np.sum(line_laplacian * line_laplacian.T)),
    "sum_A": int(np.sum(line_adjacency)),
    "sum_L": int(np.sum(line_laplacian)),
}
checksums_ok = checksums == {
    "trace_L": 15840,
    "trace_L2": 364320,
    "sum_A": 15840,
    "sum_L": 0,
}
check("the exact line-Laplacian checksums match the frozen formulas", checksums_ok, str(checksums))

wrong_degree = 21 * identity_edges - line_adjacency
wrong_degree_detected = not np.array_equal(wrong_degree, complement_form)
bad_incidence = incidence.copy()
first_endpoint = edges[0][0]
bad_incidence[0, first_endpoint] = 0
bad_incidence_detected = not np.array_equal(
    line_adjacency, bad_incidence @ bad_incidence.T - 2 * identity_edges
)
check("the wrong line degree 21 fails the exact complement identity", wrong_degree_detected)
check("deleting one endpoint incidence fails the exact adjacency identity", bad_incidence_detected)

target_firewall = {
    "Jacobi_coefficient_loaded": False,
    "action_relative_shape_basis_loaded": False,
    "oriented_Hodge_operator_loaded": False,
    "continuum_harmonic_loaded": False,
    "desired_dispersion_loaded": False,
    "desired_polarization_count_loaded": False,
    "speed_of_light_loaded": False,
    "Newton_constant_loaded": False,
    "Planck_input_loaded": False,
    "particle_input_loaded": False,
}
firewall_ok = not any(target_firewall.values())
check("the target firewall excludes every Jacobi and physics target", firewall_ok)

controls_ok = bool(
    provenance_ok and upstream_ok and geometry_ok and line_geometry_ok
    and rank_ok and checksums_ok and wrong_degree_detected
    and bad_incidence_detected and firewall_ok
)
identities_ok = adjacency_identity_ok and laplacian_identity_ok
if not controls_ok:
    outcome = "EDGE_LINE_LAPLACIAN_CONTROL_FAILED"
elif not identities_ok:
    outcome = "EDGE_LINE_LAPLACIAN_IDENTITY_FAILED"
elif rational_rank != 120 or complement_dimension != 600:
    outcome = "EDGE_LINE_LAPLACIAN_COMPLEMENT_OPEN"
else:
    outcome = "EDGE_LINE_LAPLACIAN_COMPARATOR_BOUNDED_NO_GO"

allowed = {
    "EDGE_LINE_LAPLACIAN_CONTROL_FAILED",
    "EDGE_LINE_LAPLACIAN_IDENTITY_FAILED",
    "EDGE_LINE_LAPLACIAN_COMPLEMENT_OPEN",
    "EDGE_LINE_LAPLACIAN_COMPARATOR_BOUNDED_NO_GO",
}
check("the frozen hierarchy assigns exactly one comparator outcome", outcome in allowed, outcome)

artifact = {
    "prior_art_commit": PRIOR_ART_COMMIT,
    "protocol_commit": PROTOCOL_COMMIT,
    "input_sha256": hashes,
    "outcome": outcome,
    "hypotheses": {
        "carrier": "720 unoriented scalar edge functions",
        "incidence": "unsigned vertex-edge incidence",
        "line_graph": "unweighted shared-endpoint graph",
        "laplacian": "D_line-A_line",
    },
    "carrier": {
        "vertices": len(vertices),
        "edges": len(edges),
        "vertex_degree": int(vertex_degrees[0]),
        "line_degree": int(line_degrees[0]),
        "unsigned_incidence_rank_Q": rational_rank,
        "modular_ranks": modular_ranks,
        "unsigned_incidence_complement_dimension": complement_dimension,
    },
    "identities": {
        "A_line_equals_CCT_minus_2I": bool(adjacency_identity_ok),
        "L_line_equals_24I_minus_CCT": bool(laplacian_identity_ok),
        "eigenvalue_24_multiplicity": complement_dimension,
        "eigenvalue_24_eigenspace": "ker(C^T)",
    },
    "checksums": checksums,
    "upstream_selection_obstruction": {
        "symmetric_H4_dimension": phase["commutant"]["symmetric_dimension"],
        "nearest_neighbour_dimension": phase["locality"]["nearest_neighbour_dimension"],
        "common_tetrahedron_dimension": phase["locality"]["common_tetrahedron_dimension"],
    },
    "different_carrier_control": {
        "static_vertex_potential_Hessian": shift["verdict"],
        "adversarial_confirmation": shift_adversarial["verdict"],
        "unequal_scale_extension": dynamic["verdict"],
        "equal_scale_dimension": 119,
        "unequal_scale_dimension": 0,
    },
    "hostile_controls": {
        "wrong_degree_21_detected": wrong_degree_detected,
        "deleted_incidence_detected": bad_incidence_detected,
    },
    "target_firewall": target_firewall,
    "classification": {
        "line_graph_identity": "DERIVED EXACT" if identities_ok else "OPEN",
        "flat_600_dimensional_complement": "DERIVED EXACT"
        if outcome == "EDGE_LINE_LAPLACIAN_COMPARATOR_BOUNDED_NO_GO" else "OPEN",
        "unique_selection_by_symmetry_locality_positivity": "DERIVED NEGATIVE UPSTREAM",
        "line_Laplacian_as_combinatorial_control": "STRUCTURAL",
        "physical_gravitational_spatial_operator": "OPEN / NOT SELECTED",
        "wave_graviton_dispersion_speed": "OPEN / NOT COMPUTED",
    },
    "kill_scope": (
        "The ordinary unweighted edge line-Laplacian cannot provide a nontrivial "
        "frequency ordering on the full unsigned incidence complement and is not "
        "uniquely selected by the current symmetry/locality/positivity hypotheses."
    ),
    "reopen_condition": (
        "An action-derived physical carrier and operator, an oriented-cochain field "
        "dictionary, or a separately selected refined tensor operator."
    ),
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"Outcome: {outcome}")
print(f"Tests: {passed}/{tests}")
print(f"Artifact: {OUTPUT}")
if passed != tests:
    raise SystemExit(1)
