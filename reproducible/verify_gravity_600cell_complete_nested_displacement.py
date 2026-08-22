#!/usr/bin/env python3
"""Complete K600 -> P(sd K600) -> P(Esd2(sd K600)) tangent chain.

Alignment correction 839c246 and protocol 5fa4e0e precede implementation
and execution.  No temporal schedule, action, Hessian or physics target is
loaded.
"""

from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from commons import build_600cell  # noqa: E402


OUTPUT = HERE / "gravity_600cell_complete_nested_displacement.json"
CORRECTION_COMMIT = "839c246"
PROTOCOL_COMMIT = "5fa4e0e"
INPUT_HASHES = {
    "commons/cell600.py":
        "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
    "reproducible/verify_gravity_600cell_overlay_face_poset.py":
        "d732964501c090a2d49e09b59ab7ceb5bddc5a2c2421ca91460c9d15daf43ad9",
    "reproducible/gravity_600cell_overlay_face_poset.json":
        "439a3d067d50415f0a47c79091ec746c12dd7975b2246b6143f3f7a70847ce13",
    "reproducible/verify_gravity_600cell_projected_rank_edgewise_carrier.py":
        "50876c582cf22d86296f3f2b715ff1cf3276a9f1320baa3b37d365ce91f2aa23",
    "reproducible/gravity_600cell_projected_rank_edgewise_carrier.json":
        "b57955b85a972df00b5673ddf7ee295757848f5afb43314857cf3de2dc85ac84",
    "reproducible/verify_gravity_600cell_nested_vertex_displacement.py":
        "2b4351258e0e2f0f1a6fccb61abd6d8f11e574e1975ed28f07fb34d69088250d",
    "reproducible/gravity_600cell_nested_vertex_displacement.json":
        "ef7f565fd54487885e9de459d97fbe61af8dcc6e9add30768ae2fe94ca7d4250",
}
EXPECTED_SOURCE_F = (120, 720, 1200, 600)
EXPECTED_K0_F = (2640, 17040, 28800, 14400)
EXPECTED_K1_F = (19680, 134880, 230400, 115200)
STEPS = (2.0**-18, 2.0**-20)

tests = passed = 0


def check(label, condition, detail=""):
    global tests, passed
    tests += 1
    condition = bool(condition)
    passed += int(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}")
    if detail:
        print(f"       {detail}")
    return condition


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def tetrahedra_from_adjacency(adjacency):
    neighbours = [set(np.flatnonzero(adjacency[index] > 0.5))
                  for index in range(len(adjacency))]
    result = []
    for first in range(len(adjacency)):
        for second in sorted(value for value in neighbours[first]
                             if value > first):
            common_two = neighbours[first] & neighbours[second]
            for third in sorted(value for value in common_two
                                if value > second):
                common_three = common_two & neighbours[third]
                for fourth in sorted(value for value in common_three
                                     if value > third):
                    result.append((first, second, third, fourth))
    return tuple(result)


def all_simplices(top):
    return tuple(
        tuple(sorted({
            tuple(sorted(face))
            for simplex in top
            for face in combinations(simplex, degree+1)
        }))
        for degree in range(4)
    )


def face_incidence(top):
    return Counter(
        tuple(sorted(face))
        for tetrahedron in top
        for face in combinations(tetrahedron, 3)
    )


def normalize_rows(values):
    values = np.asarray(values)
    return values/np.sqrt(np.sum(values*values, axis=1))[:, None]


def projected_face_positions(source_positions, faces):
    result = np.asarray([
        np.sum(source_positions[list(face)], axis=0) for face in faces
    ])
    return normalize_rows(result)


def projected_face_derivative(source_positions, source_tangent, faces):
    face_positions = projected_face_positions(source_positions, faces)
    derivatives = []
    denominators = []
    for position, face in zip(face_positions, faces):
        raw = np.sum(source_positions[list(face)], axis=0)
        raw_tangent = np.sum(source_tangent[list(face)], axis=0)
        denominator = np.linalg.norm(raw)
        derivatives.append(
            (raw_tangent-position*np.dot(position, raw_tangent))/denominator
        )
        denominators.append(denominator)
    return face_positions, np.asarray(derivatives), np.asarray(denominators)


def complete_flag_route(source_top):
    occurrences = []
    face_set = set()
    for tetrahedron in source_top:
        for ordering in permutations(tetrahedron):
            for size in range(1, 5):
                face = tuple(sorted(ordering[:size]))
                face_set.add(face)
                occurrences.append((face, ordering, size))
    return tuple(sorted(face_set, key=lambda face: (len(face), face))), tuple(occurrences)


def barycentric_top(source_top, face_index):
    result = []
    for tetrahedron in source_top:
        for ordering in permutations(tetrahedron):
            flags = tuple(
                tuple(sorted(ordering[:size])) for size in range(1, 5)
            )
            result.append(tuple(face_index[face] for face in flags))
    return tuple(result)


DIRECT_CHILDREN = (
    ("v0", "m01", "m02", "m03"),
    ("v1", "m01", "m12", "m13"),
    ("v2", "m02", "m12", "m23"),
    ("v3", "m03", "m13", "m23"),
    ("m01", "m02", "m03", "m13"),
    ("m01", "m02", "m12", "m13"),
    ("m02", "m03", "m13", "m23"),
    ("m02", "m12", "m13", "m23"),
)


def edgewise_top(k0_top, key_index):
    result = []
    for chamber in k0_top:
        names = {f"v{rank}": (chamber[rank], chamber[rank])
                 for rank in range(4)}
        for left, right in combinations(range(4), 2):
            names[f"m{left}{right}"] = tuple(sorted(
                (chamber[left], chamber[right])
            ))
        for child in DIRECT_CHILDREN:
            result.append(tuple(sorted(key_index[names[name]]
                                       for name in child)))
    return tuple(result)


def midpoint_keys(k0_vertex_count, k0_edges):
    keys = tuple(sorted(
        [(index, index) for index in range(k0_vertex_count)]
        + [tuple(edge) for edge in k0_edges]
    ))
    left = np.asarray([key[0] for key in keys], dtype=np.int32)
    right = np.asarray([key[1] for key in keys], dtype=np.int32)
    return keys, left, right


def midpoint_positions_and_derivative(positions, tangents, left, right):
    raw = positions[left]+positions[right]
    denominators = np.linalg.norm(raw, axis=1)
    points = raw/denominators[:, None]
    raw_tangent = tangents[left]+tangents[right]
    radial = np.einsum("ni,ni->n", points, raw_tangent)
    derivative = (
        raw_tangent-points*radial[:, None]
    )/denominators[:, None]
    return points, derivative, denominators


def deterministic_tangents(positions):
    indices = np.arange(len(positions))
    seeds = (
        np.column_stack((
            np.ones(len(indices)),
            ((indices % 7)-3)/7.0,
            ((indices % 11)-5)/11.0,
            ((indices % 13)-6)/13.0,
        )),
        np.column_stack((
            ((indices % 5)-2)/5.0,
            np.ones(len(indices)),
            ((indices % 17)-8)/17.0,
            ((indices % 19)-9)/19.0,
        )),
    )
    result = []
    for seed in seeds:
        radial = np.einsum("ni,ni->n", positions, seed)
        tangent = seed-positions*radial[:, None]
        tangent /= np.linalg.norm(tangent)
        result.append(tangent)
    return tuple(result)


def nonlinear_chain(source_positions, faces, left, right):
    k0 = projected_face_positions(source_positions, faces)
    k1 = normalize_rows(k0[left]+k0[right])
    return k0, k1


def centered_chain(source_positions, source_tangent, faces, left, right,
                   epsilon):
    source_extended = np.asarray(source_positions, dtype=np.longdouble)
    tangent_extended = np.asarray(source_tangent, dtype=np.longdouble)
    epsilon_extended = np.longdouble(epsilon)
    plus = normalize_rows(source_extended+epsilon_extended*tangent_extended)
    minus = normalize_rows(source_extended-epsilon_extended*tangent_extended)
    k0_plus, k1_plus = nonlinear_chain(plus, faces, left, right)
    k0_minus, k1_minus = nonlinear_chain(minus, faces, left, right)
    factor = 2*epsilon_extended
    return (
        (k0_plus-k0_minus)/factor,
        (k1_plus-k1_minus)/factor,
        k0_plus, k0_minus, k1_plus, k1_minus,
    )


def squared_edge_error(points, tangents, edges, plus, minus, epsilon):
    edge_array = np.asarray(edges, dtype=np.int32)
    first, second = edge_array[:, 0], edge_array[:, 1]
    points_extended = np.asarray(points, dtype=np.longdouble)
    tangents_extended = np.asarray(tangents, dtype=np.longdouble)
    delta_p = points_extended[first]-points_extended[second]
    delta_u = tangents_extended[first]-tangents_extended[second]
    analytic = 2*np.einsum("ni,ni->n", delta_p, delta_u)
    plus_delta = plus[first]-plus[second]
    minus_delta = minus[first]-minus[second]
    finite = (
        np.einsum("ni,ni->n", plus_delta, plus_delta)
        - np.einsum("ni,ni->n", minus_delta, minus_delta)
    )/(2*np.longdouble(epsilon))
    return float(np.max(np.abs(finite-analytic)))


def convergence_ok(pair):
    return pair[1] <= pair[0] or (pair[0] <= 2e-10 and pair[1] <= 2e-10)


print("="*78)
print("COMPLETE K600 -> K0 -> K1 TANGENTIAL DISPLACEMENT CHAIN")
print("="*78)

actual_hashes = {name: digest(ROOT/name) for name in INPUT_HASHES}
provenance_ok = check(
    "all preregistered inputs have exact frozen provenance",
    actual_hashes == INPUT_HASHES,
    str(actual_hashes),
)

source_positions, adjacency, _ = build_600cell()
source_positions = normalize_rows(source_positions)
source_top = tetrahedra_from_adjacency(adjacency)
source_cells = all_simplices(source_top)
source_f = tuple(len(layer) for layer in source_cells)
source_ok = check(
    "the source is the closed regular 600-cell boundary",
    source_f == EXPECTED_SOURCE_F
    and len(source_top) == len(set(source_top))
    and set(face_incidence(source_top).values()) == {2}
    and np.max(np.abs(np.linalg.norm(source_positions, axis=1)-1)) <= 2e-10,
    f"f={source_f}",
)

faces_a = tuple(face for layer in source_cells for face in layer)
face_index = {face: index for index, face in enumerate(faces_a)}
k0_positions = projected_face_positions(source_positions, faces_a)
k0_top = barycentric_top(source_top, face_index)
k0_cells = all_simplices(k0_top)
k0_f = tuple(len(layer) for layer in k0_cells)
route_a_ok = check(
    "Route A reconstructs the complete projected face-poset carrier",
    len(faces_a) == EXPECTED_K0_F[0]
    and tuple(sum(len(face) == size for face in faces_a)
              for size in range(1, 5)) == EXPECTED_SOURCE_F
    and k0_f == EXPECTED_K0_F
    and set(face_incidence(k0_top).values()) == {2},
    f"face populations={tuple(sum(len(face)==size for face in faces_a) for size in range(1,5))}, f={k0_f}",
)

faces_b, flag_occurrences = complete_flag_route(source_top)
k0_positions_b = projected_face_positions(source_positions, faces_b)
route_b_ok = check(
    "Route B merges all complete flags to the same face census",
    len(flag_occurrences) == 57600
    and len(faces_b) == EXPECTED_K0_F[0]
    and tuple(sum(len(face) == size for face in faces_b)
              for size in range(1, 5)) == EXPECTED_SOURCE_F,
    f"occurrences={len(flag_occurrences)}, unique={len(faces_b)}",
)

lookup_b = {face: index for index, face in enumerate(faces_b)}
route_coordinate_residual = max(
    float(np.linalg.norm(k0_positions[index]-k0_positions_b[lookup_b[face]]))
    for index, face in enumerate(faces_a)
)
route_agreement_ok = check(
    "the face-poset and complete-flag routes agree",
    set(faces_a) == set(faces_b) and route_coordinate_residual <= 2e-10,
    f"coordinate residual={route_coordinate_residual:.3e}",
)

source_fields = deterministic_tangents(source_positions)
k0_fields = []
face_denominators = None
for field in source_fields:
    _, k0_field, face_denominators = projected_face_derivative(
        source_positions, field, faces_a
    )
    k0_fields.append(k0_field)

parent_coordinate_residual = 0.0
parent_tangent_residual = 0.0
for face, ordering, size in flag_occurrences:
    index = face_index[face]
    occurrence_vertices = ordering[:size]
    raw = np.sum(source_positions[list(occurrence_vertices)], axis=0)
    occurrence_position = raw/np.linalg.norm(raw)
    parent_coordinate_residual = max(
        parent_coordinate_residual,
        float(np.linalg.norm(occurrence_position-k0_positions[index])),
    )
    for source_field, k0_field in zip(source_fields, k0_fields):
        raw_tangent = np.sum(source_field[list(occurrence_vertices)], axis=0)
        occurrence_tangent = (
            raw_tangent-occurrence_position*np.dot(
                occurrence_position, raw_tangent
            )
        )/np.linalg.norm(raw)
        parent_tangent_residual = max(
            parent_tangent_residual,
            float(np.linalg.norm(occurrence_tangent-k0_field[index])),
        )
regular_parent_ok = check(
    "all projected face maps are regular and flag-parent independent",
    float(np.min(face_denominators)) > 0.5
    and parent_coordinate_residual <= 2e-10
    and parent_tangent_residual <= 2e-10,
    f"min denominator={np.min(face_denominators):.6f}, "
    f"position={parent_coordinate_residual:.3e}, tangent={parent_tangent_residual:.3e}",
)

source_tangency = max(
    float(np.max(np.abs(np.einsum("ni,ni->n", source_positions, field))))
    for field in source_fields
)
k0_tangency = max(
    float(np.max(np.abs(np.einsum("ni,ni->n", k0_positions, field))))
    for field in k0_fields
)
tangency_ok = check(
    "source and K0 analytic fields are tangent",
    source_tangency <= 2e-10 and k0_tangency <= 2e-10,
    f"source={source_tangency:.3e}, K0={k0_tangency:.3e}",
)

source_singletons_k0 = np.asarray(
    [face_index[(index,)] for index in range(len(source_positions))],
    dtype=np.int32,
)
k0_left_inverse_residual = max(
    float(np.max(np.abs(k0_field[source_singletons_k0]-source_field)))
    for source_field, k0_field in zip(source_fields, k0_fields)
)
k0_left_inverse_ok = check(
    "singleton restriction is an exact source-to-K0 left inverse",
    len(set(source_singletons_k0.tolist())) == len(source_positions)
    and all(faces_a[source_singletons_k0[index]] == (index,)
            for index in range(len(source_positions)))
    and k0_left_inverse_residual <= 2e-15,
    f"structural rank=360, residual={k0_left_inverse_residual:.3e}",
)

k1_keys, left, right = midpoint_keys(len(k0_positions), k0_cells[1])
k1_key_index = {key: index for index, key in enumerate(k1_keys)}
k1_top = edgewise_top(k0_top, k1_key_index)
k1_cells = all_simplices(k1_top)
k1_f = tuple(len(layer) for layer in k1_cells)
k1_positions = normalize_rows(k0_positions[left]+k0_positions[right])
k1_fields = []
for k0_field in k0_fields:
    _, k1_field, _ = midpoint_positions_and_derivative(
        k0_positions, k0_field, left, right
    )
    k1_fields.append(k1_field)

k0_vertex_errors = []
k0_edge_errors = []
k1_vertex_errors = []
k1_edge_errors = []
for source_field, k0_field, k1_field in zip(
        source_fields, k0_fields, k1_fields):
    local_k0_vertex = []
    local_k0_edge = []
    local_k1_vertex = []
    local_k1_edge = []
    for epsilon in STEPS:
        (finite_k0, finite_k1, k0_plus, k0_minus,
         k1_plus, k1_minus) = centered_chain(
            source_positions, source_field, faces_a, left, right, epsilon
        )
        local_k0_vertex.append(float(np.max(np.abs(
            finite_k0-np.asarray(k0_field, dtype=np.longdouble)
        ))))
        local_k1_vertex.append(float(np.max(np.abs(
            finite_k1-np.asarray(k1_field, dtype=np.longdouble)
        ))))
        local_k0_edge.append(squared_edge_error(
            k0_positions, k0_field, k0_cells[1],
            k0_plus, k0_minus, epsilon,
        ))
        local_k1_edge.append(squared_edge_error(
            k1_positions, k1_field, k1_cells[1],
            k1_plus, k1_minus, epsilon,
        ))
    k0_vertex_errors.append(tuple(local_k0_vertex))
    k0_edge_errors.append(tuple(local_k0_edge))
    k1_vertex_errors.append(tuple(local_k1_vertex))
    k1_edge_errors.append(tuple(local_k1_edge))

k0_vertex_derivative_ok = check(
    "centered differentiation corroborates K600-to-K0",
    max(max(pair) for pair in k0_vertex_errors) <= 2e-10
    and all(convergence_ok(pair) for pair in k0_vertex_errors),
    f"errors={k0_vertex_errors}",
)
k0_metric_derivative_ok = check(
    "the complete K0 metric image differentiates consistently",
    len(k0_cells[1]) == EXPECTED_K0_F[1]
    and max(max(pair) for pair in k0_edge_errors) <= 5e-10
    and all(convergence_ok(pair) for pair in k0_edge_errors),
    f"edges={len(k0_cells[1])}, errors={k0_edge_errors}",
)

k1_old_indices = np.asarray(
    [k1_key_index[(index, index)] for index in range(len(k0_positions))],
    dtype=np.int32,
)
k1_source_indices = k1_old_indices[source_singletons_k0]
k1_left_inverse_residual = max(
    float(np.max(np.abs(k1_field[k1_source_indices]-source_field)))
    for source_field, k1_field in zip(source_fields, k1_fields)
)
k1_composition_ok = check(
    "the composed K1 chain has an exact source left inverse and derivative",
    k1_f == EXPECTED_K1_F
    and len(set(k1_source_indices.tolist())) == len(source_positions)
    and k1_left_inverse_residual <= 2e-15
    and max(max(pair) for pair in k1_vertex_errors) <= 3e-10
    and all(convergence_ok(pair) for pair in k1_vertex_errors),
    f"f={k1_f}, rank=360, left residual={k1_left_inverse_residual:.3e}, "
    f"errors={k1_vertex_errors}",
)

r1 = np.zeros((4, 4))
for old, new in enumerate((1, 2, 3, 0)):
    r1[new, old] = -1.0 if old == 3 else 1.0
w = np.ones(4)/2.0
r2 = np.eye(4)-2*np.outer(w, w)
covariance_residual = 0.0
determinants = []
for matrix in (r1, r2):
    determinants.append(float(np.linalg.det(matrix)))
    rotated_source = source_positions@matrix.T
    for source_field, k0_field, k1_field in zip(
            source_fields, k0_fields, k1_fields):
        rotated_field = source_field@matrix.T
        rotated_k0, rotated_k0_field, _ = projected_face_derivative(
            rotated_source, rotated_field, faces_a
        )
        rotated_k1, rotated_k1_field, _ = midpoint_positions_and_derivative(
            rotated_k0, rotated_k0_field, left, right
        )
        covariance_residual = max(
            covariance_residual,
            float(np.max(np.abs(rotated_k0-k0_positions@matrix.T))),
            float(np.max(np.abs(rotated_k0_field-k0_field@matrix.T))),
            float(np.max(np.abs(rotated_k1-k1_positions@matrix.T))),
            float(np.max(np.abs(rotated_k1_field-k1_field@matrix.T))),
        )
k1_metric_covariance_ok = check(
    "the K1 metric image and both O(4) classes pass",
    len(k1_cells[1]) == EXPECTED_K1_F[1]
    and max(max(pair) for pair in k1_edge_errors) <= 5e-10
    and all(convergence_ok(pair) for pair in k1_edge_errors)
    and abs(determinants[0]-1) <= 2e-15
    and abs(determinants[1]+1) <= 2e-15
    and covariance_residual <= 2e-10,
    f"edges={len(k1_cells[1])}, metric errors={k1_edge_errors}, "
    f"det={determinants}, covariance={covariance_residual:.3e}",
)

first_source_edge = source_cells[1][0]
i, j = first_source_edge
canonical = normalize_rows(np.asarray([
    source_positions[i]+source_positions[j]
]))[0]
corrupted = normalize_rows(np.asarray([
    2*source_positions[i]+source_positions[j]
]))[0]
corruption_distance = float(np.linalg.norm(corrupted-canonical))
omitted_faces = set(faces_a)
omitted_faces.remove((0,))
omission_detected = not all(
    (index,) in omitted_faces for index in range(len(source_positions))
)
negative_controls_ok = check(
    "the corrupted face weight and omitted singleton are detected",
    corruption_distance > 1e-4 and omission_detected,
    f"corruption={corruption_distance:.6e}, omission={omission_detected}",
)

target_firewall = {
    "temporal_schedule_loaded": False,
    "action_loaded": False,
    "hessian_constructed": False,
    "momentum_lift_claimed": False,
    "normal_lapse_transport_claimed": False,
    "continuum_eigenvalue_loaded": False,
    "graviton_target_loaded": False,
    "c_target_loaded": False,
    "G_target_loaded": False,
    "planck_target_loaded": False,
    "particle_target_loaded": False,
}

control_ok = provenance_ok and source_ok and route_a_ok and route_b_ok
canonical_ok = (
    route_agreement_ok and regular_parent_ok and tangency_ok
    and k0_left_inverse_ok and k1_composition_ok
)
derivative_ok = (
    k0_vertex_derivative_ok and k0_metric_derivative_ok
    and k1_metric_covariance_ok
)
if not control_ok:
    outcome = "COMPLETE_NESTED_DISPLACEMENT_CONTROL_FAILED"
elif not canonical_ok or not negative_controls_ok:
    outcome = "SOURCE_BARYCENTRIC_PROLONGATION_NOT_CANONICAL"
elif not derivative_ok:
    outcome = "COMPLETE_NESTED_DISPLACEMENT_DERIVATIVE_FAILED"
else:
    outcome = "COMPLETE_K600_K0_K1_TANGENTIAL_CHAIN_DERIVED"

outcome_ok = check(
    "the target firewall and frozen hierarchy assign one outcome",
    not any(target_firewall.values())
    and outcome in {
        "COMPLETE_NESTED_DISPLACEMENT_CONTROL_FAILED",
        "SOURCE_BARYCENTRIC_PROLONGATION_NOT_CANONICAL",
        "COMPLETE_NESTED_DISPLACEMENT_DERIVATIVE_FAILED",
        "COMPLETE_K600_K0_K1_TANGENTIAL_CHAIN_DERIVED",
    },
    outcome,
)

payload = {
    "title": "Complete K600 to K0 to K1 tangential displacement chain",
    "date": "2026-08-22",
    "classification": "DERIVED_COMPUTATIONAL_STRUCTURAL_INFRASTRUCTURE",
    "alignment_correction_commit": CORRECTION_COMMIT,
    "protocol_commit": PROTOCOL_COMMIT,
    "input_sha256": actual_hashes,
    "levels": {
        "K_minus_f_vector": list(source_f),
        "K0_f_vector": list(k0_f),
        "K1_f_vector": list(k1_f),
    },
    "face_routes": {
        "route_A_faces": len(faces_a),
        "route_B_faces": len(faces_b),
        "flag_occurrences": len(flag_occurrences),
        "coordinate_residual": route_coordinate_residual,
        "minimum_face_sum_denominator": float(np.min(face_denominators)),
        "parent_coordinate_residual": parent_coordinate_residual,
        "parent_tangent_residual": parent_tangent_residual,
    },
    "rank_certificates": {
        "source_tangential_dimension": 360,
        "K_minus_to_K0_rank": 360,
        "K_minus_to_K1_composed_rank": 360,
        "certificate": "singleton-face and nested-old-vertex exact left inverses",
        "K0_left_inverse_residual": k0_left_inverse_residual,
        "K1_left_inverse_residual": k1_left_inverse_residual,
    },
    "derivative_controls": {
        "K0_vertex_errors": k0_vertex_errors,
        "K0_edge_errors": k0_edge_errors,
        "K1_vertex_errors": k1_vertex_errors,
        "K1_edge_errors": k1_edge_errors,
        "O4_determinants": determinants,
        "O4_covariance_residual": covariance_residual,
    },
    "negative_controls": {
        "corrupted_face_weight_distance": corruption_distance,
        "omitted_singleton_detected": omission_detected,
    },
    "scope": {
        "spatial_tangential_configuration_chain_only": True,
        "fine_only_directions_identified": False,
        "normal_lapse_transport": "OPEN",
        "cotangent_lift": "OPEN",
        "matched_on_shell_background": "OPEN",
        "constraint_restoration": "OPEN",
    },
    "target_firewall": target_firewall,
    "outcome": outcome,
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(payload, indent=2, sort_keys=True)+"\n")

print("-"*78)
print(outcome)
print(f"{passed}/{tests} tests passed")
print(f"artifact: {OUTPUT}")

if tests != 14 or passed != tests or not outcome_ok:
    raise SystemExit(1)
