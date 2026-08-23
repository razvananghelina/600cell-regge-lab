#!/usr/bin/env python3
"""Blind current-branch action-relative shape and recurrence-root census.

Prior-art commit: bb25ca4.
Protocol commit: ac6c4d5, clarified before execution through d5051a3.
No spatial operator, continuum harmonic, desired root count or physics target
is loaded.
"""

from collections import Counter
from itertools import combinations
import ast
import hashlib
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
import scipy.linalg as la
from scipy.optimize import linear_sum_assignment


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

from commons.cell600 import build_600cell  # noqa: E402


JACOBI_JSON = HERE / "gravity_600cell_finite_height_jacobi.json"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
JACOBI_SOURCE = HERE / "verify_gravity_600cell_finite_height_jacobi.py"
FIRST_JSON = HERE / "gravity_600cell_finite_height_full_boundary_tangent.json"
SECOND_JSON = HERE / "gravity_600cell_finite_height_second_full_boundary_tangent.json"
SECTOR_SOURCE = HERE / "verify_gravity_600cell_dust_full_boundary_tangent.py"
GEOMETRY_SOURCE = HERE / "verify_gravity_global_regge_orbits.py"
COMMONS_SOURCE = ROOT / "commons/cell600.py"
OUTPUT = HERE / "gravity_600cell_finite_height_shape_recurrence.json"

PRIOR_ART_COMMIT = "bb25ca4"
PROTOCOL_COMMIT = "ac6c4d5"
PROTOCOL_CLARIFICATION_COMMITS = ("3c3369f", "d5051a3")
EXPECTED_HASHES = {
    "jacobi_json": "3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036",
    "jacobi_npz": "64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a",
    "jacobi_source": "c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290",
    "first_json": "266638aeaa825b327b63a84eda36a499456dc4b4f9a86f964cee5f79d6d6e930",
    "second_json": "f97db13031fd366b74e7d327abf61d8d23c24ee2889e500a2cfc747ed7dd6990",
    "sector_source": "c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571",
    "geometry_source": "ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf",
    "commons_source": "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
}
PAIR_LABELS = ("even_even", "even_odd", "odd_even", "odd_odd")
DIMENSIONS = (3, 2, 2, 2, 1, 1, 1)
POSITION_DIMS = tuple(30 * value for value in DIMENSIONS)
MATRIX_NAMES = ("M", "N", "V", "Gamma", "Omega")
MACHINE_EPSILON = np.finfo(float).eps
mp.mp.dps = 100
I = mp.mpc(0, 1)
tests = passed = 0


def check(label, condition, detail=""):
    global tests, passed
    tests += 1
    ok = bool(condition)
    passed += int(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}", flush=True)
    if detail:
        print(f"       {detail}", flush=True)
    return ok


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sf(value):
    value = float(value)
    if math.isnan(value):
        return "nan"
    if math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return f"{value:.17e}"


def sc(value):
    value = complex(value)
    return {"real": sf(value.real), "imaginary": sf(value.imag)}


def operator_norm(matrix):
    if matrix.size == 0:
        return 0.0
    return float(la.svdvals(matrix)[0])


def load_named_functions(path, names):
    tree = ast.parse(path.read_text(), filename=str(path))
    selected = [
        node for node in tree.body
        if isinstance(node, ast.FunctionDef) and node.name in names
    ]
    found = {node.name for node in selected}
    if found != set(names):
        raise RuntimeError(f"audited function mismatch in {path}: {set(names)-found}")
    exec(compile(ast.Module(body=selected, type_ignores=[]), str(path), "exec"), globals())


def rank_mod_prime(matrix, prime):
    work = np.asarray(matrix, dtype=np.int64).copy() % prime
    rows, columns = work.shape
    rank = 0
    for column in range(columns):
        pivots = np.flatnonzero(work[rank:, column])
        if len(pivots) == 0:
            continue
        pivot = rank + int(pivots[0])
        if pivot != rank:
            work[[rank, pivot]] = work[[pivot, rank]]
        work[rank] = (work[rank] * pow(int(work[rank, column]), -1, prime)) % prime
        active = np.flatnonzero(work[:, column])
        active = active[active != rank]
        if len(active):
            factors = work[active, column].copy()
            work[active] = (work[active] - factors[:, None] * work[rank]) % prime
        rank += 1
        if rank == rows:
            break
    return rank


def group_index(actions):
    arrays = tuple(np.asarray(action, dtype=np.int16) for action in actions)
    tuples = tuple(tuple(int(value) for value in action) for action in arrays)
    index = {action: position for position, action in enumerate(tuples)}
    identity = index[tuple(range(120))]
    table = np.empty((24, 24), dtype=np.int16)
    for left, action in enumerate(arrays):
        for right, other in enumerate(arrays):
            table[left, right] = index[tuple(int(value) for value in action[other])]
    inverses = tuple(
        next(
            right for right in range(24)
            if table[left, right] == identity and table[right, left] == identity
        )
        for left in range(24)
    )
    orders = []
    for element in range(24):
        product = identity
        order = 0
        while True:
            order += 1
            product = int(table[product, element])
            if product == identity:
                break
        orders.append(order)
    unseen = set(range(24))
    classes = []
    while unseen:
        seed = min(unseen)
        conjugacy_class = tuple(sorted({
            int(table[table[group, seed], inverses[group]]) for group in range(24)
        }))
        classes.append(conjugacy_class)
        unseen -= set(conjugacy_class)
    classes = tuple(sorted(classes, key=lambda item: (len(item), orders[item[0]], item)))
    return {
        "actions": arrays,
        "table": table,
        "identity": identity,
        "orders": tuple(orders),
        "classes": classes,
    }


def edge_image(action, edge):
    return tuple(sorted((int(action[edge[0]]), int(action[edge[1]]))))


def reconstruct_carrier():
    load_named_functions(
        GEOMETRY_SOURCE,
        {
            "qmul", "canonical_key", "build_tetrahedra", "build_slab",
            "extended_image", "orbit_partition", "construct_model",
        },
    )
    load_named_functions(
        SECTOR_SOURCE,
        {"mp_frobenius", "mp_submatrix", "cluster_sorted", "high_precision_sector_bases"},
    )

    vertices, adjacency_float, _ = build_600cell()
    adjacency = adjacency_float > 0.5
    neighbours, tetrahedra = build_tetrahedra(adjacency)

    multiplication = np.empty((120, 120), dtype=np.int16)
    for left in range(120):
        for right in range(120):
            multiplication[left, right] = int(np.argmax(
                vertices @ qmul(vertices[left], vertices[right])
            ))
    conjugate = np.asarray([
        int(np.argmax(vertices @ (vertex * np.asarray((1, -1, -1, -1)))))
        for vertex in vertices
    ], dtype=np.int16)
    binary_tetrahedral = frozenset(
        index for index, vertex in enumerate(vertices)
        if (
            np.count_nonzero(np.abs(vertex) > 1e-8) == 1
            and np.max(np.abs(vertex)) > 1 - 1e-8
        ) or np.all(np.abs(np.abs(vertex) - 0.5) < 1e-8)
    )
    unseen = set(range(120))
    cover_cells = []
    while unseen:
        representative = min(unseen)
        cell = frozenset(
            int(multiplication[representative, element])
            for element in binary_tetrahedral
        )
        cover_cells.append(cell)
        unseen -= cell
    cover_cells = tuple(sorted(cover_cells, key=canonical_key))
    cover = frozenset(cover_cells)

    actions_set = set()
    plain = np.arange(120, dtype=np.int16)
    for reflected in (False, True):
        seed = conjugate if reflected else plain
        for left in range(120):
            left_images = multiplication[left, seed]
            for right in range(120):
                actions_set.add(tuple(
                    int(value)
                    for value in multiplication[left_images, conjugate[right]]
                ))
    h4_actions = tuple(np.asarray(action, dtype=np.int16) for action in actions_set)
    orderings = {
        "even": cover_cells,
        "odd": (cover_cells[1], cover_cells[0], *cover_cells[2:]),
    }
    models = {
        parity: construct_model(
            vertices, adjacency, tetrahedra, multiplication, conjugate,
            h4_actions, cover, ordering,
        )
        for parity, ordering in orderings.items()
    }
    actions = {
        parity: tuple(sorted(
            (tuple(int(value) for value in action) for action in model["stabilizer"])
        ))
        for parity, model in models.items()
    }
    common_actions = tuple(np.asarray(action, dtype=np.int16) for action in actions["even"])
    old_orbits = {
        parity: orbit_partition(model["old_edges"], model["stabilizer"])
        for parity, model in models.items()
    }
    seed_sets = {
        parity: {min(orbit) for orbit in orbits}
        for parity, orbits in old_orbits.items()
    }
    common_seeds = tuple(sorted(seed_sets["even"]))
    edges = tuple(
        edge_image(action, seed)
        for seed in common_seeds for action in common_actions
    )
    edge_index = {edge: index for index, edge in enumerate(edges)}
    incidence = np.zeros((720, 120), dtype=np.int8)
    for row, (left, right) in enumerate(edges):
        incidence[row, left] = 1
        incidence[row, right] = 1

    equivariant = True
    for action in common_actions:
        for row, edge in enumerate(edges):
            moved = edge_index.get(edge_image(action, edge))
            if moved is None or not np.array_equal(incidence[moved, action], incidence[row]):
                equivariant = False
                break
        if not equivariant:
            break

    index_data = group_index(common_actions)
    sectors, sector_control = high_precision_sector_bases(index_data)
    graph_triangles = int(np.trace(
        adjacency.astype(np.int64) @ adjacency.astype(np.int64)
        @ adjacency.astype(np.int64)
    ) // 6)
    geometry_ok = bool(
        vertices.shape == (120, 4)
        and adjacency.shape == (120, 120)
        and np.all(np.sum(adjacency, axis=1) == 12)
        and int(np.sum(adjacency) // 2) == 720
        and len(tetrahedra) == 600
        and graph_triangles == 1200
        and len(actions["even"]) == len(actions["odd"]) == 24
        and actions["even"] == actions["odd"]
        and seed_sets["even"] == seed_sets["odd"]
        and len(common_seeds) == 30
        and len(edges) == len(set(edges)) == 720
        and incidence.shape == (720, 120)
        and np.all(np.sum(incidence, axis=1) == 2)
        and np.all(np.sum(incidence, axis=0) == 12)
        and equivariant
    )
    return {
        "vertices": vertices,
        "adjacency": adjacency,
        "tetrahedra": tetrahedra,
        "triangles": graph_triangles,
        "actions": common_actions,
        "common_seeds": common_seeds,
        "edges": edges,
        "incidence": incidence,
        "sectors": sectors,
        "sector_control": sector_control,
        "geometry_ok": geometry_ok,
        "rank_mod_101": rank_mod_prime(incidence, 101),
        "rank_mod_1000003": rank_mod_prime(incidence, 1000003),
    }


def invariance_label(value, error):
    if not math.isfinite(value) or not math.isfinite(error):
        return "INVARIANCE_OPEN"
    if value <= 10 * error:
        return "INVARIANT_CONSISTENT"
    if value > 100 * error:
        return "MIXING_RESOLVED"
    return "INVARIANCE_OPEN"


def regularity_label(value, error):
    if not math.isfinite(value) or not math.isfinite(error):
        return "REGULARITY_OPEN"
    if value > 100 * error:
        return "REGULAR_RESOLVED"
    if value <= 10 * error:
        return "SINGULAR_CONSISTENT"
    return "REGULARITY_OPEN"


def modulus_label(value, error):
    if not math.isfinite(value) or not math.isfinite(error):
        return "MODULUS_OPEN"
    if value < 1 - 100 * error:
        return "CONTRACTING_RESOLVED"
    if value > 1 + 100 * error:
        return "EXPANDING_RESOLVED"
    if abs(value - 1) <= 10 * error:
        return "UNIT_CONSISTENT"
    return "MODULUS_OPEN"


def schedule_label(value, error):
    if not math.isfinite(value) or not math.isfinite(error):
        return "SCHEDULE_OPEN"
    if value <= 10 * error:
        return "SCHEDULE_ROBUST"
    if value > 100 * error:
        return "SCHEDULE_DEPENDENT"
    return "SCHEDULE_OPEN"


def restriction_error(matrix, source_error, eta, n):
    norm = operator_norm(matrix)
    return float(
        source_error + 2 * eta * (norm + source_error)
        + 1000 * MACHINE_EPSILON * n * max(1.0, norm)
    )


def build_companion(gamma, omega, epsilon_gamma, epsilon_omega):
    size = gamma.shape[0]
    identity = np.eye(size, dtype=np.complex128)
    twist = identity + gamma
    singular = la.svdvals(twist)
    minimum = float(singular[-1])
    regularity = regularity_label(minimum, epsilon_gamma)
    record = {
        "dimension": size,
        "twist_minimum_singular": sf(minimum),
        "twist_error": sf(epsilon_gamma),
        "twist_classification": regularity,
        "constructed": False,
    }
    if regularity != "REGULAR_RESOLVED":
        return record

    inverse = la.solve(twist, identity, assume_a="gen")
    inverse_norm = operator_norm(inverse)
    denominator = 1 - inverse_norm * epsilon_gamma
    if not math.isfinite(denominator) or denominator <= 0:
        record["twist_classification"] = "REGULARITY_OPEN"
        record["inverse_perturbation_denominator"] = sf(denominator)
        return record
    epsilon_inverse = inverse_norm**2 * epsilon_gamma / denominator
    left_source = identity - gamma
    right_source = 2 * identity - omega
    left = -inverse @ left_source
    right = inverse @ right_source
    roundoff = 1000 * MACHINE_EPSILON * size * max(
        1.0,
        inverse_norm * max(operator_norm(left_source), operator_norm(right_source)),
    )
    epsilon_left = (
        epsilon_inverse * (operator_norm(left_source) + epsilon_gamma)
        + inverse_norm * epsilon_gamma + roundoff
    )
    epsilon_right = (
        epsilon_inverse * (operator_norm(right_source) + epsilon_omega)
        + inverse_norm * epsilon_omega + roundoff
    )
    block_roundoff = 1000 * MACHINE_EPSILON * (2 * size) * max(
        1.0, operator_norm(left), operator_norm(right)
    )
    epsilon_companion = float(epsilon_left + epsilon_right + block_roundoff)
    companion = np.block([
        [np.zeros((size, size), dtype=np.complex128), identity],
        [left, right],
    ])
    roots, vectors = la.eig(companion)
    finite = bool(np.all(np.isfinite(roots)) and np.all(np.isfinite(vectors)))
    vector_condition = float(np.linalg.cond(vectors)) if finite else math.inf
    if math.isfinite(vector_condition):
        epsilon_root = float(
            vector_condition * epsilon_companion
            + 1000 * MACHINE_EPSILON * (2 * size)
            * max(1.0, operator_norm(companion))
        )
    else:
        epsilon_root = math.inf
    root_records = [
        {
            "value": sc(value),
            "modulus": sf(abs(value)),
            "classification": modulus_label(float(abs(value)), epsilon_root),
        }
        for value in roots
    ]
    companion_singular = la.svdvals(companion)
    record.update({
        "constructed": True,
        "inverse_perturbation_denominator": sf(denominator),
        "epsilon_companion": sf(epsilon_companion),
        "epsilon_root": sf(epsilon_root),
        "right_eigenvector_condition": sf(vector_condition),
        "spectral_radius": sf(max(abs(value) for value in roots)),
        "minimum_singular": sf(companion_singular[-1]),
        "maximum_singular": sf(companion_singular[0]),
        "root_classification_counts": dict(Counter(
            item["classification"] for item in root_records
        )),
        "roots": root_records,
        "_root_values": roots,
        "_singular_values": companion_singular,
        "_matrix": companion,
        "_epsilon_companion": epsilon_companion,
        "_epsilon_root": epsilon_root,
    })
    return record


def public_companion(record):
    return {key: value for key, value in record.items() if not key.startswith("_")}


def compare_companions(left, right):
    roots_left = left["_root_values"]
    roots_right = right["_root_values"]
    costs = np.abs(roots_left[:, None] - roots_right[None, :])
    rows, columns = linear_sum_assignment(costs)
    root_distance = float(np.max(costs[rows, columns]))
    root_error = float(
        left["_epsilon_root"] + right["_epsilon_root"]
        + 1000 * MACHINE_EPSILON * len(roots_left)
        * max(1.0, np.max(np.abs(roots_left)), np.max(np.abs(roots_right)))
    )
    singular_distance = float(np.max(np.abs(
        left["_singular_values"] - right["_singular_values"]
    )))
    singular_error = float(
        left["_epsilon_companion"] + right["_epsilon_companion"]
        + 1000 * MACHINE_EPSILON * len(roots_left)
        * max(1.0, left["_singular_values"][0], right["_singular_values"][0])
    )
    return {
        "root_distance": sf(root_distance),
        "root_error": sf(root_error),
        "root_label": schedule_label(root_distance, root_error),
        "singular_distance": sf(singular_distance),
        "singular_error": sf(singular_error),
        "singular_label": schedule_label(singular_distance, singular_error),
    }


def scalar_controls():
    unit = build_companion(
        np.zeros((1, 1), dtype=np.complex128),
        np.ones((1, 1), dtype=np.complex128),
        1e-16, 1e-16,
    )
    hyperbolic = build_companion(
        np.zeros((1, 1), dtype=np.complex128),
        -np.ones((1, 1), dtype=np.complex128),
        1e-16, 1e-16,
    )
    return {
        "unit_labels": dict(unit.get("root_classification_counts", {})),
        "hyperbolic_labels": dict(hyperbolic.get("root_classification_counts", {})),
        "passed": bool(
            unit.get("root_classification_counts") == {"UNIT_CONSISTENT": 2}
            and hyperbolic.get("root_classification_counts")
            == {"CONTRACTING_RESOLVED": 1, "EXPANDING_RESOLVED": 1}
        ),
    }


print("=" * 78)
print("BLIND CURRENT FINITE-HEIGHT ACTION-RELATIVE SHAPE RECURRENCE")
print("=" * 78)

hashes = {
    "jacobi_json": sha256(JACOBI_JSON),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "jacobi_source": sha256(JACOBI_SOURCE),
    "first_json": sha256(FIRST_JSON),
    "second_json": sha256(SECOND_JSON),
    "sector_source": sha256(SECTOR_SOURCE),
    "geometry_source": sha256(GEOMETRY_SOURCE),
    "commons_source": sha256(COMMONS_SOURCE),
}
jacobi = json.loads(JACOBI_JSON.read_text())
first = json.loads(FIRST_JSON.read_text())
second = json.loads(SECOND_JSON.read_text())
archive = np.load(JACOBI_NPZ)

expected_keys = {
    f"{pair}_sector{sector}_K12_{matrix}_{field}"
    for pair in PAIR_LABELS for sector in range(7)
    for matrix in MATRIX_NAMES for field in ("midpoint", "radii")
}
provenance_ok = bool(
    hashes == EXPECTED_HASHES
    and jacobi.get("outcome") == "CURRENT_BRANCH_JACOBI_CERTIFIED"
    and jacobi.get("passed") == jacobi.get("tests") == 12
    and first.get("outcome") == "FINITE_HEIGHT_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_PRIMARY"
    and second.get("outcome") == "TWO_STEP_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_PRIMARY"
    and first.get("common_basis_distance") == "0.0"
    and set(archive.files) == expected_keys
    and len(archive.files) == 280
)
check("all current inputs have exact frozen provenance and schema", provenance_ok, str(hashes))

target_firewall = {
    "desired_root_count_loaded": False,
    "continuum_harmonic_loaded": False,
    "polarization_target_loaded": False,
    "spatial_laplacian_loaded": False,
    "dispersion_target_loaded": False,
    "speed_of_light_loaded": False,
    "newton_constant_loaded": False,
    "planck_input_loaded": False,
    "particle_input_loaded": False,
}
check("the target firewall excludes every spatial and physics target", not any(target_firewall.values()))

carrier = reconstruct_carrier()
sector_residual = max(
    value for key, value in carrier["sector_control"].items()
    if key.startswith("maximum_")
)
geometry_ok = bool(
    carrier["geometry_ok"]
    and carrier["rank_mod_101"] == carrier["rank_mod_1000003"] == 120
    and tuple(item["dimension"] for item in carrier["sectors"]) == DIMENSIONS
    and sector_residual < mp.mpf("1e-70")
)
check(
    "the common-order 600-cell incidence and seven minimal sectors reconstruct exactly",
    geometry_ok,
    f"ranks={carrier['rank_mod_101']},{carrier['rank_mod_1000003']}; "
    f"dims={[item['dimension'] for item in carrier['sectors']]}; "
    f"basis_residual={mp.nstr(sector_residual, 5)}",
)

scalar_control = scalar_controls()
check("known unit and hyperbolic scalar companions calibrate the classifier", scalar_control["passed"], str(scalar_control))

incidence = carrier["incidence"].astype(np.complex128)
conformal = []
all_conformal_resolved = True
for sector_index, sector in enumerate(carrier["sectors"]):
    dimension = sector["dimension"]
    basis = np.asarray([
        [complex(sector["basis"][row, column]) for column in range(dimension)]
        for row in range(24)
    ], dtype=np.complex128)
    edge_basis = np.kron(np.eye(30, dtype=np.complex128), basis)
    compressed = edge_basis.conj().T @ incidence
    left, singular, _ = la.svd(compressed, full_matrices=False, lapack_driver="gesvd")
    n = 30 * dimension
    rank = 5 * dimension
    epsilon_c = 1000 * MACHINE_EPSILON * n * max(1.0, singular[0])
    nonzero = int(np.sum(singular > 100 * epsilon_c))
    zero = int(np.sum(singular < 10 * epsilon_c))
    resolved = bool(nonzero == rank and zero == len(singular) - rank)
    denominator = singular[rank - 1] - 2 * epsilon_c
    eta_k = (
        2 * epsilon_c / denominator + 1000 * MACHINE_EPSILON * n
        if denominator > 0 else math.inf
    )
    all_conformal_resolved &= bool(resolved and math.isfinite(eta_k))
    conformal.append({
        "basis": left[:, :rank],
        "eta": eta_k,
        "record": {
            "sector_index": sector_index,
            "irrep_dimension": dimension,
            "position_dimension": n,
            "conformal_dimension": rank,
            "resolved_nonzero": nonzero,
            "resolved_zero": zero,
            "epsilon_C": sf(epsilon_c),
            "minimum_nonzero": sf(singular[rank - 1]),
            "eta_K": sf(eta_k),
        },
    })
check("all seven literal conformal images have resolved rank 5d", all_conformal_resolved)

source_cells = {
    (pair, int(item["sector_index"])): item
    for pair in PAIR_LABELS for item in jacobi["pairs"][pair]
}
records = {pair: [] for pair in PAIR_LABELS}
runtime = {"full": {pair: {} for pair in PAIR_LABELS}, "shape": {pair: {} for pair in PAIR_LABELS}}
carrier_open = False
kinetic_control_failed = False
error_control_failed = False
invariance_disagreement = False
invariance_counts = Counter()
hostile_control = None

for pair in PAIR_LABELS:
    for sector_index, dimension in enumerate(DIMENSIONS):
        print(f"[{pair}] sector {sector_index + 1}/7, d={dimension}", flush=True)
        n = 30 * dimension
        rank = 5 * dimension
        shape_dimension = 25 * dimension
        source = source_cells[(pair, sector_index)]
        matrices = {}
        errors = {}
        error_controls = {}
        for name in MATRIX_NAMES:
            prefix = f"{pair}_sector{sector_index}_K12_{name}"
            matrix = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
            radii = np.asarray(archive[f"{prefix}_radii"], dtype=float)
            source_error = float(source["matrix_errors"][name]["epsilon"])
            floor = 1000 * MACHINE_EPSILON * n * max(1.0, operator_norm(matrix))
            dominated = source_error + 1e-30 >= la.norm(radii, "fro") + floor
            error_controls[name] = bool(dominated)
            error_control_failed |= not dominated
            matrices[name] = matrix
            errors[name] = source_error

        u_basis = conformal[sector_index]["basis"]
        eta_k = conformal[sector_index]["eta"]
        hermitian = (matrices["M"] + matrices["M"].conj().T) / 2
        row_operator = u_basis.conj().T @ hermitian
        epsilon_a = float(
            errors["M"] + 2 * eta_k * (operator_norm(hermitian) + errors["M"])
            + 1000 * MACHINE_EPSILON * n * max(1.0, operator_norm(row_operator))
        )
        _, singular_a, right_a = la.svd(
            row_operator, full_matrices=True, lapack_driver="gesvd"
        )
        denominator_a = singular_a[rank - 1] - 2 * epsilon_a
        rank_resolved = bool(
            len(singular_a) == rank
            and np.all(singular_a > 100 * epsilon_a)
            and denominator_a > 0
        )
        eta_s = (
            2 * epsilon_a / denominator_a + 1000 * MACHINE_EPSILON * n
            if denominator_a > 0 else math.inf
        )
        w_basis = right_a.conj().T[:, rank:]
        direct_sum = np.hstack((u_basis, w_basis))
        direct_singular = la.svdvals(direct_sum)
        direct_error = eta_k + eta_s + 1000 * MACHINE_EPSILON * n
        direct_resolved = bool(
            math.isfinite(direct_error) and direct_singular[-1] > 100 * direct_error
        )
        carrier_cell_open = not (rank_resolved and direct_resolved)
        carrier_open |= carrier_cell_open

        epsilon_bs = restriction_error(hermitian, errors["M"], eta_s, n)
        kinetic = -(w_basis.conj().T @ hermitian @ w_basis)
        kinetic_values = la.eigvalsh((kinetic + kinetic.conj().T) / 2)
        kinetic_positive = bool(kinetic_values[0] > 100 * epsilon_bs)
        kinetic_control_failed |= not kinetic_positive

        invariance = {}
        shape_admitted = not carrier_cell_open and kinetic_positive
        for name in ("Gamma", "Omega"):
            matrix = matrices[name]
            matrix_error = errors[name]
            norm_x = operator_norm(matrix)
            residual_a = operator_norm(row_operator @ matrix @ w_basis)
            error_a = float(
                epsilon_a * (norm_x + matrix_error)
                + operator_norm(row_operator) * matrix_error
                + (operator_norm(row_operator) + epsilon_a)
                * (norm_x + matrix_error) * eta_s
                + 1000 * MACHINE_EPSILON * n
                * max(1.0, operator_norm(row_operator) * norm_x)
            )
            projector = np.eye(n, dtype=np.complex128) - w_basis @ w_basis.conj().T
            residual_p = operator_norm(projector @ matrix @ w_basis)
            error_p = float(
                matrix_error + 2 * eta_s * (norm_x + matrix_error)
                + 1000 * MACHINE_EPSILON * n * max(1.0, norm_x)
            )
            label_a = invariance_label(residual_a, error_a)
            label_p = invariance_label(residual_p, error_p)
            agreement = label_a == label_p
            invariance_disagreement |= not agreement
            invariance_counts.update((label_a, label_p))
            shape_admitted &= label_a == label_p == "INVARIANT_CONSISTENT"
            invariance[name] = {
                "kernel_residual": sf(residual_a),
                "kernel_error": sf(error_a),
                "kernel_label": label_a,
                "projector_residual": sf(residual_p),
                "projector_error": sf(error_p),
                "projector_label": label_p,
                "classification_agrees": agreement,
                "restricted_source_error": sf(
                    restriction_error(matrix, matrix_error, eta_s, n)
                    + residual_p + error_p
                ),
            }

        full_companion = build_companion(
            matrices["Gamma"], matrices["Omega"], errors["Gamma"], errors["Omega"]
        )
        runtime["full"][pair][sector_index] = full_companion
        shape_companion = None
        if shape_admitted:
            gamma_s = w_basis.conj().T @ matrices["Gamma"] @ w_basis
            omega_s = w_basis.conj().T @ matrices["Omega"] @ w_basis
            epsilon_gs = float(invariance["Gamma"]["restricted_source_error"])
            epsilon_os = float(invariance["Omega"]["restricted_source_error"])
            shape_companion = build_companion(gamma_s, omega_s, epsilon_gs, epsilon_os)
            runtime["shape"][pair][sector_index] = shape_companion

        if hostile_control is None and not carrier_cell_open and kinetic_positive:
            alpha = 1e-1 * max(1.0, operator_norm(matrices["Gamma"]))
            corrupted = matrices["Gamma"] + alpha * np.outer(
                u_basis[:, 0], w_basis[:, 0].conj()
            )
            norm_bad = operator_norm(corrupted)
            residual_bad_a = operator_norm(row_operator @ corrupted @ w_basis)
            error_bad_a = float(
                epsilon_a * (norm_bad + errors["Gamma"])
                + operator_norm(row_operator) * errors["Gamma"]
                + (operator_norm(row_operator) + epsilon_a)
                * (norm_bad + errors["Gamma"]) * eta_s
                + 1000 * MACHINE_EPSILON * n
                * max(1.0, operator_norm(row_operator) * norm_bad)
            )
            projector = np.eye(n, dtype=np.complex128) - w_basis @ w_basis.conj().T
            residual_bad_p = operator_norm(projector @ corrupted @ w_basis)
            error_bad_p = float(
                errors["Gamma"] + 2 * eta_s * (norm_bad + errors["Gamma"])
                + 1000 * MACHINE_EPSILON * n * max(1.0, norm_bad)
            )
            hostile_control = {
                "pair": pair,
                "sector_index": sector_index,
                "alpha": sf(alpha),
                "kernel_residual": sf(residual_bad_a),
                "kernel_error": sf(error_bad_a),
                "kernel_label": invariance_label(residual_bad_a, error_bad_a),
                "projector_residual": sf(residual_bad_p),
                "projector_error": sf(error_bad_p),
                "projector_label": invariance_label(residual_bad_p, error_bad_p),
            }

        records[pair].append({
            "sector_index": sector_index,
            "irrep_dimension": dimension,
            "position_dimension": n,
            "shape_dimension": shape_dimension,
            "source_error_controls": error_controls,
            "carrier": {
                "epsilon_A": sf(epsilon_a),
                "minimum_row_singular": sf(singular_a[-1]),
                "rank_resolved": rank_resolved,
                "eta_S": sf(eta_s),
                "direct_sum_minimum_singular": sf(direct_singular[-1]),
                "direct_sum_condition": sf(direct_singular[0] / direct_singular[-1]),
                "direct_sum_resolved": direct_resolved,
                "kinetic_minimum_eigenvalue": sf(kinetic_values[0]),
                "kinetic_error": sf(epsilon_bs),
                "kinetic_positive_definite_resolved": kinetic_positive,
            },
            "invariance": invariance,
            "shape_companion_admitted": shape_admitted,
            "full_companion": public_companion(full_companion),
            "shape_companion": public_companion(shape_companion) if shape_companion else None,
        })

hostile_ok = bool(
    hostile_control is not None
    and hostile_control["kernel_label"] == "MIXING_RESOLVED"
    and hostile_control["projector_label"] == "MIXING_RESOLVED"
)
check("the frozen off-block corruption is detected by both invariance formulations", hostile_ok, str(hostile_control))

carrier_controls_ok = bool(
    all_conformal_resolved and not carrier_open and not kinetic_control_failed
    and not error_control_failed and not invariance_disagreement
)
check(
    "all 28 action-relative carriers, source errors and kinetic forms are resolved",
    carrier_controls_ok,
    f"carrier_open={carrier_open}, kinetic_failed={kinetic_control_failed}, "
    f"error_failed={error_control_failed}, invariance_disagreement={invariance_disagreement}",
)

comparisons = {"full": [], "shape": []}
for kind in ("full", "shape"):
    for sector_index in range(7):
        for left_pair, right_pair in combinations(PAIR_LABELS, 2):
            left = runtime[kind][left_pair].get(sector_index)
            right = runtime[kind][right_pair].get(sector_index)
            if not left or not right or not left.get("constructed") or not right.get("constructed"):
                continue
            comparison = compare_companions(left, right)
            comparisons[kind].append({
                "sector_index": sector_index,
                "left_pair": left_pair,
                "right_pair": right_pair,
                **comparison,
            })

full_companions = [
    runtime["full"][pair][sector] for pair in PAIR_LABELS for sector in range(7)
]
shape_companions = [
    runtime["shape"][pair].get(sector) for pair in PAIR_LABELS for sector in range(7)
]
full_twist_labels = Counter(item["twist_classification"] for item in full_companions)
shape_twist_labels = Counter(
    item["twist_classification"] for item in shape_companions if item is not None
)
full_root_counts = Counter()
shape_root_counts = Counter()
full_direct_roots = full_weighted_roots = 0
shape_direct_roots = shape_weighted_roots = 0
for pair in PAIR_LABELS:
    for sector, dimension in enumerate(DIMENSIONS):
        full = runtime["full"][pair][sector]
        if full.get("constructed"):
            full_root_counts.update(full["root_classification_counts"])
            count = len(full["roots"])
            full_direct_roots += count
            full_weighted_roots += count * dimension
        shape = runtime["shape"][pair].get(sector)
        if shape and shape.get("constructed"):
            shape_root_counts.update(shape["root_classification_counts"])
            count = len(shape["roots"])
            shape_direct_roots += count
            shape_weighted_roots += count * dimension

full_schedule_counts = Counter(
    item[label] for item in comparisons["full"]
    for label in ("root_label", "singular_label")
)
shape_schedule_counts = Counter(
    item[label] for item in comparisons["shape"]
    for label in ("root_label", "singular_label")
)

control_failed = bool(
    not provenance_ok or not geometry_ok or not scalar_control["passed"]
    or not hostile_ok or not carrier_controls_ok
)
any_mixing = invariance_counts["MIXING_RESOLVED"] > 0
any_invariance_open = invariance_counts["INVARIANCE_OPEN"] > 0

if control_failed:
    outcome = "CURRENT_SHAPE_RECURRENCE_CONTROL_FAILED"
elif carrier_open:
    outcome = "CURRENT_SHAPE_RECURRENCE_CARRIER_OPEN"
elif full_twist_labels["SINGULAR_CONSISTENT"]:
    outcome = "CURRENT_FULL_RECURRENCE_SINGULAR"
elif full_twist_labels["REGULARITY_OPEN"]:
    outcome = "CURRENT_FULL_RECURRENCE_REGULARITY_OPEN"
elif full_schedule_counts["SCHEDULE_DEPENDENT"]:
    outcome = "CURRENT_FULL_RECURRENCE_SCHEDULE_DEPENDENT"
elif full_schedule_counts["SCHEDULE_OPEN"]:
    outcome = "CURRENT_FULL_RECURRENCE_SCHEDULE_OPEN"
elif any_mixing:
    outcome = "CURRENT_SHAPE_RECURRENCE_MIXED"
elif any_invariance_open:
    outcome = "CURRENT_SHAPE_RECURRENCE_INVARIANCE_OPEN"
elif shape_twist_labels["SINGULAR_CONSISTENT"]:
    outcome = "CURRENT_SHAPE_RECURRENCE_SINGULAR"
elif shape_twist_labels["REGULARITY_OPEN"]:
    outcome = "CURRENT_SHAPE_RECURRENCE_REGULARITY_OPEN"
elif shape_schedule_counts["SCHEDULE_DEPENDENT"]:
    outcome = "CURRENT_SHAPE_RECURRENCE_SCHEDULE_DEPENDENT"
elif shape_schedule_counts["SCHEDULE_OPEN"]:
    outcome = "CURRENT_SHAPE_RECURRENCE_SCHEDULE_OPEN"
elif shape_root_counts["EXPANDING_RESOLVED"] or shape_root_counts["CONTRACTING_RESOLVED"]:
    outcome = "CURRENT_SHAPE_RECURRENCE_LOCAL_NONUNIT_RESOLVED"
elif shape_root_counts["MODULUS_OPEN"]:
    outcome = "CURRENT_SHAPE_RECURRENCE_MODULUS_OPEN"
else:
    outcome = "CURRENT_SHAPE_RECURRENCE_UNIT_CIRCLE_CONSISTENT"

enumeration_ok = bool(
    len(records) == 4 and all(len(value) == 7 for value in records.values())
    and full_direct_roots in (0, 2880)
    and full_weighted_roots in (0, 5760)
    and shape_direct_roots in (0, 2400)
    and shape_weighted_roots in (0, 4800)
    and len(comparisons["full"]) in (0, 42)
    and len(comparisons["shape"]) in (0, 42)
)
check(
    "the complete 28-cell census and every available schedule comparison are accounted for",
    enumeration_ok,
    f"roots direct/full={full_direct_roots}, shape={shape_direct_roots}; "
    f"comparisons full/shape={len(comparisons['full'])}/{len(comparisons['shape'])}",
)

scientific_outcome_ok = outcome in {
    "CURRENT_SHAPE_RECURRENCE_CARRIER_OPEN",
    "CURRENT_FULL_RECURRENCE_SINGULAR",
    "CURRENT_FULL_RECURRENCE_REGULARITY_OPEN",
    "CURRENT_FULL_RECURRENCE_SCHEDULE_DEPENDENT",
    "CURRENT_FULL_RECURRENCE_SCHEDULE_OPEN",
    "CURRENT_SHAPE_RECURRENCE_MIXED",
    "CURRENT_SHAPE_RECURRENCE_INVARIANCE_OPEN",
    "CURRENT_SHAPE_RECURRENCE_SINGULAR",
    "CURRENT_SHAPE_RECURRENCE_REGULARITY_OPEN",
    "CURRENT_SHAPE_RECURRENCE_SCHEDULE_DEPENDENT",
    "CURRENT_SHAPE_RECURRENCE_SCHEDULE_OPEN",
    "CURRENT_SHAPE_RECURRENCE_LOCAL_NONUNIT_RESOLVED",
    "CURRENT_SHAPE_RECURRENCE_MODULUS_OPEN",
    "CURRENT_SHAPE_RECURRENCE_UNIT_CIRCLE_CONSISTENT",
}
check("a preregistered scientific outcome is reached without a control failure", scientific_outcome_ok, outcome)

interpretation = {
    "finite_action_relative_local_recurrence": "DERIVED_COMPUTATIONAL",
    "local_root_modulus_census": "STRUCTURAL",
    "long_time_stability": "OPEN",
    "physical_graviton": "OPEN",
    "spatial_dispersion": "OPEN",
    "effective_speed": "OPEN",
    "absolute_tick": "OPEN",
    "newton_constant": "OPEN",
    "planck_units": "OPEN",
    "external_novelty": "OPEN",
    "shape_means_transverse_traceless": False,
    "one_step_roots_called_lyapunov_exponents": False,
}

result = {
    "outcome": outcome,
    "prior_art_commit": PRIOR_ART_COMMIT,
    "protocol_commit": PROTOCOL_COMMIT,
    "protocol_clarification_commits": list(PROTOCOL_CLARIFICATION_COMMITS),
    "input_sha256": hashes,
    "hypotheses": {
        "carrier": "fixed regular 600-cell, 720 logarithmic signed-squared boundary edges",
        "background": "first two accepted positive-height branch-B slabs at v=3/2",
        "matter": "conserved homogeneous total dust",
        "action": "zero-Lambda Lorentzian Regge action with boundary term",
        "constraint_quotient": "none; complete current maps are regular",
        "proper_time_normalization": "not supplied",
        "refinement": "not used",
        "spatial_operator": "not used",
    },
    "geometry": {
        "vertices": 120,
        "edges": 720,
        "tetrahedra": 600,
        "triangles": carrier["triangles"],
        "vertex_degree": 12,
        "stabilizer_order": 24,
        "edge_orbits": 30,
        "incidence_rank_mod_101": carrier["rank_mod_101"],
        "incidence_rank_mod_1000003": carrier["rank_mod_1000003"],
        "equivariant": carrier["geometry_ok"],
    },
    "conformal_sectors": [item["record"] for item in conformal],
    "cells": records,
    "invariance_classification_counts": dict(invariance_counts),
    "twist_classification_counts": {
        "full": dict(full_twist_labels),
        "shape": dict(shape_twist_labels),
    },
    "root_counts": {
        "full_direct": full_direct_roots,
        "full_irrep_weighted": full_weighted_roots,
        "shape_direct": shape_direct_roots,
        "shape_irrep_weighted": shape_weighted_roots,
        "full_classifications": dict(full_root_counts),
        "shape_classifications": dict(shape_root_counts),
    },
    "schedule_comparisons": comparisons,
    "schedule_classification_counts": {
        "full": dict(full_schedule_counts),
        "shape": dict(shape_schedule_counts),
    },
    "controls": {
        "scalar": scalar_control,
        "hostile_off_block": hostile_control,
        "source_error_controls_pass": not error_control_failed,
        "invariance_formulations_agree": not invariance_disagreement,
    },
    "target_firewall": target_firewall,
    "interpretation": interpretation,
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"OUTCOME: {outcome}")
print(f"INVARIANCE COUNTS: {dict(invariance_counts)}")
print(f"FULL ROOT COUNTS: {dict(full_root_counts)}")
print(f"SHAPE ROOT COUNTS: {dict(shape_root_counts)}")
print(f"SCHEDULE FULL/SHAPE: {dict(full_schedule_counts)} / {dict(shape_schedule_counts)}")
print(f"{passed}/{tests} tests passed")

if passed != tests:
    raise SystemExit(1)
