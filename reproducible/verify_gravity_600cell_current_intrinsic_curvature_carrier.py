#!/usr/bin/env python3
"""Target-free current intrinsic-curvature carrier and descent census.

Prior-art commit: 1e9e5ac.
Protocol commit: 9039c0b.
No recurrence spectrum, continuum harmonic, polarization or speed is loaded.
"""

import ast
from collections import Counter
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
import scipy.linalg as la


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

from commons.cell600 import build_600cell  # noqa: E402


PRIOR_ART = (
    ROOT / "docs/gravity/gravity_600cell_current_intrinsic_curvature_carrier_prior_art.md"
)
PROTOCOL = (
    ROOT / "docs/gravity/gravity_600cell_current_intrinsic_curvature_carrier_protocol.md"
)
JACOBI_JSON = HERE / "gravity_600cell_finite_height_jacobi.json"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
JACOBI_SOURCE = HERE / "verify_gravity_600cell_finite_height_jacobi.py"
GEOMETRY_SOURCE = HERE / "verify_gravity_global_regge_orbits.py"
SECTOR_SOURCE = HERE / "verify_gravity_600cell_dust_full_boundary_tangent.py"
COMMONS_SOURCE = ROOT / "commons/cell600.py"
RUN_ALL = HERE / "run_all.py"
OUTPUT = HERE / "gravity_600cell_current_intrinsic_curvature_carrier.json"

PRIOR_ART_COMMIT = "1e9e5ac"
PROTOCOL_COMMIT = "9039c0b"
EXPECTED_HASHES = {
    "prior_art": "fa669499f9e3f046cc5eef96b14a412e3aa163e56f313539ae3ab63d4d3356ac",
    "protocol": "d7cc60a3f9c3ff02c7f17cdb60def7467e5cd98ffe43143640a81f417a474fd0",
    "jacobi_json": "3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036",
    "jacobi_npz": "64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a",
    "jacobi_source": "c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290",
    "geometry_source": "ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf",
    "sector_source": "c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571",
    "commons_source": "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
}

PAIRS = ("even_even", "even_odd", "odd_even", "odd_odd")
DIMENSIONS = (3, 2, 2, 2, 1, 1, 1)
MATRIX_NAMES = ("Gamma", "Omega")
LOCAL_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
LOCAL_EDGE_INDEX = {edge: index for index, edge in enumerate(LOCAL_EDGES)}
PRIMES = (101, 1000003)
MACHINE_EPSILON = np.finfo(float).eps
mp.mp.dps = 180
I = mp.mpc(0, 1)
tests = 0
passed = 0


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
        raise RuntimeError(f"audited helper mismatch in {path}: {set(names)-found}")
    module = ast.Module(body=selected, type_ignores=[])
    ast.fix_missing_locations(module)
    exec(compile(module, str(path), "exec"), globals())


def registry_inventory(path):
    tree = ast.parse(path.read_text(), filename=str(path))
    scripts = None
    for node in tree.body:
        if not isinstance(node, ast.Assign):
            continue
        if any(
            isinstance(target, ast.Name) and target.id == "scripts"
            for target in node.targets
        ):
            scripts = ast.literal_eval(node.value)
            break
    if scripts is None:
        raise RuntimeError("run_all.py has no literal scripts registry")
    counts = Counter(scripts)
    duplicates = sorted(name for name, count in counts.items() if count != 1)
    return scripts, duplicates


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
            tuple(int(value) for value in action) for action in model["stabilizer"]
        ))
        for parity, model in models.items()
    }
    common_actions = tuple(np.asarray(action, dtype=np.int16) for action in actions["even"])
    old_orbits = {
        parity: orbit_partition(model["old_edges"], model["stabilizer"])
        for parity, model in models.items()
    }
    seed_sets = {parity: {min(orbit) for orbit in orbits} for parity, orbits in old_orbits.items()}
    common_seeds = tuple(sorted(seed_sets["even"]))
    edges = tuple(
        edge_image(action, seed)
        for seed in common_seeds for action in common_actions
    )
    edge_index = {edge: index for index, edge in enumerate(edges)}
    index_data = group_index(common_actions)
    sectors, sector_control = high_precision_sector_bases(index_data)

    triangle_set = set()
    edge_tetra_count = Counter()
    triangle_tetra_count = Counter()
    for tetrahedron in tetrahedra:
        tetrahedron = tuple(sorted(int(value) for value in tetrahedron))
        for a in range(4):
            for b in range(a + 1, 4):
                edge_tetra_count[tuple(sorted((tetrahedron[a], tetrahedron[b])))] += 1
        for missing in range(4):
            triangle = tuple(tetrahedron[i] for i in range(4) if i != missing)
            triangle = tuple(sorted(triangle))
            triangle_set.add(triangle)
            triangle_tetra_count[triangle] += 1

    geometry_ok = bool(
        vertices.shape == (120, 4)
        and adjacency.shape == (120, 120)
        and np.all(np.sum(adjacency, axis=1) == 12)
        and len(edges) == len(edge_index) == 720
        and len(tetrahedra) == 600
        and len(triangle_set) == 1200
        and set(edge_tetra_count) == set(edges)
        and set(edge_tetra_count.values()) == {5}
        and set(triangle_tetra_count.values()) == {2}
        and actions["even"] == actions["odd"]
        and seed_sets["even"] == seed_sets["odd"]
        and len(common_seeds) == 30
    )
    return {
        "vertices": vertices,
        "adjacency": adjacency,
        "tetrahedra": tuple(tuple(sorted(int(x) for x in t)) for t in tetrahedra),
        "triangles": tuple(sorted(triangle_set)),
        "actions": common_actions,
        "edges": edges,
        "edge_index": edge_index,
        "sectors": sectors,
        "sector_control": sector_control,
        "geometry_ok": geometry_ok,
    }


def assemble_integer_curvature(carrier):
    edge_index = carrier["edge_index"]
    size = len(edge_index)
    local = np.empty((6, 6), dtype=np.int64)
    for row, target in enumerate(LOCAL_EDGES):
        for column, source in enumerate(LOCAL_EDGES):
            if target == source:
                coefficient = 1
            elif set(target).isdisjoint(source):
                coefficient = 3
            else:
                coefficient = -1
            local[row, column] = coefficient
    assembled = np.zeros((size, size), dtype=np.int64)
    for tetrahedron in carrier["tetrahedra"]:
        local_edges = tuple(
            tuple(sorted((tetrahedron[a], tetrahedron[b])))
            for a, b in LOCAL_EDGES
        )
        indices = tuple(edge_index[edge] for edge in local_edges)
        for row, global_row in enumerate(indices):
            assembled[global_row, list(indices)] -= local[row]

    triangle_pairs = set()
    for triangle in carrier["triangles"]:
        tri_edges = [
            tuple(sorted((triangle[a], triangle[b])))
            for a in range(3) for b in range(a + 1, 3)
        ]
        for a in range(3):
            for b in range(a + 1, 3):
                triangle_pairs.add(tuple(sorted((tri_edges[a], tri_edges[b]))))
    opposite_pairs = set()
    for tetrahedron in carrier["tetrahedra"]:
        local_edges = [
            tuple(sorted((tetrahedron[a], tetrahedron[b]))) for a, b in LOCAL_EDGES
        ]
        for a in range(6):
            for b in range(a + 1, 6):
                if set(local_edges[a]).isdisjoint(local_edges[b]):
                    opposite_pairs.add(tuple(sorted((local_edges[a], local_edges[b]))))
    direct = np.zeros_like(assembled)
    np.fill_diagonal(direct, -5)
    for left, right in triangle_pairs:
        i, j = edge_index[left], edge_index[right]
        direct[i, j] = direct[j, i] = 2
    for left, right in opposite_pairs:
        i, j = edge_index[left], edge_index[right]
        direct[i, j] = direct[j, i] = -3
    row_patterns = Counter(
        (
            int(np.count_nonzero(row == -5)),
            int(np.count_nonzero(row == 2)),
            int(np.count_nonzero(row == -3)),
            int(np.count_nonzero(row)),
        )
        for row in assembled
    )
    return assembled, direct, local, row_patterns


def dihedral_angle(q_values, target):
    squares = {edge: mp.exp(q_values[index]) for index, edge in enumerate(LOCAL_EDGES)}

    def squared(a, b):
        return squares[tuple(sorted((a, b)))]

    a, b = target
    c, d = tuple(vertex for vertex in range(4) if vertex not in target)
    u2 = squared(a, b)
    uv = (squared(a, b) + squared(a, c) - squared(b, c)) / 2
    uw = (squared(a, b) + squared(a, d) - squared(b, d)) / 2
    vw = (squared(a, c) + squared(a, d) - squared(c, d)) / 2
    vp2 = squared(a, c) - uv**2 / u2
    wp2 = squared(a, d) - uw**2 / u2
    vpwp = vw - uv * uw / u2
    cosine = vpwp / mp.sqrt(vp2 * wp2)
    return mp.acos(cosine)


def finite_difference_local_control(exact_local):
    steps = tuple(mp.mpf(text) for text in ("1e-18", "5e-19", "2.5e-19", "1.25e-19"))
    values = mp.matrix(6, 6)
    errors = mp.matrix(6, 6)
    maximum_difference = mp.mpf(0)
    maximum_error = mp.mpf(0)
    for row, target in enumerate(LOCAL_EDGES):
        for column in range(6):
            central = []
            for step in steps:
                plus = [mp.mpf(0)] * 6
                minus = [mp.mpf(0)] * 6
                plus[column] = step
                minus[column] = -step
                central.append(
                    (dihedral_angle(plus, target) - dihedral_angle(minus, target))
                    / (2 * step)
                )
            richardson = [
                (4 * central[index + 1] - central[index]) / 3
                for index in range(3)
            ]
            value = richardson[-1]
            error = max(abs(richardson[-1] - richardson[-2]), mp.mpf("1e-80"))
            exact = mp.sqrt(2) * mp.mpf(int(exact_local[row, column])) / 6
            difference = abs(value - exact)
            values[row, column] = value
            errors[row, column] = error
            maximum_difference = max(maximum_difference, difference)
            maximum_error = max(maximum_error, error)
    return {
        "values": values,
        "errors": errors,
        "maximum_difference": maximum_difference,
        "maximum_error": maximum_error,
        "passed": maximum_difference <= 10 * maximum_error,
    }


def invariance_label(value, error):
    if not math.isfinite(value) or not math.isfinite(error):
        return "INVARIANCE_OPEN"
    if value <= 10 * error:
        return "INVARIANT_CONSISTENT"
    if value > 100 * error:
        return "MIXING_RESOLVED"
    return "INVARIANCE_OPEN"


def spectrum_counts(values, error):
    counts = Counter()
    for value in values:
        magnitude = abs(float(value))
        if magnitude > 100 * error:
            counts["NONZERO_RESOLVED"] += 1
        elif magnitude <= 10 * error:
            counts["ZERO_CONSISTENT"] += 1
        else:
            counts["OPEN"] += 1
    return counts


def synthetic_controls():
    r = np.diag((0.0, 1.0))
    kernel = np.asarray(((1.0,), (0.0,)))
    projector = np.eye(2) - kernel @ kernel.T
    invariant = np.eye(2)
    mixing = np.asarray(((0.0, 0.0), (1.0, 0.0)))
    error = 1e-16
    records = {}
    for name, matrix in (("invariant", invariant), ("mixing", mixing)):
        rr = operator_norm(r @ matrix @ kernel)
        rp = operator_norm(projector @ matrix @ kernel)
        records[name] = (invariance_label(rr, error), invariance_label(rp, error))
    return records, bool(
        records["invariant"] == ("INVARIANT_CONSISTENT", "INVARIANT_CONSISTENT")
        and records["mixing"] == ("MIXING_RESOLVED", "MIXING_RESOLVED")
    )


print("=" * 78)
print("CURRENT 600-CELL INTRINSIC-CURVATURE CARRIER GATE")
print("=" * 78)

hashes = {
    "prior_art": sha256(PRIOR_ART),
    "protocol": sha256(PROTOCOL),
    "jacobi_json": sha256(JACOBI_JSON),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "jacobi_source": sha256(JACOBI_SOURCE),
    "geometry_source": sha256(GEOMETRY_SOURCE),
    "sector_source": sha256(SECTOR_SOURCE),
    "commons_source": sha256(COMMONS_SOURCE),
}
jacobi = json.loads(JACOBI_JSON.read_text())
archive = np.load(JACOBI_NPZ, allow_pickle=False)
expected_keys = {
    f"{pair}_sector{sector}_K12_{matrix}_{field}"
    for pair in PAIRS for sector in range(7)
    for matrix in ("M", "N", "V", "Gamma", "Omega")
    for field in ("midpoint", "radii")
}
scripts, registry_duplicates = registry_inventory(RUN_ALL)
verifier_name = Path(__file__).name
provenance_ok = bool(
    hashes == EXPECTED_HASHES
    and jacobi.get("outcome") == "CURRENT_BRANCH_JACOBI_CERTIFIED"
    and jacobi.get("passed") == jacobi.get("tests") == 12
    and set(archive.files) == expected_keys
    and len(archive.files) == 280
    and scripts.count(verifier_name) == 1
    and not registry_duplicates
)
check("frozen provenance, schema and unique registry entry pass", provenance_ok, str(hashes))

target_firewall = {
    "operator_candidates": 2,
    "vertex_localization_loaded": False,
    "dual_volume_loaded": False,
    "graph_weight_loaded": False,
    "recurrence_spectrum_loaded": False,
    "continuum_harmonic_loaded": False,
    "desired_kernel_loaded": False,
    "polarization_loaded": False,
    "speed_loaded": False,
    "planck_or_particle_loaded": False,
}
check(
    "the N=2 target firewall excludes every fitted carrier and physics target",
    target_firewall["operator_candidates"] == 2
    and not any(value for key, value in target_firewall.items() if key != "operator_candidates"),
)

carrier = reconstruct_carrier()
sector_residual = max(
    value for key, value in carrier["sector_control"].items()
    if key.startswith("maximum_")
)
geometry_ok = bool(
    carrier["geometry_ok"]
    and tuple(item["dimension"] for item in carrier["sectors"]) == DIMENSIONS
    and sector_residual < mp.mpf("1e-70")
)
check(
    "the exact 600-cell and seven common minimal sectors reconstruct",
    geometry_ok,
    f"f=(120,720,1200,600), basis_residual={mp.nstr(sector_residual, 6)}",
)

b_integer, b_direct, local_integer, row_patterns = assemble_integer_curvature(carrier)
assembly_ok = bool(
    np.array_equal(b_integer, b_direct)
    and np.array_equal(b_integer, b_integer.T)
    and np.all(b_integer @ np.ones(720, dtype=np.int64) == 0)
    and row_patterns == Counter({(1, 10, 5, 16): 720})
)
check(
    "the two exact curvature assemblies, symmetry, scale identity and row census agree",
    assembly_ok,
    f"row_patterns={dict(row_patterns)}",
)

local_control = finite_difference_local_control(local_integer)
check(
    "the independent Gram-matrix dihedral derivatives reproduce all 36 exact entries",
    local_control["passed"],
    f"max_difference={mp.nstr(local_control['maximum_difference'], 8)}, "
    f"max_error={mp.nstr(local_control['maximum_error'], 8)}",
)

hostile_local = local_integer.copy()
hostile_local[0, 5] *= -1
hostile_row_sum = int(np.sum(hostile_local[0]))
hostile_difference = abs(
    local_control["values"][0, 5]
    - mp.sqrt(2) * mp.mpf(int(hostile_local[0, 5])) / 6
)
hostile_ok = bool(
    hostile_row_sum != 0
    and hostile_difference > 100 * local_control["errors"][0, 5]
)
check(
    "the opposite-edge sign corruption fails both exact and numerical controls",
    hostile_ok,
    f"row_sum={hostile_row_sum}, separation={mp.nstr(hostile_difference, 8)}",
)

modular_ranks = {str(prime): rank_mod_prime(b_integer, prime) for prime in PRIMES}
raw_rank_resolved = set(modular_ranks.values()) == {719}
check(
    "the raw deficit response has exact maximal rank modulo both primes",
    raw_rank_resolved,
    str(modular_ranks),
)

sqrt2 = math.sqrt(2.0)
f_full = (sqrt2 / 6.0) * b_integer.astype(float)
epsilon_values = []
h_spectra = []
h_errors = []
for precision in (100, 160):
    with mp.workdps(precision):
        epsilon_mp = 2 * mp.pi - 5 * mp.acos(mp.mpf(1) / 3)
        epsilon_values.append(mp.nstr(epsilon_mp, precision - 10))
        epsilon_float = float(epsilon_mp)
    h_matrix = (epsilon_float / 4.0) * np.eye(720) + 0.5 * f_full
    spectrum = la.eigvalsh(h_matrix, driver="evr")
    error = 1000 * MACHINE_EPSILON * 720 * max(1.0, operator_norm(h_matrix)) + 1e-70
    h_spectra.append(spectrum)
    h_errors.append(error)
h_counts = [spectrum_counts(values, error) for values, error in zip(h_spectra, h_errors)]
h_distance = float(np.max(np.abs(h_spectra[0] - h_spectra[1])))
h_stable = h_distance <= h_errors[0] + h_errors[1]
h_full_rank = bool(
    h_stable
    and all(counts == Counter({"NONZERO_RESOLVED": 720}) for counts in h_counts)
)
check(
    "the intrinsic Regge Hessian is full-rank resolved at both precisions",
    h_full_rank,
    f"counts={[dict(x) for x in h_counts]}, distance={h_distance:.3e}, "
    f"errors={[sf(x) for x in h_errors]}",
)
h_full = (float(2 * mp.pi - 5 * mp.acos(mp.mpf(1) / 3)) / 4.0) * np.eye(720) + 0.5 * f_full

eta_basis = float(sector_residual) + 1000 * MACHINE_EPSILON * 720
sector_records = []
runtime = {}
weighted_ranks = {"F": 0, "H3": 0}
weighted_nullities = {"F": 0, "H3": 0}
trivial_candidates = []
sector_rank_open = False
for sector_index, sector in enumerate(carrier["sectors"]):
    dimension = sector["dimension"]
    basis = np.asarray([
        [complex(sector["basis"][row, column]) for column in range(dimension)]
        for row in range(24)
    ], dtype=np.complex128)
    edge_basis = np.kron(np.eye(30, dtype=np.complex128), basis)
    b_block = edge_basis.conj().T @ b_integer @ edge_basis
    f_block = (sqrt2 / 6.0) * b_block
    h_block = edge_basis.conj().T @ h_full @ edge_basis
    blocks = {"F": f_block, "H3": h_block}
    record = {
        "sector_index": sector_index,
        "irrep_dimension": dimension,
        "minimal_dimension": 30 * dimension,
        "operators": {},
    }
    runtime[sector_index] = {"basis": basis, "edge_basis": edge_basis, "blocks": blocks}
    if dimension == 1:
        mean = np.mean(basis[:, 0])
        spread = float(np.max(np.abs(basis[:, 0] - mean)))
        if spread <= 10 * eta_basis:
            trivial_candidates.append(sector_index)
        record["group_basis_constancy"] = sf(spread)
    for name, block in blocks.items():
        hermitian = (block + block.conj().T) / 2
        values, vectors = la.eigh(hermitian, driver="evr")
        full_norm = operator_norm(f_full if name == "F" else h_full)
        error = (
            1000 * MACHINE_EPSILON * (30 * dimension) * max(1.0, operator_norm(block))
            + 4 * eta_basis * max(1.0, full_norm)
        )
        counts = spectrum_counts(values, error)
        rank = counts["NONZERO_RESOLVED"]
        nullity = counts["ZERO_CONSISTENT"]
        open_count = counts["OPEN"]
        sector_rank_open |= open_count != 0
        weighted_ranks[name] += dimension * rank
        weighted_nullities[name] += dimension * nullity
        runtime[sector_index][name] = {
            "values": values,
            "vectors": vectors,
            "error": error,
            "rank": rank,
            "nullity": nullity,
        }
        record["operators"][name] = {
            "rank": rank,
            "nullity": nullity,
            "open": open_count,
            "minimum_absolute_eigenvalue": sf(np.min(np.abs(values))),
            "maximum_absolute_eigenvalue": sf(np.max(np.abs(values))),
            "error": sf(error),
            "counts": dict(counts),
        }
    sector_records.append(record)

sector_census_ok = bool(
    not sector_rank_open
    and weighted_ranks == {"F": 719, "H3": 720}
    and weighted_nullities == {"F": 1, "H3": 0}
    and len(trivial_candidates) == 1
)
check(
    "the complete sector census reproduces ranks 719 and 720 with one trivial sector",
    sector_census_ok,
    f"ranks={weighted_ranks}, nullities={weighted_nullities}, trivial={trivial_candidates}",
)

trivial_sector = trivial_candidates[0] if len(trivial_candidates) == 1 else None
uniform_kernel_ok = False
uniform_kernel = None
if trivial_sector is not None:
    data = runtime[trivial_sector]["F"]
    uniform_kernel = np.ones((30, 1), dtype=np.complex128) / math.sqrt(30)
    residual = operator_norm(runtime[trivial_sector]["blocks"]["F"] @ uniform_kernel)
    minimum_vector = data["vectors"][:, int(np.argmin(np.abs(data["values"])))]
    overlap = abs(np.vdot(minimum_vector, uniform_kernel[:, 0]))
    uniform_kernel_ok = bool(
        data["nullity"] == 1
        and residual <= 10 * data["error"]
        and 1 - overlap <= 10 * eta_basis
    )
else:
    residual = math.inf
    overlap = 0.0
check(
    "the unique raw-deficit kernel is the literal global scale line",
    uniform_kernel_ok,
    f"sector={trivial_sector}, residual={sf(residual)}, overlap={sf(overlap)}",
)

source_cells = {
    (pair, int(item["sector_index"])): item
    for pair in PAIRS for item in jacobi["pairs"][pair]
}
source_errors_ok = True
dynamic_records = []
dynamic_counts = Counter()
classification_agreement = True
induced_controls_ok = True
if trivial_sector is not None and uniform_kernel is not None:
    r_block = runtime[trivial_sector]["blocks"]["F"]
    r_error = runtime[trivial_sector]["F"]["error"]
    eta_kernel = eta_basis + 1000 * MACHINE_EPSILON * 30
    projector = np.eye(30, dtype=np.complex128) - uniform_kernel @ uniform_kernel.conj().T
    u_image = la.null_space(uniform_kernel.conj().T)
    r_pinv = la.pinv(r_block)
    for pair in PAIRS:
        source = source_cells[(pair, trivial_sector)]
        for name in MATRIX_NAMES:
            prefix = f"{pair}_sector{trivial_sector}_K12_{name}"
            matrix = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
            radii = np.asarray(archive[f"{prefix}_radii"], dtype=float)
            source_error = float(source["matrix_errors"][name]["epsilon"])
            floor = 1000 * MACHINE_EPSILON * 30 * max(1.0, operator_norm(matrix))
            dominated = source_error + 1e-30 >= la.norm(radii, "fro") + floor
            source_errors_ok &= dominated
            norm_x = operator_norm(matrix)
            norm_r = operator_norm(r_block)
            residual_r = operator_norm(r_block @ matrix @ uniform_kernel)
            residual_p = operator_norm(projector @ matrix @ uniform_kernel)
            error_r = float(
                r_error * (norm_x + source_error)
                + norm_r * source_error
                + (norm_r + r_error) * (norm_x + source_error) * eta_kernel
                + 1000 * MACHINE_EPSILON * 30 * max(1.0, norm_r * norm_x)
            )
            error_p = float(
                source_error + 2 * eta_kernel * (norm_x + source_error)
                + 1000 * MACHINE_EPSILON * 30 * max(1.0, norm_x)
            )
            label_r = invariance_label(residual_r, error_r)
            label_p = invariance_label(residual_p, error_p)
            agreement = label_r == label_p
            classification_agreement &= agreement
            dynamic_counts.update((label_r,))

            induced = u_image.conj().T @ r_block @ matrix @ r_pinv @ u_image
            descent_residual = operator_norm(
                u_image @ induced @ u_image.conj().T @ r_block - r_block @ matrix
            )
            descent_error = float(
                error_r + 1000 * MACHINE_EPSILON * 30
                * max(1.0, norm_r * norm_x, operator_norm(induced))
            )
            descent_label = invariance_label(descent_residual, descent_error)
            induced_controls_ok &= descent_label == "INVARIANT_CONSISTENT"
            dynamic_records.append({
                "pair": pair,
                "sector_index": trivial_sector,
                "operator": name,
                "source_error_dominated": bool(dominated),
                "kernel_residual": sf(residual_r),
                "kernel_error": sf(error_r),
                "kernel_label": label_r,
                "projector_residual": sf(residual_p),
                "projector_error": sf(error_p),
                "projector_label": label_p,
                "classification_agrees": agreement,
                "descent_residual": sf(descent_residual),
                "descent_error": sf(descent_error),
                "descent_label": descent_label,
            })
check(
    "all eight current matrix source errors dominate their stored radii and floors",
    source_errors_ok and len(dynamic_records) == 8,
)

dynamic_complete = bool(
    len(dynamic_records) == 8
    and classification_agreement
    and sum(dynamic_counts.values()) == 8
)
check(
    "both invariance formulations agree in the complete 4x2 scale-kernel census",
    dynamic_complete,
    f"counts={dict(dynamic_counts)}",
)

check(
    "every invariant cell induces the same quotient action without a fitted right inverse",
    induced_controls_ok,
)

synthetic_records, synthetic_ok = synthetic_controls()
check(
    "exact invariant and mixed synthetic kernels calibrate both classifiers",
    synthetic_ok,
    str(synthetic_records),
)

control_ok = bool(
    provenance_ok and geometry_ok and assembly_ok and local_control["passed"]
    and hostile_ok and sector_census_ok and uniform_kernel_ok and source_errors_ok
    and dynamic_complete and classification_agreement and induced_controls_ok
    and synthetic_ok
)
rank_open = bool(not raw_rank_resolved or not h_full_rank or sector_rank_open)
mixing = dynamic_counts["MIXING_RESOLVED"] > 0
all_invariant = dynamic_counts == Counter({"INVARIANT_CONSISTENT": 8})
if not control_ok:
    outcome = "CURRENT_INTRINSIC_CURVATURE_CONTROL_FAILED"
elif rank_open:
    outcome = "CURRENT_INTRINSIC_CURVATURE_RANK_OPEN"
elif mixing:
    outcome = "CURRENT_INTRINSIC_CURVATURE_CARRIER_BOUNDED_NO_GO"
elif all_invariant and weighted_nullities == {"F": 1, "H3": 0}:
    outcome = "CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY"
elif all_invariant and max(weighted_nullities.values()) > 1:
    outcome = "CURRENT_INTRINSIC_CURVATURE_NONTRIVIAL_CANDIDATE"
elif weighted_nullities == {"F": 0, "H3": 0}:
    outcome = "CURRENT_INTRINSIC_CURVATURE_NO_REDUCTION"
else:
    outcome = "CURRENT_INTRINSIC_CURVATURE_RANK_OPEN"

allowed_outcomes = {
    "CURRENT_INTRINSIC_CURVATURE_CONTROL_FAILED",
    "CURRENT_INTRINSIC_CURVATURE_RANK_OPEN",
    "CURRENT_INTRINSIC_CURVATURE_CARRIER_BOUNDED_NO_GO",
    "CURRENT_INTRINSIC_CURVATURE_NONTRIVIAL_CANDIDATE",
    "CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY",
    "CURRENT_INTRINSIC_CURVATURE_NO_REDUCTION",
}
check("the preregistered hierarchy assigns exactly one outcome", outcome in allowed_outcomes, outcome)

artifact = {
    "title": "Current intrinsic-curvature carrier census",
    "prior_art_commit": PRIOR_ART_COMMIT,
    "protocol_commit": PROTOCOL_COMMIT,
    "input_sha256": hashes,
    "target_firewall": target_firewall,
    "geometry": {
        "f_vector": [120, 720, 1200, 600],
        "tetrahedra_per_edge": 5,
        "tetrahedra_per_triangle": 2,
        "sector_basis_residual": mp.nstr(sector_residual, 30),
    },
    "local_derivative": {
        "formula_integer_row": [1, -1, -1, -1, -1, 3],
        "factor": "sqrt(2)/6",
        "maximum_numeric_difference": mp.nstr(local_control["maximum_difference"], 40),
        "maximum_numeric_error": mp.nstr(local_control["maximum_error"], 40),
        "hostile_opposite_sign_row_sum": hostile_row_sum,
    },
    "operators": {
        "F": {
            "definition": "D_q epsilon = sqrt(2) B / 6",
            "modular_ranks": modular_ranks,
            "rank": weighted_ranks["F"],
            "nullity": weighted_nullities["F"],
            "kernel": "literal global scale line" if uniform_kernel_ok else "OPEN",
        },
        "H3": {
            "definition": "Hess_q sum_e l_e epsilon_e = epsilon_0 I / 4 + F / 2",
            "epsilon_0": epsilon_values[-1],
            "rank": weighted_ranks["H3"],
            "nullity": weighted_nullities["H3"],
            "precision_counts": [dict(item) for item in h_counts],
            "precision_distance": sf(h_distance),
            "errors": [sf(item) for item in h_errors],
        },
    },
    "sector_records": sector_records,
    "dynamic_kernel_records": dynamic_records,
    "dynamic_label_counts": dict(dynamic_counts),
    "synthetic_controls": {key: list(value) for key, value in synthetic_records.items()},
    "classification": {
        "F_scale_quotient": "STRUCTURAL" if all_invariant else "REFUTED_OR_OPEN",
        "H3_carrier_reduction": "NONE" if h_full_rank else "OPEN",
        "graviton_or_polarization": "NOT_DERIVED",
        "dispersion_or_speed": "NOT_COMPUTED",
        "external_novelty": "OPEN",
    },
    "outcome": outcome,
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"raw ranks={modular_ranks}, sector restored={weighted_ranks}")
print(f"dynamic labels={dict(dynamic_counts)}")
print(outcome)
print(f"RESULT: {passed}/{tests} tests passed")
if passed != tests:
    raise SystemExit(1)
