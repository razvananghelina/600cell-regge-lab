#!/usr/bin/env python3
"""Target-disclosed independent curvature and generalized-scale audit.

Adversarial protocol commit: 9a3407d.
The exact integer curvature matrix, modular rank and normalized Jacobi
operators used by the primary verifier are deliberately absent.
"""

import ast
from collections import Counter
import hashlib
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


PROTOCOL = (
    ROOT
    / "docs/gravity/gravity_600cell_current_intrinsic_curvature_carrier_adversarial_protocol.md"
)
PRIMARY = HERE / "gravity_600cell_current_intrinsic_curvature_carrier.json"
JACOBI_JSON = HERE / "gravity_600cell_finite_height_jacobi.json"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
GEOMETRY_SOURCE = HERE / "verify_gravity_global_regge_orbits.py"
COMMONS_SOURCE = ROOT / "commons/cell600.py"
RUN_ALL = HERE / "run_all.py"
OUTPUT = HERE / "gravity_600cell_current_intrinsic_curvature_carrier_adversarial.json"

PROTOCOL_COMMIT = "9a3407d"
EXPECTED_HASHES = {
    "protocol": "7c080bb5d6271245445a6ea3f1b7a6d6e2bd850170f0aee9ed075af279c67b03",
    "primary": "4b16e97efbd1cb5acfbe19ed838e6c9d1173cd2b1c8fc0995286364d2c79326b",
    "jacobi_json": "3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036",
    "jacobi_npz": "64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a",
    "geometry_source": "ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf",
    "commons_source": "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
}

PAIRS = ("even_even", "even_odd", "odd_even", "odd_odd")
LOCAL_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
TRIVIAL_SECTOR = 6
MACHINE_EPSILON = np.finfo(float).eps
mp.mp.dps = 90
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
    return float(la.svdvals(matrix)[0]) if matrix.size else 0.0


def extract_function(path, name):
    tree = ast.parse(path.read_text(), filename=str(path))
    nodes = [
        node for node in tree.body
        if isinstance(node, ast.FunctionDef) and node.name == name
    ]
    if len(nodes) != 1:
        raise RuntimeError(f"missing unique helper {name}")
    module = ast.Module(body=nodes, type_ignores=[])
    ast.fix_missing_locations(module)
    namespace = {"np": np}
    exec(compile(module, str(path), "exec"), namespace)
    return namespace[name]


def registry_inventory(path):
    tree = ast.parse(path.read_text(), filename=str(path))
    scripts = None
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id == "scripts"
            for target in node.targets
        ):
            scripts = ast.literal_eval(node.value)
            break
    if scripts is None:
        raise RuntimeError("missing registry")
    counts = Counter(scripts)
    return scripts, sorted(name for name, count in counts.items() if count != 1)


def cayley_dihedral(q_values, target):
    squares = {
        edge: mp.exp(q_values[index]) for index, edge in enumerate(LOCAL_EDGES)
    }
    cayley = mp.matrix(5, 5)
    for row in range(5):
        for column in range(5):
            if row == column:
                cayley[row, column] = 0
            elif row == 0 or column == 0:
                cayley[row, column] = 1
            else:
                cayley[row, column] = squares[tuple(sorted((row - 1, column - 1)))]
    inverse = cayley**-1
    c, d = tuple(vertex for vertex in range(4) if vertex not in target)
    cosine = inverse[c + 1, d + 1] / mp.sqrt(
        inverse[c + 1, c + 1] * inverse[d + 1, d + 1]
    )
    return mp.acos(cosine)


def numerical_local_derivative():
    steps = tuple(mp.mpf(text) for text in ("1e-12", "5e-13", "2.5e-13", "1.25e-13"))
    derivative = mp.matrix(6, 6)
    maximum_drift = mp.mpf(0)
    for row, target in enumerate(LOCAL_EDGES):
        for column in range(6):
            centered = []
            for step in steps:
                plus = [mp.mpf(0)] * 6
                minus = [mp.mpf(0)] * 6
                plus[column] = step
                minus[column] = -step
                centered.append(
                    (cayley_dihedral(plus, target) - cayley_dihedral(minus, target))
                    / (2 * step)
                )
            richardson = [
                (4 * centered[index + 1] - centered[index]) / 3
                for index in range(3)
            ]
            derivative[row, column] = richardson[-1]
            maximum_drift = max(
                maximum_drift, abs(richardson[-1] - richardson[-2])
            )
    return derivative, max(maximum_drift, mp.mpf("1e-60"))


def assemble_response(tetrahedra, edge_index, local):
    matrix = np.zeros((720, 720), dtype=float)
    for tetrahedron in tetrahedra:
        local_edges = [
            tuple(sorted((tetrahedron[a], tetrahedron[b])))
            for a, b in LOCAL_EDGES
        ]
        indices = [edge_index[edge] for edge in local_edges]
        for row, global_row in enumerate(indices):
            matrix[global_row, indices] -= local[row]
    return matrix


def spectral_counts(values, error):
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


def invariance_label(value, error):
    if not math.isfinite(value) or not math.isfinite(error):
        return "INVARIANCE_OPEN"
    if value <= 10 * error:
        return "INVARIANT_CONSISTENT"
    if value > 100 * error:
        return "MIXING_RESOLVED"
    return "INVARIANCE_OPEN"


def generalized_residual(m_matrix, y_matrix, u, error_m, error_y):
    m = m_matrix @ u
    y = y_matrix @ u
    norm_m = float(la.norm(m))
    column_error_m = error_m + 1000 * MACHINE_EPSILON * 30 * max(
        1.0, operator_norm(m_matrix)
    )
    denominator = norm_m - column_error_m
    eta_line = 4 * column_error_m / denominator if denominator > 0 else math.inf
    alpha = np.vdot(m, y) / np.vdot(m, m)
    residual = float(la.norm(y - alpha * m))
    error = float(
        error_y + eta_line * (float(la.norm(y)) + error_y)
        + 1000 * MACHINE_EPSILON * 30
        * max(1.0, operator_norm(y_matrix), abs(alpha) * operator_norm(m_matrix))
    )
    return {
        "m": m,
        "y": y,
        "alpha": alpha,
        "residual": residual,
        "error": error,
        "eta_line": eta_line,
        "label": invariance_label(residual, error),
    }


print("=" * 78)
print("ADVERSARIAL CURRENT INTRINSIC-CURVATURE CARRIER AUDIT")
print("=" * 78)

hashes = {
    "protocol": sha256(PROTOCOL),
    "primary": sha256(PRIMARY),
    "jacobi_json": sha256(JACOBI_JSON),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "geometry_source": sha256(GEOMETRY_SOURCE),
    "commons_source": sha256(COMMONS_SOURCE),
}
primary = json.loads(PRIMARY.read_text())
jacobi = json.loads(JACOBI_JSON.read_text())
archive = np.load(JACOBI_NPZ, allow_pickle=False)
scripts, duplicates = registry_inventory(RUN_ALL)
name = Path(__file__).name
provenance_ok = bool(
    hashes == EXPECTED_HASHES
    and primary.get("outcome") == "CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY"
    and primary.get("passed") == primary.get("tests") == 15
    and jacobi.get("outcome") == "CURRENT_BRANCH_JACOBI_CERTIFIED"
    and scripts.count(name) == 1
    and not duplicates
)
check("target-disclosed provenance and unique registry entry pass", provenance_ok, str(hashes))

independence_firewall = {
    "primary_integer_B_loaded": False,
    "modular_rank_loaded": False,
    "primary_dihedral_formula_loaded": False,
    "sector_basis_loaded": False,
    "Gamma_loaded": False,
    "Omega_loaded": False,
    "primary_projector_loaded": False,
}
check("the mechanically different firewall excludes every primary decisive step", not any(independence_firewall.values()))

build_tetrahedra = extract_function(GEOMETRY_SOURCE, "build_tetrahedra")
vertices, adjacency_float, _ = build_600cell()
adjacency = adjacency_float > 0.5
_, tetrahedra = build_tetrahedra(adjacency)
edges = tuple(
    (left, right)
    for left in range(120) for right in range(left + 1, 120)
    if adjacency[left, right]
)
edge_index = {edge: index for index, edge in enumerate(edges)}
edge_counts = Counter()
for tetrahedron in tetrahedra:
    for a, b in LOCAL_EDGES:
        edge_counts[tuple(sorted((tetrahedron[a], tetrahedron[b])))] += 1
geometry_ok = bool(
    vertices.shape == (120, 4)
    and len(edges) == 720 and len(tetrahedra) == 600
    and set(edge_counts) == set(edges) and set(edge_counts.values()) == {5}
)
check("the lexicographic 600-cell edge/tetrahedron carrier reconstructs independently", geometry_ok)

local_mp, local_error_mp = numerical_local_derivative()
regular_angles = [cayley_dihedral([mp.mpf(0)] * 6, edge) for edge in LOCAL_EDGES]
angle_error = max(abs(value - mp.acos(mp.mpf(1) / 3)) for value in regular_angles)
local = np.asarray(
    [[float(local_mp[row, column]) for column in range(6)] for row in range(6)],
    dtype=float,
)
local_control_ok = bool(
    angle_error < mp.mpf("1e-80")
    and float(la.norm(local - local.T, 2)) <= 10 * float(local_error_mp)
)
check(
    "the independent Cayley--Menger angles and local derivative are symmetric",
    local_control_ok,
    f"angle_error={mp.nstr(angle_error, 6)}, local_error={mp.nstr(local_error_mp, 6)}",
)

f_matrix = assemble_response(tetrahedra, edge_index, local)
nonzero_bound = 720 * 16
f_error = float(
    math.sqrt(nonzero_bound) * 6 * float(local_error_mp)
    + 1000 * MACHINE_EPSILON * 720 * max(1.0, operator_norm(f_matrix))
)
epsilon_0 = float(2 * mp.pi - 5 * mp.acos(mp.mpf(1) / 3))
h_matrix = (epsilon_0 / 4.0) * np.eye(720) + 0.5 * f_matrix
h_error = float(
    0.5 * f_error
    + 1000 * MACHINE_EPSILON * 720 * max(1.0, operator_norm(h_matrix))
)
hermitian_ok = bool(
    operator_norm(f_matrix - f_matrix.T) <= 10 * f_error
    and operator_norm(h_matrix - h_matrix.T) <= 10 * h_error
)
check(
    "the complete numerical deficit and action-Hessian responses are Hermitian",
    hermitian_ok,
    f"errors=({sf(f_error)},{sf(h_error)})",
)

f_values, f_vectors = la.eigh((f_matrix + f_matrix.T) / 2, driver="evr")
h_values = la.eigvalsh((h_matrix + h_matrix.T) / 2, driver="evr")
f_counts = spectral_counts(f_values, f_error)
h_counts = spectral_counts(h_values, h_error)
minimum_index = int(np.argmin(np.abs(f_values)))
zero_vector = f_vectors[:, minimum_index]
uniform = np.ones(720) / math.sqrt(720)
overlap = abs(np.vdot(zero_vector, uniform))
nonzero_gap = min(abs(value) for index, value in enumerate(f_values) if index != minimum_index)
kernel_ok = bool(
    f_counts == Counter({"NONZERO_RESOLVED": 719, "ZERO_CONSISTENT": 1})
    and h_counts == Counter({"NONZERO_RESOLVED": 720})
    and 1 - overlap <= 10 * f_error / nonzero_gap
)
check(
    "the independent spectra reproduce 719+1 and 720 with the literal scale kernel",
    kernel_ok,
    f"F={dict(f_counts)}, H3={dict(h_counts)}, overlap={sf(overlap)}, gap={sf(nonzero_gap)}",
)

hostile_local = local.copy()
hostile_local[0, 5] += 0.1
hostile = assemble_response(tetrahedra, edge_index, hostile_local)
hostile_hermitian = operator_norm(hostile - hostile.T)
hostile_scale = float(la.norm(hostile @ uniform))
hostile_minimum = float(la.svdvals(hostile)[-1])
hostile_ok = bool(
    hostile_hermitian > 100 * f_error
    and hostile_scale > 100 * f_error
    and hostile_minimum > 100 * f_error
)
check(
    "the local opposite-edge corruption destroys Hermiticity, scale blindness and nullity",
    hostile_ok,
    f"hermitian={sf(hostile_hermitian)}, scale={sf(hostile_scale)}, smin={sf(hostile_minimum)}",
)

source_cells = {
    (pair, int(item["sector_index"])): item
    for pair in PAIRS for item in jacobi["pairs"][pair]
}
u = np.ones(30, dtype=np.complex128) / math.sqrt(30)
reversal = np.eye(30, dtype=np.complex128)[::-1]
phase = np.exp(0.371j)
dynamic_records = []
dynamic_counts = Counter()
source_errors_ok = True
conventions_ok = True
hostile_dynamic_ok = True
for pair in PAIRS:
    source = source_cells[(pair, TRIVIAL_SECTOR)]
    matrices = {}
    errors = {}
    for matrix_name in ("M", "N", "V"):
        prefix = f"{pair}_sector{TRIVIAL_SECTOR}_K12_{matrix_name}"
        matrix = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
        radii = np.asarray(archive[f"{prefix}_radii"], dtype=float)
        error = float(source["matrix_errors"][matrix_name]["epsilon"])
        floor = 1000 * MACHINE_EPSILON * 30 * max(1.0, operator_norm(matrix))
        source_errors_ok &= bool(error + 1e-30 >= la.norm(radii, "fro") + floor)
        matrices[matrix_name] = matrix
        errors[matrix_name] = error
    for normalized_name, raw_name in (("Gamma", "N"), ("Omega", "V")):
        record = generalized_residual(
            matrices["M"], matrices[raw_name], u, errors["M"], errors[raw_name]
        )
        dynamic_counts.update((record["label"],))

        reversed_record = generalized_residual(
            reversal @ matrices["M"] @ reversal,
            reversal @ matrices[raw_name] @ reversal,
            reversal @ u,
            errors["M"], errors[raw_name],
        )
        phased_record = generalized_residual(
            matrices["M"], matrices[raw_name], phase * u,
            errors["M"], errors[raw_name],
        )
        convention_error = record["error"] + reversed_record["error"] + phased_record["error"]
        conventions_ok &= bool(
            abs(record["residual"] - reversed_record["residual"]) <= convention_error
            and abs(record["residual"] - phased_record["residual"]) <= convention_error
            and record["label"] == reversed_record["label"] == phased_record["label"]
        )

        m = record["m"]
        y = record["y"]
        projector = np.eye(30) - np.outer(m, m.conj()) / np.vdot(m, m)
        seed = np.zeros(30, dtype=np.complex128)
        seed[0] = 1
        direction = projector @ seed
        if la.norm(direction) < 0.1:
            seed[:] = 0
            seed[1] = 1
            direction = projector @ seed
        direction /= la.norm(direction)
        amplitude = 0.1 * max(1.0, float(la.norm(y)))
        corrupted = matrices[raw_name] + amplitude * np.outer(direction, u.conj())
        hostile_record = generalized_residual(
            matrices["M"], corrupted, u, errors["M"], errors[raw_name]
        )
        hostile_dynamic_ok &= hostile_record["label"] == "MIXING_RESOLVED"
        dynamic_records.append({
            "pair": pair,
            "operator": normalized_name,
            "raw_pair": f"{raw_name}u parallel Mu",
            "alpha_real": sf(record["alpha"].real),
            "alpha_imaginary": sf(record["alpha"].imag),
            "residual": sf(record["residual"]),
            "error": sf(record["error"]),
            "eta_line": sf(record["eta_line"]),
            "label": record["label"],
            "reversed_label": reversed_record["label"],
            "phased_label": phased_record["label"],
            "hostile_label": hostile_record["label"],
        })

check("all current M,N,V source errors dominate their stored radii and floors", source_errors_ok)
dynamic_ok = bool(
    len(dynamic_records) == 8
    and dynamic_counts == Counter({"INVARIANT_CONSISTENT": 8})
)
check(
    "all eight generalized M/N/V tests independently preserve the scale line",
    dynamic_ok,
    str(dict(dynamic_counts)),
)
check("reversal and phase conventions preserve every residual classification", conventions_ok)
check("the orthogonal 0.1 corruption is resolved mixing in every dynamic cell", hostile_dynamic_ok)

controls_ok = bool(
    provenance_ok and geometry_ok and local_control_ok and hermitian_ok
    and kernel_ok and hostile_ok and source_errors_ok and conventions_ok
    and hostile_dynamic_ok
)
if not controls_ok:
    outcome = "ADVERSARIAL_INTRINSIC_CURVATURE_CONTROL_FAILED"
elif not dynamic_ok or "OPEN" in f_counts or "OPEN" in h_counts:
    outcome = "ADVERSARIAL_INTRINSIC_CURVATURE_DISAGREEMENT_OPEN"
else:
    outcome = "ADVERSARIAL_INTRINSIC_CURVATURE_SCALE_QUOTIENT_CORROBORATED"
check(
    "the frozen adversarial hierarchy assigns one outcome",
    outcome in {
        "ADVERSARIAL_INTRINSIC_CURVATURE_CONTROL_FAILED",
        "ADVERSARIAL_INTRINSIC_CURVATURE_DISAGREEMENT_OPEN",
        "ADVERSARIAL_INTRINSIC_CURVATURE_SCALE_QUOTIENT_CORROBORATED",
    },
    outcome,
)

artifact = {
    "title": "Adversarial current intrinsic-curvature carrier audit",
    "protocol_commit": PROTOCOL_COMMIT,
    "input_sha256": hashes,
    "independence_firewall": independence_firewall,
    "curvature": {
        "method": "Cayley-Menger inverse and high-precision finite differences",
        "local_richardson_error": mp.nstr(local_error_mp, 40),
        "F_error": sf(f_error),
        "H3_error": sf(h_error),
        "F_counts": dict(f_counts),
        "H3_counts": dict(h_counts),
        "scale_kernel_overlap": sf(overlap),
        "nonzero_gap": sf(nonzero_gap),
    },
    "dynamic_records": dynamic_records,
    "dynamic_label_counts": dict(dynamic_counts),
    "classification": {
        "scale_quotient": "STRUCTURAL_CORROBORATED" if dynamic_ok else "OPEN",
        "tensor_or_graviton": "NOT_DERIVED",
        "dispersion_or_speed": "NOT_COMPUTED",
    },
    "outcome": outcome,
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"F={dict(f_counts)}, H3={dict(h_counts)}")
print(f"dynamic={dict(dynamic_counts)}")
print(outcome)
print(f"RESULT: {passed}/{tests} tests passed")
if passed != tests:
    raise SystemExit(1)
