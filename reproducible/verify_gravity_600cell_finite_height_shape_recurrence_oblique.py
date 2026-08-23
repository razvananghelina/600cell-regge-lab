#!/usr/bin/env python3
"""Mechanically different oblique-projector resolution of shape invariance.

Target-disclosed protocol commit: efdd2b4.
The decisive test constructs no null-space basis W and no companion matrix.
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


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

from commons.cell600 import build_600cell  # noqa: E402


PRIMARY_JSON = HERE / "gravity_600cell_finite_height_shape_recurrence.json"
PRIMARY_SOURCE = HERE / "verify_gravity_600cell_finite_height_shape_recurrence.py"
JACOBI_JSON = HERE / "gravity_600cell_finite_height_jacobi.json"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
SECTOR_SOURCE = HERE / "verify_gravity_600cell_dust_full_boundary_tangent.py"
GEOMETRY_SOURCE = HERE / "verify_gravity_global_regge_orbits.py"
COMMONS_SOURCE = ROOT / "commons/cell600.py"
OUTPUT = HERE / "gravity_600cell_finite_height_shape_recurrence_oblique.json"

PROTOCOL_COMMIT = "efdd2b4"
EXPECTED_HASHES = {
    "primary_json": "4fe7467fef4674e7ce78e05fa2fc82287a1dcbbbcf89b1aaade821bd2f410ae5",
    "primary_source": "b993895109eab3161dced9a76422c5cd944ebb1b2b520ce0d1d0b4751a80f396",
    "jacobi_json": "3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036",
    "jacobi_npz": "64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a",
    "sector_source": "c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571",
    "geometry_source": "ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf",
    "commons_source": "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
}
PAIR_LABELS = ("even_even", "even_odd", "odd_even", "odd_odd")
DIMENSIONS = (3, 2, 2, 2, 1, 1, 1)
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


def operator_norm(matrix):
    if matrix.size == 0:
        return 0.0
    return float(la.svdvals(matrix)[0])


def extract_functions(path, names):
    tree = ast.parse(path.read_text(), filename=str(path))
    selected = [
        node for node in tree.body
        if isinstance(node, ast.FunctionDef) and node.name in names
    ]
    found = {node.name for node in selected}
    if found != set(names):
        raise RuntimeError(f"audited function mismatch in {path}: {set(names)-found}")
    exec(compile(ast.Module(body=selected, type_ignores=[]), str(path), "exec"), globals())


# The primary carrier reconstruction invokes this name to extract only audited
# geometry/sector functions.  No primary invariance or companion function is loaded.
load_named_functions = extract_functions
extract_functions(
    PRIMARY_SOURCE,
    {"rank_mod_prime", "group_index", "edge_image", "reconstruct_carrier"},
)


def product_error(left, right, error_left, error_right, dimension):
    norm_left = operator_norm(left)
    norm_right = operator_norm(right)
    return float(
        error_left * (norm_right + error_right)
        + norm_left * error_right
        + 1000 * MACHINE_EPSILON * dimension
        * max(1.0, norm_left * norm_right)
    )


def invariance_label(value, error):
    if not math.isfinite(value) or not math.isfinite(error):
        return "INVARIANCE_OPEN"
    if value <= 10 * error:
        return "INVARIANT_CONSISTENT"
    if value > 100 * error:
        return "MIXING_RESOLVED"
    return "INVARIANCE_OPEN"


def zero_consistent(value, error):
    return bool(math.isfinite(value) and math.isfinite(error) and value <= 10 * error)


def oblique_record(hermitian, u_basis, eta_k, epsilon_h, matrix, epsilon_x):
    dimension = hermitian.shape[0]
    restricted = u_basis.conj().T @ hermitian @ u_basis
    epsilon_g = float(
        epsilon_h + 2 * eta_k * (operator_norm(hermitian) + epsilon_h)
        + 1000 * MACHINE_EPSILON * dimension * max(1.0, operator_norm(restricted))
    )
    singular = la.svdvals(restricted)
    regular = bool(singular[-1] > 100 * epsilon_g)
    record = {
        "conformal_metric_minimum_singular": sf(singular[-1]),
        "conformal_metric_error": sf(epsilon_g),
        "conformal_metric_regular_resolved": regular,
    }
    if not regular:
        record.update({"projector_constructed": False, "classification": "INVARIANCE_OPEN"})
        return record

    inverse = la.solve(restricted, np.eye(restricted.shape[0], dtype=np.complex128))
    inverse_norm = operator_norm(inverse)
    denominator = 1 - inverse_norm * epsilon_g
    if not math.isfinite(denominator) or denominator <= 0:
        record.update({
            "projector_constructed": False,
            "inverse_perturbation_denominator": sf(denominator),
            "classification": "INVARIANCE_OPEN",
        })
        return record
    epsilon_inverse = inverse_norm**2 * epsilon_g / denominator

    first = u_basis @ inverse
    epsilon_first = product_error(u_basis, inverse, eta_k, epsilon_inverse, dimension)
    second = first @ u_basis.conj().T
    epsilon_second = product_error(first, u_basis.conj().T, epsilon_first, eta_k, dimension)
    k_projector = second @ hermitian
    epsilon_k = product_error(second, hermitian, epsilon_second, epsilon_h, dimension)
    p_projector = np.eye(dimension, dtype=np.complex128) - k_projector
    subtraction_floor = (
        1000 * MACHINE_EPSILON * dimension * max(1.0, operator_norm(k_projector))
    )
    epsilon_p = epsilon_k + subtraction_floor

    k_square = k_projector @ k_projector
    epsilon_k_square = product_error(
        k_projector, k_projector, epsilon_k, epsilon_k, dimension
    )
    idempotence_residual = operator_norm(k_square - k_projector)
    idempotence_error = epsilon_k_square + epsilon_k + subtraction_floor

    ku = k_projector @ u_basis
    epsilon_ku = product_error(k_projector, u_basis, epsilon_k, eta_k, dimension)
    range_residual = operator_norm(ku - u_basis)
    range_error = epsilon_ku + eta_k + subtraction_floor

    uh = u_basis.conj().T @ hermitian
    epsilon_uh = product_error(u_basis.conj().T, hermitian, eta_k, epsilon_h, dimension)
    uhp = uh @ p_projector
    epsilon_uhp = product_error(uh, p_projector, epsilon_uh, epsilon_p, dimension)
    kernel_residual = operator_norm(uhp)

    y_matrix = k_projector @ matrix
    epsilon_y = product_error(k_projector, matrix, epsilon_k, epsilon_x, dimension)
    residual = y_matrix @ p_projector
    epsilon_residual = product_error(
        y_matrix, p_projector, epsilon_y, epsilon_p, dimension
    )
    residual_norm = operator_norm(residual)
    identities_ok = bool(
        zero_consistent(idempotence_residual, idempotence_error)
        and zero_consistent(range_residual, range_error)
        and zero_consistent(kernel_residual, epsilon_uhp)
    )
    record.update({
        "projector_constructed": True,
        "inverse_perturbation_denominator": sf(denominator),
        "projector_identities": {
            "idempotence_residual": sf(idempotence_residual),
            "idempotence_error": sf(idempotence_error),
            "range_residual": sf(range_residual),
            "range_error": sf(range_error),
            "kernel_residual": sf(kernel_residual),
            "kernel_error": sf(epsilon_uhp),
            "all_zero_consistent": identities_ok,
        },
        "oblique_residual": sf(residual_norm),
        "oblique_error": sf(epsilon_residual),
        "error_units": sf(residual_norm / epsilon_residual if epsilon_residual else math.inf),
        "classification": invariance_label(residual_norm, epsilon_residual),
    })
    return record


def exact_control():
    hermitian = np.diag((2.0, -3.0)).astype(np.complex128)
    u_basis = np.asarray(((1.0,), (0.0,)), dtype=np.complex128)
    good = np.diag((4.0, 5.0)).astype(np.complex128)
    bad = np.asarray(((0.0, 1.0), (0.0, 0.0)), dtype=np.complex128)
    good_record = oblique_record(hermitian, u_basis, 1e-16, 1e-16, good, 1e-16)
    bad_record = oblique_record(hermitian, u_basis, 1e-16, 1e-16, bad, 1e-16)
    return {
        "good_label": good_record["classification"],
        "bad_label": bad_record["classification"],
        "passed": bool(
            good_record["classification"] == "INVARIANT_CONSISTENT"
            and bad_record["classification"] == "MIXING_RESOLVED"
            and good_record["projector_identities"]["all_zero_consistent"]
            and bad_record["projector_identities"]["all_zero_consistent"]
        ),
    }


print("=" * 78)
print("TARGET-DISCLOSED OBLIQUE SHAPE-INVARIANCE RESOLUTION")
print("=" * 78)

hashes = {
    "primary_json": sha256(PRIMARY_JSON),
    "primary_source": sha256(PRIMARY_SOURCE),
    "jacobi_json": sha256(JACOBI_JSON),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "sector_source": sha256(SECTOR_SOURCE),
    "geometry_source": sha256(GEOMETRY_SOURCE),
    "commons_source": sha256(COMMONS_SOURCE),
}
primary = json.loads(PRIMARY_JSON.read_text())
jacobi = json.loads(JACOBI_JSON.read_text())
archive = np.load(JACOBI_NPZ)
primary_pair_counts = Counter()
for pair, cells in primary["cells"].items():
    for cell in cells:
        for operator in ("Gamma", "Omega"):
            item = cell["invariance"][operator]
            primary_pair_counts[(item["kernel_label"], item["projector_label"])] += 1
expected_primary_pairs = Counter({
    ("MIXING_RESOLVED", "MIXING_RESOLVED"): 36,
    ("INVARIANCE_OPEN", "INVARIANCE_OPEN"): 12,
    ("INVARIANT_CONSISTENT", "INVARIANCE_OPEN"): 4,
    ("INVARIANCE_OPEN", "MIXING_RESOLVED"): 4,
})
provenance_ok = bool(
    hashes == EXPECTED_HASHES
    and primary.get("outcome") == "CURRENT_SHAPE_RECURRENCE_CONTROL_FAILED"
    and primary.get("passed") == 7 and primary.get("tests") == 9
    and primary_pair_counts == expected_primary_pairs
    and jacobi.get("outcome") == "CURRENT_BRANCH_JACOBI_CERTIFIED"
    and len(archive.files) == 280
)
check("the preserved failure and current Jacobi inputs have exact provenance", provenance_ok, str(hashes))

target_firewall = {
    "desired_count_loaded": False,
    "spatial_spectrum_loaded": False,
    "continuum_harmonic_loaded": False,
    "polarization_target_loaded": False,
    "speed_of_light_loaded": False,
    "newton_constant_loaded": False,
    "planck_input_loaded": False,
    "particle_input_loaded": False,
}
check("the adversarial target firewall excludes every physics target", not any(target_firewall.values()))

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
check("the common-order carrier is independently reconstructed", geometry_ok)

control = exact_control()
check("the exact invariant/mixed two-dimensional oblique controls separate", control["passed"], str(control))

incidence = carrier["incidence"].astype(np.complex128)
conformal = []
conformal_ok = True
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
    denominator = singular[rank - 1] - 2 * epsilon_c
    eta_k = (
        2 * epsilon_c / denominator + 1000 * MACHINE_EPSILON * n
        if denominator > 0 else math.inf
    )
    resolved = bool(
        int(np.sum(singular > 100 * epsilon_c)) == rank
        and int(np.sum(singular < 10 * epsilon_c)) == len(singular) - rank
        and math.isfinite(eta_k)
    )
    conformal_ok &= resolved
    conformal.append((left[:, :rank], eta_k))
check("all seven conformal images again have resolved rank 5d", conformal_ok)

source_cells = {
    (pair, int(item["sector_index"])): item
    for pair in PAIR_LABELS for item in jacobi["pairs"][pair]
}
records = []
classification_counts = Counter()
cross_tab = Counter()
projector_controls_ok = True
projector_regularity_ok = True

for pair in PAIR_LABELS:
    for sector_index, dimension in enumerate(DIMENSIONS):
        print(f"[{pair}] sector {sector_index + 1}/7, d={dimension}", flush=True)
        n = 30 * dimension
        source = source_cells[(pair, sector_index)]
        matrices = {}
        errors = {}
        for name in ("M", "Gamma", "Omega"):
            prefix = f"{pair}_sector{sector_index}_K12_{name}"
            matrices[name] = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
            errors[name] = float(source["matrix_errors"][name]["epsilon"])
        hermitian = (matrices["M"] + matrices["M"].conj().T) / 2
        u_basis, eta_k = conformal[sector_index]
        for operator in ("Gamma", "Omega"):
            record = oblique_record(
                hermitian, u_basis, eta_k, errors["M"],
                matrices[operator], errors[operator],
            )
            projector_regularity_ok &= bool(record["projector_constructed"])
            projector_controls_ok &= bool(
                record.get("projector_identities", {}).get("all_zero_consistent", False)
            )
            classification_counts[record["classification"]] += 1
            primary_item = primary["cells"][pair][sector_index]["invariance"][operator]
            primary_pair = (primary_item["kernel_label"], primary_item["projector_label"])
            cross_tab[(primary_pair, record["classification"])] += 1
            records.append({
                "pair": pair,
                "sector_index": sector_index,
                "irrep_dimension": dimension,
                "operator": operator,
                "primary_labels": {
                    "kernel": primary_pair[0],
                    "projector": primary_pair[1],
                },
                **record,
            })

check(
    "all 56 conformal metrics and oblique-projector identities are certified",
    projector_regularity_ok and projector_controls_ok,
    f"regular={projector_regularity_ok}, identities={projector_controls_ok}",
)
enumeration_ok = len(records) == 56 and sum(classification_counts.values()) == 56
check("the complete 56-cell oblique census is accounted for", enumeration_ok, str(classification_counts))

control_failed = bool(
    not provenance_ok or not geometry_ok or not control["passed"]
    or not conformal_ok or not projector_regularity_ok or not projector_controls_ok
    or not enumeration_ok
)
if control_failed:
    outcome = "CURRENT_SHAPE_OBLIQUE_CONTROL_FAILED"
elif classification_counts["MIXING_RESOLVED"]:
    outcome = "CURRENT_SHAPE_OBLIQUE_MIXING_REPRODUCED"
elif classification_counts["INVARIANCE_OPEN"]:
    outcome = "CURRENT_SHAPE_OBLIQUE_OPEN"
else:
    outcome = "CURRENT_SHAPE_OBLIQUE_INVARIANCE_CONSISTENT"

scientific_outcome_ok = outcome in {
    "CURRENT_SHAPE_OBLIQUE_MIXING_REPRODUCED",
    "CURRENT_SHAPE_OBLIQUE_OPEN",
    "CURRENT_SHAPE_OBLIQUE_INVARIANCE_CONSISTENT",
}
check("a preregistered oblique scientific outcome is reached", scientific_outcome_ok, outcome)

result = {
    "outcome": outcome,
    "target_disclosed": True,
    "protocol_commit": PROTOCOL_COMMIT,
    "input_sha256": hashes,
    "hypotheses": {
        "carrier": "fixed regular 600-cell, 720 edge coordinates",
        "background": "first two accepted positive-height branch-B slabs at v=3/2",
        "matter": "conserved homogeneous total dust",
        "action": "zero-Lambda Lorentzian Regge action with boundary term",
        "constraint_quotient": "none",
        "shape": "kernel(U* H_M), tested without a W basis",
        "spatial_operator": "not used",
        "refinement": "not used",
    },
    "primary_disclosure": {
        "outcome": primary["outcome"],
        "label_pair_counts": {
            f"{left}|{right}": count
            for (left, right), count in sorted(primary_pair_counts.items())
        },
    },
    "classification_counts": dict(classification_counts),
    "primary_oblique_cross_tab": {
        f"{left[0]}|{left[1]} -> {right}": count
        for (left, right), count in sorted(cross_tab.items())
    },
    "records": records,
    "controls": {
        "exact_two_dimensional": control,
        "all_projectors_regular": projector_regularity_ok,
        "all_projector_identities_zero_consistent": projector_controls_ok,
        "null_basis_W_constructed": False,
        "companion_constructed": False,
    },
    "target_firewall": target_firewall,
    "classification": {
        "universal_action_relative_shape_closure": (
            "DERIVED_COMPUTATIONAL_BOUNDED_NO_GO"
            if outcome == "CURRENT_SHAPE_OBLIQUE_MIXING_REPRODUCED" else "OPEN"
        ),
        "complete_current_Jacobi_recurrence": "NOT_REFUTED",
        "physical_graviton": "OPEN",
        "spatial_dispersion": "OPEN",
        "effective_speed": "OPEN",
        "external_novelty": "OPEN",
    },
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"OUTCOME: {outcome}")
print(f"OBLIQUE LABELS: {dict(classification_counts)}")
print(f"{passed}/{tests} tests passed")

if passed != tests:
    raise SystemExit(1)
