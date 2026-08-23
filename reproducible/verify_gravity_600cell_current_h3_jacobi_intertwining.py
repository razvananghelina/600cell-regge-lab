#!/usr/bin/env python3
"""Target-free current intrinsic-H3/Jacobi intertwining census.

Prior-art commit: 19cb719.
Protocol commit: fbe6c62.
No recurrence eigenvalue, continuum harmonic, polarization or speed is loaded.
"""

from __future__ import annotations

import ast
from collections import Counter, defaultdict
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


PRIOR_ART = ROOT / "docs/gravity/gravity_600cell_current_h3_jacobi_intertwining_prior_art.md"
PROTOCOL = ROOT / "docs/gravity/gravity_600cell_current_h3_jacobi_intertwining_protocol.md"
CORRECTION_PROTOCOL = ROOT / "docs/gravity/gravity_600cell_current_h3_jacobi_affine_control_correction_protocol.md"
FAILURE_NOTE = ROOT / "docs/gravity/gravity_600cell_current_h3_jacobi_intertwining_first_run_failure.md"
CURVATURE_RESULT = ROOT / "docs/gravity/gravity_600cell_current_intrinsic_curvature_carrier_result.md"
CURVATURE_JSON = HERE / "gravity_600cell_current_intrinsic_curvature_carrier.json"
CURVATURE_SOURCE = HERE / "verify_gravity_600cell_current_intrinsic_curvature_carrier.py"
JACOBI_JSON = HERE / "gravity_600cell_finite_height_jacobi.json"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
JACOBI_SOURCE = HERE / "verify_gravity_600cell_finite_height_jacobi.py"
GEOMETRY_SOURCE = HERE / "verify_gravity_global_regge_orbits.py"
SECTOR_SOURCE = HERE / "verify_gravity_600cell_dust_full_boundary_tangent.py"
COMMONS_SOURCE = ROOT / "commons/cell600.py"
RUN_ALL = HERE / "run_all.py"
FAILED_OUTPUT = HERE / "gravity_600cell_current_h3_jacobi_intertwining.json"
OUTPUT = HERE / "gravity_600cell_current_h3_jacobi_intertwining_corrected.json"

PRIOR_ART_COMMIT = "19cb719"
PROTOCOL_COMMIT = "fbe6c62"
CORRECTION_PROTOCOL_COMMIT = "a547de8"
EXPECTED_HASHES = {
    "prior_art": "c9057458c1cf074c4c59df2d121dde883bb850e03ef0563ae840ea6379fbf116",
    "protocol": "837beb273fa745ff4dd3b804bb5afd78291e683d9f790e350c3c9a907aec437d",
    "correction_protocol": "2c18dbbb271e816d6c3c63fdd593bb3a44a7c27ea7082470146a5936e0c2c939",
    "failure_note": "f449db6fef800da9e089b636f22e2036ef38251e05b2d5e730568fd38fad411c",
    "failed_output": "c8026d3063d3dbf6b80389376aed98aaf237ec7b2131b6fa76df97dec4ca46be",
    "curvature_result": "aa9f4a28e5050983360fe614e0d296902fb5c1d42d7ca81b44742582808cd4b0",
    "curvature_json": "4b16e97efbd1cb5acfbe19ed838e6c9d1173cd2b1c8fc0995286364d2c79326b",
    "curvature_source": "cefe048d0aca8ae2538d85eb0b54f3dfa8ece1a722e467dea511d93beb5534c0",
    "jacobi_json": "3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036",
    "jacobi_npz": "64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a",
    "jacobi_source": "c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290",
    "geometry_source": "ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf",
    "sector_source": "c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571",
    "commons_source": "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
}

PAIRS = ("even_even", "even_odd", "odd_even", "odd_odd")
DIMENSIONS = (3, 2, 2, 2, 1, 1, 1)
OPERATORS = ("Gamma", "Omega")
LOCAL_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PRIMES = (101, 1000003)
MACHINE_EPSILON = np.finfo(float).eps
mp.mp.dps = 180
I = mp.mpc(0, 1)
tests = 0
passed = 0


def check(label: str, condition: object, detail: str = "") -> bool:
    global tests, passed
    tests += 1
    ok = bool(condition)
    passed += int(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}", flush=True)
    if detail:
        print(f"       {detail}", flush=True)
    return ok


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sf(value: float) -> str:
    value = float(value)
    if math.isnan(value):
        return "nan"
    if math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return f"{value:.17e}"


def operator_norm(matrix: np.ndarray) -> float:
    if matrix.size == 0:
        return 0.0
    return float(la.svdvals(matrix)[0])


def load_named_functions(path: Path, names: set[str]) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    selected = [
        node for node in tree.body
        if isinstance(node, ast.FunctionDef) and node.name in names
    ]
    found = {node.name for node in selected}
    if found != names:
        raise RuntimeError(f"audited helper mismatch in {path}: {names-found}")
    module = ast.Module(body=selected, type_ignores=[])
    ast.fix_missing_locations(module)
    exec(compile(module, str(path), "exec"), globals())


def registry_inventory(path: Path) -> tuple[list[str], list[str]]:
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


def helmert_basis(size: int) -> np.ndarray:
    basis = np.zeros((size, size - 1), dtype=np.complex128)
    for column in range(size - 1):
        denominator = math.sqrt((column + 1) * (column + 2))
        basis[: column + 1, column] = 1.0 / denominator
        basis[column + 1, column] = -(column + 1) / denominator
    return basis


def intertwining_label(residual: float, error: float) -> str:
    if residual <= 10.0 * error:
        return "COMMUTES_CONSISTENT"
    if residual > 100.0 * error:
        return "MIXING_RESOLVED"
    return "INTERTWINING_OPEN"


def commutator_data(
    b_midpoint: np.ndarray,
    b_error: float,
    x_midpoint: np.ndarray,
    x_error: float,
) -> dict[str, object]:
    size = b_midpoint.shape[0]
    norm_b = operator_norm(b_midpoint)
    norm_x = operator_norm(x_midpoint)
    b_bar_error = float(
        b_error + 1000 * MACHINE_EPSILON * size * max(1.0, norm_b)
    )
    x_bar_error = float(
        x_error + 1000 * MACHINE_EPSILON * size * max(1.0, norm_x)
    )
    commutator = b_midpoint @ x_midpoint - x_midpoint @ b_midpoint
    residual = operator_norm(commutator)
    error = float(
        2.0 * (
            norm_b * x_bar_error
            + norm_x * b_bar_error
            + b_bar_error * x_bar_error
        )
        + 2000 * MACHINE_EPSILON * size * max(1.0, norm_b * norm_x)
    )
    return {
        "commutator": commutator,
        "residual": residual,
        "error": error,
        "margin": residual / error if error > 0 else math.inf,
        "label": intertwining_label(residual, error),
        "b_error": b_bar_error,
        "x_error": x_bar_error,
        "norm_b": norm_b,
        "norm_x": norm_x,
    }


load_named_functions(
    CURVATURE_SOURCE,
    {
        "rank_mod_prime",
        "group_index",
        "edge_image",
        "reconstruct_carrier",
        "assemble_integer_curvature",
    },
)


print("=" * 78)
print("CURRENT 600-CELL INTRINSIC-H3 / JACOBI INTERTWINING GATE")
print("=" * 78)

hashes = {
    "prior_art": sha256(PRIOR_ART),
    "protocol": sha256(PROTOCOL),
    "correction_protocol": sha256(CORRECTION_PROTOCOL),
    "failure_note": sha256(FAILURE_NOTE),
    "failed_output": sha256(FAILED_OUTPUT),
    "curvature_result": sha256(CURVATURE_RESULT),
    "curvature_json": sha256(CURVATURE_JSON),
    "curvature_source": sha256(CURVATURE_SOURCE),
    "jacobi_json": sha256(JACOBI_JSON),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "jacobi_source": sha256(JACOBI_SOURCE),
    "geometry_source": sha256(GEOMETRY_SOURCE),
    "sector_source": sha256(SECTOR_SOURCE),
    "commons_source": sha256(COMMONS_SOURCE),
}
curvature = json.loads(CURVATURE_JSON.read_text())
jacobi = json.loads(JACOBI_JSON.read_text())
failed_report = json.loads(FAILED_OUTPUT.read_text())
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
    and curvature.get("outcome") == "CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY"
    and curvature.get("passed") == curvature.get("tests") == 15
    and jacobi.get("outcome") == "CURRENT_BRANCH_JACOBI_CERTIFIED"
    and jacobi.get("passed") == jacobi.get("tests") == 12
    and set(archive.files) == expected_keys
    and len(archive.files) == 280
    and scripts.count(verifier_name) == 1
    and not registry_duplicates
)
check("frozen provenance, inherited outcomes and unique registration pass", provenance_ok, str(hashes))

target_firewall = {
    "mandatory_cells": len(PAIRS) * len(DIMENSIONS) * len(OPERATORS),
    "recurrence_eigenvalue_loaded": False,
    "continuum_harmonic_loaded": False,
    "desired_degeneracy_loaded": False,
    "polarization_target_loaded": False,
    "fitted_graph_weight_loaded": False,
    "speed_or_planck_loaded": False,
    "particle_input_loaded": False,
}
firewall_ok = bool(
    target_firewall["mandatory_cells"] == 56
    and not any(
        value for key, value in target_firewall.items()
        if key != "mandatory_cells"
    )
)
check("the N=56 target firewall excludes spectra and physics targets", firewall_ok)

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
    "the complete 600-cell and seven common minimal sectors reconstruct",
    geometry_ok,
    f"f=(120,720,1200,600), basis_residual={mp.nstr(sector_residual, 6)}",
)

b_integer, b_direct, local_integer, row_patterns = assemble_integer_curvature(carrier)
modular_ranks = {str(prime): rank_mod_prime(b_integer, prime) for prime in PRIMES}
b_exact_ok = bool(
    np.array_equal(b_integer, b_direct)
    and np.array_equal(b_integer, b_integer.T)
    and np.all(b_integer @ np.ones(720, dtype=np.int64) == 0)
    and row_patterns == Counter({(1, 10, 5, 16): 720})
    and set(modular_ranks.values()) == {719}
)
check(
    "the exact integer curvature matrix, scale identity and rank 719 reproduce",
    b_exact_ok,
    f"ranks={modular_ranks}, rows={dict(row_patterns)}",
)

eta_basis = float(sector_residual) + 1000 * MACHINE_EPSILON * 720
norm_b_full = float(np.max(np.abs(la.eigvalsh(b_integer.astype(float)))))
sector_runtime: dict[int, dict[str, object]] = {}
trivial_candidates = []
weighted_rank = 0
weighted_nullity = 0
sector_open = False

for sector_index, sector in enumerate(carrier["sectors"]):
    dimension = int(sector["dimension"])
    group_basis = np.asarray([
        [complex(sector["basis"][row, column]) for column in range(dimension)]
        for row in range(24)
    ], dtype=np.complex128)
    edge_basis = np.kron(np.eye(30, dtype=np.complex128), group_basis)
    b_block = edge_basis.conj().T @ b_integer @ edge_basis
    size = 30 * dimension
    norm_b_block = operator_norm(b_block)
    b_error = float(
        1000 * MACHINE_EPSILON * size * max(1.0, norm_b_block)
        + 4 * eta_basis * max(1.0, norm_b_full)
    )
    values = la.eigvalsh((b_block + b_block.conj().T) / 2)
    nonzero = int(np.count_nonzero(np.abs(values) > 100 * b_error))
    zero = int(np.count_nonzero(np.abs(values) <= 10 * b_error))
    open_count = size - nonzero - zero
    sector_open |= open_count != 0
    weighted_rank += dimension * nonzero
    weighted_nullity += dimension * zero
    if dimension == 1:
        mean = np.mean(group_basis[:, 0])
        spread = float(np.max(np.abs(group_basis[:, 0] - mean)))
        if spread <= 10 * eta_basis:
            trivial_candidates.append(sector_index)
    sector_runtime[sector_index] = {
        "dimension": dimension,
        "group_basis": group_basis,
        "b_block": b_block,
        "b_error": b_error,
        "rank": nonzero,
        "nullity": zero,
        "open": open_count,
    }

trivial_sector = trivial_candidates[0] if len(trivial_candidates) == 1 else None
helmert = helmert_basis(30)
helmert_residual = max(
    operator_norm(helmert.conj().T @ helmert - np.eye(29)),
    operator_norm(helmert.conj().T @ np.ones((30, 1)) / math.sqrt(30)),
)
quotient_dimensions = []
restored_quotient_dimension = 0
for sector_index, runtime in sector_runtime.items():
    size = 30 * int(runtime["dimension"])
    quotient_size = size - 1 if sector_index == trivial_sector else size
    quotient_dimensions.append(quotient_size)
    restored_quotient_dimension += int(runtime["dimension"]) * quotient_size

quotient_ok = bool(
    not sector_open
    and weighted_rank == 719
    and weighted_nullity == 1
    and len(trivial_candidates) == 1
    and helmert_residual <= 1000 * MACHINE_EPSILON * 30
    and restored_quotient_dimension == 719
    and sorted(quotient_dimensions) == [29, 30, 30, 60, 60, 60, 90]
)
check(
    "the unique scale line is removed by the deterministic 719D Helmert quotient",
    quotient_ok,
    f"trivial={trivial_sector}, dims={quotient_dimensions}, "
    f"weighted=({weighted_rank},{weighted_nullity}), helmert={helmert_residual:.3e}",
)

source_cells = {
    (pair, int(item["sector_index"])): item
    for pair in PAIRS for item in jacobi["pairs"][pair]
}
records = []
source_errors_ok = True
algebra_identity_ok = True
affine_shift_ok = True
labels_by_sector_operator: dict[tuple[int, str], list[str]] = defaultdict(list)

for sector_index in range(7):
    runtime = sector_runtime[sector_index]
    size = 30 * int(runtime["dimension"])
    quotient_basis = helmert if sector_index == trivial_sector else np.eye(size, dtype=np.complex128)
    b_block = np.asarray(runtime["b_block"], dtype=np.complex128)
    b_bar = quotient_basis.conj().T @ b_block @ quotient_basis
    b_error = float(runtime["b_error"])
    quotient_size = b_bar.shape[0]
    epsilon0 = float(2 * mp.pi - 5 * mp.acos(mp.mpf(1) / 3))
    h_bar = epsilon0 / 4 * np.eye(quotient_size) + math.sqrt(2) / 12 * b_bar

    for pair in PAIRS:
        source = source_cells[(pair, sector_index)]
        for operator in OPERATORS:
            prefix = f"{pair}_sector{sector_index}_K12_{operator}"
            x_midpoint = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
            x_radii = np.asarray(archive[f"{prefix}_radii"], dtype=float)
            source_error = float(source["matrix_errors"][operator]["epsilon"])
            source_floor = float(
                1000 * MACHINE_EPSILON * size * max(1.0, operator_norm(x_midpoint))
            )
            dominated = bool(
                source_error + 1e-30 >= la.norm(x_radii, "fro") + source_floor
            )
            source_errors_ok &= dominated
            x_bar = quotient_basis.conj().T @ x_midpoint @ quotient_basis
            data = commutator_data(b_bar, b_error, x_bar, source_error)
            labels_by_sector_operator[(sector_index, operator)].append(str(data["label"]))

            h_commutator = h_bar @ x_bar - x_bar @ h_bar
            scaled_b_commutator = math.sqrt(2) / 12 * np.asarray(data["commutator"])
            identity_residual = operator_norm(h_commutator - scaled_b_commutator)
            identity_error = float(
                2000 * MACHINE_EPSILON * quotient_size
                * max(1.0, operator_norm(h_bar) * operator_norm(x_bar))
            )
            identity_pass = identity_residual <= identity_error
            algebra_identity_ok &= identity_pass

            shift_controls = {}
            for shift in (-3.0, 2.0, 11.0):
                shifted_b = b_bar + shift * np.eye(quotient_size)
                shifted_commutator = shifted_b @ x_bar - x_bar @ shifted_b
                shifted_residual = operator_norm(shifted_commutator)
                shifted_label = intertwining_label(
                    shifted_residual, float(data["error"])
                )
                midpoint_difference = operator_norm(
                    shifted_commutator - np.asarray(data["commutator"])
                )
                midpoint_floor = float(
                    4000 * MACHINE_EPSILON * quotient_size
                    * max(1.0, operator_norm(shifted_b) * operator_norm(x_bar))
                )
                shift_pass = bool(
                    midpoint_difference <= midpoint_floor
                    and shifted_label == data["label"]
                )
                affine_shift_ok &= shift_pass
                shift_controls[str(int(shift))] = {
                    "midpoint_difference": sf(midpoint_difference),
                    "midpoint_floor": sf(midpoint_floor),
                    "classification_error": sf(float(data["error"])),
                    "label": shifted_label,
                    "passed": shift_pass,
                }

            records.append({
                "pair": pair,
                "sector_index": sector_index,
                "irrep_dimension": int(runtime["dimension"]),
                "quotient_dimension": quotient_size,
                "operator": operator,
                "source_error_dominated": dominated,
                "residual": sf(float(data["residual"])),
                "error": sf(float(data["error"])),
                "margin": sf(float(data["margin"])),
                "label": data["label"],
                "h3_affine_identity_residual": sf(identity_residual),
                "h3_affine_identity_error": sf(identity_error),
                "h3_affine_identity_passed": identity_pass,
                "affine_shift_controls": shift_controls,
            })

check(
    "all 56 archived source errors dominate component radii and binary floors",
    source_errors_ok and len(records) == 56,
    f"records={len(records)}",
)

def frozen_cell_signature(record: dict[str, object]) -> tuple[str, int, str, str, str, str, str]:
    return (
        str(record["pair"]),
        int(record["sector_index"]),
        str(record["operator"]),
        str(record["residual"]),
        str(record["error"]),
        str(record["margin"]),
        str(record["label"]),
    )


failed_signatures = sorted(frozen_cell_signature(record) for record in failed_report["records"])
corrected_signatures = sorted(frozen_cell_signature(record) for record in records)
unshifted_reproduced = bool(
    failed_report.get("outcome") == "CURRENT_H3_JACOBI_INTERTWINING_CONTROL_FAILED"
    and failed_report.get("label_counts")
    == {"COMMUTES_CONSISTENT": 8, "INTERTWINING_OPEN": 24, "MIXING_RESOLVED": 24}
    and failed_signatures == corrected_signatures
)
check(
    "the correction reproduces all 56 failed-run scientific cells byte for byte",
    unshifted_reproduced,
)

synthetic_b = np.diag((0.0, 1.0)).astype(np.complex128)
synthetic_commuting = np.eye(2, dtype=np.complex128)
synthetic_mixing = np.asarray(((0.0, 1.0), (1.0, 0.0)), dtype=np.complex128)
synthetic_zero = commutator_data(synthetic_b, 1e-16, synthetic_commuting, 1e-16)
synthetic_nonzero = commutator_data(synthetic_b, 1e-16, synthetic_mixing, 1e-16)
synthetic_ok = bool(
    synthetic_zero["label"] == "COMMUTES_CONSISTENT"
    and synthetic_nonzero["label"] == "MIXING_RESOLVED"
)
check(
    "the frozen two-by-two controls calibrate commuting and mixed classifiers",
    synthetic_ok,
    f"zero={synthetic_zero['label']}, mixed={synthetic_nonzero['label']}",
)

b_square = b_integer @ b_integer
polynomial = np.eye(720, dtype=np.int64) + b_integer + b_square
polynomial_commutator = b_integer @ polynomial - polynomial @ b_integer
indices = np.arange(720, dtype=np.int64)
diagonal_commutator = b_integer * (indices[np.newaxis, :] - indices[:, np.newaxis])
full_controls_ok = bool(
    np.count_nonzero(polynomial_commutator) == 0
    and np.count_nonzero(diagonal_commutator) > 0
)
check(
    "exact full-carrier polynomial and diagonal controls separate the centralizer",
    full_controls_ok,
    f"polynomial_nnz={np.count_nonzero(polynomial_commutator)}, "
    f"diagonal_nnz={np.count_nonzero(diagonal_commutator)}",
)

label_counts = Counter(str(record["label"]) for record in records)
margin_values = [float(record["margin"]) for record in records]
complete_census_ok = bool(
    len(records) == 56
    and sum(label_counts.values()) == 56
    and all(math.isfinite(value) for value in margin_values)
)
check(
    "the complete preregistered 4x7x2 commutator census is classified",
    complete_census_ok,
    f"labels={dict(label_counts)}, margins=({min(margin_values):.6g},{max(margin_values):.6g})",
)

check(
    "the intrinsic-H3 affine identity holds in every mandatory cell",
    algebra_identity_ok,
)
check(
    "all three affine shifts preserve every commutator and classification",
    affine_shift_ok,
)

schedule_disagreements = {
    f"sector{sector}_{operator}": labels
    for (sector, operator), labels in labels_by_sector_operator.items()
    if len(set(labels)) != 1
}
schedule_ok = not schedule_disagreements
check(
    "every fixed sector/operator has one schedule-independent label",
    schedule_ok,
    str(schedule_disagreements),
)

original_multiset = sorted(
    (int(record["sector_index"]), str(record["operator"]), str(record["pair"]), str(record["label"]))
    for record in records
)
reversed_multiset = sorted(
    (int(record["sector_index"]), str(record["operator"]), str(record["pair"]), str(record["label"]))
    for sector in reversed(range(7))
    for record in records if int(record["sector_index"]) == sector
)
phase_residual = 0.0
for sector_index, runtime in sector_runtime.items():
    phase = np.exp(1j * (sector_index + 1) / 17.0)
    basis = np.asarray(runtime["group_basis"])
    phased_edge_basis = np.kron(np.eye(30), phase * basis)
    phased_b = phased_edge_basis.conj().T @ b_integer @ phased_edge_basis
    phase_residual = max(phase_residual, operator_norm(phased_b - runtime["b_block"]))
phase_floor = 1000 * MACHINE_EPSILON * 720 * max(1.0, norm_b_full)
convention_ok = bool(
    reversed_multiset == original_multiset and phase_residual <= phase_floor
)
check(
    "sector reversal and deterministic group-basis phases preserve the census",
    convention_ok,
    f"phase_residual={phase_residual:.3e}, floor={phase_floor:.3e}",
)

controls_ok = bool(
    provenance_ok
    and firewall_ok
    and geometry_ok
    and b_exact_ok
    and quotient_ok
    and source_errors_ok
    and unshifted_reproduced
    and synthetic_ok
    and full_controls_ok
    and complete_census_ok
    and algebra_identity_ok
    and affine_shift_ok
    and convention_ok
)

if not controls_ok:
    outcome = "CURRENT_H3_JACOBI_INTERTWINING_CONTROL_FAILED"
elif not schedule_ok or label_counts["INTERTWINING_OPEN"]:
    outcome = "CURRENT_H3_JACOBI_INTERTWINING_OPEN"
elif label_counts["COMMUTES_CONSISTENT"] == 56:
    outcome = "CURRENT_H3_JACOBI_SIMULTANEOUS_MODE_CANDIDATE"
elif label_counts["MIXING_RESOLVED"] > 0:
    outcome = "CURRENT_H3_JACOBI_GLOBAL_INTERTWINING_BOUNDED_NO_GO"
else:
    outcome = "CURRENT_H3_JACOBI_INTERTWINING_CONTROL_FAILED"

hierarchy_ok = bool(
    outcome in {
        "CURRENT_H3_JACOBI_INTERTWINING_CONTROL_FAILED",
        "CURRENT_H3_JACOBI_INTERTWINING_OPEN",
        "CURRENT_H3_JACOBI_SIMULTANEOUS_MODE_CANDIDATE",
        "CURRENT_H3_JACOBI_GLOBAL_INTERTWINING_BOUNDED_NO_GO",
    }
    and not (
        outcome == "CURRENT_H3_JACOBI_GLOBAL_INTERTWINING_BOUNDED_NO_GO"
        and label_counts["MIXING_RESOLVED"] == 0
    )
)
check("the preregistered hierarchy assigns exactly one outcome", hierarchy_ok, outcome)

report = {
    "prior_art_commit": PRIOR_ART_COMMIT,
    "protocol_commit": PROTOCOL_COMMIT,
    "correction_protocol_commit": CORRECTION_PROTOCOL_COMMIT,
    "input_sha256": hashes,
    "target_firewall": target_firewall,
    "geometry": {
        "f_vector": [120, 720, 1200, 600],
        "sector_dimensions": list(DIMENSIONS),
        "sector_basis_residual": mp.nstr(sector_residual, 30),
    },
    "curvature": {
        "modular_ranks": modular_ranks,
        "weighted_sector_rank": weighted_rank,
        "weighted_sector_nullity": weighted_nullity,
        "trivial_sector": trivial_sector,
    },
    "quotient": {
        "dimensions": quotient_dimensions,
        "restored_dimension": restored_quotient_dimension,
        "helmert_residual": sf(helmert_residual),
    },
    "records": records,
    "label_counts": dict(sorted(label_counts.items())),
    "distinct_labels": len(label_counts),
    "schedule_disagreements": schedule_disagreements,
    "controls": {
        "synthetic": {
            "commuting": synthetic_zero["label"],
            "mixing": synthetic_nonzero["label"],
        },
        "full_polynomial_nnz": int(np.count_nonzero(polynomial_commutator)),
        "full_diagonal_nnz": int(np.count_nonzero(diagonal_commutator)),
        "affine_identity": algebra_identity_ok,
        "affine_shifts": affine_shift_ok,
        "conventions": convention_ok,
    },
    "classification": {
        "finite_structural_simultaneous_modes": (
            "CANDIDATE" if outcome == "CURRENT_H3_JACOBI_SIMULTANEOUS_MODE_CANDIDATE"
            else "BOUNDED_NO_GO" if outcome == "CURRENT_H3_JACOBI_GLOBAL_INTERTWINING_BOUNDED_NO_GO"
            else "OPEN"
        ),
        "physical_graviton": "OPEN / NOT COMPUTED",
        "dispersion_or_speed": "OPEN / NOT COMPUTED",
        "continuum_refinement": "OPEN / NOT COMPUTED",
    },
    "outcome": outcome,
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"labels={dict(label_counts)}, distinct={len(label_counts)}")
print(f"margin range=({min(margin_values):.6g},{max(margin_values):.6g})")
print(outcome)
print(f"RESULT: {passed}/{tests} tests passed")
if passed != tests:
    sys.exit(1)
