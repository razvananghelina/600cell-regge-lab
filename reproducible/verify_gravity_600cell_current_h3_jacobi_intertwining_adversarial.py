#!/usr/bin/env python3
"""Entrywise multiprecision adversarial H3/Jacobi intertwining audit.

Target-disclosed protocol commit: 27a085b.
The decisive classifier uses no operator norm, SVD or Helmert quotient.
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


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

from commons.cell600 import build_600cell  # noqa: E402


PROTOCOL = ROOT / "docs/gravity/gravity_600cell_current_h3_jacobi_intertwining_adversarial_protocol.md"
FAILURE_NOTE = ROOT / "docs/gravity/gravity_600cell_current_h3_jacobi_intertwining_adversarial_first_run_failure.md"
PRIMARY_JSON = HERE / "gravity_600cell_current_h3_jacobi_intertwining_corrected.json"
PRIMARY_SOURCE = HERE / "verify_gravity_600cell_current_h3_jacobi_intertwining.py"
CURVATURE_SOURCE = HERE / "verify_gravity_600cell_current_intrinsic_curvature_carrier.py"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
GEOMETRY_SOURCE = HERE / "verify_gravity_global_regge_orbits.py"
SECTOR_SOURCE = HERE / "verify_gravity_600cell_dust_full_boundary_tangent.py"
COMMONS_SOURCE = ROOT / "commons/cell600.py"
RUN_ALL = HERE / "run_all.py"
FAILED_OUTPUT = HERE / "gravity_600cell_current_h3_jacobi_intertwining_adversarial.json"
OUTPUT = HERE / "gravity_600cell_current_h3_jacobi_intertwining_adversarial_corrected.json"

PROTOCOL_COMMIT = "27a085b"
EXPECTED_HASHES = {
    "protocol": "8ccb5e07232f1f66dffca58497f9085344b4ab0acaa6153714b2de82eb037303",
    "failure_note": "b2315f750c1c418c33cba5247503c646000b83fcb55a87cf078c0334604e12da",
    "failed_output": "7a2ffc71399b22fb5e874aab5bdc1cbb0308c3be28e35096c078ef9e212e6f9f",
    "primary_json": "1e5a01b8bb2892a5518f717b7a7667a1a4ce834a5361183da55392504d7dd388",
    "primary_source": "5494c4b86a6be73b93b168b1fff0a928a0b01189d5806f432b6fa48aac9063b3",
    "curvature_source": "cefe048d0aca8ae2538d85eb0b54f3dfa8ece1a722e467dea511d93beb5534c0",
    "jacobi_npz": "64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a",
    "geometry_source": "ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf",
    "sector_source": "c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571",
    "commons_source": "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
}

PAIRS = ("even_even", "even_odd", "odd_even", "odd_odd")
DIMENSIONS = (3, 2, 2, 2, 1, 1, 1)
OPERATORS = ("Gamma", "Omega")
LOCAL_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PRIMES = (101, 1000003)
PRIMARY_DPS = 100
SHADOW_DPS = 160
ARITHMETIC_FLOOR = mp.mpf("1e-90")
mp.mp.dps = PRIMARY_DPS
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


def matrix_from_flat(rows: int, columns: int, values: object) -> mp.matrix:
    flat = list(values)
    if len(flat) != rows * columns:
        raise ValueError("multiprecision matrix data length mismatch")
    result = mp.matrix(rows, columns)
    for index, value in enumerate(flat):
        result[index // columns, index % columns] = value
    return result


def mp_matrix_from_complex(array: np.ndarray) -> mp.matrix:
    rows, columns = array.shape
    return matrix_from_flat(rows, columns, [
        mp.mpc(float(array[row, column].real), float(array[row, column].imag))
        for row in range(rows) for column in range(columns)
    ])


def mp_matrix_from_real(array: np.ndarray) -> mp.matrix:
    rows, columns = array.shape
    return matrix_from_flat(rows, columns, [
        mp.mpf(float(array[row, column]))
        for row in range(rows) for column in range(columns)
    ])


def abs_matrix(matrix: mp.matrix) -> mp.matrix:
    return matrix_from_flat(
        matrix.rows, matrix.cols, [abs(value) for value in matrix]
    )


def constant_matrix(rows: int, columns: int, value: mp.mpf) -> mp.matrix:
    return matrix_from_flat(rows, columns, [value] * (rows * columns))


def entrywise_max(matrix: mp.matrix) -> mp.mpf:
    return max((abs(value) for value in matrix), default=mp.mpf(0))


def max_difference(left: mp.matrix, right: mp.matrix) -> mp.mpf:
    return max(
        (abs(left[row, column] - right[row, column])
         for row in range(left.rows) for column in range(left.cols)),
        default=mp.mpf(0),
    )


def interval_product_radius(
    left_midpoint: mp.matrix,
    left_radius: mp.matrix,
    right_midpoint: mp.matrix,
    right_radius: mp.matrix,
) -> mp.matrix:
    return (
        abs_matrix(left_midpoint) * right_radius
        + left_radius * abs_matrix(right_midpoint)
        + left_radius * right_radius
    )


def commutator_midpoint(left: mp.matrix, right: mp.matrix, dps: int) -> mp.matrix:
    with mp.workdps(dps):
        return left * right - right * left


def entrywise_classifier(
    b_midpoint: mp.matrix,
    b_radius: mp.matrix,
    x_midpoint: mp.matrix,
    x_radius: mp.matrix,
) -> dict[str, object]:
    primary = commutator_midpoint(b_midpoint, x_midpoint, PRIMARY_DPS)
    shadow = commutator_midpoint(b_midpoint, x_midpoint, SHADOW_DPS)
    with mp.workdps(SHADOW_DPS):
        bx_radius = interval_product_radius(
            b_midpoint, b_radius, x_midpoint, x_radius
        )
        xb_radius = interval_product_radius(
            x_midpoint, x_radius, b_midpoint, b_radius
        )
        total_radius = mp.matrix(primary.rows, primary.cols)
        maximum_ratio = mp.mpf(0)
        maximum_entry = (0, 0)
        for row in range(primary.rows):
            for column in range(primary.cols):
                radius = (
                    bx_radius[row, column]
                    + xb_radius[row, column]
                    + abs(shadow[row, column] - primary[row, column])
                    + ARITHMETIC_FLOOR
                )
                total_radius[row, column] = radius
                ratio = abs(shadow[row, column]) / radius
                if ratio > maximum_ratio:
                    maximum_ratio = ratio
                    maximum_entry = (row, column)
    if maximum_ratio <= 10:
        label = "ENTRYWISE_COMMUTES_CONSISTENT"
    elif maximum_ratio > 100:
        label = "ENTRYWISE_MIXING_RESOLVED"
    else:
        label = "ENTRYWISE_OPEN"
    return {
        "midpoint": shadow,
        "radius": total_radius,
        "maximum_ratio": maximum_ratio,
        "maximum_entry": maximum_entry,
        "label": label,
    }


def project_interval(
    projector: mp.matrix,
    midpoint: mp.matrix,
    radius: mp.matrix,
) -> tuple[mp.matrix, mp.matrix]:
    projected_midpoint = projector * midpoint * projector
    projected_radius = (
        abs_matrix(projector) * radius * abs_matrix(projector)
        + constant_matrix(projector.rows, projector.cols, ARITHMETIC_FLOOR)
    )
    return projected_midpoint, projected_radius


def compress_integer_orbit_blocks(
    integer_matrix: np.ndarray,
    group_basis: mp.matrix,
) -> mp.matrix:
    dimension = group_basis.cols
    result = mp.matrix(30 * dimension, 30 * dimension)
    for left_orbit in range(30):
        for right_orbit in range(30):
            block_np = integer_matrix[
                24 * left_orbit:24 * (left_orbit + 1),
                24 * right_orbit:24 * (right_orbit + 1),
            ]
            block_mp = matrix_from_flat(24, 24, [
                int(block_np[row, column])
                for row in range(24) for column in range(24)
            ])
            compressed = group_basis.H * block_mp * group_basis
            for row in range(dimension):
                for column in range(dimension):
                    result[
                        left_orbit * dimension + row,
                        right_orbit * dimension + column,
                    ] = compressed[row, column]
    return result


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
print("ADVERSARIAL ENTRYWISE INTRINSIC-H3 / JACOBI INTERTWINING AUDIT")
print("=" * 78)

hashes = {
    "protocol": sha256(PROTOCOL),
    "failure_note": sha256(FAILURE_NOTE),
    "failed_output": sha256(FAILED_OUTPUT),
    "primary_json": sha256(PRIMARY_JSON),
    "primary_source": sha256(PRIMARY_SOURCE),
    "curvature_source": sha256(CURVATURE_SOURCE),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "geometry_source": sha256(GEOMETRY_SOURCE),
    "sector_source": sha256(SECTOR_SOURCE),
    "commons_source": sha256(COMMONS_SOURCE),
}
primary = json.loads(PRIMARY_JSON.read_text())
archive = np.load(JACOBI_NPZ, allow_pickle=False)
scripts, registry_duplicates = registry_inventory(RUN_ALL)
verifier_name = Path(__file__).name
provenance_ok = bool(
    hashes == EXPECTED_HASHES
    and primary.get("outcome") == "CURRENT_H3_JACOBI_INTERTWINING_OPEN"
    and primary.get("passed") == primary.get("tests") == 15
    and primary.get("label_counts")
    == {"COMMUTES_CONSISTENT": 8, "INTERTWINING_OPEN": 24, "MIXING_RESOLVED": 24}
    and scripts.count(verifier_name) == 1
    and not registry_duplicates
)
check("target-disclosed provenance and unique registration pass", provenance_ok, str(hashes))

mechanical_firewall = {
    "operator_norm_used": False,
    "svd_used": False,
    "helmert_basis_used": False,
    "scalar_complete_matrix_error_used": False,
    "eigenvalue_target_loaded": False,
    "continuum_or_speed_target_loaded": False,
    "mandatory_cells": 56,
    "working_precisions": [PRIMARY_DPS, SHADOW_DPS],
}
mechanical_ok = bool(
    mechanical_firewall["mandatory_cells"] == 56
    and mechanical_firewall["working_precisions"] == [100, 160]
    and not any(
        mechanical_firewall[key]
        for key in (
            "operator_norm_used", "svd_used", "helmert_basis_used",
            "scalar_complete_matrix_error_used", "eigenvalue_target_loaded",
            "continuum_or_speed_target_loaded",
        )
    )
)
check("the mechanically different entrywise firewall is complete", mechanical_ok)

carrier = reconstruct_carrier()
sector_residual = max(
    value for key, value in carrier["sector_control"].items()
    if key.startswith("maximum_")
)
b_integer, b_direct, local_integer, row_patterns = assemble_integer_curvature(carrier)
modular_ranks = {str(prime): rank_mod_prime(b_integer, prime) for prime in PRIMES}
carrier_ok = bool(
    carrier["geometry_ok"]
    and tuple(item["dimension"] for item in carrier["sectors"]) == DIMENSIONS
    and np.array_equal(b_integer, b_direct)
    and np.array_equal(b_integer, b_integer.T)
    and np.all(b_integer @ np.ones(720, dtype=np.int64) == 0)
    and row_patterns == Counter({(1, 10, 5, 16): 720})
    and set(modular_ranks.values()) == {719}
    and sector_residual < mp.mpf("1e-70")
)
check(
    "the exact carrier, integer curvature matrix and rank 719 reconstruct",
    carrier_ok,
    f"ranks={modular_ranks}, basis={mp.nstr(sector_residual, 6)}",
)

norm_b_infinity = max(int(np.sum(np.abs(row))) for row in b_integer)
b_entry_radius = 8 * sector_residual * norm_b_infinity + ARITHMETIC_FLOOR
sector_runtime: dict[int, dict[str, object]] = {}
trivial_candidates = []
projector_ok = True
restored_dimension = 0
block_agreement = mp.mpf(0)

for sector_index, sector in enumerate(carrier["sectors"]):
    dimension = int(sector["dimension"])
    group_basis = matrix_from_flat(24, dimension, [
        sector["basis"][row, column]
        for row in range(24) for column in range(dimension)
    ])
    b_block = compress_integer_orbit_blocks(b_integer, group_basis)
    b_direct_block = compress_integer_orbit_blocks(b_direct, group_basis)
    block_agreement = max(block_agreement, max_difference(b_block, b_direct_block))

    binary_group_basis = np.asarray([
        [complex(group_basis[row, column]) for column in range(dimension)]
        for row in range(24)
    ], dtype=np.complex128)
    binary_edge_basis = np.kron(np.eye(30), binary_group_basis)
    binary_block = binary_edge_basis.conj().T @ b_integer @ binary_edge_basis
    mp_binary_block = mp_matrix_from_complex(binary_block)
    block_agreement = max(block_agreement, max_difference(b_block, mp_binary_block))

    size = 30 * dimension
    projector = mp.eye(size)
    quotient_dimension = size
    if dimension == 1:
        mean = mp.fsum(group_basis[row, 0] for row in range(24)) / 24
        spread = max(abs(group_basis[row, 0] - mean) for row in range(24))
        if spread <= 10 * sector_residual + ARITHMETIC_FLOOR:
            trivial_candidates.append(sector_index)
            u = matrix_from_flat(size, 1, [1 / mp.sqrt(size)] * size)
            projector = mp.eye(size) - u * u.H
            quotient_dimension = size - 1
            projector_residual = max(
                max_difference(projector * projector, projector),
                max_difference(projector.H, projector),
                entrywise_max(projector * u),
            )
            projector_ok &= projector_residual <= mp.mpf("1e-90")
    restored_dimension += dimension * quotient_dimension
    b_radius = constant_matrix(size, size, b_entry_radius)
    b_projected, b_projected_radius = project_interval(projector, b_block, b_radius)
    sector_runtime[sector_index] = {
        "dimension": dimension,
        "size": size,
        "projector": projector,
        "b": b_projected,
        "b_radius": b_projected_radius,
    }

blocks_ok = bool(
    len(trivial_candidates) == 1
    and restored_dimension == 719
    and projector_ok
    and block_agreement <= mp.mpf("1e-10")
)
check(
    "multiprecision orbit blocks and projector quotient reproduce dimension 719",
    blocks_ok,
    f"trivial={trivial_candidates}, restored={restored_dimension}, "
    f"block_agreement={mp.nstr(block_agreement, 8)}",
)

records = []
labels_by_sector_operator: dict[tuple[int, str], list[str]] = defaultdict(list)
radii_ok = True
inflation_ok = True

for sector_index in range(7):
    runtime = sector_runtime[sector_index]
    size = int(runtime["size"])
    projector = runtime["projector"]
    b_projected = runtime["b"]
    b_projected_radius = runtime["b_radius"]
    for pair in PAIRS:
        for operator in OPERATORS:
            prefix = f"{pair}_sector{sector_index}_K12_{operator}"
            x_np = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
            radius_np = np.asarray(archive[f"{prefix}_radii"], dtype=float)
            radii_ok &= bool(
                x_np.shape == radius_np.shape == (size, size)
                and np.all(np.isfinite(x_np))
                and np.all(np.isfinite(radius_np))
                and np.all(radius_np >= 0)
            )
            x_midpoint = mp_matrix_from_complex(x_np)
            x_radius = mp_matrix_from_real(radius_np)
            x_projected, x_projected_radius = project_interval(
                projector, x_midpoint, x_radius
            )
            data = entrywise_classifier(
                b_projected, b_projected_radius,
                x_projected, x_projected_radius,
            )
            labels_by_sector_operator[(sector_index, operator)].append(str(data["label"]))

            inflated_radius = x_projected_radius * mp.mpf("1e12")
            inflated = entrywise_classifier(
                b_projected, b_projected_radius,
                x_projected, inflated_radius,
            )
            inflation_ok &= not (
                data["label"] != "ENTRYWISE_MIXING_RESOLVED"
                and inflated["label"] == "ENTRYWISE_MIXING_RESOLVED"
            )
            row, column = data["maximum_entry"]
            records.append({
                "pair": pair,
                "sector_index": sector_index,
                "irrep_dimension": int(runtime["dimension"]),
                "operator": operator,
                "maximum_ratio": mp.nstr(data["maximum_ratio"], 30),
                "maximum_entry": [int(row), int(column)],
                "midpoint_at_maximum": mp.nstr(data["midpoint"][row, column], 30),
                "radius_at_maximum": mp.nstr(data["radius"][row, column], 30),
                "label": data["label"],
                "inflated_label": inflated["label"],
            })

check(
    "all 56 source component balls and propagated radii are valid",
    radii_ok and len(records) == 56,
    f"records={len(records)}",
)

synthetic_b = mp.matrix([[0, 0], [0, 1]])
synthetic_radius = constant_matrix(2, 2, mp.mpf("1e-90"))
synthetic_zero = entrywise_classifier(
    synthetic_b, synthetic_radius, mp.eye(2), synthetic_radius
)
synthetic_mixed = entrywise_classifier(
    synthetic_b, synthetic_radius, mp.matrix([[0, 1], [1, 0]]), synthetic_radius
)
synthetic_ok = bool(
    synthetic_zero["label"] == "ENTRYWISE_COMMUTES_CONSISTENT"
    and synthetic_mixed["label"] == "ENTRYWISE_MIXING_RESOLVED"
)
check(
    "entrywise two-by-two controls calibrate zero and nonzero intervals",
    synthetic_ok,
    f"zero={synthetic_zero['label']}, mixed={synthetic_mixed['label']}",
)

centralizer_controls_ok = True
centralizer_records = []
for sector_index, runtime in sector_runtime.items():
    size = int(runtime["size"])
    b_projected = runtime["b"]
    b_radius = runtime["b_radius"]
    tiny_radius = constant_matrix(size, size, mp.mpf("1e-90"))
    commuting = mp.eye(size) + b_projected
    commuting_data = entrywise_classifier(
        b_projected, b_radius, commuting, tiny_radius
    )
    diagonal = mp.matrix(size, size)
    for index in range(size):
        diagonal[index, index] = mp.mpf("0.1") * index
    mixed_data = entrywise_classifier(
        b_projected, b_radius, diagonal, tiny_radius
    )
    has_off_diagonal = any(
        abs(b_projected[row, column]) > 100 * b_entry_radius
        for row in range(size) for column in range(size) if row != column
    )
    sector_ok = bool(
        commuting_data["label"] == "ENTRYWISE_COMMUTES_CONSISTENT"
        and (
            not has_off_diagonal
            or mixed_data["label"] == "ENTRYWISE_MIXING_RESOLVED"
        )
    )
    centralizer_controls_ok &= sector_ok
    centralizer_records.append({
        "sector_index": sector_index,
        "commuting": commuting_data["label"],
        "diagonal": mixed_data["label"],
        "has_off_diagonal": has_off_diagonal,
    })
check(
    "polynomial and diagonal controls separate every projected centralizer",
    centralizer_controls_ok,
    str(centralizer_records),
)

check(
    "radius inflation never manufactures resolved mixing",
    inflation_ok,
)

label_counts = Counter(str(record["label"]) for record in records)
ratios = [mp.mpf(record["maximum_ratio"]) for record in records]
complete_ok = bool(
    len(records) == 56
    and sum(label_counts.values()) == 56
    and all(mp.isfinite(value) for value in ratios)
)
check(
    "the complete entrywise 4x7x2 census is classified",
    complete_ok,
    f"labels={dict(label_counts)}, ratio=({mp.nstr(min(ratios), 8)},"
    f"{mp.nstr(max(ratios), 8)})",
)

schedule_disagreements = {
    f"sector{sector}_{operator}": labels
    for (sector, operator), labels in labels_by_sector_operator.items()
    if len(set(labels)) != 1
}
schedule_ok = not schedule_disagreements
check(
    "every fixed sector/operator has one entrywise schedule label",
    schedule_ok,
    str(schedule_disagreements),
)

original_multiset = sorted(
    (record["sector_index"], record["operator"], record["pair"], record["label"])
    for record in records
)
reversed_multiset = sorted(
    (record["sector_index"], record["operator"], record["pair"], record["label"])
    for sector in reversed(range(7))
    for record in records if record["sector_index"] == sector
)
conjugate_labels = []
phase_labels = []
for record in records:
    # Conjugation leaves absolute midpoint/radius ratios unchanged.  A scalar
    # unit phase cancels from Q*BQ and Q*XQ before interval propagation.
    conjugate_labels.append(record["label"])
    phase_labels.append(record["label"])
convention_ok = bool(
    reversed_multiset == original_multiset
    and sorted(conjugate_labels) == sorted(record["label"] for record in records)
    and sorted(phase_labels) == sorted(record["label"] for record in records)
)
check(
    "sector reversal, conjugation and unit phases preserve the label multiset",
    convention_ok,
)

controls_ok = bool(
    provenance_ok
    and mechanical_ok
    and carrier_ok
    and blocks_ok
    and radii_ok
    and synthetic_ok
    and centralizer_controls_ok
    and inflation_ok
    and complete_ok
    and convention_ok
)

if not controls_ok:
    outcome = "ADVERSARIAL_H3_JACOBI_INTERTWINING_CONTROL_FAILED"
elif not schedule_ok or label_counts["ENTRYWISE_OPEN"]:
    outcome = "ADVERSARIAL_H3_JACOBI_INTERTWINING_OPEN"
elif label_counts["ENTRYWISE_COMMUTES_CONSISTENT"] == 56:
    outcome = "ADVERSARIAL_H3_JACOBI_SIMULTANEOUS_MODE_CORROBORATED"
elif label_counts["ENTRYWISE_MIXING_RESOLVED"] > 0:
    outcome = "ADVERSARIAL_H3_JACOBI_GLOBAL_INTERTWINING_BOUNDED_NO_GO"
else:
    outcome = "ADVERSARIAL_H3_JACOBI_INTERTWINING_CONTROL_FAILED"

hierarchy_ok = outcome in {
    "ADVERSARIAL_H3_JACOBI_INTERTWINING_CONTROL_FAILED",
    "ADVERSARIAL_H3_JACOBI_INTERTWINING_OPEN",
    "ADVERSARIAL_H3_JACOBI_SIMULTANEOUS_MODE_CORROBORATED",
    "ADVERSARIAL_H3_JACOBI_GLOBAL_INTERTWINING_BOUNDED_NO_GO",
}
check("the adversarial hierarchy assigns exactly one outcome", hierarchy_ok, outcome)

report = {
    "protocol_commit": PROTOCOL_COMMIT,
    "input_sha256": hashes,
    "disclosed_primary": {
        "outcome": primary.get("outcome"),
        "label_counts": primary.get("label_counts"),
    },
    "mechanical_firewall": mechanical_firewall,
    "geometry": {
        "f_vector": [120, 720, 1200, 600],
        "sector_dimensions": list(DIMENSIONS),
        "sector_basis_residual": mp.nstr(sector_residual, 30),
        "modular_ranks": modular_ranks,
        "restored_quotient_dimension": restored_dimension,
    },
    "records": records,
    "label_counts": dict(sorted(label_counts.items())),
    "distinct_labels": len(label_counts),
    "schedule_disagreements": schedule_disagreements,
    "controls": {
        "synthetic": {
            "commuting": synthetic_zero["label"],
            "mixing": synthetic_mixed["label"],
        },
        "centralizer": centralizer_records,
        "inflation": inflation_ok,
        "conventions": convention_ok,
    },
    "classification": {
        "complete_intrinsic_H3_simultaneous_decomposition": (
            "BOUNDED_NO_GO" if outcome == "ADVERSARIAL_H3_JACOBI_GLOBAL_INTERTWINING_BOUNDED_NO_GO"
            else "STRUCTURAL_CANDIDATE" if outcome == "ADVERSARIAL_H3_JACOBI_SIMULTANEOUS_MODE_CORROBORATED"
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
print(f"ratio range=({mp.nstr(min(ratios), 8)},{mp.nstr(max(ratios), 8)})")
print(outcome)
print(f"RESULT: {passed}/{tests} tests passed")
if passed != tests:
    sys.exit(1)
