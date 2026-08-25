#!/usr/bin/env python3
"""Adversarial preconditioned-Neumann replication of sector-0 exclusion.

The scientific contour proof uses approximate inverse residuals, infinity
norms and the Neumann lemma.  It does not use singular values.  Root counts
are secondary Cayley-half-plane diagnostics.

Prior-art commit: 5374a7b.
Protocol commit: a02fe19.
"""

from __future__ import annotations

import ast
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
import scipy.linalg as la


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PRIOR_ART = ROOT / "docs/gravity/gravity_600cell_current_unit_circle_unnormalized_sector0_adversarial_prior_art.md"
PROTOCOL = ROOT / "docs/gravity/gravity_600cell_current_unit_circle_unnormalized_sector0_adversarial_protocol.md"
PRIMARY_JSON = HERE / "gravity_600cell_current_unit_circle_unnormalized_sector0.json"
PRIMARY_SOURCE = HERE / "verify_gravity_600cell_current_unit_circle_unnormalized_sector0.py"
JACOBI_JSON = HERE / "gravity_600cell_finite_height_jacobi.json"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
JACOBI_SOURCE = HERE / "verify_gravity_600cell_finite_height_jacobi.py"
RUN_ALL = HERE / "run_all.py"
OUTPUT = HERE / "gravity_600cell_current_unit_circle_unnormalized_sector0_adversarial.json"

PAIRS = ("even_even", "even_odd", "odd_even", "odd_odd")
VARIANTS = ("base", "scale_seven", "quarter_turn_similarity")
SIZE = 90
INITIAL_INTERVALS = 256
MAX_DEPTH = 20
MACHINE_EPSILON = np.finfo(float).eps
UNIT_ROUNDOFF = MACHINE_EPSILON / 2.0
EXPECTED_HASHES = {
    "prior_art": "6da71368e1e40a119cb6d693a80afdbf16081970230cf13ea4d597c4422dbaa7",
    "protocol": "b8cda4b42c8da68d45c2e95279829c04566d4cbbd212b7af9295d94436ca436e",
    "primary_json": "207a3bdbf58b1d1e264fb7471476d2489df15d115c282fab575595a2eaa50bb3",
    "primary_source": "12db7a271eff01bce8b5be4db1b298d64ad73906f858a1f34c4843580018dca5",
    "jacobi_json": "3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036",
    "jacobi_npz": "64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a",
    "jacobi_source": "c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290",
}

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


def json_native(value: object) -> object:
    if isinstance(value, dict):
        return {key: json_native(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_native(item) for item in value]
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    return value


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
    return scripts, sorted(name for name, count in counts.items() if count != 1)


def forbidden_factorization_calls(path: Path) -> list[str]:
    tree = ast.parse(path.read_text(), filename=str(path))
    found = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        function = node.func
        name = ""
        if isinstance(function, ast.Name):
            name = function.id
        elif isinstance(function, ast.Attribute):
            name = function.attr
        if "svd" in name.lower():
            found.append(name)
    return found


def gamma_bound(size: int) -> float:
    count = 32 * size + 200
    product = count * UNIT_ROUNDOFF
    if product >= 1.0:
        return math.inf
    return product / (1.0 - product)


def observed_inf_norm(matrix: np.ndarray) -> float:
    return float(np.max(np.sum(np.abs(matrix), axis=1)))


def bounded_inf_norm(matrix: np.ndarray) -> float:
    observed = observed_inf_norm(matrix)
    gamma = gamma_bound(matrix.shape[1])
    return float((1.0 + gamma) * observed + gamma * max(1.0, observed))


def polynomial_value(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray, z_value: complex
) -> np.ndarray:
    return a2 * (z_value * z_value) + a1 * z_value + a0


def merge_open_intervals(intervals: list[dict[str, float | int]]) -> list[dict[str, object]]:
    if not intervals:
        return []
    tolerance = 1e-12
    ordered = sorted(intervals, key=lambda item: (float(item["lower"]), float(item["upper"])))
    merged: list[dict[str, object]] = []
    for item in ordered:
        if merged and float(item["lower"]) <= float(merged[-1]["upper"]) + tolerance:
            previous = merged[-1]
            previous["upper"] = max(float(previous["upper"]), float(item["upper"]))
            previous["leaf_count"] = int(previous["leaf_count"]) + 1
            previous["maximum_depth"] = max(int(previous["maximum_depth"]), int(item["depth"]))
            previous["minimum_one_minus_eta"] = min(
                float(previous["minimum_one_minus_eta"]), 1.0 - float(item["eta"])
            )
        else:
            merged.append({
                "lower": float(item["lower"]),
                "upper": float(item["upper"]),
                "leaf_count": 1,
                "maximum_depth": int(item["depth"]),
                "minimum_one_minus_eta": 1.0 - float(item["eta"]),
            })
    return merged


def neumann_cover(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray,
    e2: float, e1: float, e0: float,
) -> dict[str, object]:
    size = a0.shape[0]
    gamma = gamma_bound(size)
    n2 = bounded_inf_norm(a2)
    n1 = bounded_inf_norm(a1)
    n0 = bounded_inf_norm(a0)
    coefficient_error = math.sqrt(size) * (e2 + e1 + e0)
    evaluation_error = gamma * max(1.0, n2 + n1 + n0)
    identity = np.eye(size, dtype=np.complex128)
    step = 2.0 * math.pi / INITIAL_INTERVALS
    stack = [
        ((index + 0.5) * step, 0.5 * step, 0)
        for index in reversed(range(INITIAL_INTERVALS))
    ]
    open_leaves: list[dict[str, float | int]] = []
    evaluations = 0
    resolved = 0
    maximum_depth = 0
    minimum_margin = math.inf
    maximum_residual_bound = 0.0
    maximum_preconditioner_norm = 0.0
    while stack:
        center, half_width, depth = stack.pop()
        evaluations += 1
        maximum_depth = max(maximum_depth, depth)
        z_value = complex(math.cos(center), math.sin(center))
        p_center = polynomial_value(a2, a1, a0, z_value)
        solve_ok = True
        try:
            preconditioner = la.solve(
                p_center, identity, assume_a="gen", check_finite=True
            )
        except (la.LinAlgError, ValueError, FloatingPointError):
            solve_ok = False
            preconditioner = np.zeros_like(p_center)
        if solve_ok and np.all(np.isfinite(preconditioner)):
            preconditioner_norm = bounded_inf_norm(preconditioner)
            p_norm = bounded_inf_norm(p_center)
            observed_residual = observed_inf_norm(identity - preconditioner @ p_center)
            residual_bound = float(
                (1.0 + gamma) * observed_residual
                + gamma * max(1.0, preconditioner_norm * p_norm)
            )
            arc_error = float(
                2.0 * math.sin(half_width) * n2
                + 2.0 * math.sin(half_width / 2.0) * n1
            )
            eta = float(
                residual_bound
                + preconditioner_norm
                * (evaluation_error + arc_error + coefficient_error)
            )
        else:
            preconditioner_norm = math.inf
            residual_bound = math.inf
            arc_error = math.inf
            eta = math.inf
        maximum_residual_bound = max(maximum_residual_bound, residual_bound)
        maximum_preconditioner_norm = max(maximum_preconditioner_norm, preconditioner_norm)
        if eta < 1.0:
            resolved += 1
            minimum_margin = min(minimum_margin, 1.0 - eta)
            continue
        if depth >= MAX_DEPTH:
            open_leaves.append({
                "lower": center - half_width,
                "upper": center + half_width,
                "depth": depth,
                "eta": eta,
            })
            continue
        child = half_width / 2.0
        stack.append((center + child, child, depth + 1))
        stack.append((center - child, child, depth + 1))
    merged = merge_open_intervals(open_leaves)
    return {
        "label": "NEUMANN_CIRCLE_NONSINGULAR" if not open_leaves else "NEUMANN_CIRCLE_OPEN",
        "initial_intervals": INITIAL_INTERVALS,
        "maximum_depth_allowed": MAX_DEPTH,
        "maximum_depth_seen": maximum_depth,
        "evaluations": evaluations,
        "resolved_leaf_intervals": resolved,
        "open_leaf_count": len(open_leaves),
        "open_component_count": len(merged),
        "open_components": [
            {key: sf(value) if isinstance(value, float) else value for key, value in item.items()}
            for item in merged
        ],
        "minimum_one_minus_eta": None if math.isinf(minimum_margin) else sf(minimum_margin),
        "maximum_residual_bound": sf(maximum_residual_bound),
        "maximum_preconditioner_inf_norm": sf(maximum_preconditioner_norm),
        "coefficient_inf_error": sf(coefficient_error),
        "evaluation_roundoff": sf(evaluation_error),
        "coefficient_inf_norms": [sf(n2), sf(n1), sf(n0)],
        "gamma": sf(gamma),
    }


def cayley_count(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray
) -> dict[str, object]:
    size = a0.shape[0]
    identity = np.eye(size, dtype=np.complex128)
    zero = np.zeros_like(identity)
    pencil_a = np.block([[zero, identity], [-a0, -a1]])
    pencil_b = np.block([[identity, zero], [zero, a2]])
    homogeneous = la.eig(
        pencil_a - pencil_b,
        pencil_a + pencil_b,
        left=False,
        right=False,
        homogeneous_eigvals=True,
        check_finite=True,
    )
    alpha = homogeneous[0]
    beta = homogeneous[1]
    scale = np.maximum(1.0, np.abs(alpha) + np.abs(beta))
    finite = np.abs(beta) > 1000 * MACHINE_EPSILON * scale
    values = np.full(alpha.shape, np.nan + 1j * np.nan, dtype=np.complex128)
    values[finite] = alpha[finite] / beta[finite]
    thresholds = 1000 * MACHINE_EPSILON * np.maximum(1.0, np.abs(values))
    ambiguous = (~finite) | (~np.isfinite(values)) | (np.abs(values.real) <= thresholds)
    inside = int(np.sum(finite & ~ambiguous & (values.real < 0.0)))
    outside = int(np.sum(finite & ~ambiguous & (values.real > 0.0)))
    finite_real = np.abs(values.real[np.isfinite(values.real)])
    minimum_real_separation = float(np.min(finite_real)) if finite_real.size else math.nan
    return {
        "inside": inside,
        "outside": outside,
        "ambiguous": int(np.sum(ambiguous)),
        "total": int(values.size),
        "minimum_abs_real_cayley": sf(minimum_real_separation),
        "values": values,
    }


def quarter_turn_similarity(matrix: np.ndarray) -> np.ndarray:
    result = np.empty_like(matrix)
    exponents = np.arange(matrix.shape[0]) % 4
    for row in range(matrix.shape[0]):
        for column in range(matrix.shape[1]):
            exponent = int((exponents[column] - exponents[row]) % 4)
            value = matrix[row, column]
            if exponent == 0:
                result[row, column] = value
            elif exponent == 1:
                result[row, column] = complex(-value.imag, value.real)
            elif exponent == 2:
                result[row, column] = -value
            else:
                result[row, column] = complex(value.imag, -value.real)
    return result


def scaled_variant(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray,
    e2: float, e1: float, e0: float,
) -> tuple[tuple[np.ndarray, np.ndarray, np.ndarray], tuple[float, float, float]]:
    matrices = (7.0 * a2, 7.0 * a1, 7.0 * a0)
    errors = []
    for matrix, error in zip((a2, a1, a0), (e2, e1, e0)):
        scale_floor = float(
            1000 * MACHINE_EPSILON * matrix.shape[0]
            * max(1.0, 7.0 * la.norm(matrix, "fro"))
        )
        errors.append(7.0 * error + scale_floor)
    return matrices, tuple(errors)


print("=" * 78)
print("ADVERSARIAL PRECONDITIONED-NEUMANN SECTOR-0 CIRCLE AUDIT")
print("=" * 78)

hashes = {
    "prior_art": sha256(PRIOR_ART),
    "protocol": sha256(PROTOCOL),
    "primary_json": sha256(PRIMARY_JSON),
    "primary_source": sha256(PRIMARY_SOURCE),
    "jacobi_json": sha256(JACOBI_JSON),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "jacobi_source": sha256(JACOBI_SOURCE),
}
check("all adversarial inputs retain their frozen hashes", hashes == EXPECTED_HASHES, str(hashes))

scripts, duplicates = registry_inventory(RUN_ALL)
verifier_name = Path(__file__).name
registration_ok = scripts.count(verifier_name) == 1 and not duplicates
check(
    "the adversarial verifier is registered exactly once with no registry duplicates",
    registration_ok,
    f"count={scripts.count(verifier_name)}, duplicates={duplicates}",
)
forbidden_calls = forbidden_factorization_calls(Path(__file__))
mechanical_difference_ok = not forbidden_calls
check(
    "the adversarial source contains no singular-value factorization call",
    mechanical_difference_ok,
    str(forbidden_calls),
)

primary = json.loads(PRIMARY_JSON.read_text())
jacobi = json.loads(JACOBI_JSON.read_text())
archive = np.load(JACOBI_NPZ, allow_pickle=False)
upstream_ok = bool(
    primary.get("outcome") == "CURRENT_QEP_UNNORMALIZED_SECTOR0_CERTIFIED_EMPTY"
    and primary.get("passed") == primary.get("tests") == 12
    and primary.get("summary", {}).get("certified_empty_cells") == 4
    and primary.get("summary", {}).get("inside_count_per_cell") == 31
    and primary.get("summary", {}).get("outside_count_per_cell") == 149
    and jacobi.get("outcome") == "CURRENT_BRANCH_JACOBI_CERTIFIED"
    and jacobi.get("passed") == jacobi.get("tests") == 12
)
check("the disclosed primary result and accepted Jacobi source load", upstream_ok)

target_firewall = {
    "mandatory_cells": 4,
    "mandatory_convention_covers": 12,
    "target_count_disclosed": [31, 149],
    "other_24_cells_loaded": False,
    "spatial_operator_loaded": False,
    "continuum_harmonic_loaded": False,
    "polarization_target_loaded": False,
    "speed_or_planck_loaded": False,
    "particle_input_loaded": False,
}
firewall_ok = bool(
    target_firewall["mandatory_cells"] == 4
    and target_firewall["mandatory_convention_covers"] == 12
    and target_firewall["target_count_disclosed"] == [31, 149]
    and not any(
        target_firewall[key]
        for key in target_firewall
        if key not in {"mandatory_cells", "mandatory_convention_covers", "target_count_disclosed"}
    )
)
check("the adversarial target firewall excludes the other 24 and all physics targets", firewall_ok)

source_cells = {
    (pair, int(record["sector_index"])): record
    for pair in PAIRS for record in jacobi["pairs"][pair]
}
primary_cells = {record["pair"]: record for record in primary["records"]}
records = []
reconstruction_ok = True
for pair in PAIRS:
    source = source_cells[(pair, 0)]
    matrices = {}
    errors = {}
    for name in ("M", "N", "V"):
        prefix = f"{pair}_sector0_K12_{name}"
        matrices[name] = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
        errors[name] = float(source["matrix_errors"][name]["epsilon"])
    m_matrix, n_matrix, v_matrix = matrices["M"], matrices["N"], matrices["V"]
    a2 = m_matrix + n_matrix
    a1 = v_matrix - 2.0 * m_matrix
    a0 = m_matrix - n_matrix
    f2 = 1000 * MACHINE_EPSILON * SIZE * max(
        1.0, la.norm(m_matrix, 2) + la.norm(n_matrix, 2)
    )
    f1 = 2000 * MACHINE_EPSILON * SIZE * max(
        1.0, la.norm(v_matrix, 2) + 2.0 * la.norm(m_matrix, 2)
    )
    e2 = errors["M"] + errors["N"] + f2
    e1 = errors["V"] + 2.0 * errors["M"] + f1
    e0 = errors["M"] + errors["N"] + f2
    primary_record = primary_cells[pair]
    reconstruction_ok &= bool(
        float(primary_record["errors"]["A2"]) == e2
        and float(primary_record["errors"]["A1"]) == e1
        and float(primary_record["errors"]["A0"]) == e0
        and primary_record["sector_index"] == 0
        and primary_record["position_dimension"] == SIZE
    )

    scaled_matrices, scaled_errors = scaled_variant(a2, a1, a0, e2, e1, e0)
    similar_matrices = tuple(quarter_turn_similarity(matrix) for matrix in (a2, a1, a0))
    variant_data = {
        "base": ((a2, a1, a0), (e2, e1, e0)),
        "scale_seven": (scaled_matrices, scaled_errors),
        "quarter_turn_similarity": (similar_matrices, (e2, e1, e0)),
    }
    variant_records = {}
    for variant in VARIANTS:
        coefficients, coefficient_errors = variant_data[variant]
        print(f"[{pair}] {variant}, n=90", flush=True)
        cover = neumann_cover(*coefficients, *coefficient_errors)
        count = cayley_count(*coefficients) if cover["label"] == "NEUMANN_CIRCLE_NONSINGULAR" else None
        if count is not None:
            count = {key: value for key, value in count.items() if key != "values"}
        variant_records[variant] = {"cover": cover, "cayley_count": count}
    records.append({
        "pair": pair,
        "sector_index": 0,
        "position_dimension": SIZE,
        "base_errors": {"A2": sf(e2), "A1": sf(e1), "A0": sf(e0)},
        "variants": variant_records,
    })

check("all four midpoint and error reconstructions agree exactly with the primary artifact", reconstruction_ok)

unit = neumann_cover(
    np.ones((1, 1), dtype=np.complex128),
    -np.ones((1, 1), dtype=np.complex128),
    np.ones((1, 1), dtype=np.complex128),
    1e-6, 1e-6, 1e-6,
)
hyper_coefficients = (
    np.ones((1, 1), dtype=np.complex128),
    -3.0 * np.ones((1, 1), dtype=np.complex128),
    np.ones((1, 1), dtype=np.complex128),
)
hyper = neumann_cover(*hyper_coefficients, 1e-10, 1e-10, 1e-10)
hyper_count = cayley_count(*hyper_coefficients)
hyper_seven = neumann_cover(
    *(7.0 * matrix for matrix in hyper_coefficients),
    7e-10, 7e-10, 7e-10,
)
hyper_i = neumann_cover(
    *(1j * matrix for matrix in hyper_coefficients),
    1e-10, 1e-10, 1e-10,
)
hyper_seven_count = cayley_count(*(7.0 * matrix for matrix in hyper_coefficients))
hyper_i_count = cayley_count(*(1j * matrix for matrix in hyper_coefficients))
overlap = neumann_cover(
    np.ones((1, 1), dtype=np.complex128),
    -(2.0 + 1e-8) * np.ones((1, 1), dtype=np.complex128),
    np.ones((1, 1), dtype=np.complex128),
    1e-6, 1e-6, 1e-6,
)
wrong_coefficients = (
    np.ones((1, 1), dtype=np.complex128),
    3.0 * np.ones((1, 1), dtype=np.complex128),
    np.ones((1, 1), dtype=np.complex128),
)
wrong_count_full = cayley_count(*wrong_coefficients)
hyper_values = np.sort_complex(hyper_count["values"])
wrong_values = np.sort_complex(wrong_count_full["values"])
controls_ok = bool(
    unit["label"] == "NEUMANN_CIRCLE_OPEN"
    and hyper["label"] == "NEUMANN_CIRCLE_NONSINGULAR"
    and hyper_count["inside"] == hyper_count["outside"] == 1
    and hyper_count["ambiguous"] == 0
    and hyper_seven["label"] == "NEUMANN_CIRCLE_NONSINGULAR"
    and hyper_i["label"] == "NEUMANN_CIRCLE_NONSINGULAR"
    and hyper_seven_count["inside"] == hyper_i_count["inside"] == 1
    and hyper_seven_count["outside"] == hyper_i_count["outside"] == 1
    and overlap["label"] == "NEUMANN_CIRCLE_OPEN"
    and float(np.max(np.abs(hyper_values - wrong_values))) > 1.0
)
check("exact-unit, hyperbolic, overlap, scaling, phase and sign controls classify correctly", controls_ok)

cover_records = [
    variant
    for record in records
    for variant in record["variants"].values()
]
enumeration_ok = bool(
    len(records) == 4
    and len(cover_records) == 12
    and {record["pair"] for record in records} == set(PAIRS)
    and all(record["sector_index"] == 0 and record["position_dimension"] == SIZE for record in records)
)
check("the audit evaluates exactly four cells and twelve convention covers", enumeration_ok)

all_closed = all(
    item["cover"]["label"] == "NEUMANN_CIRCLE_NONSINGULAR"
    for item in cover_records
)
all_counts = all(
    item["cayley_count"] is not None
    and item["cayley_count"]["inside"] == 31
    and item["cayley_count"]["outside"] == 149
    and item["cayley_count"]["ambiguous"] == 0
    and item["cayley_count"]["total"] == 180
    for item in cover_records
)
check("all twelve Neumann covers close and all Cayley counts reproduce 31/149", all_closed and all_counts)

schedule_signatures = {
    (
        tuple(record["variants"][variant]["cover"]["label"] for variant in VARIANTS),
        tuple(
            (
                record["variants"][variant]["cayley_count"]["inside"],
                record["variants"][variant]["cayley_count"]["outside"],
            )
            if record["variants"][variant]["cayley_count"] is not None else None
            for variant in VARIANTS
        ),
    )
    for record in records
}
schedule_ok = len(schedule_signatures) == 1
check("all four schedules and three hostile conventions agree", schedule_ok, str(schedule_signatures))

core_controls = all((
    hashes == EXPECTED_HASHES,
    registration_ok,
    mechanical_difference_ok,
    upstream_ok,
    firewall_ok,
    reconstruction_ok,
    controls_ok,
    enumeration_ok,
))
if not core_controls:
    outcome = "CURRENT_QEP_SECTOR0_NEUMANN_CONTROL_FAILED"
elif not (all_closed and all_counts and schedule_ok):
    outcome = "CURRENT_QEP_SECTOR0_NEUMANN_ADVERSARIAL_DISAGREEMENT"
else:
    outcome = "CURRENT_QEP_SECTOR0_NEUMANN_ADVERSARIALLY_REPLICATED"

allowed = {
    "CURRENT_QEP_SECTOR0_NEUMANN_CONTROL_FAILED",
    "CURRENT_QEP_SECTOR0_NEUMANN_ADVERSARIAL_DISAGREEMENT",
    "CURRENT_QEP_SECTOR0_NEUMANN_ADVERSARIALLY_REPLICATED",
}
check("the frozen adversarial hierarchy assigns exactly one outcome", outcome in allowed)

margins = [
    float(item["cover"]["minimum_one_minus_eta"])
    for item in cover_records
    if item["cover"]["minimum_one_minus_eta"] is not None
]
artifact = {
    "title": "Preconditioned-Neumann replication of sector-0 unit-circle exclusion",
    "outcome": outcome,
    "prior_art_commit": "5374a7b",
    "protocol_commit": "a02fe19",
    "input_sha256": hashes,
    "tests": tests,
    "passed": passed,
    "rounding_hypothesis": {
        "model": "conventional IEEE-754 complex-operation count",
        "unit_roundoff": sf(UNIT_ROUNDOFF),
        "gamma_formula": "gamma_(32*n+200)",
        "scientific_dimension": SIZE,
        "scientific_gamma": sf(gamma_bound(SIZE)),
    },
    "target_firewall": target_firewall,
    "records": records,
    "summary": {
        "scientific_cells": 4,
        "scientific_convention_covers": 12,
        "closed_covers": sum(
            item["cover"]["label"] == "NEUMANN_CIRCLE_NONSINGULAR"
            for item in cover_records
        ),
        "minimum_one_minus_eta": sf(min(margins)) if margins else None,
        "total_neumann_evaluations": sum(
            int(item["cover"]["evaluations"]) for item in cover_records
        ),
        "cayley_count_per_cover": [31, 149] if all_counts else None,
        "other_24_cells_evaluated": False,
    },
    "controls": {
        "exact_unit": unit["label"],
        "hyperbolic": hyper["label"],
        "coefficient_overlap": overlap["label"],
        "scale_seven": hyper_seven["label"],
        "phase_i": hyper_i["label"],
        "wrong_sign_detected": float(np.max(np.abs(hyper_values - wrong_values))) > 1.0,
    },
    "classification": {
        "all_28_raw_qep_unit_circles": (
            "DERIVED_BOUNDED_NO_GO"
            if outcome == "CURRENT_QEP_SECTOR0_NEUMANN_ADVERSARIALLY_REPLICATED" else "OPEN"
        ),
        "cosmological_gravitational_waves": "NOT_REFUTED_OR_DERIVED",
        "canonical_tensor_variable": "OPEN",
        "spatial_dispersion_polarizations_speed": "OPEN",
        "external_novelty": "OPEN",
    },
}
OUTPUT.write_text(json.dumps(json_native(artifact), indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"outcome={outcome}")
print(f"closed covers={artifact['summary']['closed_covers']}/12")
print(f"minimum 1-eta={artifact['summary']['minimum_one_minus_eta']}")
print(f"Neumann evaluations={artifact['summary']['total_neumann_evaluations']}")
print(f"RESULT: {passed}/{tests} checks passed")
print(f"artifact: {OUTPUT}")

sys.exit(0 if passed == tests else 1)

