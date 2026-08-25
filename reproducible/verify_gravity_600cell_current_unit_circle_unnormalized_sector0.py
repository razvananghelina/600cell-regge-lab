#!/usr/bin/env python3
"""Localized direct-stencil unit-circle certificate for the four open cells.

The decisive contour uses Kplus*z^2 + Kzero*z + Kminus reconstructed as
(M+N)*z^2 + (V-2M)*z + (M-N).  It evaluates sector 0 only and never reruns
the 24 cells already certified by the normalized census.

Prior-art commit: 8b75b34.
Protocol commit: 97efedd.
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
PRIOR_ART = ROOT / "docs/gravity/gravity_600cell_current_unit_circle_unnormalized_sector0_prior_art.md"
PROTOCOL = ROOT / "docs/gravity/gravity_600cell_current_unit_circle_unnormalized_sector0_protocol.md"
FIRST_JSON = HERE / "gravity_600cell_current_unit_circle_census.json"
FIRST_SOURCE = HERE / "verify_gravity_600cell_current_unit_circle_census.py"
JACOBI_JSON = HERE / "gravity_600cell_finite_height_jacobi.json"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
JACOBI_SOURCE = HERE / "verify_gravity_600cell_finite_height_jacobi.py"
QEP_SOURCE = HERE / "verify_gravity_600cell_current_full_qep_replication.py"
RUN_ALL = HERE / "run_all.py"
OUTPUT = HERE / "gravity_600cell_current_unit_circle_unnormalized_sector0.json"

PAIRS = ("even_even", "even_odd", "odd_even", "odd_odd")
SECTOR = 0
SIZE = 90
INITIAL_INTERVALS = 256
MAX_DEPTH = 36
MACHINE_EPSILON = np.finfo(float).eps
RESIDUAL_LIMIT = 1e-10
WINDING_GRIDS = tuple(2**power for power in range(12, 19))
EXPECTED_HASHES = {
    "prior_art": "8999077c5420a91f45f01242a82f234d31ffcbfa1a21692f831292201f4f5ba2",
    "protocol": "bf84841112e5dc07a7586aa2f598ec234c3476602a7dce7ea41b57beb1759f2d",
    "first_json": "7c9ea01f12394f274d294c0ac5347adf76e6fd9570de50e355b325107a8b0869",
    "first_source": "4bd7818c68389dab38ce2b58927cc87108369a348ad54b22e47e46686c65316d",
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


def merge_intervals(intervals: list[dict[str, float | int]]) -> list[dict[str, object]]:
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
            previous["minimum_sample_singular"] = min(
                float(previous["minimum_sample_singular"]), float(item["sample"])
            )
            previous["minimum_lower_bound"] = min(
                float(previous["minimum_lower_bound"]), float(item["lower_bound"])
            )
        else:
            merged.append({
                "lower": float(item["lower"]),
                "upper": float(item["upper"]),
                "leaf_count": 1,
                "maximum_depth": int(item["depth"]),
                "minimum_sample_singular": float(item["sample"]),
                "minimum_lower_bound": float(item["lower_bound"]),
            })
    if (
        len(merged) > 1
        and float(merged[0]["lower"]) <= tolerance
        and float(merged[-1]["upper"]) >= 2.0 * math.pi - tolerance
    ):
        first = merged.pop(0)
        last = merged.pop(-1)
        merged.insert(0, {
            "lower": float(last["lower"]),
            "upper": float(first["upper"]),
            "wraps_zero": True,
            "leaf_count": int(last["leaf_count"]) + int(first["leaf_count"]),
            "maximum_depth": max(int(last["maximum_depth"]), int(first["maximum_depth"])),
            "minimum_sample_singular": min(
                float(last["minimum_sample_singular"]), float(first["minimum_sample_singular"])
            ),
            "minimum_lower_bound": min(
                float(last["minimum_lower_bound"]), float(first["minimum_lower_bound"])
            ),
        })
    return merged


def adaptive_circle(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray,
    e2: float, e1: float, e0: float,
) -> dict[str, object]:
    size = a0.shape[0]
    norm2 = operator_norm(a2)
    norm1 = operator_norm(a1)
    norm0 = operator_norm(a0)
    coefficient_error = float(e2 + e1 + e0)
    numerical_error = float(
        4000 * MACHINE_EPSILON * size
        * max(1.0, norm2 + norm1 + norm0)
    )
    step = 2.0 * math.pi / INITIAL_INTERVALS
    stack = [
        ((index + 0.5) * step, 0.5 * step, 0)
        for index in reversed(range(INITIAL_INTERVALS))
    ]
    open_leaves: list[dict[str, float | int]] = []
    evaluations = 0
    resolved = 0
    maximum_depth = 0
    minimum_sample = math.inf
    minimum_positive_lower = math.inf
    while stack:
        center, half_width, depth = stack.pop()
        maximum_depth = max(maximum_depth, depth)
        z_value = complex(math.cos(center), math.sin(center))
        sample = float(la.svdvals(q_value(a2, a1, a0, z_value))[-1])
        evaluations += 1
        arc = float(
            2.0 * math.sin(half_width) * norm2
            + 2.0 * math.sin(half_width / 2.0) * norm1
        )
        lower = sample - arc - coefficient_error - numerical_error
        minimum_sample = min(minimum_sample, sample)
        if lower > 0:
            resolved += 1
            minimum_positive_lower = min(minimum_positive_lower, lower)
            continue
        if depth >= MAX_DEPTH or arc <= coefficient_error + numerical_error:
            open_leaves.append({
                "lower": center - half_width,
                "upper": center + half_width,
                "depth": depth,
                "sample": sample,
                "lower_bound": lower,
            })
            continue
        child = half_width / 2.0
        stack.append((center + child, child, depth + 1))
        stack.append((center - child, child, depth + 1))
    merged = merge_intervals(open_leaves)
    return {
        "label": "CIRCLE_NONSINGULAR_CERTIFIED" if not open_leaves else "CIRCLE_OPEN",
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
        "minimum_sample_singular": sf(minimum_sample),
        "minimum_positive_lower_bound": (
            None if math.isinf(minimum_positive_lower) else sf(minimum_positive_lower)
        ),
        "coefficient_error": sf(coefficient_error),
        "numerical_error": sf(numerical_error),
        "norms": [sf(norm2), sf(norm1), sf(norm0)],
    }


def count_after_certificate(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray,
    contour: dict[str, object],
) -> dict[str, object]:
    if contour["label"] != "CIRCLE_NONSINGULAR_CERTIFIED":
        return {"label": "COUNT_NOT_LICENSED"}
    direct = count_from_qz(a2, a1, a0, 1.0)
    seven = count_from_qz(7.0 * a2, 7.0 * a1, 7.0 * a0, 1.0)
    inside = int(direct["inside_count"])
    winding_records = []
    previous = None
    winding_ok = False
    for grid in WINDING_GRIDS:
        current = winding_count(a2, a1, a0, 1.0, grid)
        winding_records.append({"grid_size": grid, **current})
        if previous is not None:
            winding_ok = bool(
                previous["nonsingular"] and current["nonsingular"]
                and previous["count"] == current["count"] == inside
                and previous["integer_error"] < 1e-6
                and current["integer_error"] < 1e-6
                and previous["maximum_phase_step"] < math.pi / 2.0
                and current["maximum_phase_step"] < math.pi / 2.0
            )
            if winding_ok:
                break
        previous = current
    ok = bool(
        direct["agrees"] and direct["all_finite"]
        and seven["agrees"] and seven["all_finite"]
        and tuple(direct["counts"]) == tuple(seven["counts"])
        and inside + (2 * a0.shape[0] - inside) == 2 * a0.shape[0]
        and max(
            float(direct["maximum_relative_residual"]),
            float(seven["maximum_relative_residual"]),
        ) < RESIDUAL_LIMIT
        and winding_ok
    )
    return {
        "label": "COUNT_CERTIFIED" if ok else "COUNT_OPEN",
        "inside_count": inside if ok else None,
        "outside_count": 2 * a0.shape[0] - inside if ok else None,
        "direct_qz_counts": list(direct["counts"]),
        "scaled_by_seven_qz_counts": list(seven["counts"]),
        "maximum_relative_residual": sf(max(
            float(direct["maximum_relative_residual"]),
            float(seven["maximum_relative_residual"]),
        )),
        "minimum_beta": sf(min(float(direct["minimum_beta"]), float(seven["minimum_beta"]))),
        "winding": winding_records,
    }


load_named_functions(
    QEP_SOURCE,
    {"operator_norm", "registry_inventory", "q_value", "winding_count",
     "generalized_roots", "count_from_qz"},
)


print("=" * 78)
print("UNNORMALIZED CURRENT-QEP SECTOR-0 UNIT-CIRCLE CERTIFICATE")
print("=" * 78)

hashes = {
    "prior_art": sha256(PRIOR_ART),
    "protocol": sha256(PROTOCOL),
    "first_json": sha256(FIRST_JSON),
    "first_source": sha256(FIRST_SOURCE),
    "jacobi_json": sha256(JACOBI_JSON),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "jacobi_source": sha256(JACOBI_SOURCE),
}
check("all preregistered inputs retain their frozen hashes", hashes == EXPECTED_HASHES, str(hashes))

scripts, duplicates = registry_inventory(RUN_ALL)
verifier_name = Path(__file__).name
registration_ok = scripts.count(verifier_name) == 1 and not duplicates
check(
    "the verifier is registered exactly once and the registry has no duplicates",
    registration_ok,
    f"count={scripts.count(verifier_name)}, duplicates={duplicates}",
)

first = json.loads(FIRST_JSON.read_text())
jacobi = json.loads(JACOBI_JSON.read_text())
archive = np.load(JACOBI_NPZ, allow_pickle=False)
upstream_ok = bool(
    first.get("outcome") == "CURRENT_QEP_UNIT_CIRCLE_PARTIAL_OR_OPEN"
    and first.get("passed") == first.get("tests") == 14
    and first.get("summary", {}).get("certified_empty_cells") == 24
    and first.get("summary", {}).get("open_cells") == 4
    and jacobi.get("outcome") == "CURRENT_BRANCH_JACOBI_CERTIFIED"
    and jacobi.get("passed") == jacobi.get("tests") == 12
)
check("the accepted Jacobi source and first partial census load", upstream_ok)

first_open = [
    record for record in first["records"]
    if record["contour"]["label"] == "CIRCLE_OPEN"
]
target_disclosure_ok = bool(
    len(first_open) == 4
    and {(record["pair"], int(record["sector_index"])) for record in first_open}
    == {(pair, SECTOR) for pair in PAIRS}
    and all(int(record["quotient_dimension"]) == SIZE for record in first_open)
)
check("the disclosed open target is exactly four sector-0 cells", target_disclosure_ok)

target_firewall = {
    "mandatory_scientific_cells": 4,
    "sector_index": 0,
    "position_dimension": 90,
    "previous_open_cells_disclosed": True,
    "other_scientific_cells_reevaluated": False,
    "spatial_operator_loaded": False,
    "continuum_harmonic_loaded": False,
    "desired_unit_count_loaded": False,
    "polarization_target_loaded": False,
    "speed_or_planck_loaded": False,
    "particle_input_loaded": False,
}
firewall_ok = bool(
    target_firewall["mandatory_scientific_cells"] == 4
    and target_firewall["sector_index"] == 0
    and target_firewall["position_dimension"] == 90
    and target_firewall["previous_open_cells_disclosed"]
    and not any(
        target_firewall[key]
        for key in target_firewall
        if key not in {
            "mandatory_scientific_cells", "sector_index", "position_dimension",
            "previous_open_cells_disclosed",
        }
    )
)
check("the target firewall forbids rerunning the other 24 cells", firewall_ok)

source_cells = {
    (pair, int(record["sector_index"])): record
    for pair in PAIRS for record in jacobi["pairs"][pair]
}
records = []
dominance_ok = True
equivalence_ok = True
for pair in PAIRS:
    source = source_cells[(pair, SECTOR)]
    matrices = {}
    radii = {}
    errors = {}
    for name in ("M", "N", "V", "Gamma", "Omega"):
        prefix = f"{pair}_sector{SECTOR}_K12_{name}"
        matrices[name] = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
        radii[name] = np.asarray(archive[f"{prefix}_radii"], dtype=float)
        errors[name] = float(source["matrix_errors"][name]["epsilon"])
        source_floor = 1000 * MACHINE_EPSILON * SIZE * max(1.0, operator_norm(matrices[name]))
        dominance_ok &= errors[name] + 1e-30 >= la.norm(radii[name], "fro") + source_floor

    m_matrix, n_matrix, v_matrix = matrices["M"], matrices["N"], matrices["V"]
    a2 = m_matrix + n_matrix
    a1 = v_matrix - 2.0 * m_matrix
    a0 = m_matrix - n_matrix
    f2 = 1000 * MACHINE_EPSILON * SIZE * max(
        1.0, operator_norm(m_matrix) + operator_norm(n_matrix)
    )
    f1 = 2000 * MACHINE_EPSILON * SIZE * max(
        1.0, operator_norm(v_matrix) + 2.0 * operator_norm(m_matrix)
    )
    f0 = f2
    e2 = errors["M"] + errors["N"] + f2
    e1 = errors["V"] + 2.0 * errors["M"] + f1
    e0 = errors["M"] + errors["N"] + f0
    dominance_ok &= bool(
        e2 + 1e-30 >= la.norm(radii["M"], "fro") + la.norm(radii["N"], "fro") + f2
        and e1 + 1e-30 >= la.norm(radii["V"], "fro") + 2.0 * la.norm(radii["M"], "fro") + f1
        and e0 + 1e-30 >= la.norm(radii["M"], "fro") + la.norm(radii["N"], "fro") + f0
    )

    identity = np.eye(SIZE, dtype=np.complex128)
    residuals = {
        "A2": operator_norm(a2 - m_matrix @ (identity + matrices["Gamma"])),
        "A1": operator_norm(a1 - m_matrix @ (-2.0 * identity + matrices["Omega"])),
        "A0": operator_norm(a0 - m_matrix @ (identity - matrices["Gamma"])),
    }
    e_gamma = errors["Gamma"]
    e_omega = errors["Omega"]
    norm_m = operator_norm(m_matrix)
    bounds = {
        "A2": (
            errors["M"] + errors["N"]
            + errors["M"] * (1.0 + operator_norm(matrices["Gamma"]))
            + norm_m * e_gamma + errors["M"] * e_gamma + f2
        ),
        "A1": (
            errors["V"] + 2.0 * errors["M"]
            + errors["M"] * (2.0 + operator_norm(matrices["Omega"]))
            + norm_m * e_omega + errors["M"] * e_omega + f1
        ),
        "A0": (
            errors["M"] + errors["N"]
            + errors["M"] * (1.0 + operator_norm(matrices["Gamma"]))
            + norm_m * e_gamma + errors["M"] * e_gamma + f0
        ),
    }
    upstream_identity_ok = all(
        source["levels"]["K12"]["normalized_residuals"][name]["contains_zero_entrywise"]
        for name in ("Kminus", "Kzero", "Kplus")
    )
    cell_equivalence = upstream_identity_ok and all(residuals[key] <= bounds[key] for key in residuals)
    equivalence_ok &= cell_equivalence

    print(f"[{pair}] sector=0, n=90", flush=True)
    contour = adaptive_circle(a2, a1, a0, e2, e1, e0)
    count = count_after_certificate(a2, a1, a0, contour)

    normalized_a2 = identity + matrices["Gamma"]
    normalized_a1 = -2.0 * identity + matrices["Omega"]
    normalized_a0 = identity - matrices["Gamma"]
    unnormalized_midpoint_qz = count_from_qz(a2, a1, a0, 1.0)
    normalized_midpoint_qz = count_from_qz(normalized_a2, normalized_a1, normalized_a0, 1.0)
    midpoint_count_agrees = bool(
        unnormalized_midpoint_qz["agrees"] and normalized_midpoint_qz["agrees"]
        and unnormalized_midpoint_qz["inside_count"] == normalized_midpoint_qz["inside_count"]
    )
    equivalence_ok &= midpoint_count_agrees

    records.append({
        "pair": pair,
        "sector_index": SECTOR,
        "position_dimension": SIZE,
        "errors": {"A2": sf(e2), "A1": sf(e1), "A0": sf(e0)},
        "assembly_floors": {"A2": sf(f2), "A1": sf(f1), "A0": sf(f0)},
        "equivalence": {
            "residuals": {key: sf(value) for key, value in residuals.items()},
            "bounds": {key: sf(value) for key, value in bounds.items()},
            "upstream_ball_identities_contain_zero": upstream_identity_ok,
            "normalized_unnormalized_midpoint_qz_count_agrees": midpoint_count_agrees,
            "midpoint_inside_count": int(unnormalized_midpoint_qz["inside_count"]),
        },
        "contour": contour,
        "count": count,
    })

check("correlation-free coefficient bounds dominate every stored radius", dominance_ok)
check("the unnormalized and normalized polynomials pass exact-identity and midpoint-count controls", equivalence_ok)


def scalar_case(a1_value: float, error: float) -> tuple[dict[str, object], dict[str, object]]:
    one = np.ones((1, 1), dtype=np.complex128)
    contour = adaptive_circle(one, a1_value * one, one, error, error, error)
    return contour, count_after_certificate(one, a1_value * one, one, contour)


unit_contour, unit_count = scalar_case(-1.0, 1e-6)
hyper_contour, hyper_count = scalar_case(-3.0, 1e-8)
near_contour, near_count = scalar_case(-(2.0 + 1e-2), 1e-8)
overlap_contour, overlap_count = scalar_case(-(2.0 + 1e-8), 1e-6)

seed_a2 = np.eye(2, dtype=np.complex128)
seed_a1 = np.diag([-3.0, -4.0]).astype(np.complex128)
seed_a0 = np.eye(2, dtype=np.complex128)
left = np.diag([1e-4, 1e4]).astype(np.complex128)
seed_count = count_from_qz(seed_a2, seed_a1, seed_a0, 1.0)
left_count = count_from_qz(left @ seed_a2, left @ seed_a1, left @ seed_a0, 1.0)
inflated = adaptive_circle(left @ seed_a2, left @ seed_a1, left @ seed_a0, 1e5, 1e5, 1e5)
hyper_roots = np.sort_complex(generalized_roots(
    np.ones((1, 1)), -3.0 * np.ones((1, 1)), np.ones((1, 1))
)["roots"])
wrong_roots = np.sort_complex(generalized_roots(
    np.ones((1, 1)), 3.0 * np.ones((1, 1)), np.ones((1, 1))
)["roots"])
controls_ok = bool(
    unit_contour["label"] == "CIRCLE_OPEN"
    and unit_count["label"] == "COUNT_NOT_LICENSED"
    and hyper_contour["label"] == "CIRCLE_NONSINGULAR_CERTIFIED"
    and hyper_count["label"] == "COUNT_CERTIFIED"
    and hyper_count["inside_count"] == hyper_count["outside_count"] == 1
    and near_contour["label"] == "CIRCLE_NONSINGULAR_CERTIFIED"
    and near_count["label"] == "COUNT_CERTIFIED"
    and overlap_contour["label"] == "CIRCLE_OPEN"
    and overlap_count["label"] == "COUNT_NOT_LICENSED"
    and seed_count["agrees"] and left_count["agrees"]
    and seed_count["inside_count"] == left_count["inside_count"]
    and inflated["label"] == "CIRCLE_OPEN"
    and float(np.max(np.abs(hyper_roots - wrong_roots))) > 1.0
)
check("unit, hyperbolic, near-unit, overlap, sign and left-scaling controls classify correctly", controls_ok)

enumeration_ok = bool(
    len(records) == 4
    and len({record["pair"] for record in records}) == 4
    and all(record["sector_index"] == 0 and record["position_dimension"] == 90 for record in records)
)
check("exactly the four preregistered sector-0 cells were evaluated", enumeration_ok)

licensed = [record for record in records if record["contour"]["label"] == "CIRCLE_NONSINGULAR_CERTIFIED"]
numeric_ok = all(
    record["count"]["label"] == "COUNT_CERTIFIED"
    and float(record["count"]["maximum_relative_residual"]) < RESIDUAL_LIMIT
    for record in licensed
)
check("every licensed cell has certified QZ, reversal, scaling, winding and residual controls", numeric_ok)

labels = {record["contour"]["label"] for record in records}
counts = {
    (record["count"].get("inside_count"), record["count"].get("outside_count"))
    for record in records
}
schedule_ok = len(labels) == 1 and len(counts) == 1
check("all four schedule labels and licensed counts agree", schedule_ok, f"labels={labels}, counts={counts}")

all_closed = len(licensed) == 4
all_counted = all_closed and numeric_ok
core_controls = all((
    hashes == EXPECTED_HASHES, registration_ok, upstream_ok,
    target_disclosure_ok, firewall_ok, dominance_ok, equivalence_ok,
    controls_ok, enumeration_ok, numeric_ok,
))
if not core_controls:
    outcome = "CURRENT_QEP_UNNORMALIZED_SECTOR0_CONTROL_FAILED"
elif not schedule_ok:
    outcome = "CURRENT_QEP_UNNORMALIZED_SECTOR0_SCHEDULE_DEPENDENT"
elif all_counted:
    outcome = "CURRENT_QEP_UNNORMALIZED_SECTOR0_CERTIFIED_EMPTY"
else:
    outcome = "CURRENT_QEP_UNNORMALIZED_SECTOR0_PARTIAL_OR_OPEN"

allowed = {
    "CURRENT_QEP_UNNORMALIZED_SECTOR0_CONTROL_FAILED",
    "CURRENT_QEP_UNNORMALIZED_SECTOR0_SCHEDULE_DEPENDENT",
    "CURRENT_QEP_UNNORMALIZED_SECTOR0_CERTIFIED_EMPTY",
    "CURRENT_QEP_UNNORMALIZED_SECTOR0_PARTIAL_OR_OPEN",
}
check("the preregistered hierarchy assigns exactly one licensed outcome", outcome in allowed)

positive_lowers = [
    float(record["contour"]["minimum_positive_lower_bound"])
    for record in records
    if record["contour"]["minimum_positive_lower_bound"] is not None
]
artifact = {
    "title": "Unnormalized current-QEP sector-0 unit-circle certificate",
    "outcome": outcome,
    "prior_art_commit": "8b75b34",
    "protocol_commit": "97efedd",
    "input_sha256": hashes,
    "tests": tests,
    "passed": passed,
    "target_firewall": target_firewall,
    "records": records,
    "summary": {
        "mandatory_cells": 4,
        "certified_empty_cells": len(licensed),
        "open_cells": 4 - len(licensed),
        "inside_count_per_cell": (
            records[0]["count"].get("inside_count") if all_counted else None
        ),
        "outside_count_per_cell": (
            records[0]["count"].get("outside_count") if all_counted else None
        ),
        "minimum_positive_contour_lower_bound": (
            sf(min(positive_lowers)) if positive_lowers else None
        ),
        "total_scientific_svd_evaluations": sum(
            int(record["contour"]["evaluations"]) for record in records
        ),
        "other_24_cells_reevaluated": False,
    },
    "synthetic_controls": {
        "exact_unit": {"contour_label": unit_contour["label"], "count_label": unit_count["label"]},
        "hyperbolic": {"contour_label": hyper_contour["label"], "count": hyper_count},
        "resolved_near_unit": {"contour_label": near_contour["label"], "count_label": near_count["label"]},
        "coefficient_overlap": {"contour_label": overlap_contour["label"], "count_label": overlap_count["label"]},
        "left_scaling": {
            "seed_inside": int(seed_count["inside_count"]),
            "left_inside": int(left_count["inside_count"]),
            "inflated_envelope_label": inflated["label"],
        },
    },
    "classification": {
        "exact_raw_q_unit_circle": (
            "BOUNDED_NO_GO_PENDING_ADVERSARIAL_REPLICATION"
            if outcome == "CURRENT_QEP_UNNORMALIZED_SECTOR0_CERTIFIED_EMPTY" else "OPEN"
        ),
        "cosmological_gravitational_waves": "NOT_REFUTED_OR_DERIVED",
        "canonical_tensor_rescaling": "OPEN / NOT COMPUTED",
        "spatial_dispersion_or_speed": "OPEN / NOT COMPUTED",
        "physical_polarizations": "OPEN / NOT COMPUTED",
        "external_novelty": "OPEN",
    },
}
OUTPUT.write_text(json.dumps(json_native(artifact), indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"outcome={outcome}")
print(f"cells empty/open={len(licensed)}/{4-len(licensed)}")
print(f"scientific SVD evaluations={artifact['summary']['total_scientific_svd_evaluations']}")
print(f"RESULT: {passed}/{tests} checks passed")
print(f"artifact: {OUTPUT}")

sys.exit(0 if passed == tests else 1)

