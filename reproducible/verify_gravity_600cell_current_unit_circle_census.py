#!/usr/bin/env python3
"""Adaptive whole-contour unit-circle census for the current full QEP.

The decisive step covers |z|=1 by singular-value lower bounds.  Approximate
root moduli are never used to assert exact unit-circle membership.

Prior-art commits: 8d46ce9, 90cc2cc.
Protocol commit: 7e6cdd3.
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


mp.mp.dps = 100
I = mp.mpc(0, 1)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

from commons.cell600 import build_600cell  # noqa: E402


PRIOR_ART = ROOT / "docs/gravity/gravity_600cell_current_unit_circle_census_prior_art.md"
PROTOCOL = ROOT / "docs/gravity/gravity_600cell_current_unit_circle_census_protocol.md"
JACOBI_JSON = HERE / "gravity_600cell_finite_height_jacobi.json"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
JACOBI_SOURCE = HERE / "verify_gravity_600cell_finite_height_jacobi.py"
CURVATURE_JSON = HERE / "gravity_600cell_current_intrinsic_curvature_carrier.json"
CURVATURE_SOURCE = HERE / "verify_gravity_600cell_current_intrinsic_curvature_carrier.py"
FULL_QEP_JSON = HERE / "gravity_600cell_current_full_qep_replication.json"
FULL_QEP_SOURCE = HERE / "verify_gravity_600cell_current_full_qep_replication.py"
DISCLOSED_JSON = HERE / "gravity_600cell_finite_height_shape_recurrence.json"
DISCLOSED_SOURCE = HERE / "verify_gravity_600cell_finite_height_shape_recurrence.py"
GEOMETRY_SOURCE = HERE / "verify_gravity_global_regge_orbits.py"
SECTOR_SOURCE = HERE / "verify_gravity_600cell_dust_full_boundary_tangent.py"
COMMONS_SOURCE = ROOT / "commons/cell600.py"
RUN_ALL = HERE / "run_all.py"
OUTPUT = HERE / "gravity_600cell_current_unit_circle_census.json"

PRIOR_ART_COMMITS = ("8d46ce9", "90cc2cc")
PROTOCOL_COMMIT = "7e6cdd3"
EXPECTED_HASHES = {
    "prior_art": "4fe6e577f4c889cfbe384cbb55b2b1e2d0aa3f44a1f16ce125502e9644362e6b",
    "protocol": "429cced9f07a8e4f792961d6421a1c54c6936c2199cf579a3bfd74eb69e85bf9",
    "jacobi_json": "3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036",
    "jacobi_npz": "64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a",
    "jacobi_source": "c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290",
    "curvature_json": "4b16e97efbd1cb5acfbe19ed838e6c9d1173cd2b1c8fc0995286364d2c79326b",
    "curvature_source": "cefe048d0aca8ae2538d85eb0b54f3dfa8ece1a722e467dea511d93beb5534c0",
    "full_qep_json": "2008d88e6aab510cf9c60aeddefd298340ca392b3651851b64fbf4adf1fb448d",
    "full_qep_source": "a40de54d9b312a191b87125b0e761af38e7587d380adb406c4de21529073a2e8",
    "disclosed_json": "4fe7467fef4674e7ce78e05fa2fc82287a1dcbbbcf89b1aaade821bd2f410ae5",
    "disclosed_source": "b993895109eab3161dced9a76422c5cd944ebb1b2b520ce0d1d0b4751a80f396",
    "geometry_source": "ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf",
    "sector_source": "c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571",
    "commons_source": "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
}

PAIRS = ("even_even", "even_odd", "odd_even", "odd_odd")
DIMENSIONS = (3, 2, 2, 2, 1, 1, 1)
QUOTIENT_DIMENSIONS = (90, 60, 60, 60, 30, 30, 29)
MATRIX_NAMES = ("M", "N", "V", "Gamma", "Omega")
INITIAL_INTERVALS = 256
MAX_DEPTH = 36
MACHINE_EPSILON = np.finfo(float).eps
RESIDUAL_LIMIT = 1e-10
WINDING_GRIDS = tuple(2**power for power in range(12, 19))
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


def compact_synthetic_contour(contour: dict[str, object]) -> dict[str, object]:
    """Bound artifact size without changing any synthetic-control decision."""
    result = dict(contour)
    intervals = list(result.get("open_intervals", []))
    if len(intervals) <= 16:
        return result
    canonical = json.dumps(
        json_native(intervals), separators=(",", ":"), sort_keys=True
    ).encode()
    result["open_intervals"] = {
        "stored_completely": False,
        "count": len(intervals),
        "sha256": hashlib.sha256(canonical).hexdigest(),
        "first_eight": intervals[:8],
        "last_eight": intervals[-8:],
    }
    return result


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


def merge_open_intervals(intervals: list[dict[str, object]]) -> list[dict[str, object]]:
    if not intervals:
        return []
    ordered = sorted(intervals, key=lambda item: (float(item["lower_angle"]), float(item["upper_angle"])))
    merged: list[dict[str, object]] = []
    for item in ordered:
        if merged and abs(float(item["lower_angle"]) - float(merged[-1]["upper_angle"])) <= 1e-15:
            previous = merged[-1]
            previous["upper_angle"] = item["upper_angle"]
            previous["leaf_count"] = int(previous["leaf_count"]) + int(item["leaf_count"])
            previous["maximum_depth"] = max(int(previous["maximum_depth"]), int(item["maximum_depth"]))
            previous["minimum_sample_singular"] = min(
                float(previous["minimum_sample_singular"]), float(item["minimum_sample_singular"])
            )
            previous["minimum_lower_bound"] = min(
                float(previous["minimum_lower_bound"]), float(item["minimum_lower_bound"])
            )
        else:
            merged.append(dict(item))
    return merged


def adaptive_circle(
    a2: np.ndarray,
    a1: np.ndarray,
    a0: np.ndarray,
    e2: float,
    e1: float,
    e0: float,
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
    scaled_numerical_error = float(
        4000 * MACHINE_EPSILON * size
        * max(1.0, 7.0 * (norm2 + norm1 + norm0))
    )
    step = 2.0 * math.pi / INITIAL_INTERVALS
    stack = [
        ((index + 0.5) * step, 0.5 * step, 0)
        for index in reversed(range(INITIAL_INTERVALS))
    ]
    open_leaves: list[dict[str, object]] = []
    evaluations = 0
    resolved_intervals = 0
    minimum_positive_lower = math.inf
    minimum_sample = math.inf
    minimum_separation_ratio = math.inf
    minimum_scaled_separation_ratio = math.inf
    maximum_depth_seen = 0

    while stack:
        center, half_width, depth = stack.pop()
        maximum_depth_seen = max(maximum_depth_seen, depth)
        z_value = complex(math.cos(center), math.sin(center))
        singular = la.svdvals(q_value(a2, a1, a0, z_value))
        sample = float(singular[-1])
        evaluations += 1
        arc = float(
            2.0 * math.sin(half_width) * norm2
            + 2.0 * math.sin(half_width / 2.0) * norm1
        )
        uncertainty = arc + coefficient_error + numerical_error
        lower = sample - uncertainty
        ratio = sample / uncertainty if uncertainty > 0 else math.inf
        scaled_uncertainty = 7.0 * (arc + coefficient_error) + scaled_numerical_error
        scaled_ratio = 7.0 * sample / scaled_uncertainty if scaled_uncertainty > 0 else math.inf
        minimum_sample = min(minimum_sample, sample)
        minimum_separation_ratio = min(minimum_separation_ratio, ratio)
        minimum_scaled_separation_ratio = min(minimum_scaled_separation_ratio, scaled_ratio)
        if lower > 0:
            resolved_intervals += 1
            minimum_positive_lower = min(minimum_positive_lower, lower)
            continue

        stop = depth >= MAX_DEPTH or arc <= coefficient_error + numerical_error
        if stop:
            open_leaves.append({
                "lower_angle": center - half_width,
                "upper_angle": center + half_width,
                "leaf_count": 1,
                "maximum_depth": depth,
                "minimum_sample_singular": sample,
                "minimum_lower_bound": lower,
                "arc_error": arc,
            })
            continue

        child_half = half_width / 2.0
        stack.append((center + child_half, child_half, depth + 1))
        stack.append((center - child_half, child_half, depth + 1))

    merged = merge_open_intervals(open_leaves)
    return {
        "label": "CIRCLE_NONSINGULAR_CERTIFIED" if not open_leaves else "CIRCLE_OPEN",
        "initial_intervals": INITIAL_INTERVALS,
        "maximum_depth_allowed": MAX_DEPTH,
        "maximum_depth_seen": maximum_depth_seen,
        "evaluations": evaluations,
        "resolved_leaf_intervals": resolved_intervals,
        "open_leaf_count": len(open_leaves),
        "open_merged_count": len(merged),
        "open_intervals": [
            {
                key: (sf(value) if isinstance(value, float) else value)
                for key, value in item.items()
            }
            for item in merged
        ],
        "minimum_sample_singular": sf(minimum_sample),
        "minimum_positive_lower_bound": None if math.isinf(minimum_positive_lower) else sf(minimum_positive_lower),
        "minimum_separation_ratio": sf(minimum_separation_ratio),
        "minimum_scaled_separation_ratio": sf(minimum_scaled_separation_ratio),
        "coefficient_error": sf(coefficient_error),
        "numerical_error": sf(numerical_error),
        "norms": [sf(norm2), sf(norm1), sf(norm0)],
    }


def winding_pair(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray, expected: int
) -> dict[str, object]:
    previous = None
    records = []
    accepted = False
    for grid in WINDING_GRIDS:
        current = winding_count(a2, a1, a0, 1.0, grid)
        records.append({"grid_size": grid, **current})
        if previous is not None:
            accepted = bool(
                previous["nonsingular"]
                and current["nonsingular"]
                and previous["integer_error"] < 1e-6
                and current["integer_error"] < 1e-6
                and previous["count"] == current["count"] == expected
                and previous["maximum_phase_step"] < math.pi / 2.0
                and current["maximum_phase_step"] < math.pi / 2.0
            )
            if accepted:
                break
        previous = current
    return {"passed": accepted, "records": records}


def certified_count(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray,
    contour: dict[str, object],
) -> dict[str, object]:
    if contour["label"] != "CIRCLE_NONSINGULAR_CERTIFIED":
        return {"label": "COUNT_NOT_LICENSED"}
    qz = count_from_qz(a2, a1, a0, 1.0)
    inside = int(qz["inside_count"])
    winding = winding_pair(a2, a1, a0, inside)
    scaled = count_from_qz(7.0 * a2, 7.0 * a1, 7.0 * a0, 1.0)
    original_ratio = float(contour["minimum_separation_ratio"])
    scaled_ratio = float(contour["minimum_scaled_separation_ratio"])
    scaling_ok = bool(
        scaled["agrees"]
        and scaled["inside_count"] == inside
        and scaled["all_finite"]
        and abs(scaled_ratio - original_ratio)
        <= 1e-9 * max(1.0, abs(original_ratio))
    )
    ok = bool(
        qz["agrees"]
        and qz["all_finite"]
        and qz["maximum_relative_residual"] < RESIDUAL_LIMIT
        and winding["passed"]
        and scaling_ok
    )
    return {
        "label": "COUNT_CERTIFIED" if ok else "COUNT_OPEN",
        "inside_count": inside if ok else None,
        "outside_count": 2 * a0.shape[0] - inside if ok else None,
        "qz_counts": list(qz["counts"]),
        "qz_agrees": qz["agrees"],
        "qz_all_finite": qz["all_finite"],
        "minimum_beta": sf(qz["minimum_beta"]),
        "maximum_relative_residual": sf(qz["maximum_relative_residual"]),
        "winding": winding,
        "scaling_control": {
            "qz_counts": list(scaled["counts"]),
            "minimum_ratio": sf(scaled_ratio),
            "passed": scaling_ok,
        },
    }


# Load the already-audited algebraic helpers without executing either source.
load_named_functions(
    FULL_QEP_SOURCE,
    {
        "operator_norm", "registry_inventory", "quotient_coordinates",
        "q_value", "generalized_roots", "count_from_qz", "winding_count",
    },
)
load_named_functions(
    DISCLOSED_SOURCE,
    {"rank_mod_prime", "group_index", "edge_image", "reconstruct_carrier"},
)


print("=" * 78)
print("CURRENT FULL-QEP UNIT-CIRCLE ADAPTIVE CENSUS")
print("=" * 78)

hashes = {
    "prior_art": sha256(PRIOR_ART),
    "protocol": sha256(PROTOCOL),
    "jacobi_json": sha256(JACOBI_JSON),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "jacobi_source": sha256(JACOBI_SOURCE),
    "curvature_json": sha256(CURVATURE_JSON),
    "curvature_source": sha256(CURVATURE_SOURCE),
    "full_qep_json": sha256(FULL_QEP_JSON),
    "full_qep_source": sha256(FULL_QEP_SOURCE),
    "disclosed_json": sha256(DISCLOSED_JSON),
    "disclosed_source": sha256(DISCLOSED_SOURCE),
    "geometry_source": sha256(GEOMETRY_SOURCE),
    "sector_source": sha256(SECTOR_SOURCE),
    "commons_source": sha256(COMMONS_SOURCE),
}
jacobi = json.loads(JACOBI_JSON.read_text())
curvature = json.loads(CURVATURE_JSON.read_text())
full_qep = json.loads(FULL_QEP_JSON.read_text())
disclosed = json.loads(DISCLOSED_JSON.read_text())
archive = np.load(JACOBI_NPZ, allow_pickle=False)
scripts, registry_duplicates = registry_inventory(RUN_ALL)
verifier_name = Path(__file__).name

check("all preregistered inputs retain their frozen hashes", hashes == EXPECTED_HASHES, str(hashes))
registration_ok = scripts.count(verifier_name) == 1 and not registry_duplicates
check(
    "the verifier is registered exactly once and the registry has no duplicates",
    registration_ok,
    f"count={scripts.count(verifier_name)}, duplicates={registry_duplicates}",
)

expected_keys = {
    f"{pair}_sector{sector}_K12_{matrix}_{field}"
    for pair in PAIRS for sector in range(7)
    for matrix in MATRIX_NAMES for field in ("midpoint", "radii")
}
upstream_ok = bool(
    jacobi.get("outcome") == "CURRENT_BRANCH_JACOBI_CERTIFIED"
    and jacobi.get("passed") == jacobi.get("tests") == 12
    and set(archive.files) == expected_keys
    and curvature.get("outcome") == "CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY"
    and curvature.get("passed") == curvature.get("tests") == 15
    and full_qep.get("outcome") == "CURRENT_FULL_QEP_UNIVERSAL_NONEXPANSION_BOUNDED_NO_GO"
    and full_qep.get("passed") == full_qep.get("tests") == 12
    and disclosed.get("outcome") == "CURRENT_SHAPE_RECURRENCE_CONTROL_FAILED"
    and disclosed.get("root_counts", {}).get("full_classifications")
    == {"EXPANDING_RESOLVED": 72, "MODULUS_OPEN": 572, "UNIT_CONSISTENT": 2236}
)
check("all frozen upstream outcomes and the disclosed coarse census load", upstream_ok)

target_firewall = {
    "mandatory_cells": 28,
    "direct_roots": 2872,
    "irrep_weighted_roots": 5752,
    "previous_counts_disclosed": True,
    "root_value_loaded_before_protocol": False,
    "spatial_operator_loaded": False,
    "continuum_harmonic_loaded": False,
    "desired_unit_count_loaded": False,
    "polarization_target_loaded": False,
    "speed_or_planck_loaded": False,
    "particle_input_loaded": False,
}
firewall_ok = bool(
    target_firewall["mandatory_cells"] == 28
    and target_firewall["direct_roots"] == 2872
    and target_firewall["irrep_weighted_roots"] == 5752
    and target_firewall["previous_counts_disclosed"]
    and not any(
        target_firewall[key]
        for key in target_firewall
        if key not in {"mandatory_cells", "direct_roots", "irrep_weighted_roots", "previous_counts_disclosed"}
    )
)
check("the target firewall and exact look-elsewhere counts are frozen", firewall_ok)

carrier = reconstruct_carrier()
sector_residual = max(
    value for key, value in carrier["sector_control"].items()
    if key.startswith("maximum_")
)
constancy = {}
for sector_index, sector in enumerate(carrier["sectors"]):
    if int(sector["dimension"]) != 1:
        continue
    values = np.asarray([complex(sector["basis"][row, 0]) for row in range(24)])
    phase = values[0] / abs(values[0])
    aligned = values / phase
    constancy[sector_index] = float(np.max(np.abs(aligned - np.mean(aligned))))
trivial_candidates = [index for index, value in constancy.items() if value < 1e-70]
trivial_sector = trivial_candidates[0] if len(trivial_candidates) == 1 else -1
geometry_ok = bool(
    carrier["geometry_ok"]
    and carrier["rank_mod_101"] == carrier["rank_mod_1000003"] == 120
    and tuple(int(sector["dimension"]) for sector in carrier["sectors"]) == DIMENSIONS
    and sector_residual < mp.mpf("1e-70")
    and trivial_candidates == [6]
)
check("the exact carrier and unique trivial sector reconstruct", geometry_ok, str(trivial_candidates))

quotient_controls = []
quotient_dimensions = []
for sector_index, dimension in enumerate(DIMENSIONS):
    size = 30 * dimension
    d_matrix, l_matrix = quotient_coordinates(size, sector_index == trivial_sector)
    quotient_dimensions.append(d_matrix.shape[1])
    quotient_controls.append(bool(
        la.norm(l_matrix @ d_matrix - np.eye(d_matrix.shape[1]), 2) < 1e-13
        and (sector_index != trivial_sector or la.norm(l_matrix @ np.ones(size), 2) < 1e-13)
    ))
direct_quotient_dimension = sum(quotient_dimensions)
weighted_quotient_dimension = sum(
    d * q for d, q in zip(DIMENSIONS, quotient_dimensions)
)
quotient_ok = bool(
    all(quotient_controls)
    and tuple(quotient_dimensions) == QUOTIENT_DIMENSIONS
    and direct_quotient_dimension == 359
    and weighted_quotient_dimension == 719
)
check(
    "fixed difference coordinates reproduce the exact 359/719 quotient",
    quotient_ok,
    str(quotient_dimensions),
)

source_cells = {
    (pair, int(record["sector_index"])): record
    for pair in PAIRS for record in jacobi["pairs"][pair]
}
records = []
runtime_polynomials = {}
source_errors_ok = True
scale_leakage_ok = True

for pair in PAIRS:
    for sector_index, dimension in enumerate(DIMENSIONS):
        size = 30 * dimension
        d_matrix, l_matrix = quotient_coordinates(size, sector_index == trivial_sector)
        norm_d = operator_norm(d_matrix)
        norm_l = operator_norm(l_matrix)
        source = source_cells[(pair, sector_index)]
        matrices = {}
        errors = {}
        leakage = {}
        for name in ("Gamma", "Omega"):
            prefix = f"{pair}_sector{sector_index}_K12_{name}"
            matrix = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
            radii = np.asarray(archive[f"{prefix}_radii"], dtype=float)
            source_error = float(source["matrix_errors"][name]["epsilon"])
            source_floor = 1000 * MACHINE_EPSILON * size * max(1.0, operator_norm(matrix))
            source_errors_ok &= source_error + 1e-30 >= la.norm(radii, "fro") + source_floor
            quotient_matrix = l_matrix @ matrix @ d_matrix
            quotient_roundoff = float(
                2000 * MACHINE_EPSILON * size
                * max(1.0, norm_l * operator_norm(matrix) * norm_d)
            )
            quotient_error = norm_l * source_error * norm_d + quotient_roundoff
            matrices[name] = quotient_matrix
            errors[name] = quotient_error
            if sector_index == trivial_sector:
                ones = np.ones(size, dtype=np.complex128)
                residual = la.norm(l_matrix @ matrix @ ones)
                bound = float(
                    norm_l * source_error * la.norm(ones)
                    + 2000 * MACHINE_EPSILON * size
                    * max(1.0, norm_l * operator_norm(matrix) * la.norm(ones))
                )
                scale_leakage_ok &= residual <= bound
                leakage[name] = {"residual": sf(residual), "bound": sf(bound)}

        identity = np.eye(d_matrix.shape[1], dtype=np.complex128)
        a2 = identity + matrices["Gamma"]
        a1 = -2.0 * identity + matrices["Omega"]
        a0 = identity - matrices["Gamma"]
        print(f"[{pair}] sector={sector_index}, n={a0.shape[0]}", flush=True)
        contour = adaptive_circle(a2, a1, a0, errors["Gamma"], errors["Omega"], errors["Gamma"])
        count = certified_count(a2, a1, a0, contour)
        runtime_polynomials[(pair, sector_index)] = (a2, a1, a0)
        records.append({
            "pair": pair,
            "sector_index": sector_index,
            "irrep_dimension": dimension,
            "quotient_dimension": int(a0.shape[0]),
            "scale_leakage": leakage,
            "epsilon_A2": sf(errors["Gamma"]),
            "epsilon_A1": sf(errors["Omega"]),
            "epsilon_A0": sf(errors["Gamma"]),
            "contour": contour,
            "count": count,
        })

check("source errors dominate archive radii and quotient roundoff", source_errors_ok)
check("the exact scale line has zero-consistent quotient leakage", scale_leakage_ok)

def scalar_analysis(a1_value: float, error: float) -> tuple[dict[str, object], dict[str, object]]:
    one = np.ones((1, 1), dtype=np.complex128)
    contour = adaptive_circle(one, a1_value * one, one, error, error, error)
    return contour, certified_count(one, a1_value * one, one, contour)


unit_contour, unit_count = scalar_analysis(-1.0, 1e-14)
hyper_contour, hyper_count = scalar_analysis(-3.0, 1e-14)
near_contour, near_count = scalar_analysis(-(2.0 + 1e-4), 1e-12)
overlap_contour, overlap_count = scalar_analysis(-(2.0 + 1e-14), 1e-12)
hyper_roots = np.sort_complex(generalized_roots(
    np.ones((1, 1)), -3.0 * np.ones((1, 1)), np.ones((1, 1))
)["roots"])
wrong_roots = np.sort_complex(generalized_roots(
    np.ones((1, 1)), 3.0 * np.ones((1, 1)), np.ones((1, 1))
)["roots"])
sign_detected = float(np.max(np.abs(hyper_roots - wrong_roots))) > 1.0
synthetic_ok = bool(
    unit_contour["label"] == "CIRCLE_OPEN"
    and unit_count["label"] == "COUNT_NOT_LICENSED"
    and hyper_contour["label"] == "CIRCLE_NONSINGULAR_CERTIFIED"
    and hyper_count["label"] == "COUNT_CERTIFIED"
    and hyper_count["inside_count"] == hyper_count["outside_count"] == 1
    and near_contour["label"] == "CIRCLE_NONSINGULAR_CERTIFIED"
    and near_count["label"] == "COUNT_CERTIFIED"
    and overlap_contour["label"] == "CIRCLE_OPEN"
    and overlap_count["label"] == "COUNT_NOT_LICENSED"
    and sign_detected
)
check("exact-unit, hyperbolic, near-unit and sign controls classify correctly", synthetic_ok)

complete_ok = bool(
    len(records) == len({(record["pair"], record["sector_index"]) for record in records}) == 28
    and all(record["quotient_dimension"] == QUOTIENT_DIMENSIONS[record["sector_index"]] for record in records)
)
check("all 28 mandatory quotient polynomials are present exactly once", complete_ok)

certified_records = [record for record in records if record["contour"]["label"] == "CIRCLE_NONSINGULAR_CERTIFIED"]
open_records = [record for record in records if record["contour"]["label"] == "CIRCLE_OPEN"]
count_open_records = [record for record in certified_records if record["count"]["label"] != "COUNT_CERTIFIED"]
numeric_controls_ok = bool(
    all(
        record["count"]["qz_agrees"]
        and record["count"]["qz_all_finite"]
        and float(record["count"]["maximum_relative_residual"]) < RESIDUAL_LIMIT
        and record["count"]["winding"]["passed"]
        and record["count"]["scaling_control"]["passed"]
        for record in certified_records
        if record["count"]["label"] == "COUNT_CERTIFIED"
    )
)
check("every licensed count passes QZ, winding, residual and scale controls", numeric_controls_ok)

schedule_disagreements = {}
for sector in range(7):
    sector_records = [record for record in records if record["sector_index"] == sector]
    labels = {record["contour"]["label"] for record in sector_records}
    counts = {
        (record["count"].get("inside_count"), record["count"].get("outside_count"))
        for record in sector_records
    }
    if len(labels) != 1 or len(counts) != 1:
        schedule_disagreements[str(sector)] = {
            "labels": sorted(labels),
            "counts": sorted(counts, key=str),
        }
original_multiset = sorted(
    (
        record["pair"], record["sector_index"], record["contour"]["label"],
        record["count"].get("inside_count"), record["count"].get("outside_count"),
    )
    for record in records
)
reversed_multiset = sorted(
    (
        record["pair"], record["sector_index"], record["contour"]["label"],
        record["count"].get("inside_count"), record["count"].get("outside_count"),
    )
    for pair in reversed(PAIRS) for sector in reversed(range(7))
    for record in records
    if record["pair"] == pair and record["sector_index"] == sector
)
schedule_ok = not schedule_disagreements and original_multiset == reversed_multiset
check("schedule labels/counts and reversed enumeration agree", schedule_ok, str(schedule_disagreements))

f_operator = curvature.get("operators", {}).get("F", {})
curvature_implication_ok = bool(
    f_operator.get("rank") == 719
    and f_operator.get("nullity") == 1
    and f_operator.get("kernel") == "literal global scale line"
    and weighted_quotient_dimension == 719
)
check(
    "intrinsic curvature is injective on the exact scale quotient without per-root fitting",
    curvature_implication_ok,
)

all_contours_certified = len(certified_records) == 28
all_counts_certified = all_contours_certified and not count_open_records
if not all((hashes == EXPECTED_HASHES, registration_ok, upstream_ok, firewall_ok,
            geometry_ok, quotient_ok, source_errors_ok, scale_leakage_ok,
            synthetic_ok, complete_ok, numeric_controls_ok, curvature_implication_ok)):
    outcome = "CURRENT_QEP_UNIT_CIRCLE_CONTROL_FAILED"
elif not schedule_ok:
    outcome = "CURRENT_QEP_UNIT_CIRCLE_SCHEDULE_DEPENDENT"
elif all_counts_certified:
    outcome = "CURRENT_QEP_UNIT_CIRCLE_CERTIFIED_EMPTY"
elif all_contours_certified:
    outcome = "CURRENT_QEP_UNIT_CIRCLE_EMPTY_COUNT_OPEN"
else:
    outcome = "CURRENT_QEP_UNIT_CIRCLE_PARTIAL_OR_OPEN"

allowed_outcomes = {
    "CURRENT_QEP_UNIT_CIRCLE_CONTROL_FAILED",
    "CURRENT_QEP_UNIT_CIRCLE_SCHEDULE_DEPENDENT",
    "CURRENT_QEP_UNIT_CIRCLE_CERTIFIED_EMPTY",
    "CURRENT_QEP_UNIT_CIRCLE_EMPTY_COUNT_OPEN",
    "CURRENT_QEP_UNIT_CIRCLE_PARTIAL_OR_OPEN",
}
check("the preregistered hierarchy assigns exactly one licensed outcome", outcome in allowed_outcomes)

direct_totals = None
weighted_totals = None
if all_counts_certified:
    direct_totals = {
        "inside": sum(int(record["count"]["inside_count"]) for record in records),
        "outside": sum(int(record["count"]["outside_count"]) for record in records),
    }
    weighted_totals = {
        "inside": sum(
            int(record["irrep_dimension"]) * int(record["count"]["inside_count"])
            for record in records
        ),
        "outside": sum(
            int(record["irrep_dimension"]) * int(record["count"]["outside_count"])
            for record in records
        ),
    }

positive_lowers = [
    float(record["contour"]["minimum_positive_lower_bound"])
    for record in records
    if record["contour"]["minimum_positive_lower_bound"] is not None
]
maximum_residuals = [
    float(record["count"]["maximum_relative_residual"])
    for record in certified_records
    if record["count"]["label"] == "COUNT_CERTIFIED"
]
minimum_betas = [
    float(record["count"]["minimum_beta"])
    for record in certified_records
    if record["count"]["label"] == "COUNT_CERTIFIED"
]

artifact = {
    "title": "Adaptive unit-circle exclusion census of the current full QEP",
    "outcome": outcome,
    "prior_art_commits": list(PRIOR_ART_COMMITS),
    "protocol_commit": PROTOCOL_COMMIT,
    "input_sha256": hashes,
    "tests": tests,
    "passed": passed,
    "target_firewall": target_firewall,
    "geometry": {
        "f_vector": [120, 720, 1200, 600],
        "sector_dimensions": list(DIMENSIONS),
        "trivial_sector": trivial_sector,
        "basis_residual": mp.nstr(sector_residual, 30),
    },
    "quotient": {
        "dimensions": quotient_dimensions,
        "direct_dimension": direct_quotient_dimension,
        "irrep_weighted_dimension": weighted_quotient_dimension,
        "direct_root_attempts": 2872,
        "irrep_weighted_root_attempts": 5752,
    },
    "disclosed_previous_counts": disclosed["root_counts"]["full_classifications"],
    "records": records,
    "summary": {
        "certified_empty_cells": len(certified_records),
        "open_cells": len(open_records),
        "count_open_after_empty_certificate": len(count_open_records),
        "direct_totals": direct_totals,
        "irrep_weighted_totals": weighted_totals,
        "minimum_positive_contour_lower_bound": sf(min(positive_lowers)) if positive_lowers else None,
        "maximum_qep_relative_residual": sf(max(maximum_residuals)) if maximum_residuals else None,
        "minimum_generalized_beta": sf(min(minimum_betas)) if minimum_betas else None,
        "total_svd_evaluations": sum(int(record["contour"]["evaluations"]) for record in records),
    },
    "schedule_disagreements": schedule_disagreements,
    "synthetic_controls": {
        "exact_unit": {"contour": compact_synthetic_contour(unit_contour), "count": unit_count},
        "hyperbolic": {"contour": compact_synthetic_contour(hyper_contour), "count": hyper_count},
        "resolved_near_unit": {"contour": compact_synthetic_contour(near_contour), "count": near_count},
        "coefficient_overlap": {"contour": compact_synthetic_contour(overlap_contour), "count": overlap_count},
        "sign_change_detected": sign_detected,
    },
    "curvature_implication": {
        "F_rank": f_operator.get("rank"),
        "F_kernel": f_operator.get("kernel"),
        "quotient_injective": curvature_implication_ok,
        "per_root_response_recomputed": False,
        "licensed_claim": "every nonzero quotient root vector changes intrinsic deficits",
    },
    "classification": {
        "exact_raw_q_unit_circle": (
            "BOUNDED_NO_GO_PENDING_ADVERSARIAL_REPLICATION"
            if outcome == "CURRENT_QEP_UNIT_CIRCLE_CERTIFIED_EMPTY" else "OPEN"
        ),
        "cosmological_gravitational_waves": "NOT_REFUTED_OR_DERIVED",
        "canonical_rescaling": "OPEN / NOT COMPUTED",
        "spatial_dispersion_or_speed": "OPEN / NOT COMPUTED",
        "physical_polarizations": "OPEN / NOT COMPUTED",
        "external_novelty": "OPEN",
    },
}
OUTPUT.write_text(json.dumps(json_native(artifact), indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"outcome={outcome}")
print(f"cells empty/open={len(certified_records)}/{len(open_records)}")
print(f"direct totals={direct_totals}, weighted totals={weighted_totals}")
print(f"svd evaluations={artifact['summary']['total_svd_evaluations']}")
print(f"RESULT: {passed}/{tests} checks passed")
print(f"artifact: {OUTPUT}")

sys.exit(0 if passed == tests else 1)
