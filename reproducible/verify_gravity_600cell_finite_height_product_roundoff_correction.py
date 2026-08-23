#!/usr/bin/env python3
"""Repair and certify the omitted binary64 product-roundoff enclosure.

Correction protocol commit: 19d5b28.
The correction factor is frozen before this script constructs any corrected
radius.  No spatial or physical target is loaded.
"""

import hashlib
import io
import json
import math
from pathlib import Path
import zipfile

from flint import arb, acb, acb_mat, ctx
import numpy as np
import scipy.linalg as la


HERE = Path(__file__).resolve().parent
FIRST_NPZ = HERE / "gravity_600cell_finite_height_full_boundary_tangent.npz"
SECOND_NPZ = HERE / "gravity_600cell_finite_height_second_full_boundary_tangent.npz"
OUTPUT = HERE / "gravity_600cell_finite_height_product_roundoff_correction.json"
NUMERIC_OUTPUT = HERE / "gravity_600cell_finite_height_product_roundoff_correction.npz"
PROTOCOL_COMMIT = "19d5b28"
EXPECTED_HASHES = {
    "first_npz": "0c34f179821f9d0b74de4906051bbcb7149b4e79881410ea662241adc0aa19bf",
    "second_npz": "c80a1af93deddc9526c362a8a76eec5dfc4b8360440a1a69f73ca61a419aac9a",
}
PARITIES = ("even", "odd")
LEVELS = ("K01", "K12", "K23")
DIMENSIONS = (3, 2, 2, 2, 1, 1, 1)
POSITION_DIMS = tuple(30 * value for value in DIMENSIONS)
UNIT_ROUNDOFF = 2.0 ** -53
OPERATION_ALLOWANCE = 64
ctx.dps = 80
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


def serialize_float(value):
    value = float(value)
    if math.isnan(value):
        return "nan"
    if math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return f"{value:.17e}"


def radius_ball(midpoint, radius):
    center = arb(format(float(midpoint), ".17g"))
    if radius <= 0:
        return center
    return center + arb(0, format(float(radius), ".17g"))


def reenclose_binary_matrix(midpoint, radii):
    rows, columns = midpoint.shape
    matrix = acb_mat(rows, columns)
    for row in range(rows):
        for column in range(columns):
            value = complex(midpoint[row, column])
            stored = float(radii[row, column])
            real_radius = stored + 0.5 * abs(float(np.spacing(value.real)))
            imag_radius = stored + 0.5 * abs(float(np.spacing(value.imag)))
            matrix[row, column] = acb(
                radius_ball(value.real, real_radius),
                radius_ball(value.imag, imag_radius),
            )
    return matrix


def residual_stats(matrix):
    contains_zero = True
    resolved = False
    maximum_midpoint = 0.0
    maximum_radius = 0.0
    for row in range(matrix.nrows()):
        for column in range(matrix.ncols()):
            value = matrix[row, column]
            current = value.contains(0)
            contains_zero &= current
            resolved |= not current
            midpoint = complex(float(value.real.mid()), float(value.imag.mid()))
            radius = math.hypot(
                float(value.real.rad().upper()), float(value.imag.rad().upper())
            )
            maximum_midpoint = max(maximum_midpoint, abs(midpoint))
            maximum_radius = max(maximum_radius, radius)
    return {
        "contains_zero_entrywise": bool(contains_zero),
        "has_resolved_nonzero_entry": bool(resolved),
        "maximum_midpoint_modulus": serialize_float(maximum_midpoint),
        "maximum_radius": serialize_float(maximum_radius),
    }


def deterministic_npz(path, arrays):
    temporary = path.with_suffix(path.suffix + ".tmp")
    with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name in sorted(arrays):
            buffer = io.BytesIO()
            np.lib.format.write_array(buffer, np.asarray(arrays[name]), allow_pickle=False)
            info = zipfile.ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            archive.writestr(info, buffer.getvalue())
    temporary.replace(path)


def expected_first_keys():
    return {
        f"{parity}_sector{sector}_{level}_{kind}_{field}"
        for parity in PARITIES for sector in range(7) for level in LEVELS
        for kind in ("tangent", "defect") for field in ("midpoint", "radii")
    }


def expected_second_keys():
    direct = {
        f"{parity}_sector{sector}_{scale}_{level}_{kind}_{field}"
        for parity in PARITIES for sector in range(7)
        for scale in ("normalized", "physical") for level in LEVELS
        for kind in ("tangent", "defect") for field in ("midpoint", "radii")
    }
    products = {
        f"product_{left}_{right}_sector{sector}_{level}_{kind}_{field}"
        for left in PARITIES for right in PARITIES for sector in range(7)
        for level in LEVELS for kind in ("tangent", "defect")
        for field in ("midpoint", "radii")
    }
    return direct | products


print("=" * 78)
print("FINITE-HEIGHT PRODUCT ROUNDOFF ENCLOSURE CORRECTION")
print("=" * 78)

hashes = {"first_npz": sha256(FIRST_NPZ), "second_npz": sha256(SECOND_NPZ)}
first = np.load(FIRST_NPZ)
second = np.load(SECOND_NPZ)
provenance_ok = hashes == EXPECTED_HASHES
schema_ok = (
    len(first.files) == 168 and set(first.files) == expected_first_keys()
    and len(second.files) == 672 and set(second.files) == expected_second_keys()
)
check("both input archives have exact frozen provenance", provenance_ok, str(hashes))
check("both input archives retain their exact schemas", schema_ok)

records = []
arrays = {}
all_corrected_overlap = True
uncorrected_failure_count = 0
finite_normal_ok = True
corrupt_control_detected = False
minimum_corrected_radius = math.inf
maximum_corrected_radius = 0.0
minimum_old_positive_radius = math.inf
maximum_ratio = 0.0

for left_parity in PARITIES:
    for right_parity in PARITIES:
        pair = f"{left_parity}_{right_parity}"
        for sector, size in enumerate(POSITION_DIMS):
            print(f"[{pair}] sector {sector + 1}/7 n={size}", flush=True)
            for level in LEVELS:
                first_prefix = f"{left_parity}_sector{sector}_{level}_tangent"
                second_prefix = f"{right_parity}_sector{sector}_physical_{level}_tangent"
                product_prefix = f"product_{pair}_sector{sector}_{level}_tangent"
                right_mid = np.asarray(first[f"{first_prefix}_midpoint"])
                right_rad = np.asarray(first[f"{first_prefix}_radii"])
                left_mid = np.asarray(second[f"{second_prefix}_midpoint"])
                left_rad = np.asarray(second[f"{second_prefix}_radii"])
                old_mid = np.asarray(second[f"{product_prefix}_midpoint"])
                old_rad = np.asarray(second[f"{product_prefix}_radii"])

                inner = left_mid.shape[1]
                gamma_argument = OPERATION_ALLOWANCE * inner * UNIT_ROUNDOFF
                gamma = gamma_argument / (1.0 - gamma_argument)
                propagated = (
                    np.abs(left_mid) @ right_rad
                    + left_rad @ np.abs(right_mid)
                    + left_rad @ right_rad
                )
                roundoff = gamma * (np.abs(left_mid) @ np.abs(right_mid))
                corrected_rad = propagated + roundoff

                values = (right_mid, right_rad, left_mid, left_rad, old_mid,
                          old_rad, propagated, roundoff, corrected_rad)
                finite_normal_ok &= all(np.all(np.isfinite(value)) for value in values)
                finite_normal_ok &= gamma_argument < 1.0
                finite_normal_ok &= float(np.max(np.abs(old_mid))) < np.finfo(float).max
                positive = [
                    np.abs(value[np.nonzero(value)]) for value in values
                    if np.count_nonzero(value)
                ]
                if positive:
                    finite_normal_ok &= min(float(np.min(value)) for value in positive) >= np.finfo(float).tiny

                direct = (
                    reenclose_binary_matrix(left_mid, left_rad)
                    * reenclose_binary_matrix(right_mid, right_rad)
                )
                corrected = reenclose_binary_matrix(old_mid, corrected_rad)
                uncorrected = reenclose_binary_matrix(old_mid, old_rad)
                corrected_stats = residual_stats(direct - corrected)
                uncorrected_stats = residual_stats(direct - uncorrected)
                all_corrected_overlap &= corrected_stats["contains_zero_entrywise"]
                uncorrected_failure_count += int(
                    uncorrected_stats["has_resolved_nonzero_entry"]
                )

                minimum_corrected_radius = min(
                    minimum_corrected_radius, float(np.min(corrected_rad))
                )
                maximum_corrected_radius = max(
                    maximum_corrected_radius, float(np.max(corrected_rad))
                )
                positive_old = old_rad[old_rad > 0]
                if positive_old.size:
                    minimum_old_positive_radius = min(
                        minimum_old_positive_radius, float(np.min(positive_old))
                    )
                    maximum_ratio = max(
                        maximum_ratio,
                        float(np.max(corrected_rad / np.maximum(old_rad, np.finfo(float).tiny))),
                    )

                arrays[f"{product_prefix}_midpoint"] = old_mid
                arrays[f"{product_prefix}_radii"] = corrected_rad
                records.append({
                    "pair": pair,
                    "sector_index": sector,
                    "level": level,
                    "phase_dimension": inner,
                    "gamma": serialize_float(gamma),
                    "old_maximum_radius": serialize_float(np.max(old_rad)),
                    "corrected_maximum_radius": serialize_float(np.max(corrected_rad)),
                    "corrected_overlap": corrected_stats,
                    "uncorrected_overlap": uncorrected_stats,
                })

                if pair == "even_even" and sector == 0 and level == "K12":
                    corrupt_mid = np.array(old_mid, copy=True)
                    corrupt_mid[0, 0] += 1e-3
                    corrupt_stats = residual_stats(
                        direct - reenclose_binary_matrix(corrupt_mid, corrected_rad)
                    )
                    corrupt_control_detected = corrupt_stats["has_resolved_nonzero_entry"]

cell_count = len(records)
check("the correction enumerates exactly 84 frozen products", cell_count == 84)
check(
    "all arithmetic-domain checks are finite and normal under the stated hypothesis",
    finite_normal_ok,
)
check(
    "deleting the roundoff term reproduces a resolved enclosure failure",
    uncorrected_failure_count > 0,
    f"failed_cells={uncorrected_failure_count}/84",
)
check("the fixed 1e-3 corrupted midpoint is resolved nonzero", corrupt_control_detected)

archive_ok = len(arrays) == 168
deterministic_npz(NUMERIC_OUTPUT, arrays)
check(
    "the deterministic correction archive contains exactly 168 arrays",
    archive_ok,
    f"arrays={len(arrays)}, sha={sha256(NUMERIC_OUTPUT)}",
)

controls_ok = bool(
    provenance_ok and schema_ok and cell_count == 84 and finite_normal_ok
    and uncorrected_failure_count > 0 and corrupt_control_detected and archive_ok
)
if not controls_ok:
    outcome = "PRODUCT_ROUNDOFF_CORRECTION_CONTROL_FAILED"
elif not all_corrected_overlap:
    outcome = "PRODUCT_ROUNDOFF_CORRECTION_OPEN"
else:
    outcome = "PRODUCT_ROUNDOFF_CORRECTION_CERTIFIED"
check(
    "the frozen correction hierarchy assigns exactly one outcome",
    outcome in {
        "PRODUCT_ROUNDOFF_CORRECTION_CONTROL_FAILED",
        "PRODUCT_ROUNDOFF_CORRECTION_OPEN",
        "PRODUCT_ROUNDOFF_CORRECTION_CERTIFIED",
    },
    outcome,
)

artifact = {
    "protocol_commit": PROTOCOL_COMMIT,
    "input_sha256": hashes,
    "blind_physics_targets": True,
    "outcome": outcome,
    "hypotheses": {
        "unit_roundoff": serialize_float(UNIT_ROUNDOFF),
        "operation_allowance_per_inner_term": OPERATION_ALLOWANCE,
        "rounding_mode": "round-to-nearest",
        "finite_normal_no_overflow_underflow": bool(finite_normal_ok),
        "complex_GEMM_operation_count": "STRUCTURAL HYPOTHESIS: at most 64*k contributing real roundings per output",
    },
    "cell_count": cell_count,
    "corrected_overlap_all_cells": bool(all_corrected_overlap),
    "uncorrected_failure_count": uncorrected_failure_count,
    "radius_summary": {
        "minimum_corrected": serialize_float(minimum_corrected_radius),
        "maximum_corrected": serialize_float(maximum_corrected_radius),
        "minimum_old_positive": serialize_float(minimum_old_positive_radius),
        "maximum_corrected_to_old_ratio": serialize_float(maximum_ratio),
    },
    "hostile_controls": {
        "deleted_roundoff_term_detected": uncorrected_failure_count > 0,
        "product_entry_plus_1e_3_detected": corrupt_control_detected,
    },
    "numeric_archive": {
        "path": NUMERIC_OUTPUT.name,
        "arrays": len(arrays),
        "sha256": sha256(NUMERIC_OUTPUT),
    },
    "products": records,
    "classification": {
        "old_product_enclosure_defect": "DERIVED NUMERICAL DEFECT",
        "corrected_product_enclosure": "DERIVED NUMERICAL, CONDITIONAL ON STATED GEMM HYPOTHESIS"
        if outcome == "PRODUCT_ROUNDOFF_CORRECTION_CERTIFIED" else "OPEN",
        "Jacobi_physics": "OPEN",
    },
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"Outcome: {outcome}")
print(f"Tests: {passed}/{tests}")
print(f"Uncorrected failures: {uncorrected_failure_count}/84")
print(f"Artifact: {OUTPUT}")
print(f"Numeric archive: {NUMERIC_OUTPUT}")
if passed != tests:
    raise SystemExit(1)
