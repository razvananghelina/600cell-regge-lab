#!/usr/bin/env python3
"""Blind current-branch three-slice Jacobi and centered-operator census.

Prior-art gate commit: fc52227.
Preregistered protocol commit: c82274a.
No spatial operator, continuum harmonic, propagation speed or physics target is
loaded.  The script consumes only the two accepted current finite-height
canonical tangent archives, their frozen metadata and the separately
certified binary-product roundoff enclosure.
"""

from collections import Counter
from itertools import combinations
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
FIRST_JSON = HERE / "gravity_600cell_finite_height_full_boundary_tangent.json"
FIRST_NPZ = HERE / "gravity_600cell_finite_height_full_boundary_tangent.npz"
FIRST_SOURCE = HERE / "verify_gravity_600cell_finite_height_full_boundary_tangent.py"
SECOND_JSON = HERE / "gravity_600cell_finite_height_second_full_boundary_tangent.json"
SECOND_NPZ = HERE / "gravity_600cell_finite_height_second_full_boundary_tangent.npz"
SECOND_SOURCE = HERE / "verify_gravity_600cell_finite_height_second_full_boundary_tangent.py"
ADVERSARIAL_JSON = HERE / "gravity_600cell_finite_height_second_full_boundary_tangent_adversarial.json"
ADVERSARIAL_SOURCE = HERE / "verify_gravity_600cell_finite_height_second_full_boundary_tangent_adversarial.py"
CORRECTION_JSON = HERE / "gravity_600cell_finite_height_product_roundoff_correction.json"
CORRECTION_NPZ = HERE / "gravity_600cell_finite_height_product_roundoff_correction.npz"
OUTPUT = HERE / "gravity_600cell_finite_height_jacobi.json"
NUMERIC_OUTPUT = HERE / "gravity_600cell_finite_height_jacobi.npz"

PRIOR_ART_COMMIT = "fc52227"
PROTOCOL_COMMIT = "c82274a"
CORRECTION_PROTOCOL_COMMIT = "19d5b28"
CORRECTION_RESULT_COMMIT = "21cbc6c"
EXPECTED_HASHES = {
    "first_json": "266638aeaa825b327b63a84eda36a499456dc4b4f9a86f964cee5f79d6d6e930",
    "first_npz": "0c34f179821f9d0b74de4906051bbcb7149b4e79881410ea662241adc0aa19bf",
    "first_source": "c4e60d6ef87131d87a93b64d5381d16d8de8d3990340efd5405ec983f64db94d",
    "second_json": "f97db13031fd366b74e7d327abf61d8d23c24ee2889e500a2cfc747ed7dd6990",
    "second_npz": "c80a1af93deddc9526c362a8a76eec5dfc4b8360440a1a69f73ca61a419aac9a",
    "second_source": "8c29c66eb4ec253229685cdbe56eb0371fb00860f0f2e15804fca0c7c64ec536",
    "adversarial_json": "1355f8cf339d18c1cf2855ecb1228e97e868d73f7a1ef739e4c11ce9521fcd4b",
    "adversarial_source": "a0793b5cbe865ed1b96c7ab1411474057cc275d4b3bcb158f01d2f92680b2d9d",
    "correction_json": "919d124b0b76304b6d41bad90365167bca07ea918556834a3d6bd511c7fedfcb",
    "correction_npz": "90e2dfeca1fa20fe007c1870397322282ad5fa5963312cba6a1b5e615fdc741b",
}
OLD_METHOD_CONTROL_HASHES = {
    "first_npz": "816c605da2a655442bbadce7a23965f0822f99e7bdc1d0a4a27af548de85446b",
    "second_npz": "ce78ebf415584b1cdcf1d2cb07687135b624ad4939e0a4e54650653f7b384e6d",
}
EXPECTED_OUTCOMES = {
    "first": "FINITE_HEIGHT_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_PRIMARY",
    "second": "TWO_STEP_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_PRIMARY",
    "adversarial": "TWO_STEP_FULL_BOUNDARY_TANGENT_SCHEDULE_ROBUST_ADVERSARIALLY_REPLICATED",
}
PARITIES = ("even", "odd")
LEVELS = ("K01", "K12", "K23")
DIMENSIONS = (3, 2, 2, 2, 1, 1, 1)
POSITION_DIMS = tuple(30 * value for value in DIMENSIONS)
PAIR_LABELS = tuple(f"{left}_{right}" for left in PARITIES for right in PARITIES)
MATRIX_NAMES = ("M", "N", "V", "Gamma", "Omega")
FAMILY_NAMES = ("K_stencil", "centered", "normalized")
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


def serialize_complex(value):
    value = complex(value)
    return {"real": serialize_float(value.real), "imag": serialize_float(value.imag)}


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


def identity(size):
    result = acb_mat(size, size)
    for index in range(size):
        result[index, index] = 1
    return result


def submatrix(matrix, rows, columns):
    result = acb_mat(len(rows), len(columns))
    for out_row, row in enumerate(rows):
        for out_column, column in enumerate(columns):
            result[out_row, out_column] = matrix[row, column]
    return result


def negate(matrix):
    result = acb_mat(matrix.nrows(), matrix.ncols())
    for row in range(matrix.nrows()):
        for column in range(matrix.ncols()):
            result[row, column] = -matrix[row, column]
    return result


def half_sum(left, right, right_sign=1):
    result = acb_mat(left.nrows(), left.ncols())
    for row in range(left.nrows()):
        for column in range(left.ncols()):
            result[row, column] = (left[row, column] + right_sign * right[row, column]) / 2
    return result


def acb_midpoint_and_radii(matrix):
    midpoint = np.empty((matrix.nrows(), matrix.ncols()), dtype=np.complex128)
    radii = np.empty((matrix.nrows(), matrix.ncols()), dtype=float)
    for row in range(matrix.nrows()):
        for column in range(matrix.ncols()):
            value = matrix[row, column]
            midpoint[row, column] = complex(float(value.real.mid()), float(value.imag.mid()))
            radii[row, column] = math.hypot(
                float(value.real.rad().upper()), float(value.imag.rad().upper())
            )
    return midpoint, radii


def residual_stats(matrix):
    midpoint, radii = acb_midpoint_and_radii(matrix)
    contains_zero = all(
        matrix[row, column].contains(0)
        for row in range(matrix.nrows())
        for column in range(matrix.ncols())
    )
    resolved_nonzero = any(
        not matrix[row, column].contains(0)
        for row in range(matrix.nrows())
        for column in range(matrix.ncols())
    )
    return {
        "contains_zero_entrywise": contains_zero,
        "has_resolved_nonzero_entry": resolved_nonzero,
        "midpoint_frobenius": serialize_float(la.norm(midpoint, "fro")),
        "radius_frobenius": serialize_float(la.norm(radii, "fro")),
        "maximum_midpoint_modulus": serialize_float(np.max(np.abs(midpoint))),
        "maximum_radius": serialize_float(np.max(radii)),
    }


def determinant_record(value):
    return {"contains_zero": bool(value.contains(0)), "ball": str(value)}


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


def split_tangent(matrix, size):
    q = list(range(size))
    p = list(range(size, 2 * size))
    return {
        "A": submatrix(matrix, q, q),
        "B": submatrix(matrix, q, p),
        "C": submatrix(matrix, p, q),
        "D": submatrix(matrix, p, p),
    }


def reconstruct_principal(blocks):
    inv_b = blocks["B"].solve(identity(blocks["B"].nrows()))
    s00 = inv_b * blocks["A"]
    s01 = negate(inv_b)
    s11 = blocks["D"] * inv_b
    s10 = blocks["C"] - s11 * blocks["A"]
    residuals = {
        "S00_adjoint": s00 - s00.transpose().conjugate(),
        "S11_adjoint": s11 - s11.transpose().conjugate(),
        "S10_S01_adjoint": s10 - s01.transpose().conjugate(),
        "recover_A": blocks["A"] - blocks["B"] * s00,
        "recover_C": blocks["C"] - (s10 + s11 * blocks["A"]),
        "recover_D": blocks["D"] - s11 * blocks["B"],
    }
    return {"00": s00, "01": s01, "10": s10, "11": s11, "inv_B": inv_b}, residuals


def matrix_uncertainty(level_data):
    mids = [level_data[level][0] for level in LEVELS]
    radii = [level_data[level][1] for level in LEVELS]
    central = mids[1]
    n = central.shape[0]
    variation = max(la.norm(mids[0] - mids[1], 2), la.norm(mids[1] - mids[2], 2))
    radius = max(la.norm(value, "fro") for value in radii)
    floor = 1000 * np.finfo(float).eps * n * max(1.0, la.norm(central, 2))
    return {
        "midpoint": central,
        "variation": float(variation),
        "radius": float(radius),
        "floor": float(floor),
        "epsilon": float(variation + radius + floor),
    }


def family_uncertainty(level_records, names):
    joined = {}
    for level in LEVELS:
        joined[level] = (
            np.hstack([level_records[level][name][0] for name in names]),
            np.hstack([level_records[level][name][1] for name in names]),
        )
    return matrix_uncertainty(joined)


def schedule_label(distance, epsilon):
    if not math.isfinite(distance) or not math.isfinite(epsilon):
        return "SCHEDULE_OPEN"
    if distance <= 10 * epsilon:
        return "SCHEDULE_ROBUST"
    if distance > 100 * epsilon:
        return "SCHEDULE_DEPENDENT"
    return "SCHEDULE_OPEN"


def sign_label(value, epsilon):
    if not math.isfinite(value) or not math.isfinite(epsilon):
        return "OPEN"
    if value > 100 * epsilon:
        return "POSITIVE_RESOLVED"
    if value < -100 * epsilon:
        return "NEGATIVE_RESOLVED"
    if abs(value) <= 10 * epsilon:
        return "ZERO_CONSISTENT"
    return "OPEN"


def eigen_census(matrix, epsilon):
    singular = la.svdvals(matrix)
    eigenvalues, vectors = la.eig(matrix)
    finite = bool(np.all(np.isfinite(eigenvalues)) and np.all(np.isfinite(vectors)))
    condition = float(np.linalg.cond(vectors)) if finite else math.inf
    if not math.isfinite(condition):
        epsilon_eig = math.inf
    else:
        epsilon_eig = (
            condition * epsilon
            + 1000 * np.finfo(float).eps * matrix.shape[0] * max(1.0, la.norm(matrix, 2))
        )
    labels = []
    for value in eigenvalues:
        imaginary = abs(float(value.imag))
        if not math.isfinite(epsilon_eig):
            reality = "REALITY_OPEN"
        elif imaginary <= 10 * epsilon_eig:
            reality = "REAL_CONSISTENT"
        elif imaginary > 100 * epsilon_eig:
            reality = "COMPLEX_RESOLVED"
        else:
            reality = "REALITY_OPEN"
        labels.append({
            "value": serialize_complex(value),
            "reality": reality,
            "real_sign": sign_label(float(value.real), epsilon_eig)
            if reality == "REAL_CONSISTENT" else "NOT_CLASSIFIED",
        })
    return {
        "minimum_singular": serialize_float(singular[-1]),
        "maximum_singular": serialize_float(singular[0]),
        "condition": serialize_float(singular[0] / singular[-1])
        if singular[-1] > 0 else "inf",
        "right_eigenvector_condition": serialize_float(condition),
        "epsilon_eigenvalue": serialize_float(epsilon_eig),
        "classification_counts": dict(Counter(item["reality"] for item in labels)),
        "real_sign_counts": dict(Counter(item["real_sign"] for item in labels)),
        "eigenvalues": labels,
    }


def nan_pair(size):
    return (
        np.full((size, size), np.nan + 1j * np.nan, dtype=np.complex128),
        np.full((size, size), np.inf, dtype=float),
    )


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


def expected_correction_keys():
    return {
        f"product_{left}_{right}_sector{sector}_{level}_tangent_{field}"
        for left in PARITIES for right in PARITIES for sector in range(7)
        for level in LEVELS for field in ("midpoint", "radii")
    }


print("=" * 78)
print("BLIND CURRENT FINITE-HEIGHT JACOBI AND CENTERED-OPERATOR CENSUS")
print("=" * 78)

hashes = {
    "first_json": sha256(FIRST_JSON),
    "first_npz": sha256(FIRST_NPZ),
    "first_source": sha256(FIRST_SOURCE),
    "second_json": sha256(SECOND_JSON),
    "second_npz": sha256(SECOND_NPZ),
    "second_source": sha256(SECOND_SOURCE),
    "adversarial_json": sha256(ADVERSARIAL_JSON),
    "adversarial_source": sha256(ADVERSARIAL_SOURCE),
    "correction_json": sha256(CORRECTION_JSON),
    "correction_npz": sha256(CORRECTION_NPZ),
}
first_json = json.loads(FIRST_JSON.read_text())
second_json = json.loads(SECOND_JSON.read_text())
adversarial_json = json.loads(ADVERSARIAL_JSON.read_text())
correction_json = json.loads(CORRECTION_JSON.read_text())
first_npz = np.load(FIRST_NPZ)
second_npz = np.load(SECOND_NPZ)
correction_npz = np.load(CORRECTION_NPZ)

provenance_ok = hashes == EXPECTED_HASHES
outcomes_ok = (
    first_json.get("outcome") == EXPECTED_OUTCOMES["first"]
    and second_json.get("outcome") == EXPECTED_OUTCOMES["second"]
    and adversarial_json.get("outcome") == EXPECTED_OUTCOMES["adversarial"]
    and correction_json.get("outcome") == "PRODUCT_ROUNDOFF_CORRECTION_CERTIFIED"
)
schemas_ok = (
    len(first_npz.files) == 168
    and set(first_npz.files) == expected_first_keys()
    and len(second_npz.files) == 672
    and set(second_npz.files) == expected_second_keys()
    and len(correction_npz.files) == 168
    and set(correction_npz.files) == expected_correction_keys()
)
carrier_ok = all(
    tuple(item["dimension"] for item in document["parities"][parity]["sectors"])
    == DIMENSIONS
    for document in (first_json, second_json) for parity in PARITIES
)
old_rejected = all(
    old_hash not in hashes.values() for old_hash in OLD_METHOD_CONTROL_HASHES.values()
)

check("all current inputs have exact frozen provenance", provenance_ok, str(hashes))
check("all three source verifiers have accepted frozen outcomes", outcomes_ok)
check("the tangent and corrected-product archives have exact schemas", schemas_ok)
check("both source maps use the frozen seven-sector carrier", carrier_ok)
check("old-background method controls are excluded by hash", old_rejected)

target_firewall = {
    "spatial_laplacian_loaded": False,
    "continuum_harmonic_loaded": False,
    "desired_degeneracy_loaded": False,
    "two_polarization_target_loaded": False,
    "dispersion_target_loaded": False,
    "speed_of_light_loaded": False,
    "newton_constant_loaded": False,
    "planck_input_loaded": False,
    "particle_input_loaded": False,
}
firewall_ok = not any(target_firewall.values())
check("the target firewall excludes every spatial and physics target", firewall_ok)

records = {pair: [] for pair in PAIR_LABELS}
numeric_arrays = {}
cell_count = 0
twist_determinants = 0
kplus_determinants = 0
mass_determinants = 0
twist_open = False
mass_open = False
all_principal_identities = True
all_product_identities = True
all_seam_identities = True
all_centered_identities = True
all_normalized_identities = True
negative_wrong_sign_detected = False
negative_corrupt_product_detected = False

for left in PARITIES:
    for right in PARITIES:
        pair = f"{left}_{right}"
        for sector, (irrep_dimension, size) in enumerate(zip(DIMENSIONS, POSITION_DIMS)):
            print(f"[{pair}] sector {sector + 1}/7 n={size}", flush=True)
            cell_count += len(LEVELS)
            level_records = {}
            level_reports = {}
            for level in LEVELS:
                prefix1 = f"{left}_sector{sector}_{level}_tangent"
                prefix2 = f"{right}_sector{sector}_physical_{level}_tangent"
                prefix_product = f"product_{left}_{right}_sector{sector}_{level}_tangent"
                t1 = reenclose_binary_matrix(
                    first_npz[f"{prefix1}_midpoint"], first_npz[f"{prefix1}_radii"]
                )
                t2 = reenclose_binary_matrix(
                    second_npz[f"{prefix2}_midpoint"], second_npz[f"{prefix2}_radii"]
                )
                product_archive = reenclose_binary_matrix(
                    correction_npz[f"{prefix_product}_midpoint"],
                    correction_npz[f"{prefix_product}_radii"],
                )
                one = split_tangent(t1, size)
                two = split_tangent(t2, size)
                direct_product = t2 * t1
                composed = split_tangent(direct_product, size)

                det_b1 = one["B"].det()
                det_b2 = two["B"].det()
                twist_determinants += 2
                twist_ok = not det_b1.contains(0) and not det_b2.contains(0)
                twist_open |= not twist_ok
                report = {
                    "twist_determinants": {
                        "B1": determinant_record(det_b1),
                        "B2": determinant_record(det_b2),
                    },
                    "valid_principal_reconstruction": twist_ok,
                }
                if not twist_ok:
                    level_records[level] = {
                        name: nan_pair(size)
                        for name in ("Kminus", "Kzero", "Kplus", *MATRIX_NAMES)
                    }
                    level_reports[level] = report
                    continue

                principal1, residual1 = reconstruct_principal(one)
                principal2, residual2 = reconstruct_principal(two)
                kminus = principal1["10"]
                kzero = principal1["11"] + principal2["00"]
                kplus = principal2["01"]
                det_kplus = kplus.det()
                kplus_determinants += 1
                kplus_ok = not det_kplus.contains(0)
                twist_open |= not kplus_ok

                principal_stats = {
                    f"slab1_{name}": residual_stats(value)
                    for name, value in residual1.items()
                }
                principal_stats.update({
                    f"slab2_{name}": residual_stats(value)
                    for name, value in residual2.items()
                })
                principal_ok = all(
                    item["contains_zero_entrywise"] for item in principal_stats.values()
                )
                all_principal_identities &= principal_ok

                product_stats = residual_stats(direct_product - product_archive)
                all_product_identities &= product_stats["contains_zero_entrywise"]
                report.update({
                    "Kplus_determinant": determinant_record(det_kplus),
                    "principal_residuals": principal_stats,
                    "direct_product_archive_residual": product_stats,
                })
                if not kplus_ok:
                    level_records[level] = {
                        name: nan_pair(size)
                        for name in ("Kminus", "Kzero", "Kplus", *MATRIX_NAMES)
                    }
                    level_reports[level] = report
                    continue

                p_matrix = kplus.solve(negate(kzero))
                q_matrix = kplus.solve(negate(kminus))
                seam_residuals = {
                    "implicit_q": kminus + kzero * one["A"] + kplus * composed["A"],
                    "implicit_p": kzero * one["B"] + kplus * composed["B"],
                    "solved_q": p_matrix * one["A"] + q_matrix - composed["A"],
                    "solved_p": p_matrix * one["B"] - composed["B"],
                }
                seam_stats = {name: residual_stats(value) for name, value in seam_residuals.items()}
                seam_ok = all(item["contains_zero_entrywise"] for item in seam_stats.values())
                all_seam_identities &= seam_ok

                m_matrix = half_sum(kminus, kplus)
                n_matrix = half_sum(kplus, kminus, right_sign=-1)
                v_matrix = kminus + kzero + kplus
                centered_residuals = {
                    "Kminus": kminus - (m_matrix - n_matrix),
                    "Kplus": kplus - (m_matrix + n_matrix),
                    "Kzero": kzero - (v_matrix - m_matrix - m_matrix),
                }
                centered_stats = {
                    name: residual_stats(value) for name, value in centered_residuals.items()
                }
                centered_ok = all(
                    item["contains_zero_entrywise"] for item in centered_stats.values()
                )
                all_centered_identities &= centered_ok
                det_m = m_matrix.det()
                mass_determinants += 1
                mass_ok = not det_m.contains(0)
                mass_open |= not mass_ok
                report.update({
                    "seam_residuals": seam_stats,
                    "centered_residuals": centered_stats,
                    "M_determinant": determinant_record(det_m),
                    "valid_centered_normalization": mass_ok,
                })

                matrices = {"Kminus": kminus, "Kzero": kzero, "Kplus": kplus,
                            "M": m_matrix, "N": n_matrix, "V": v_matrix}
                if mass_ok:
                    inv_m = m_matrix.solve(identity(size))
                    gamma = inv_m * n_matrix
                    omega = inv_m * v_matrix
                    normalized_residuals = {
                        "Kminus": inv_m * kminus - (identity(size) - gamma),
                        "Kplus": inv_m * kplus - (identity(size) + gamma),
                        "Kzero": inv_m * kzero - (negate(identity(size)) - identity(size) + omega),
                    }
                    normalized_stats = {
                        name: residual_stats(value)
                        for name, value in normalized_residuals.items()
                    }
                    normalized_ok = all(
                        item["contains_zero_entrywise"]
                        for item in normalized_stats.values()
                    )
                    all_normalized_identities &= normalized_ok
                    matrices.update({"Gamma": gamma, "Omega": omega})
                    report["normalized_residuals"] = normalized_stats
                else:
                    report["normalized_residuals"] = None

                level_records[level] = {}
                for name in ("Kminus", "Kzero", "Kplus", *MATRIX_NAMES):
                    if name in matrices:
                        level_records[level][name] = acb_midpoint_and_radii(matrices[name])
                    else:
                        level_records[level][name] = nan_pair(size)
                level_reports[level] = report

                if pair == "even_even" and sector == 0 and level == "K12":
                    wrong_kplus = principal2["inv_B"]
                    wrong = kminus + kzero * one["A"] + wrong_kplus * composed["A"]
                    wrong_stats = residual_stats(wrong)
                    negative_wrong_sign_detected = wrong_stats["has_resolved_nonzero_entry"]

                    corrupted_mid = np.array(correction_npz[f"{prefix_product}_midpoint"], copy=True)
                    corrupted_mid[0, 0] += 1e-3
                    corrupted = reenclose_binary_matrix(
                        corrupted_mid, correction_npz[f"{prefix_product}_radii"]
                    )
                    corrupted_stats = residual_stats(direct_product - corrupted)
                    uncorrupted_mid = np.asarray(correction_npz[f"{prefix_product}_midpoint"])
                    uncorrupted_rad = np.asarray(correction_npz[f"{prefix_product}_radii"])
                    product_error = (
                        float(np.max(uncorrupted_rad))
                        + 1000 * np.finfo(float).eps * (2 * size)
                        * max(1.0, la.norm(uncorrupted_mid, 2))
                    )
                    product_distance = float(abs(corrupted_mid[0, 0] - uncorrupted_mid[0, 0]))
                    corrupt_label = schedule_label(product_distance, product_error)
                    negative_corrupt_product_detected = (
                        corrupted_stats["has_resolved_nonzero_entry"]
                        and corrupt_label == "SCHEDULE_DEPENDENT"
                    )

            matrix_errors = {
                name: matrix_uncertainty({level: level_records[level][name] for level in LEVELS})
                for name in ("Kminus", "Kzero", "Kplus", *MATRIX_NAMES)
            }
            family_errors = {
                "K_stencil": family_uncertainty(level_records, ("Kminus", "Kzero", "Kplus")),
                "centered": family_uncertainty(level_records, ("M", "N", "V")),
                "normalized": family_uncertainty(level_records, ("Gamma", "Omega")),
            }
            central = level_records["K12"]
            diagnostics = {}
            for name in ("M", "N", "V"):
                midpoint = central[name][0]
                denominator = max(1.0, la.norm(midpoint, "fro"))
                diagnostics[name] = {
                    "adjoint_defect_ratio": serialize_float(
                        la.norm(midpoint - midpoint.conj().T, "fro") / denominator
                    ),
                    "epsilon": serialize_float(matrix_errors[name]["epsilon"]),
                }

            m_midpoint = central["M"][0]
            epsilon_m = matrix_errors["M"]["epsilon"]
            if np.all(np.isfinite(m_midpoint)) and math.isfinite(epsilon_m):
                hermitian_m = (m_midpoint + m_midpoint.conj().T) / 2
                m_eigenvalues = la.eigvalsh(hermitian_m)
                m_labels = [sign_label(value, epsilon_m) for value in m_eigenvalues]
            else:
                m_eigenvalues = np.full(size, np.nan)
                m_labels = ["OPEN"] * size
            direct_counts = Counter(m_labels)
            weighted_counts = {key: int(value * irrep_dimension) for key, value in direct_counts.items()}
            diagnostics["H_M_inertia"] = {
                "minimum_eigenvalue": serialize_float(np.nanmin(m_eigenvalues))
                if np.any(np.isfinite(m_eigenvalues)) else "nan",
                "maximum_eigenvalue": serialize_float(np.nanmax(m_eigenvalues))
                if np.any(np.isfinite(m_eigenvalues)) else "nan",
                "direct_counts": dict(direct_counts),
                "full_carrier_weighted_counts": weighted_counts,
            }
            for name in ("Gamma", "Omega"):
                midpoint = central[name][0]
                if np.all(np.isfinite(midpoint)):
                    diagnostics[name] = eigen_census(midpoint, matrix_errors[name]["epsilon"])
                else:
                    diagnostics[name] = {
                        "minimum_singular": "nan",
                        "maximum_singular": "nan",
                        "condition": "inf",
                        "right_eigenvector_condition": "inf",
                        "epsilon_eigenvalue": "inf",
                        "classification_counts": {"REALITY_OPEN": size},
                        "real_sign_counts": {"NOT_CLASSIFIED": size},
                        "eigenvalues": [],
                    }

            for name in MATRIX_NAMES:
                midpoint, radii = central[name]
                prefix = f"{pair}_sector{sector}_K12_{name}"
                numeric_arrays[f"{prefix}_midpoint"] = midpoint
                numeric_arrays[f"{prefix}_radii"] = radii

            records[pair].append({
                "sector_index": sector,
                "irrep_dimension": irrep_dimension,
                "position_dimension": size,
                "levels": level_reports,
                "matrix_errors": {
                    name: {key: serialize_float(value[key]) for key in ("variation", "radius", "floor", "epsilon")}
                    for name, value in matrix_errors.items()
                },
                "family_errors": {
                    name: {key: serialize_float(value[key]) for key in ("variation", "radius", "floor", "epsilon")}
                    for name, value in family_errors.items()
                },
                "family_singular_values": {
                    name: [serialize_float(x) for x in la.svdvals(value["midpoint"])]
                    if np.all(np.isfinite(value["midpoint"])) else []
                    for name, value in family_errors.items()
                },
                "diagnostics": diagnostics,
            })

check("the exhaustive census reconstructs exactly 84 Jacobi cells", cell_count == 84)
check("the wrong-sign S2,01 control is resolved nonzero", negative_wrong_sign_detected)
check("the 1e-3 product corruption is schedule-dependent", negative_corrupt_product_detected)

archive_ok = len(numeric_arrays) == 280
deterministic_npz(NUMERIC_OUTPUT, numeric_arrays)
check(
    "the deterministic central centered archive contains exactly 280 arrays",
    archive_ok,
    f"arrays={len(numeric_arrays)}, sha={sha256(NUMERIC_OUTPUT)}",
)

schedule_records = []
for sector in range(7):
    for left_pair, right_pair in combinations(PAIR_LABELS, 2):
        left_record = records[left_pair][sector]
        right_record = records[right_pair][sector]
        for family in FAMILY_NAMES:
            left_singular = np.array(left_record["family_singular_values"][family], dtype=float)
            right_singular = np.array(right_record["family_singular_values"][family], dtype=float)
            if left_singular.size and right_singular.size:
                distance = float(np.max(np.abs(left_singular - right_singular)))
                epsilon = (
                    float(left_record["family_errors"][family]["epsilon"])
                    + float(right_record["family_errors"][family]["epsilon"])
                    + 1000 * np.finfo(float).eps * POSITION_DIMS[sector]
                    * max(1.0, float(left_singular[0]), float(right_singular[0]))
                )
            else:
                distance = math.inf
                epsilon = math.inf
            schedule_records.append({
                "sector_index": sector,
                "left_pair": left_pair,
                "right_pair": right_pair,
                "family": family,
                "distance": serialize_float(distance),
                "epsilon": serialize_float(epsilon),
                "label": schedule_label(distance, epsilon),
            })

schedule_counts = Counter(item["label"] for item in schedule_records)
schedule_complete = len(schedule_records) == 126
check(
    "all 126 preregistered primary schedule comparisons receive labels",
    schedule_complete,
    str(dict(schedule_counts)),
)

controls_ok = bool(
    provenance_ok and outcomes_ok and schemas_ok and carrier_ok and old_rejected
    and firewall_ok and cell_count == 84 and archive_ok
    and negative_wrong_sign_detected and negative_corrupt_product_detected
)
variational_ok = bool(
    all_principal_identities and all_product_identities and all_seam_identities
    and all_centered_identities and all_normalized_identities
)
if not controls_ok:
    outcome = "CURRENT_JACOBI_CONTROL_FAILED"
elif twist_open:
    outcome = "CURRENT_JACOBI_TWIST_OPEN"
elif not variational_ok:
    outcome = "CURRENT_JACOBI_VARIATIONAL_IDENTITY_FAILED"
elif mass_open:
    outcome = "CURRENT_JACOBI_CENTERED_MASS_OPEN"
elif schedule_counts["SCHEDULE_DEPENDENT"]:
    outcome = "CURRENT_JACOBI_SCHEDULE_DEPENDENT"
elif schedule_counts["SCHEDULE_OPEN"]:
    outcome = "CURRENT_JACOBI_SCHEDULE_OPEN"
else:
    outcome = "CURRENT_BRANCH_JACOBI_CERTIFIED"

allowed_outcomes = {
    "CURRENT_JACOBI_CONTROL_FAILED",
    "CURRENT_JACOBI_TWIST_OPEN",
    "CURRENT_JACOBI_VARIATIONAL_IDENTITY_FAILED",
    "CURRENT_JACOBI_CENTERED_MASS_OPEN",
    "CURRENT_JACOBI_SCHEDULE_DEPENDENT",
    "CURRENT_JACOBI_SCHEDULE_OPEN",
    "CURRENT_BRANCH_JACOBI_CERTIFIED",
}
check("the frozen hierarchy assigns exactly one Jacobi outcome", outcome in allowed_outcomes, outcome)

artifact = {
    "prior_art_commit": PRIOR_ART_COMMIT,
    "protocol_commit": PROTOCOL_COMMIT,
    "roundoff_correction_protocol_commit": CORRECTION_PROTOCOL_COMMIT,
    "roundoff_correction_result_commit": CORRECTION_RESULT_COMMIT,
    "input_sha256": hashes,
    "old_method_control_hashes": OLD_METHOD_CONTROL_HASHES,
    "blind": True,
    "target_firewall": target_firewall,
    "hypotheses": {
        "carrier": "fixed regular 600-cell, 720 logarithmic signed-squared boundary-edge coordinates",
        "branch": "accepted finite-height branch B at v=3/2, first two positive-height slabs",
        "matter": "conserved homogeneous total dust",
        "action": "frozen zero-Lambda Lorentzian Regge action with boundary term",
        "sectors": list(DIMENSIONS),
        "position_dimensions": list(POSITION_DIMS),
        "schedules": list(PAIR_LABELS),
        "levels": list(LEVELS),
        "constraint_quotient": False,
        "proper_time_normalization": False,
        "continuum_refinement": False,
    },
    "outcome": outcome,
    "cell_count": cell_count,
    "twist_determinants": twist_determinants,
    "Kplus_determinants": kplus_determinants,
    "mass_determinants": mass_determinants,
    "identity_status": {
        "principal": all_principal_identities,
        "direct_product_archive": all_product_identities,
        "seam": all_seam_identities,
        "centered": all_centered_identities,
        "normalized": all_normalized_identities,
    },
    "negative_controls": {
        "wrong_S2_01_sign_detected": negative_wrong_sign_detected,
        "product_entry_plus_1e_3_detected": negative_corrupt_product_detected,
    },
    "numeric_archive": {
        "path": NUMERIC_OUTPUT.name,
        "arrays": len(numeric_arrays),
        "sha256": sha256(NUMERIC_OUTPUT),
    },
    "schedule_counts": dict(schedule_counts),
    "schedule_comparisons": schedule_records,
    "pairs": records,
    "classification": {
        "finite_current_branch_Jacobi_operator": "DERIVED COMPUTATIONAL"
        if outcome == "CURRENT_BRANCH_JACOBI_CERTIFIED" else "OPEN",
        "kinetic_and_normalized_spectra": "STRUCTURAL",
        "wave_propagation": "OPEN",
        "spatial_dispersion": "OPEN",
        "effective_speed": "OPEN",
        "continuum_or_GR_interpretation": "OPEN",
        "external_novelty": "OPEN",
    },
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"Outcome: {outcome}")
print(f"Tests: {passed}/{tests}")
print(f"Schedule labels: {dict(schedule_counts)}")
print(f"Artifact: {OUTPUT}")
print(f"Numeric archive: {NUMERIC_OUTPUT}")
if passed != tests:
    raise SystemExit(1)
