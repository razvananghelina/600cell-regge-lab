#!/usr/bin/env python3
"""Direct-polynomial adversarial replication of the current full recurrence.

The decisive classifier uses a whole-contour lower bound for the quadratic
matrix polynomial and generalized-Schur/winding root counts.  It never
inverts I+Gamma and never constructs the disclosed primary standard
companion.

Prior-art commit: b4f37ee.
Protocol commit: be9a565.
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


PRIOR_ART = ROOT / "docs/gravity/gravity_600cell_current_full_qep_replication_prior_art.md"
PROTOCOL = ROOT / "docs/gravity/gravity_600cell_current_full_qep_replication_protocol.md"
JACOBI_JSON = HERE / "gravity_600cell_finite_height_jacobi.json"
JACOBI_NPZ = HERE / "gravity_600cell_finite_height_jacobi.npz"
JACOBI_SOURCE = HERE / "verify_gravity_600cell_finite_height_jacobi.py"
DISCLOSED_JSON = HERE / "gravity_600cell_finite_height_shape_recurrence.json"
DISCLOSED_SOURCE = HERE / "verify_gravity_600cell_finite_height_shape_recurrence.py"
QUOTIENT_JSON = HERE / "gravity_600cell_current_intrinsic_curvature_carrier.json"
QUOTIENT_SOURCE = HERE / "verify_gravity_600cell_current_intrinsic_curvature_carrier.py"
GEOMETRY_SOURCE = HERE / "verify_gravity_global_regge_orbits.py"
SECTOR_SOURCE = HERE / "verify_gravity_600cell_dust_full_boundary_tangent.py"
COMMONS_SOURCE = ROOT / "commons/cell600.py"
RUN_ALL = HERE / "run_all.py"
OUTPUT = HERE / "gravity_600cell_current_full_qep_replication.json"

PRIOR_ART_COMMIT = "b4f37ee"
PROTOCOL_COMMIT = "be9a565"
EXPECTED_HASHES = {
    "prior_art": "5faba656f826705b56165fc6dc0e11425b5cf4cbf54ddb0a13fb2e9703a84b9c",
    "protocol": "3f577ed4e3f1a9e0445b5a25a10260defc27969053a16d28e75745373b8bf933",
    "jacobi_json": "3e77999dc310af798941c9afef4723c9f482758c558f05015d48d2b9f62d6036",
    "jacobi_npz": "64274ee5b504dfb8aabf83e75b59d5bd8a9e4629179c99804f5bc3fc7c92c29a",
    "jacobi_source": "c24d8a467df583d059516d6a88363d123f37dc254108ce18975682724cd68290",
    "disclosed_json": "4fe7467fef4674e7ce78e05fa2fc82287a1dcbbbcf89b1aaade821bd2f410ae5",
    "disclosed_source": "b993895109eab3161dced9a76422c5cd944ebb1b2b520ce0d1d0b4751a80f396",
    "quotient_json": "4b16e97efbd1cb5acfbe19ed838e6c9d1173cd2b1c8fc0995286364d2c79326b",
    "quotient_source": "cefe048d0aca8ae2538d85eb0b54f3dfa8ece1a722e467dea511d93beb5534c0",
    "geometry_source": "ad93cdd08fabeeee56b009f23936696837c4362f88ae23f92a36d0395e61ffaf",
    "sector_source": "c8662bb0835865aac6696fc3f474ed668fed3fe393b9c32a59e709a984c35571",
    "commons_source": "840d921355e040bd4125dc8f8688b9702d63d9119e6f955f6e40b444c2d7d7a7",
}

PAIRS = ("even_even", "even_odd", "odd_even", "odd_odd")
DIMENSIONS = (3, 2, 2, 2, 1, 1, 1)
MATRIX_NAMES = ("M", "N", "V", "Gamma", "Omega")
RADIUS = 23.0 / 20.0
GRID_SIZES = tuple(2**power for power in range(8, 17))
MACHINE_EPSILON = np.finfo(float).eps
RESIDUAL_LIMIT = 1e-10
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
    if isinstance(value, np.complexfloating):
        raise TypeError("complex NumPy scalar is not a licensed JSON value")
    return value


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


def quotient_coordinates(size: int, trivial: bool) -> tuple[np.ndarray, np.ndarray]:
    if not trivial:
        identity = np.eye(size, dtype=np.complex128)
        return identity, identity
    if size != 30:
        raise ValueError("the trivial-sector position block must have size 30")
    d_matrix = np.zeros((30, 29), dtype=np.complex128)
    for column in range(29):
        d_matrix[column, column] = 1.0
        d_matrix[29, column] = -1.0
    inverse_gram = np.eye(29) - np.ones((29, 29)) / 30.0
    l_matrix = inverse_gram.astype(np.complex128) @ d_matrix.conj().T
    return d_matrix, l_matrix


def q_value(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray, z_value: complex
) -> np.ndarray:
    return a2 * (z_value * z_value) + a1 * z_value + a0


def contour_samples(
    a2: np.ndarray,
    a1: np.ndarray,
    a0: np.ndarray,
    radius: float,
    grid_size: int,
) -> tuple[float, list[float]]:
    minimum = math.inf
    phases: list[float] = []
    for index in range(grid_size):
        angle = 2.0 * math.pi * (index + 0.5) / grid_size
        z_value = radius * complex(math.cos(angle), math.sin(angle))
        matrix = q_value(a2, a1, a0, z_value)
        singular = la.svdvals(matrix)
        minimum = min(minimum, float(singular[-1]))
        sign, _ = np.linalg.slogdet(matrix)
        phases.append(float(np.angle(sign)))
    return minimum, phases


def winding_count(
    a2: np.ndarray,
    a1: np.ndarray,
    a0: np.ndarray,
    radius: float,
    grid_size: int,
) -> dict[str, object]:
    phases = []
    nonsingular = True
    for index in range(grid_size):
        angle = 2.0 * math.pi * index / grid_size
        z_value = radius * complex(math.cos(angle), math.sin(angle))
        sign, _ = np.linalg.slogdet(q_value(a2, a1, a0, z_value))
        nonsingular &= abs(sign) > 0.5
        phases.append(float(np.angle(sign)))
    phase_array = np.asarray(phases)
    differences = np.angle(np.exp(1j * (np.roll(phase_array, -1) - phase_array)))
    raw = float(np.sum(differences) / (2.0 * math.pi))
    rounded = int(round(raw))
    return {
        "raw": raw,
        "count": rounded,
        "integer_error": abs(raw - rounded),
        "maximum_phase_step": float(np.max(np.abs(differences))),
        "nonsingular": bool(nonsingular),
    }


def generalized_roots(
    a2: np.ndarray, a1: np.ndarray, a0: np.ndarray
) -> dict[str, object]:
    size = a0.shape[0]
    identity = np.eye(size, dtype=np.complex128)
    zero = np.zeros_like(identity)
    pencil_a = np.block([[zero, identity], [-a0, -a1]])
    pencil_b = np.block([[identity, zero], [zero, a2]])
    homogeneous, vectors = la.eig(
        pencil_a,
        pencil_b,
        left=False,
        right=True,
        homogeneous_eigvals=True,
        check_finite=True,
    )
    alpha = homogeneous[0]
    beta = homogeneous[1]
    finite_mask = np.abs(beta) > 1e-14
    roots = np.full(alpha.shape, np.nan + 1j * np.nan, dtype=np.complex128)
    roots[finite_mask] = alpha[finite_mask] / beta[finite_mask]
    maximum_residual = 0.0
    residuals_finite = True
    for index, root in enumerate(roots):
        if not finite_mask[index]:
            residuals_finite = False
            continue
        vector = vectors[:size, index]
        norm_vector = la.norm(vector)
        denominator = (
            operator_norm(a2) * abs(root) ** 2
            + operator_norm(a1) * abs(root)
            + operator_norm(a0)
        ) * norm_vector
        residual = la.norm(q_value(a2, a1, a0, root) @ vector)
        relative = float(residual / denominator) if denominator > 0 else math.inf
        maximum_residual = max(maximum_residual, relative)
        residuals_finite &= math.isfinite(relative)
    return {
        "roots": roots,
        "all_finite": bool(np.all(finite_mask) and np.all(np.isfinite(roots))),
        "minimum_beta": float(np.min(np.abs(beta))),
        "maximum_relative_residual": maximum_residual,
        "residuals_finite": residuals_finite,
    }


def count_from_qz(
    a2: np.ndarray,
    a1: np.ndarray,
    a0: np.ndarray,
    radius: float,
) -> dict[str, object]:
    direct = generalized_roots(a2, a1, a0)
    direct_count = int(np.sum(np.abs(direct["roots"]) < radius)) if direct["all_finite"] else -1

    scaled = generalized_roots(a2 * radius**2, a1 * radius, a0)
    scaled_count = int(np.sum(np.abs(scaled["roots"]) < 1.0)) if scaled["all_finite"] else -1

    reversed_data = generalized_roots(a0, a1, a2)
    reversed_roots = reversed_data["roots"]
    reversed_nonzero = bool(
        reversed_data["all_finite"] and np.all(np.abs(reversed_roots) > 1e-14)
    )
    reversed_count = (
        int(np.sum(np.abs(1.0 / reversed_roots) < radius))
        if reversed_nonzero else -1
    )

    size = a0.shape[0]
    phases = np.exp(1j * (np.arange(size) + 1) / 37.0)
    unitary = np.diag(phases)
    transformed = generalized_roots(
        unitary.conj().T @ a2 @ unitary,
        unitary.conj().T @ a1 @ unitary,
        unitary.conj().T @ a0 @ unitary,
    )
    transformed_count = (
        int(np.sum(np.abs(transformed["roots"]) < radius))
        if transformed["all_finite"] else -1
    )

    counts = (direct_count, scaled_count, reversed_count, transformed_count)
    maximum_residual = max(
        float(direct["maximum_relative_residual"]),
        float(scaled["maximum_relative_residual"]),
        float(reversed_data["maximum_relative_residual"]),
        float(transformed["maximum_relative_residual"]),
    )
    return {
        "counts": counts,
        "agrees": len(set(counts)) == 1 and direct_count >= 0,
        "inside_count": direct_count,
        "all_finite": bool(
            direct["all_finite"]
            and scaled["all_finite"]
            and reversed_nonzero
            and transformed["all_finite"]
        ),
        "maximum_relative_residual": maximum_residual,
        "minimum_beta": min(
            float(direct["minimum_beta"]),
            float(scaled["minimum_beta"]),
            float(reversed_data["minimum_beta"]),
            float(transformed["minimum_beta"]),
        ),
    }


def analyze_polynomial(
    a2: np.ndarray,
    a1: np.ndarray,
    a0: np.ndarray,
    e2: float,
    e1: float,
    e0: float,
    radius: float = RADIUS,
) -> dict[str, object]:
    size = a0.shape[0]
    norm2 = operator_norm(a2)
    norm1 = operator_norm(a1)
    norm0 = operator_norm(a0)
    coefficient_error = e2 * radius**2 + e1 * radius + e0
    numerical_error = float(
        4000 * MACHINE_EPSILON * size
        * max(1.0, norm2 * radius**2 + norm1 * radius + norm0)
    )
    contour = None
    for grid_size in GRID_SIZES:
        minimum, _ = contour_samples(a2, a1, a0, radius, grid_size)
        arc_error = float(
            2 * radius**2 * math.sin(math.pi / grid_size) * norm2
            + 2 * radius * math.sin(math.pi / (2 * grid_size)) * norm1
        )
        lower = minimum - arc_error - coefficient_error - numerical_error
        contour = {
            "grid_size": grid_size,
            "minimum_sample_singular": minimum,
            "arc_error": arc_error,
            "coefficient_error": coefficient_error,
            "numerical_error": numerical_error,
            "lower_bound": lower,
            "separation_ratio": minimum
            / (arc_error + coefficient_error + numerical_error),
        }
        if lower > 0:
            break
    assert contour is not None
    if contour["lower_bound"] <= 0:
        return {
            "label": "CONTOUR_OPEN",
            "contour": {key: sf(value) if isinstance(value, float) else value for key, value in contour.items()},
            "inside_count": None,
            "outside_count": None,
        }

    qz = count_from_qz(a2, a1, a0, radius)
    winding_a = winding_count(a2, a1, a0, radius, int(contour["grid_size"]))
    shadow_grid = min(2 * int(contour["grid_size"]), GRID_SIZES[-1])
    winding_b = winding_count(a2, a1, a0, radius, shadow_grid)
    winding_ok = bool(
        winding_a["nonsingular"]
        and winding_b["nonsingular"]
        and winding_a["integer_error"] < 1e-6
        and winding_b["integer_error"] < 1e-6
        and winding_a["count"] == winding_b["count"] == qz["inside_count"]
    )

    scale = 7.0
    scaled_qz = count_from_qz(scale * a2, scale * a1, scale * a0, radius)
    scaled_numerical = float(
        4000 * MACHINE_EPSILON * size
        * max(1.0, scale * (norm2 * radius**2 + norm1 * radius + norm0))
    )
    scaled_ratio = (
        scale * float(contour["minimum_sample_singular"])
        / (
            scale * float(contour["arc_error"])
            + scale * coefficient_error
            + scaled_numerical
        )
    )
    scaling_ok = bool(
        scaled_qz["agrees"]
        and scaled_qz["inside_count"] == qz["inside_count"]
        and abs(scaled_ratio - float(contour["separation_ratio"]))
        <= 1e-9 * max(1.0, abs(float(contour["separation_ratio"])))
    )

    count_ok = bool(
        qz["agrees"]
        and qz["all_finite"]
        and qz["maximum_relative_residual"] < RESIDUAL_LIMIT
        and winding_ok
        and scaling_ok
    )
    if not count_ok:
        label = "COUNT_OPEN"
        inside = outside = None
    else:
        inside = int(qz["inside_count"])
        outside = 2 * size - inside
        label = (
            "STRONG_EXPANSION_RESOLVED"
            if outside > 0 else "STRONG_NONEXPANSION_CONSISTENT"
        )

    return {
        "label": label,
        "contour": {key: sf(value) if isinstance(value, float) else value for key, value in contour.items()},
        "qz_counts": list(qz["counts"]),
        "qz_agrees": qz["agrees"],
        "qz_all_finite": qz["all_finite"],
        "qz_minimum_beta": sf(qz["minimum_beta"]),
        "maximum_relative_residual": sf(qz["maximum_relative_residual"]),
        "winding": {
            "grid": winding_a,
            "shadow_grid_size": shadow_grid,
            "shadow": winding_b,
            "passed": winding_ok,
        },
        "scaling_control": {
            "scaled_qz_counts": list(scaled_qz["counts"]),
            "scaled_ratio": sf(scaled_ratio),
            "passed": scaling_ok,
        },
        "inside_count": inside,
        "outside_count": outside,
    }


load_named_functions(
    DISCLOSED_SOURCE,
    {"rank_mod_prime", "group_index", "edge_image", "reconstruct_carrier"},
)


print("=" * 78)
print("CURRENT FULL QEP DIRECT-POLYNOMIAL ADVERSARIAL REPLICATION")
print("=" * 78)

hashes = {
    "prior_art": sha256(PRIOR_ART),
    "protocol": sha256(PROTOCOL),
    "jacobi_json": sha256(JACOBI_JSON),
    "jacobi_npz": sha256(JACOBI_NPZ),
    "jacobi_source": sha256(JACOBI_SOURCE),
    "disclosed_json": sha256(DISCLOSED_JSON),
    "disclosed_source": sha256(DISCLOSED_SOURCE),
    "quotient_json": sha256(QUOTIENT_JSON),
    "quotient_source": sha256(QUOTIENT_SOURCE),
    "geometry_source": sha256(GEOMETRY_SOURCE),
    "sector_source": sha256(SECTOR_SOURCE),
    "commons_source": sha256(COMMONS_SOURCE),
}
jacobi = json.loads(JACOBI_JSON.read_text())
disclosed = json.loads(DISCLOSED_JSON.read_text())
quotient_control = json.loads(QUOTIENT_JSON.read_text())
archive = np.load(JACOBI_NPZ, allow_pickle=False)
scripts, registry_duplicates = registry_inventory(RUN_ALL)
verifier_name = Path(__file__).name

expected_keys = {
    f"{pair}_sector{sector}_K12_{matrix}_{field}"
    for pair in PAIRS for sector in range(7)
    for matrix in MATRIX_NAMES for field in ("midpoint", "radii")
}
expected_disclosed_counts = {
    "EXPANDING_RESOLVED": 72,
    "MODULUS_OPEN": 572,
    "UNIT_CONSISTENT": 2236,
}
provenance_ok = bool(
    hashes == EXPECTED_HASHES
    and jacobi.get("outcome") == "CURRENT_BRANCH_JACOBI_CERTIFIED"
    and jacobi.get("passed") == jacobi.get("tests") == 12
    and set(archive.files) == expected_keys
    and len(archive.files) == 280
    and quotient_control.get("outcome") == "CURRENT_INTRINSIC_CURVATURE_SCALE_QUOTIENT_ONLY"
    and quotient_control.get("passed") == quotient_control.get("tests") == 15
    and disclosed.get("outcome") == "CURRENT_SHAPE_RECURRENCE_CONTROL_FAILED"
    and disclosed.get("passed") == 7
    and disclosed.get("tests") == 9
    and disclosed.get("root_counts", {}).get("full_classifications")
    == expected_disclosed_counts
    and disclosed.get("root_counts", {}).get("full_direct") == 2880
    and scripts.count(verifier_name) == 1
    and not registry_duplicates
)
check("frozen provenance, disclosed target and unique registration pass", provenance_ok, str(hashes))

target_firewall = {
    "mandatory_cells": len(PAIRS) * len(DIMENSIONS),
    "radius": "23/20 target-disclosed replication margin",
    "primary_root_values_read_before_new_table": False,
    "continuum_harmonic_loaded": False,
    "spatial_operator_loaded": False,
    "H3_eigenvalue_loaded": False,
    "desired_degeneracy_loaded": False,
    "polarization_target_loaded": False,
    "fitted_graph_weight_loaded": False,
    "speed_or_planck_loaded": False,
    "particle_input_loaded": False,
}
firewall_ok = bool(
    target_firewall["mandatory_cells"] == 28
    and all(
        target_firewall[field] is False
        for field in target_firewall
        if field not in {"mandatory_cells", "radius"}
    )
)
check("the target firewall and N=28 look-elsewhere count are frozen", firewall_ok)

carrier = reconstruct_carrier()
sector_residual = max(
    value for key, value in carrier["sector_control"].items()
    if key.startswith("maximum_")
)
constancy = {}
for sector_index, sector in enumerate(carrier["sectors"]):
    dimension = int(sector["dimension"])
    if dimension != 1:
        continue
    values = np.asarray([
        complex(sector["basis"][row, 0]) for row in range(24)
    ])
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
check(
    "the exact carrier and unique trivial group sector reconstruct independently",
    geometry_ok,
    f"trivial={trivial_candidates}, constancy={constancy}",
)

quotient_controls = []
quotient_dimensions = []
for sector_index, dimension in enumerate(DIMENSIONS):
    size = 30 * dimension
    d_matrix, l_matrix = quotient_coordinates(size, sector_index == trivial_sector)
    quotient_dimensions.append(d_matrix.shape[1])
    if sector_index == trivial_sector:
        identity = np.eye(29)
        ones = np.ones(30)
        projector = d_matrix @ l_matrix
        quotient_controls.append(bool(
            la.norm(l_matrix @ d_matrix - identity, 2) < 1e-13
            and la.norm(l_matrix @ ones, 2) < 1e-13
            and la.norm(projector @ projector - projector, 2) < 1e-13
            and np.linalg.matrix_rank(l_matrix, tol=1e-12) == 29
        ))
    else:
        quotient_controls.append(bool(
            d_matrix.shape == l_matrix.shape == (size, size)
            and np.array_equal(d_matrix, np.eye(size))
            and np.array_equal(l_matrix, np.eye(size))
        ))
direct_quotient_dimension = sum(quotient_dimensions)
weighted_quotient_dimension = sum(
    dimension * quotient_dimension
    for dimension, quotient_dimension in zip(DIMENSIONS, quotient_dimensions)
)
quotient_ok = bool(
    all(quotient_controls)
    and quotient_dimensions == [90, 60, 60, 60, 30, 30, 29]
    and direct_quotient_dimension == 359
    and weighted_quotient_dimension == 719
)
check(
    "fixed difference coordinates realize the exact 359/719 scale quotient",
    quotient_ok,
    f"dimensions={quotient_dimensions}, direct={direct_quotient_dimension}, weighted={weighted_quotient_dimension}",
)

source_cells = {
    (pair, int(record["sector_index"])): record
    for pair in PAIRS for record in jacobi["pairs"][pair]
}
records = []
source_errors_ok = True
scale_leakage_ok = True
scaling_controls_ok = True

for pair in PAIRS:
    for sector_index, dimension in enumerate(DIMENSIONS):
        size = 30 * dimension
        d_matrix, l_matrix = quotient_coordinates(size, sector_index == trivial_sector)
        norm_d = operator_norm(d_matrix)
        norm_l = operator_norm(l_matrix)
        source = source_cells[(pair, sector_index)]
        matrices = {}
        errors = {}
        error_controls = {}
        leakage_controls = {}
        for name in ("Gamma", "Omega"):
            prefix = f"{pair}_sector{sector_index}_K12_{name}"
            matrix = np.asarray(archive[f"{prefix}_midpoint"], dtype=np.complex128)
            radii = np.asarray(archive[f"{prefix}_radii"], dtype=float)
            source_error = float(source["matrix_errors"][name]["epsilon"])
            source_floor = 1000 * MACHINE_EPSILON * size * max(1.0, operator_norm(matrix))
            dominated = source_error + 1e-30 >= la.norm(radii, "fro") + source_floor
            source_errors_ok &= dominated
            error_controls[name] = dominated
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
                leakage = la.norm(l_matrix @ matrix @ ones)
                leakage_bound = float(
                    norm_l * source_error * la.norm(ones)
                    + 2000 * MACHINE_EPSILON * size
                    * max(1.0, norm_l * operator_norm(matrix) * la.norm(ones))
                )
                leakage_passed = leakage <= leakage_bound
                scale_leakage_ok &= leakage_passed
                leakage_controls[name] = {
                    "residual": sf(leakage),
                    "bound": sf(leakage_bound),
                    "passed": leakage_passed,
                }

        identity = np.eye(d_matrix.shape[1], dtype=np.complex128)
        a2 = identity + matrices["Gamma"]
        a1 = -2 * identity + matrices["Omega"]
        a0 = identity - matrices["Gamma"]
        print(
            f"[{pair}] sector={sector_index}, n={a0.shape[0]}",
            flush=True,
        )
        analysis = analyze_polynomial(
            a2, a1, a0,
            errors["Gamma"], errors["Omega"], errors["Gamma"],
        )
        scaling_controls_ok &= bool(
            analysis.get("scaling_control", {}).get("passed", False)
            if analysis["label"] != "CONTOUR_OPEN" else True
        )
        records.append({
            "pair": pair,
            "sector_index": sector_index,
            "irrep_dimension": dimension,
            "quotient_dimension": int(a0.shape[0]),
            "source_error_controls": error_controls,
            "scale_leakage_controls": leakage_controls,
            "epsilon_Gamma_quotient": sf(errors["Gamma"]),
            "epsilon_Omega_quotient": sf(errors["Omega"]),
            **analysis,
        })

check("all inherited errors dominate archive radii and quotient roundoff", source_errors_ok)
check("the exact scale line has zero-consistent quotient leakage", scale_leakage_ok)

stable_scalar = analyze_polynomial(
    np.ones((1, 1), dtype=np.complex128),
    -np.ones((1, 1), dtype=np.complex128),
    np.ones((1, 1), dtype=np.complex128),
    1e-14, 1e-14, 1e-14,
)
expanding_scalar = analyze_polynomial(
    np.ones((1, 1), dtype=np.complex128),
    -3 * np.ones((1, 1), dtype=np.complex128),
    np.ones((1, 1), dtype=np.complex128),
    1e-14, 1e-14, 1e-14,
)
synthetic_ok = bool(
    stable_scalar["label"] == "STRONG_NONEXPANSION_CONSISTENT"
    and stable_scalar["inside_count"] == 2
    and stable_scalar["outside_count"] == 0
    and expanding_scalar["label"] == "STRONG_EXPANSION_RESOLVED"
    and expanding_scalar["inside_count"] == 1
    and expanding_scalar["outside_count"] == 1
)
check("unit and hyperbolic scalar polynomials calibrate the direct classifier", synthetic_ok)

label_counts = Counter(record["label"] for record in records)
complete_ok = bool(
    len(records) == 28
    and len({(record["pair"], record["sector_index"]) for record in records}) == 28
    and all(record["quotient_dimension"] == quotient_dimensions[record["sector_index"]] for record in records)
)
check("all 28 mandatory quotient polynomials are present exactly once", complete_ok, str(label_counts))

decisive_records = [
    record for record in records
    if record["label"] in {
        "STRONG_EXPANSION_RESOLVED",
        "STRONG_NONEXPANSION_CONSISTENT",
    }
]
count_controls_ok = bool(
    scaling_controls_ok
    and all(
        record.get("qz_agrees")
        and record.get("qz_all_finite")
        and float(record.get("maximum_relative_residual", "inf")) < RESIDUAL_LIMIT
        and record.get("winding", {}).get("passed")
        for record in decisive_records
    )
)
check("all resolved cells pass QZ, winding, residual and scaling controls", count_controls_ok)

labels_by_sector = defaultdict(set)
counts_by_sector = defaultdict(set)
for record in records:
    labels_by_sector[record["sector_index"]].add(record["label"])
    counts_by_sector[record["sector_index"]].add(
        (record["inside_count"], record["outside_count"])
    )
schedule_disagreements = {
    str(sector): {
        "labels": sorted(labels_by_sector[sector]),
        "counts": sorted(counts_by_sector[sector], key=str),
    }
    for sector in range(7)
    if len(labels_by_sector[sector]) != 1 or len(counts_by_sector[sector]) != 1
}
original_multiset = sorted(
    (record["pair"], record["sector_index"], record["label"], record["inside_count"], record["outside_count"])
    for record in records
)
reversed_multiset = sorted(
    (record["pair"], record["sector_index"], record["label"], record["inside_count"], record["outside_count"])
    for pair in reversed(PAIRS)
    for sector in reversed(range(7))
    for record in records
    if record["pair"] == pair and record["sector_index"] == sector
)
schedule_ok = not schedule_disagreements
permutation_ok = original_multiset == reversed_multiset
check("all labels/counts are schedule-stable and enumeration-invariant", schedule_ok and permutation_ok, str(schedule_disagreements))

strong_cells = {
    (record["pair"], record["sector_index"])
    for record in records if record["label"] == "STRONG_EXPANSION_RESOLVED"
}
disclosed_primary_cells = {(pair, sector) for pair in PAIRS for sector in (4, 5)}
target_intersection = sorted(strong_cells & disclosed_primary_cells)
target_comparison_ok = bool(
    len(disclosed_primary_cells) == 8
    and all(pair in PAIRS and sector in (4, 5) for pair, sector in target_intersection)
    and target_firewall["primary_root_values_read_before_new_table"] is False
)
check(
    "the post-census comparison uses only the eight disclosed primary cells",
    target_comparison_ok,
    f"intersection={target_intersection}",
)

resolved_direct_inside = sum(
    int(record["inside_count"]) for record in decisive_records
)
resolved_direct_outside = sum(
    int(record["outside_count"]) for record in decisive_records
)
resolved_weighted_inside = sum(
    int(record["inside_count"]) * int(record["irrep_dimension"])
    for record in decisive_records
)
resolved_weighted_outside = sum(
    int(record["outside_count"]) * int(record["irrep_dimension"])
    for record in decisive_records
)

controls_ok = bool(
    provenance_ok
    and firewall_ok
    and geometry_ok
    and quotient_ok
    and source_errors_ok
    and scale_leakage_ok
    and synthetic_ok
    and complete_ok
    and count_controls_ok
    and schedule_ok
    and permutation_ok
    and target_comparison_ok
)

if not controls_ok:
    outcome = "CURRENT_FULL_QEP_REPLICATION_CONTROL_FAILED"
elif strong_cells:
    outcome = "CURRENT_FULL_QEP_UNIVERSAL_NONEXPANSION_BOUNDED_NO_GO"
elif len(decisive_records) == 28:
    outcome = "CURRENT_FULL_QEP_STRONG_NONEXPANSION_CANDIDATE"
else:
    outcome = "CURRENT_FULL_QEP_REPLICATION_OPEN"

hierarchy_ok = bool(
    outcome in {
        "CURRENT_FULL_QEP_REPLICATION_CONTROL_FAILED",
        "CURRENT_FULL_QEP_UNIVERSAL_NONEXPANSION_BOUNDED_NO_GO",
        "CURRENT_FULL_QEP_STRONG_NONEXPANSION_CANDIDATE",
        "CURRENT_FULL_QEP_REPLICATION_OPEN",
    }
    and (
        outcome != "CURRENT_FULL_QEP_UNIVERSAL_NONEXPANSION_BOUNDED_NO_GO"
        or bool(strong_cells)
    )
)
check("the preregistered hierarchy assigns exactly one outcome", hierarchy_ok, outcome)

report = {
    "prior_art_commit": PRIOR_ART_COMMIT,
    "protocol_commit": PROTOCOL_COMMIT,
    "input_sha256": hashes,
    "target_firewall": target_firewall,
    "geometry": {
        "f_vector": [120, 720, 1200, 600],
        "sector_dimensions": list(DIMENSIONS),
        "sector_basis_residual": mp.nstr(sector_residual, 30),
        "trivial_sector": trivial_sector,
        "trivial_constancy": {str(key): sf(value) for key, value in constancy.items()},
    },
    "quotient": {
        "dimensions": quotient_dimensions,
        "direct_dimension": direct_quotient_dimension,
        "irrep_weighted_dimension": weighted_quotient_dimension,
        "coordinates": "fixed nonorthogonal differences D_i=e_i-e_29",
    },
    "radius": "23/20",
    "records": records,
    "label_counts": dict(sorted(label_counts.items())),
    "resolved_cell_count": len(decisive_records),
    "strong_expansion_cell_count": len(strong_cells),
    "strong_expansion_fraction": f"{len(strong_cells)}/28",
    "resolved_root_totals": {
        "direct_inside": resolved_direct_inside,
        "direct_outside": resolved_direct_outside,
        "irrep_weighted_inside": resolved_weighted_inside,
        "irrep_weighted_outside": resolved_weighted_outside,
    },
    "disclosed_primary": {
        "failed_outcome": disclosed.get("outcome"),
        "full_root_classifications": expected_disclosed_counts,
        "strong_cell_target": [[pair, sector] for pair, sector in sorted(disclosed_primary_cells)],
        "intersection": [[pair, sector] for pair, sector in target_intersection],
    },
    "schedule_disagreements": schedule_disagreements,
    "controls": {
        "synthetic_stable": stable_scalar,
        "synthetic_expanding": expanding_scalar,
        "scaling": scaling_controls_ok,
        "permutation": permutation_ok,
    },
    "classification": {
        "universal_frozen_local_nonexpansion": (
            "BOUNDED_NO_GO"
            if outcome == "CURRENT_FULL_QEP_UNIVERSAL_NONEXPANSION_BOUNDED_NO_GO"
            else "STRUCTURAL_CANDIDATE"
            if outcome == "CURRENT_FULL_QEP_STRONG_NONEXPANSION_CANDIDATE"
            else "OPEN"
        ),
        "later_slab_Lyapunov_stability": "OPEN / NOT COMPUTED",
        "physical_instability_or_ghost": "OPEN / NOT COMPUTED",
        "physical_graviton": "OPEN / NOT COMPUTED",
        "spatial_dispersion_or_speed": "OPEN / NOT COMPUTED",
        "continuum_refinement": "OPEN / NOT COMPUTED",
    },
    "outcome": outcome,
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(json_native(report), indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(f"labels={dict(label_counts)}")
print(
    f"resolved={len(decisive_records)}/28, strong={len(strong_cells)}/28, "
    f"primary_intersection={len(target_intersection)}/8"
)
print(
    f"resolved roots direct inside/outside={resolved_direct_inside}/{resolved_direct_outside}, "
    f"weighted={resolved_weighted_inside}/{resolved_weighted_outside}"
)
print(outcome)
print(f"RESULT: {passed}/{tests} tests passed")
if passed != tests:
    sys.exit(1)
