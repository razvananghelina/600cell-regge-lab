#!/usr/bin/env python3
"""Validate prescribed-mass metrics against the original 4D Lorentzian action."""

import ast
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_prescribed_dust_initial_geometry_adversarial.json"
PROTOCOL_COMMIT = "887169c"
PRIMARY_COMMIT = "0854796"
FROZEN = {
    "docs/gravity/gravity_prescribed_dust_initial_geometry_protocol.md":
        "19b64a2f6cd8c25d1745decd587b48d1ed77b3a7379cf91bab05ec42d6c6107a",
    "reproducible/gravity_prescribed_dust_initial_geometry.json":
        "9a76e48a042a7d3e0c7e2c17f62e2249727fd5d22c6d55bfdd4f3db9c3d377f1",
    "reproducible/verify_gravity_600cell_refined_h4_stationary_fill.py":
        "89aab727792e20a81e7577e0425f8fa4b1e84e2a7ae66caa9e79a4aebf3581e7",
    "reproducible/gravity_600cell_refined_h4_stationary_fill.json":
        "283be37bc7530a3cc4fce9e279272359f107f09fb7b1b0eaff141059bfb4e018",
    "reproducible/gravity_600cell_refined_canonical_map_feasibility.json":
        "ab6209bc745b4c988b59b8c0416522dd2e4a434f17f4cfd596df817bb48ff02e",
}
PAIRS = tuple(combinations(range(4), 2))
VARIABLES = (tuple(("old",)+p for p in PAIRS)
             + tuple(("new",)+p for p in PAIRS)
             + tuple(("cross",)+p for p in PAIRS)
             + tuple(("rho", r) for r in range(4)))
INTERNAL = tuple(("cross",)+p for p in PAIRS) + tuple(("rho", r) for r in range(4))
RANK_SIZES = (120, 720, 1200, 600)
CHECKS = {}


def check(label, condition):
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def fmt(value, digits=None):
    return mp.nstr(value, digits or mp.mp.dps-5, strip_zeros=False)


def norm(values):
    return max(abs(x) for x in values)


def load_original_action():
    source = HERE / "verify_gravity_600cell_refined_h4_stationary_fill.py"
    allowed = {
        "canonical_states", "signed_volume_square", "log_minus", "angle_record",
        "edge_coordinate", "simplex_squared", "triangle_area_and_derivatives",
        "evaluate_schedule",
    }
    nodes = [node for node in ast.parse(source.read_text()).body
             if isinstance(node, ast.FunctionDef) and node.name in allowed]
    if {node.name for node in nodes} != allowed:
        raise ValueError("missing original action definition")
    namespace = {"mp": mp, "combinations": combinations, "VARIABLES": VARIABLES}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(source), "exec"), namespace)
    return namespace


def parse_states(label):
    return tuple((int(part[1:part.index("t")]), int(part[part.index("t")+1:]))
                 for part in label.split("|"))


def parse_combinatorics(saved):
    return {
        "simplex_types": [{"states": parse_states(row["states"]), "count": row["count"]}
                          for row in saved["simplex_types"]],
        "triangle_types": [
            {"states": parse_states(row["states"]), "count": row["count"],
             "contributions": [
                 {"simplex": parse_states(c["simplex"]),
                  "triangle": parse_states(c["triangle"]), "multiplicity": c["multiplicity"]}
                 for c in row["signature"]
             ]} for row in saved["triangle_types"]
        ],
    }


def dot(a, b):
    return mp.fsum(x*y for x, y in zip(a, b))


def cross(a, b):
    return mp.matrix([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])


def cartesian_tetrahedron(lengths, populations):
    def l(a, b):
        return lengths[tuple(sorted((a, b)))]

    x2 = (l(0, 1)**2+l(0, 2)**2-l(1, 2)**2)/(2*l(0, 1))
    y2 = mp.sqrt(l(0, 2)**2-x2*x2)
    x3 = (l(0, 1)**2+l(0, 3)**2-l(1, 3)**2)/(2*l(0, 1))
    y3 = ((l(0, 2)**2+l(0, 3)**2-l(2, 3)**2)/2-x2*x3)/y2
    z3 = mp.sqrt(l(0, 3)**2-x3*x3-y3*y3)
    vertices = [mp.matrix(v) for v in ((0, 0, 0), (l(0, 1), 0, 0), (x2, y2, 0), (x3, y3, z3))]
    normals = []
    for omitted in range(4):
        a, b, c = [r for r in range(4) if r != omitted]
        normal = cross(vertices[b]-vertices[a], vertices[c]-vertices[a])
        if dot(normal, vertices[omitted]-vertices[a]) > 0:
            normal = -normal
        normals.append(normal/mp.sqrt(dot(normal, normal)))
    deficits, ranks = {}, [mp.mpf(0)]*4
    for pair in PAIRS:
        a, b = [r for r in range(4) if r not in pair]
        angle = mp.acos(-dot(normals[a], normals[b]))
        deficits[pair] = 2*mp.pi - (14400//populations[pair])*angle
        value = populations[pair]*lengths[pair]*deficits[pair]/2
        for r in pair:
            ranks[r] += value
    volume = 14400*abs(dot(vertices[1], cross(vertices[2], vertices[3])))/6
    return ranks, volume, deficits


def independent_reference(populations):
    # Four unit 600-cell vertices with the correct pairwise scalar products;
    # explicitly form normalized face sums, rather than a nested-dot formula.
    c = (1+mp.sqrt(5))/4
    matrix = mp.matrix([[mp.mpf(1) if i == j else c for j in range(4)] for i in range(4)])
    points = mp.cholesky(matrix)
    face_points = []
    for rank in range(4):
        point = mp.matrix([mp.fsum(points[i, j] for i in range(rank+1)) for j in range(4)])
        face_points.append(point/mp.sqrt(dot(point, point)))
    lengths = {p: mp.sqrt(dot(face_points[p[0]]-face_points[p[1]],
                              face_points[p[0]]-face_points[p[1]])) for p in PAIRS}
    ranks, _, _ = cartesian_tetrahedron(lengths, populations)
    factor = 8*mp.pi/mp.fsum(ranks)
    return {p: factor*l for p, l in lengths.items()}


def product_coordinates(lengths, tau):
    coordinates = {}
    for p in PAIRS:
        coordinates[("old",)+p] = lengths[p]**2
        coordinates[("new",)+p] = lengths[p]**2
        coordinates[("cross",)+p] = lengths[p]**2-tau*tau
    for r in range(4):
        coordinates["rho", r] = tau*tau
    return coordinates


def main():
    hashes = {path: sha256((ROOT/path).read_bytes()).hexdigest() for path in FROZEN}
    check("original action, full incidence, primary artifact and protocol hashes match", hashes == FROZEN)
    primary = json.loads((HERE/"gravity_prescribed_dust_initial_geometry.json").read_text())
    check("the primary candidate was committed with all 27 checks before this evaluation",
          primary["passed"] == primary["total"] == 27 and primary["mass_adjusted_after_solve"] is False)
    frozen_incidence = json.loads((HERE/"gravity_600cell_refined_h4_stationary_fill.json").read_text())
    saved_orders = {tuple(row["order"]): row for row in frozen_incidence["combinatorics"]}
    orders = ((0, 1, 2, 3), (3, 2, 1, 0))
    check("frozen unmixed complete incidence covers both independent schedules",
          all(saved_orders[o]["mixed_triangle_types"] == 0
              and saved_orders[o]["pentachora"] == 57600 for o in orders))
    combinatorics = {o: parse_combinatorics(saved_orders[o]) for o in orders}
    layer = json.loads((HERE/"gravity_600cell_refined_canonical_map_feasibility.json").read_text())["levels"]["projected_barycentric"]
    populations = {p: layer["colour_pair_edge_populations"][f"{p[0]}-{p[1]}"] for p in PAIRS}
    action = load_original_action()
    rows = []
    for dps in (80, 120):
        with mp.workdps(dps):
            gate = mp.mpf("1e-50" if dps == 80 else "1e-90")
            candidate = primary["selected"][str(dps)]
            lengths = {p: mp.mpf(candidate["edge_lengths"][f"{p[0]}-{p[1]}"]) for p in PAIRS}
            ranks, volume, deficits = cartesian_tetrahedron(lengths, populations)
            check(f"{dps}: independent Cartesian geometry and cross-product dihedrals agree",
                  abs(volume-mp.mpf(candidate["volume"])) < gate
                  and norm([r-2*mp.pi for r in ranks]) < gate
                  and norm([deficits[p]-mp.mpf(candidate["deficits"][f"{p[0]}-{p[1]}"])
                            for p in PAIRS]) < gate)
            density = [(mp.mpf(1)/(4*n))/(volume/(4*n)) for n in RANK_SIZES]
            check(f"{dps}: masses remain positive, conserved and P1-uniform on the corrected geometry",
                  min(density) > 0 and norm([d-density[0] for d in density]) < gate)
            reference = independent_reference(populations)
            check(f"{dps}: independent face-sum reconstruction recovers the uncorrected reference",
                  norm([reference[p]-mp.mpf(candidate["reference_edge_lengths"][f"{p[0]}-{p[1]}"])
                        for p in PAIRS]) < gate)
            for tau_text in ("0.01", "0.005"):
                tau = mp.mpf(tau_text)
                coordinates = product_coordinates(lengths, tau)
                reversed_gradients = []
                for order in orders:
                    print(f"[INFO] full 4D action: dps={dps}, tau={tau_text}, order={order}", flush=True)
                    comb = combinatorics[order]
                    evaluation = action["evaluate_schedule"](comb, {"mass": mp.mpf(1)}, coordinates)
                    residual = norm(evaluation["gradient"][key] for key in INTERNAL)
                    identity_error = norm(evaluation["gradient"]["rho", r]-tau*(ranks[r]-2*mp.pi)/2
                                          for r in range(4))
                    eigenvalues = []
                    for record in comb["simplex_types"]:
                        squared = action["simplex_squared"](record["states"], coordinates)
                        gram = mp.matrix([[(squared[0][i]+squared[0][j]-squared[i][j])/2
                                           for j in range(1, 5)] for i in range(1, 5)])
                        eigenvalues.append(list(mp.eigsy(gram, eigvals_only=True)))
                    tag = f"{dps}/{tau_text}/{''.join(map(str, order))}"
                    check(f"{tag}: all simplex metrics are Lorentzian and cross coordinates are nonzero",
                          all(sum(e < 0 for e in eigen) == 1 and sum(e > 0 for e in eigen) == 3
                              for eigen in eigenvalues)
                          and min(abs(coordinates[("cross",)+p]) for p in PAIRS) > 0)
                    check(f"{tag}: unchanged angle branch identities remain valid",
                          evaluation["maximum_angle_identity_residual"] < gate
                          and evaluation["maximum_imaginary_curvature"] < gate
                          and evaluation["minimum_angle_argument"] > 0)
                    check(f"{tag}: full action and every vertical/cross equation vanish",
                          residual < gate and abs(evaluation["action"]) < gate)
                    check(f"{tag}: 4D vertical action derivative agrees with independent spatial balance",
                          identity_error < gate)
                    old_evaluation = action["evaluate_schedule"](
                        comb, {"mass": mp.mpf(1)}, product_coordinates(reference, tau))
                    old_residual = norm(old_evaluation["gradient"]["rho", r] for r in range(4))
                    check(f"{tag}: the uncorrected metric with identical mass still fails",
                          old_residual > mp.mpf("1e-5"))
                    # This is the same source action with rank 0 increased and
                    # rank 1 decreased by 1/100, not a change in total mass.
                    corrupted = [evaluation["gradient"]["rho", r]
                                 - 4*mp.pi*tau*mp.mpf((1, -1, 0, 0)[r])/100 for r in range(4)]
                    check(f"{tag}: a mass-conserving rank transfer breaks local stationarity",
                          norm(corrupted) > mp.mpf("1e-5"))
                    reversed_gradients.append([evaluation["gradient"][key] for key in INTERNAL])
                    rows.append({
                        "dps": dps, "tau": tau_text, "order": order,
                        "complete_internal_residual": fmt(residual),
                        "action_absolute": fmt(abs(evaluation["action"])),
                        "spatial_action_identity_error": fmt(identity_error),
                        "uncorrected_reference_residual": fmt(old_residual),
                        "corrupted_mass_residual": fmt(norm(corrupted)),
                        "minimum_gram_eigenvalue_magnitude": fmt(min(abs(e) for ev in eigenvalues for e in ev)),
                    })
                    if dps == 80 and tau_text == "0.01" and order == orders[0]:
                        differences = []
                        for step in (mp.mpf("1e-10"), mp.mpf("5e-11")):
                            plus, minus = dict(coordinates), dict(coordinates)
                            plus["rho", 0] *= mp.exp(step)
                            minus["rho", 0] *= mp.exp(-step)
                            value_plus = action["evaluate_schedule"](comb, {"mass": mp.mpf(1)}, plus)["action"]
                            value_minus = action["evaluate_schedule"](comb, {"mass": mp.mpf(1)}, minus)["action"]
                            differences.append((value_plus-value_minus)/(2*step))
                        direct = (4*differences[1]-differences[0])/3
                        error = abs(direct-evaluation["gradient"]["rho", 0])
                        check("direct varied 4D action agrees with the assembled derivative", error < mp.mpf("1e-30"))
                        rows[-1]["direct_action_difference_error"] = fmt(error)
                check(f"{dps}/{tau_text}: reversing the complete staircase preserves every internal equation",
                      norm([a-b for a, b in zip(*reversed_gradients)]) < gate)
    passed = sum(CHECKS.values())
    result = {
        "protocol_commit": PROTOCOL_COMMIT, "primary_commit": PRIMARY_COMMIT,
        "input_sha256": hashes, "checks": CHECKS, "passed": passed, "total": len(CHECKS),
        "outcome": "PRESCRIBED_DUST_INITIAL_METRIC_4D_CORROBORATED" if passed == len(CHECKS) else "PRESCRIBED_DUST_INITIAL_METRIC_ADVERSARIAL_OPEN",
        "rows": rows, "new_roots_solved": False, "old_census_rerun": False,
        "all_24_schedules_claimed": False, "time_evolution_claimed": False,
        "physical_free_dust_claimed": False, "formal_interval_existence_claimed": False,
        "mass_fitted_after_result": False, "full_suite_run": False,
    }
    OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    print(f"RESULT: {passed}/{len(CHECKS)}; {result['outcome']}", flush=True)
    raise SystemExit(0 if passed == len(CHECKS) else 1)


if __name__ == "__main__":
    main()
