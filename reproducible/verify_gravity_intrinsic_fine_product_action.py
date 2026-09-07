#!/usr/bin/env python3
"""Complete 4D fine product: fixed-boundary stationarity, not an evolution."""

import ast
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
import traceback

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_intrinsic_fine_product_action.json"
PROTOCOL_COMMIT = "b6d09e8"
FROZEN = {
    "docs/gravity/gravity_intrinsic_fine_product_action_protocol.md":
        "b1fb1e8d84560ba1c897782c27337ae5055ec46d5f055c4c623997e8d2f50b86",
    "reproducible/gravity_intrinsic_fine_initial_metric.json":
        "af41dc5073d6c41801aacb123afa25e7942daeb652d959299b2b1fd4887e9c4f",
    "reproducible/gravity_intrinsic_fine_initial_metric_adversarial.json":
        "b534ebceca4875149d288f1bb8a76f1cd7c5aafa2f4c6a316433a767d01b51f5",
    "reproducible/verify_gravity_600cell_refined_h4_stationary_fill.py":
        "89aab727792e20a81e7577e0425f8fa4b1e84e2a7ae66caa9e79a4aebf3581e7",
}
MASKS = tuple(range(1, 16))
PAIRS = tuple((s, t) for s in MASKS for t in MASKS if s != t and s & t == s)
VARIABLES = tuple(sorted(tuple((kind,)+pair for kind in ("old", "new", "cross") for pair in PAIRS)
                         + tuple(("rho", s) for s in MASKS)))
INTERNAL = tuple(v for v in VARIABLES if v[0] in ("cross", "rho"))
ORDERS = ((1, 2, 3, 4), (4, 3, 2, 1))
CHECKS = {}
RECORD = {"protocol_commit": PROTOCOL_COMMIT, "rows": [], "combinatorics": []}


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate check label")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def fmt(v):
    return mp.nstr(v, mp.mp.dps-5, strip_zeros=False)


def zfmt(v):
    return {"real": fmt(mp.re(v)), "imag": fmt(mp.im(v))}


def norm(values):
    return max(abs(x) for x in values)


def mask(text):
    return sum(1 << int(i) for i in text)


def label(variable):
    return ":".join(map(str, variable))


def canonical(states):
    return tuple(sorted(states, key=lambda v: (v[1], v[0])))


def states_label(states):
    return "|".join(f"{s}:{t}" for s, t in states)


def largest(states):
    result = 0
    for s, _ in states:
        result |= s
    return result


def primitives():
    source = HERE/"verify_gravity_600cell_refined_h4_stationary_fill.py"
    names = {"signed_volume_square", "log_minus", "angle_record", "edge_coordinate",
             "simplex_squared", "triangle_area_and_derivatives"}
    nodes = [n for n in ast.parse(source.read_text()).body if isinstance(n, ast.FunctionDef) and n.name in names]
    if {n.name for n in nodes} != names:
        raise ValueError("original primitive missing")
    scope = {"mp": mp, "combinations": combinations}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(source), "exec"), scope)
    return scope


def incidence(order, populations):
    simplices = []
    for p in permutations(range(4)):
        chain = [sum(1 << r for r in p[:k]) for k in range(1, 5)]
        ordered = sorted(chain, key=lambda s: order.index(s.bit_count()))
        for pivot in range(4):
            simplices.append(canonical([(s, 0) for s in ordered[:pivot+1]]
                                       + [(s, 1) for s in ordered[pivot:]]))
    faces = {k: Counter() for k in range(5)}
    signatures = defaultdict(list)
    for simplex in simplices:
        for k in range(5):
            for face in combinations(simplex, k+1):
                face = canonical(face)
                faces[k][face] += 1
                if k == 2:
                    signatures[face].append(simplex)
    triangles = []
    for face, star in sorted(signatures.items()):
        n = populations[largest(face)]
        triangles.append({"states": face, "count": n,
                          "star": [(s, Fraction(14400, n)) for s in sorted(star)]})
    return {"order": order, "simplices": sorted(simplices), "faces": faces,
            "triangles": triangles, "counts": [sum(populations[largest(f)] for f in faces[k]) for k in range(5)]}


def serialize_incidence(comb, populations):
    return {"order": list(comb["order"]), "f_vector": comb["counts"],
            "type_counts": [len(comb["faces"][k]) for k in range(5)],
            "simplices": [states_label(s) for s in comb["simplices"]],
            "triangles": [{"states": states_label(r["states"]), "population": r["count"],
                           "signature": [{"simplex": states_label(s), "multiplicity": int(m)} for s, m in r["star"]]}
                          for r in comb["triangles"]],
            "edge_populations": {label(p["edge_coordinate"](*f)[0]): populations[largest(f)]
                                 for f in comb["faces"][1]}}


def product(lengths, tau):
    return {v: tau*tau if v[0] == "rho" else lengths[v[1:]]**2-(tau*tau if v[0] == "cross" else 0)
            for v in VARIABLES}


def evaluate(comb, coordinates, type_masses, geometry_checks=False):
    angles = {}
    identity_error, min_argument = mp.mpf(0), mp.inf
    lorentzian, min_face_square = True, mp.inf
    for simplex in comb["simplices"]:
        squared = p["simplex_squared"](simplex, coordinates)
        local, identity, argument = p["angle_record"](squared)
        identity_error = max(identity_error, identity)
        min_argument = min(min_argument, argument)
        for local_face, theta in local.items():
            angles[simplex, canonical(simplex[i] for i in local_face)] = theta
        if geometry_checks:
            gram = mp.matrix([[(squared[0][i]+squared[0][j]-squared[i][j])/2 for j in range(1, 5)] for i in range(1, 5)])
            ev = list(mp.eigsy(gram, eigvals_only=True))
            lorentzian &= sum(x > 0 for x in ev) == 3 and sum(x < 0 for x in ev) == 1
            for k in range(1, 5):
                min_face_square = min(min_face_square, *(abs(p["signed_volume_square"](squared, f)) for f in combinations(range(5), k+1)))
    gravity = mp.mpc(0)
    gradient = {v: mp.mpc(0) for v in VARIABLES}
    curvatures = {}
    for row in comb["triangles"]:
        states, n = row["states"], row["count"]
        base = mp.pi if len({t for s, t in states}) == 1 else 2*mp.pi
        curvature = base+mp.fsum(int(m)*angles[simplex, states] for simplex, m in row["star"])
        area, derivatives = p["triangle_area_and_derivatives"](states, coordinates)
        gravity += -mp.j*n*area*curvature
        for v, da in derivatives:
            gradient[v] += -mp.j*n*curvature*da*coordinates[v]
        curvatures[states] = curvature
    dust = -8*mp.pi*mp.fsum(type_masses[s]*mp.sqrt(coordinates["rho", s]) for s in MASKS)
    for s in MASKS:
        gradient["rho", s] -= 4*mp.pi*type_masses[s]*mp.sqrt(coordinates["rho", s])
    return {"action": gravity+dust, "gravitational": gravity, "dust": dust, "gradient": gradient,
            "curvatures": curvatures, "identity_error": identity_error, "min_argument": min_argument,
            "imaginary_curvature": norm(mp.im(c) for c in curvatures.values()),
            "lorentzian": lorentzian, "min_face_square": min_face_square}


def scales(tau, type_masses, populations, lengths):
    return {v: 4*mp.pi*tau*type_masses[v[1]] if v[0] == "rho" else
            tau*populations[v[2]]*lengths[v[1:]] for v in VARIABLES}


def main():
    hashes = {f: sha256((ROOT/f).read_bytes()).hexdigest() for f in FROZEN}
    RECORD["input_hashes"] = hashes
    check("all frozen protocol, candidate and action hashes", hashes == FROZEN)
    if hashes != FROZEN:
        raise ValueError("frozen input mismatch")
    primary = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    adversary = json.loads((HERE/"gravity_intrinsic_fine_initial_metric_adversarial.json").read_text())
    check("initial candidate was independently corroborated before this audit",
          primary["passed"] == primary["total"] == 21 and adversary["passed"] == adversary["total"] == 27)
    populations = {mask(r["label"]): r["population"] for r in primary["types"]}
    mass_fractions = {mask(r["label"]): Fraction(r["mass_per_vertex"])*r["population"] for r in primary["types"]}
    check("all fixed material type masses positive and sum to one", min(mass_fractions.values()) > 0 and sum(mass_fractions.values()) == 1)
    combs = {order: incidence(order, populations) for order in ORDERS}
    spatial_f = (62880, 408480, 691200, 345600, 0)
    expected_f = [(k+2)*spatial_f[k]+(k*spatial_f[k-1] if k else 0) for k in range(5)]
    for order, comb in combs.items():
        tag = "".join(map(str, order))
        check(f"{tag}: complete product simplex and weighted f-vector counts",
              len(set(comb["simplices"])) == 96 and comb["counts"] == expected_f
              and [len(comb["faces"][k]) for k in range(5)] == [30, 165, 340, 300, 96])
        check(f"{tag}: every incidence multiplicity is integral with correct facet gluing",
              all(m.denominator == 1 for r in comb["triangles"] for s, m in r["star"])
              and all(Fraction(n*14400, populations[largest(f)]) == (1 if len({t for s, t in f}) == 1 else 2)
                      for f, n in comb["faces"][3].items()))
        edges = {p["edge_coordinate"](*f)[0] for f in comb["faces"][1]}
        check(f"{tag}: all 165 edge types and 65 internal equations present",
              edges == set(VARIABLES) and len(INTERNAL) == 65
              and sum(populations[v[1] if v[0] == "rho" else v[2]] for v in INTERNAL) == 471360)
        check(f"{tag}: complete triangle occurrence census agrees",
              sum(r["count"]*sum(int(m) for s, m in r["star"]) for r in comb["triangles"]) == 10*expected_f[4])
        RECORD["combinatorics"].append(serialize_incidence(comb, populations))
    for dps in (80, 120):
        mp.mp.dps = dps
        gate = mp.mpf("1e-50" if dps == 80 else "1e-90")
        lengths = {tuple(mask(t) for t in k.split("|")): mp.mpf(v) for k, v in primary["selected"][str(dps)]["edge_lengths"].items()}
        type_masses = {s: mp.mpf(v.numerator)/v.denominator for s, v in mass_fractions.items()}
        spatial_k = {s: mp.mpf(primary["selected"][str(dps)]["curvature_per_vertex"]["".join(str(i) for i in range(4) if s & (1 << i))])*populations[s] for s in MASKS}
        l, tau0 = mp.mpf(".3"), mp.mpf(".01")
        tri = ((1, 0), (2, 0), (1, 1))
        calibration_coordinates = {("old", 1, 2): l*l, ("cross", 1, 2): l*l-tau0*tau0, ("rho", 1): tau0*tau0}
        area, derivatives = p["triangle_area_and_derivatives"](tri, calibration_coordinates)
        deriv = {v: q*calibration_coordinates[v] for v, q in derivatives}
        check(f"{dps}: signed timelike Heron and all three derivative controls",
              abs(area-mp.j*l*tau0/2) < gate and abs(deriv["cross", 1, 2]) < gate
              and abs(deriv["old", 1, 2]-mp.j*l*tau0/4) < gate
              and abs(deriv["rho", 1]-mp.j*l*tau0/4) < gate)
        for tau_text in ("0.001", "0.0005"):
            tau = mp.mpf(tau_text)
            coordinates = product(lengths, tau)
            scale = scales(tau, type_masses, populations, lengths)
            schedule_gradients = []
            for order in ORDERS:
                tag = f"{dps}/{tau_text}/{''.join(map(str, order))}"
                print(f"[INFO] complete 4D evaluation {tag}", flush=True)
                comb = combs[order]
                value = evaluate(comb, coordinates, type_masses, True)
                gradient = value["gradient"]
                residual = norm(gradient[v]/scale[v] for v in INTERNAL)
                action_error = abs(value["action"])/(8*mp.pi*tau)
                identity = norm((gradient["rho", s]-tau*(spatial_k[s]-8*mp.pi*type_masses[s])/2)/scale["rho", s] for s in MASKS)
                check(f"{tag}: every simplex Lorentzian, no null face or cross edge",
                      value["lorentzian"] and value["min_face_square"] > 0 and min(coordinates[("cross",)+e] for e in PAIRS) > 0)
                check(f"{tag}: complete complex angle branch and real curvature", max(value["identity_error"], value["imaginary_curvature"]) < gate and value["min_argument"] > 0)
                check(f"{tag}: full action and all internal equations stationary", max(residual, action_error) < gate)
                check(f"{tag}: all vertical equations agree with independent spatial constraints", identity < gate)
                changed = dict(type_masses)
                changed[1] += mp.mpf(1)/10000
                changed[2] -= mp.mpf(1)/10000
                wrong = {s: gradient["rho", s]-4*mp.pi*tau*(changed[s]-type_masses[s]) for s in MASKS}
                check(f"{tag}: conserved total mass with wrong local distribution fails",
                      min(changed.values()) > 0 and abs(mp.fsum(changed.values())-1) < gate
                      and norm(wrong[s]/scale["rho", s] for s in MASKS) > mp.mpf("1e-4"))
                seam = {e: gradient[("new",)+e]+gradient[("old",)+e] for e in PAIRS}
                seam_norm = norm(seam[e]/scale[("old",)+e] for e in PAIRS)
                check(f"{tag}: identical-copy seam is retained and nonzero", seam_norm > mp.mpf("1e-5"))
                row = {"dps": dps, "tau": tau_text, "order": list(order),
                       "gradient": {label(v): zfmt(g) for v, g in gradient.items()},
                       "curvature": {states_label(f): zfmt(c) for f, c in value["curvatures"].items()},
                       "action": zfmt(value["action"]), "gravity": zfmt(value["gravitational"]), "dust": fmt(value["dust"]),
                       "internal_relative_residual": fmt(residual), "action_relative_residual": fmt(action_error),
                       "spatial_action_identity_error": fmt(identity), "seam_relative_max": fmt(seam_norm),
                       "seam_scale_pullback": zfmt(2*mp.fsum(seam.values())),
                       "minimum_face_volume_square_magnitude": fmt(value["min_face_square"]),
                       "max_angle_identity_error": fmt(value["identity_error"]),
                       "max_imaginary_curvature": fmt(value["imaginary_curvature"])}
                if dps == 80 and tau_text == "0.001" and order == ORDERS[0]:
                    direction = {v: mp.mpf((-1)**j)/(j+1) for j, v in enumerate(VARIABLES)}
                    differences = []
                    for h in (mp.mpf("1e-10"), mp.mpf("5e-11")):
                        plus = {v: q*mp.exp(h*direction[v]) for v, q in coordinates.items()}
                        minus = {v: q*mp.exp(-h*direction[v]) for v, q in coordinates.items()}
                        differences.append((evaluate(comb, plus, type_masses)["action"]-evaluate(comb, minus, type_masses)["action"])/(2*h))
                    expected = mp.fsum(gradient[v]*direction[v] for v in VARIABLES)
                    fd_error = abs((4*differences[1]-differences[0])/3-expected)/max(1, abs(expected))
                    row["direct_full_action_difference_error"] = fmt(fd_error)
                    check("direct full-action Richardson derivative agrees", fd_error < mp.mpf("1e-25"))
                RECORD["rows"].append(row)
                schedule_gradients.append(gradient)
            check(f"{dps}/{tau_text}: reversing schedule preserves every internal and boundary derivative",
                  norm((schedule_gradients[0][v]-schedule_gradients[1][v])/scale[v] for v in VARIABLES) < gate)
    RECORD["scope"] = "Fixed-boundary internal stationarity only; identical-copy seam nonzero; free matter and evolution OPEN."


if __name__ == "__main__":
    try:
        p = primitives()
        main()
    except Exception:
        RECORD["exception"] = traceback.format_exc()
        print(RECORD["exception"], flush=True)
        CHECKS["execution completed without exception"] = False
    RECORD["checks"] = CHECKS
    RECORD["passed"], RECORD["total"] = sum(CHECKS.values()), len(CHECKS)
    OUTPUT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}", flush=True)
    raise SystemExit(0 if all(CHECKS.values()) else 1)
