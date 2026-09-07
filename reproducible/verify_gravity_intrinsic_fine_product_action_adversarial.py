#!/usr/bin/env python3
"""Independent product paths, Cartesian curvature and symbolic Heron audit.

No primary incidence, complex-angle or action routine is imported. The
saved primary is a target-disclosed comparator, not the geometric evaluator.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
import traceback

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_intrinsic_fine_product_action_adversarial.json"
FROZEN = {
    "docs/gravity/gravity_intrinsic_fine_product_action_protocol.md":
        "b1fb1e8d84560ba1c897782c27337ae5055ec46d5f055c4c623997e8d2f50b86",
    "reproducible/gravity_intrinsic_fine_product_action.json":
        "902bee12edd6575b129de252c8246af7210e90646422a75fa6595e2c7b5e2a73",
    "reproducible/gravity_intrinsic_fine_initial_metric.json":
        "af41dc5073d6c41801aacb123afa25e7942daeb652d959299b2b1fd4887e9c4f",
    "reproducible/gravity_600cell_refined_canonical_map_feasibility.json":
        "ab6209bc745b4c988b59b8c0416522dd2e4a434f17f4cfd596df817bb48ff02e",
}
CHECKS = {}
RECORD = {"protocol_commit": "b6d09e8", "primary_artifact_commit": "cb7365e",
          "combinatorics": [], "spatial": {}, "rows": []}


def check(name, condition):
    if name in CHECKS:
        raise ValueError("duplicate check")
    CHECKS[name] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {name}", flush=True)


def fmt(x):
    return mp.nstr(x, mp.mp.dps - 5, strip_zeros=False)


def read_complex(row):
    return mp.mpc(row["real"], row["imag"])


def peak(values):
    return max(abs(v) for v in values)


def bits(text):
    return sum(2**int(c) for c in text)


def rank_label(s):
    return "".join(str(i) for i in range(4) if s & (1 << i))


def flags(prefix=(), last=0):
    if last == 15:
        yield prefix
    else:
        for bit in (1, 2, 4, 8):
            if not last & bit:
                yield from flags(prefix + (last | bit,), last | bit)


def grid_paths(path=((0, 0),)):
    """Maximal chains of [0..3] x [0..1], not a pivot/split constructor."""
    i, t = path[-1]
    if (i, t) == (3, 1):
        yield path
    else:
        if i < 3:
            yield from grid_paths(path + ((i + 1, t),))
        if t < 1:
            yield from grid_paths(path + ((i, t + 1),))


def key(face):
    return tuple(sorted(face, key=lambda v: (v[1], v[0])))


def name(face):
    return "|".join(f"{s}:{t}" for s, t in face)


def union(face):
    return max(s for s, _ in face)  # masks form an inclusion chain


def variable(edge):
    (s, t), (u, v) = edge
    if s == u:
        return f"rho:{s}"
    a, b = sorted((s, u))
    kind = ("old" if t == 0 else "new") if t == v else "cross"
    return f"{kind}:{a}:{b}"


def product_faces(chains, order, population):
    simplices = set()
    for flag in chains:
        ordered = tuple(flag[i - 1] for i in order)
        for path in grid_paths():
            simplices.add(key((ordered[i], t) for i, t in path))
    faces = [defaultdict(set) for _ in range(5)]
    for simplex in simplices:
        for k in range(5):
            for face in combinations(simplex, k + 1):
                faces[k][key(face)].add(simplex)
    serialized = {
        "order": list(order),
        "simplices": [name(s) for s in sorted(simplices)],
        "f_vector": [sum(population[union(f)] for f in part) for part in faces],
        "type_counts": [len(part) for part in faces],
        "triangles": [],
        "edge_populations": {variable(e): population[union(e)] for e in faces[1]},
    }
    for triangle, star in sorted(faces[2].items()):
        n = population[union(triangle)]
        weight = Fraction(14400, n)
        if weight.denominator != 1:
            raise ValueError("nonintegral individual hinge multiplicity")
        serialized["triangles"].append({
            "states": name(triangle), "population": n,
            "signature": [{"simplex": name(s), "multiplicity": int(weight)}
                          for s in sorted(star)],
        })
    return simplices, faces, serialized


def scalar(a, b):
    return mp.fsum(x * y for x, y in zip(a, b))


def vector_product(a, b):
    return mp.matrix((a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
                      a[0]*b[1]-a[1]*b[0]))


def cartesian_angles(lengths, reflected=False):
    a, b, c = lengths[0, 1], lengths[0, 2], lengths[0, 3]
    x = (a*a + b*b - lengths[1, 2]**2)/(2*a)
    y = mp.sqrt(b*b-x*x)
    u = (a*a + c*c - lengths[1, 3]**2)/(2*a)
    v = ((b*b + c*c-lengths[2, 3]**2)/2-x*u)/y
    w = mp.sqrt(c*c-u*u-v*v) * (-1 if reflected else 1)
    points = [mp.matrix(p) for p in ((0, 0, 0), (a, 0, 0), (x, y, 0), (u, v, w))]
    normals = []
    for opposite in range(4):
        i, j, k = [r for r in range(4) if r != opposite]
        n = vector_product(points[j]-points[i], points[k]-points[i])
        if scalar(n, points[opposite]-points[i]) > 0:
            n = -n
        normals.append(n / mp.sqrt(scalar(n, n)))
    angles = {}
    for i, j in combinations(range(4), 2):
        p, q = [r for r in range(4) if r not in (i, j)]
        z = -scalar(normals[p], normals[q])
        if not -1 < z < 1:
            raise ValueError("invalid Cartesian dihedral")
        angles[i, j] = mp.acos(z)
    volume = abs(a*y*w)/6
    distance_error = peak(mp.sqrt(scalar(points[i]-points[j], points[i]-points[j]))
                          - lengths[i, j] for i, j in lengths)
    return angles, volume, distance_error


def symbolic_heron():
    x, y, z = sp.symbols("x y z", real=True)
    l, tau = sp.symbols("l tau", positive=True)
    polynomial = (2*x*y+2*x*z+2*y*z-x*x-y*y-z*z)/16
    product = {x: l*l, y: -tau*tau, z: l*l-tau*tau}
    area = sp.I*l*tau/2
    derivatives = [sp.simplify((q*sp.diff(polynomial, q)).subs(product)/(2*area))
                   for q in (x, y, z)]
    # y=-rho, so rho*d/d(rho) equals y*d/dy, including the minus sign.
    check("exact Heron identity differentiated BEFORE product substitution",
          sp.simplify(polynomial.subs(product)-area**2) == 0
          and derivatives == [sp.I*l*tau/4, sp.I*l*tau/4, 0])
    bad = 2*derivatives[0]
    check("a factor-two boundary derivative differs exactly from Heron",
          sp.simplify(bad-2*derivatives[0]) == 0 and sp.simplify(bad-derivatives[0]) != 0)
    RECORD["symbolic"] = {"area_square": str(polynomial),
                          "product_log_derivatives_x_y_z": list(map(str, derivatives)),
                          "deliberate_factor_two_error": str(bad)}


def reconstruct(chains, lengths, population):
    angle_sum = defaultdict(list)
    volumes, errors, mirror_errors = [], [], []
    for chain in chains:
        local = {(i, j): lengths[chain[i], chain[j]] for i, j in combinations(range(4), 2)}
        angles, volume, error = cartesian_angles(local)
        mirror, v_mirror, _ = cartesian_angles(local, True)
        mirror_errors.append(peak(angles[e]-mirror[e] for e in angles))
        mirror_errors.append(abs(volume-v_mirror))
        volumes.append(volume)
        errors.append(error)
        for (i, j), angle in angles.items():
            angle_sum[chain[i], chain[j]].append(angle)
    deficits = {e: 2*mp.pi - mp.mpf(14400)/population[e[1]]*mp.fsum(v)
                for e, v in angle_sum.items()}
    weighted = {e: population[e[1]]*lengths[e]*d for e, d in deficits.items()}
    nodal = {s: mp.fsum(v for e, v in weighted.items() if s in e)/2 for s in population}
    return deficits, weighted, nodal, volumes, max(errors), max(mirror_errors)


def assemble_product(faces, population, lengths, deficits, masses, tau):
    """Sum symbolic Heron variations on the actual independently built hinges."""
    gradient = {variable(e): mp.mpf(0) for e in faces[1]}
    curvature, gravity = {}, mp.mpf(0)
    for triangle in faces[2]:
        counts = Counter(s for s, _ in triangle)
        if len(counts) == 2:
            edge = tuple(sorted(counts))
            repeated = next(s for s, n in counts.items() if n == 2)
            spatial = next(e for e in combinations(triangle, 2) if e[0][1] == e[1][1])
            value = population[union(triangle)]*lengths[edge]*tau*deficits[edge]/4
            gradient[variable(spatial)] += value
            gradient[f"rho:{repeated}"] += value
            gravity += 2*value
            curvature[name(triangle)] = deficits[edge]
        else:
            curvature[name(triangle)] = mp.mpf(0)
    for s, mass in masses.items():
        gradient[f"rho:{s}"] -= 4*mp.pi*mass*tau
    dust = -8*mp.pi*tau*mp.fsum(masses.values())
    return gradient, curvature, gravity, dust


def main():
    hashes = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = hashes
    check("all preregistered inputs and preserved primary hashes", hashes == FROZEN)
    if hashes != FROZEN:
        raise ValueError("input hash mismatch")
    primary = json.loads((HERE/"gravity_intrinsic_fine_product_action.json").read_text())
    seed = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    meta = json.loads((HERE/"gravity_600cell_refined_canonical_map_feasibility.json").read_text())["levels"]["projected_barycentric"]
    check("comparison covers all eight saved primary cells", primary["passed"] == primary["total"] == 66
          and {(r["dps"], r["tau"], tuple(r["order"])) for r in primary["rows"]}
          == {(d, t, o) for d in (80, 120) for t in ("0.001", "0.0005")
              for o in ((1, 2, 3, 4), (4, 3, 2, 1))} and len(primary["rows"]) == 8)
    population = {}
    for s in range(1, 16):
        ranks = [i for i in range(4) if s & (1 << i)]
        if len(ranks) == 1:
            population[s] = meta["colour_class_sizes"][ranks[0]]
        elif len(ranks) == 2:
            population[s] = meta["colour_pair_edge_populations"]["-".join(map(str, ranks))]
        else:
            population[s] = 14400//(2 if len(ranks) == 3 else 1)
    mass_fraction = {s: Fraction(1, 4*comb(4, s.bit_count())) for s in population}
    check("independent old-face populations and frozen P1 masses agree",
          all(population[bits(r["label"])] == r["population"] and
              mass_fraction[bits(r["label"]) ] == Fraction(r["mass_per_vertex"])*r["population"]
              for r in seed["types"]) and sum(mass_fraction.values()) == 1)
    chains = tuple(flags())
    check("recursive complete spatial flags agree with saved carrier",
          len(chains) == 24 and {tuple(map(rank_label, c)) for c in chains}
          == {tuple(c) for c in seed["chains"]})
    symbolic_heron()
    constructions = {}
    for order in ((1, 2, 3, 4), (4, 3, 2, 1)):
        simplices, faces, serialized = product_faces(chains, order, population)
        tag = "".join(map(str, order))
        comparator = next(c for c in primary["combinatorics"] if tuple(c["order"]) == order)
        check(f"{tag}: complete maximal-path incidence matches primary signatures", serialized == comparator)
        check(f"{tag}: weighted product counts, facets and complete equation carrier",
              serialized["f_vector"] == [125760, 1288320, 3581760, 3801600, 1382400]
              and serialized["type_counts"] == [30, 165, 340, 300, 96]
              and all(len(star)*14400//population[union(f)] == (1 if len({t for _, t in f}) == 1 else 2)
                      and (len(star)*14400) % population[union(f)] == 0 for f, star in faces[3].items()))
        world = [f for f in faces[2] if len({s for s, _ in f}) == 2]
        check(f"{tag}: exactly two timelike curvature triangles per spatial edge",
              len(world) == 100 and len(faces[2])-len(world) == 240
              and set(Counter(tuple(sorted({s for s, _ in f})) for f in world).values()) == {2})
        constructions[order] = (simplices, faces)
        RECORD["combinatorics"].append(serialized)
    flip = lambda f: key((s, 1-t) for s, t in f)
    check("time reversal maps every face and its complete star between schedules",
          all({flip(f): {flip(s) for s in star} for f, star in constructions[(1, 2, 3, 4)][1][k].items()}
              == constructions[(4, 3, 2, 1)][1][k] for k in range(5)))
    for dps in (80, 120):
        mp.mp.dps = dps
        gate = mp.mpf("1e-45" if dps == 80 else "1e-85")
        regular, vol, err = cartesian_angles({e: mp.mpf(1) for e in combinations(range(4), 2)})
        check(f"{dps}: known regular tetrahedral angles and volume calibrate first",
              max(peak(a-mp.acos(mp.mpf(1)/3) for a in regular.values()),
                  abs(vol-mp.sqrt(2)/12), err) < gate)
        lengths = {tuple(bits(s) for s in k.split("|")): mp.mpf(v)
                   for k, v in seed["selected"][str(dps)]["edge_lengths"].items()}
        masses = {s: mp.mpf(m.numerator)/m.denominator for s, m in mass_fraction.items()}
        deficits, weighted, nodal, volumes, distance_error, mirror_error = reconstruct(chains, lengths, population)
        check(f"{dps}: all spatial tetrahedra valid and reflection independent",
              min(volumes) > 0 and max(distance_error, mirror_error) < gate and len(deficits) == 50)
        residual = peak((nodal[s]-8*mp.pi*masses[s])/(8*mp.pi*masses[s]) for s in population)
        check(f"{dps}: Cartesian nodal equations support the prescribed unchanged masses", residual < gate)
        RECORD["spatial"][str(dps)] = {
            "deficits": {f"{s}:{t}": fmt(v) for (s, t), v in deficits.items()},
            "weighted_edge_curvature": {f"{s}:{t}": fmt(v) for (s, t), v in weighted.items()},
            "nodal_curvature": {str(s): fmt(v) for s, v in nodal.items()},
            "nodal_relative_residual": fmt(residual),
            "negative_deficit_types": sum(v < 0 for v in deficits.values()),
            "volume": fmt(14400*mp.fsum(volumes)),
        }
        for saved in (r for r in primary["rows"] if r["dps"] == dps):
            tau, order = mp.mpf(saved["tau"]), tuple(saved["order"])
            tag = f"{dps}/{saved['tau']}/{''.join(map(str, order))}"
            _, faces = constructions[order]
            gradient, curvature, gravity, dust = assemble_product(faces, population, lengths, deficits, masses, tau)
            scales = {f"rho:{s}": 4*mp.pi*tau*m for s, m in masses.items()}
            closed = {f"rho:{s}": tau*(nodal[s]-8*mp.pi*m)/2 for s, m in masses.items()}
            for (s, t), value in weighted.items():
                for kind in ("old", "new", "cross"):
                    scales[f"{kind}:{s}:{t}"] = tau*population[t]*lengths[s, t]
                    closed[f"{kind}:{s}:{t}"] = mp.mpf(0) if kind == "cross" else tau*value/4
            curvature_error = peak(v-read_complex(saved["curvature"][f]) for f, v in curvature.items())
            gradient_error = peak((v-read_complex(saved["gradient"][e]))/scales[e] for e, v in gradient.items())
            internal_error = peak(v/scales[e] for e, v in gradient.items() if e.startswith(("rho:", "cross:")))
            action_error = max(abs(gravity-read_complex(saved["gravity"])), abs(dust-mp.mpf(saved["dust"])),
                               abs(gravity+dust-read_complex(saved["action"])))/(8*mp.pi*tau)
            check(f"{tag}: every true and artificial 4D hinge curvature agrees", set(curvature) == set(saved["curvature"]) and curvature_error < gate)
            check(f"{tag}: all 165 log derivatives agree independently", set(gradient) == set(saved["gradient"]) and gradient_error < gate)
            check(f"{tag}: geometric assembly equals closed product identities",
                  set(closed) == set(gradient) and peak((gradient[e]-v)/scales[e] for e, v in closed.items()) < gate)
            check(f"{tag}: action AND every internal equation independently stationary",
                  max(action_error, internal_error, abs(gravity+dust)/(8*mp.pi*tau)) < gate)
            seam = {f"{s}:{t}": gradient[f"old:{s}:{t}"]+gradient[f"new:{s}:{t}"] for s, t in weighted}
            seam_error = peak((v-read_complex(saved["gradient"][f"new:{e}"])-read_complex(saved["gradient"][f"old:{e}"]))/scales[f"old:{e}"] for e, v in seam.items())
            seam_scale = 2*mp.fsum(seam.values())
            check(f"{tag}: all boundary signs and nonzero identical-copy scale seam",
                  max(seam_error, abs(seam_scale-8*mp.pi*tau)/(8*mp.pi*tau),
                      abs(seam_scale-read_complex(saved["seam_scale_pullback"]))) < gate and seam_scale > 0)
            wrong_factor = peak(gradient[e]/scales[e] for e in gradient if e.startswith("old:"))
            check(f"{tag}: factor-two boundary error is rejected", wrong_factor > mp.mpf("1e-5"))
            changed = dict(masses)
            changed[1] += mp.mpf(1)/10000
            changed[2] -= mp.mpf(1)/10000
            bad = {s: tau*(nodal[s]-8*mp.pi*m)/2 for s, m in changed.items()}
            bad_error = peak(bad[s]/scales[f"rho:{s}"] for s in bad)
            check(f"{tag}: zero action with wrong positive local masses is NOT stationarity",
                  min(changed.values()) > 0 and abs(gravity-8*mp.pi*tau*mp.fsum(changed.values()))/(8*mp.pi*tau) < gate
                  and bad_error > mp.mpf("1e-4"))
            zero_gradient, zero_curvature, zero_gravity, zero_dust = assemble_product(
                faces, population, lengths, {e: mp.mpf(0) for e in deficits}, {s: mp.mpf(0) for s in masses}, tau)
            check(f"{tag}: formal flat zero-curvature/source assembly control",
                  all(v == 0 for v in zero_gradient.values()) and all(v == 0 for v in zero_curvature.values()) and zero_gravity == zero_dust == 0)
            RECORD["rows"].append({
                "dps": dps, "tau": saved["tau"], "order": list(order),
                "gradient": {e: fmt(v) for e, v in gradient.items()},
                "curvature": {f: fmt(v) for f, v in curvature.items()},
                "seam": {e: fmt(v) for e, v in seam.items()},
                "action": fmt(gravity+dust), "gravity": fmt(gravity), "dust": fmt(dust),
                "curvature_max_error": fmt(curvature_error), "gradient_relative_error": fmt(gradient_error),
                "internal_relative_residual": fmt(internal_error), "action_comparison_error": fmt(action_error),
                "seam_scale_pullback": fmt(seam_scale), "seam_relative_error": fmt(seam_error),
                "wrong_factor_relative_error": fmt(wrong_factor), "wrong_local_mass_residual": fmt(bad_error),
            })
        t1, t2 = mp.mpf("0.001"), mp.mpf("0.0005")
        unequal_seam = {e: (t1+t2)*v/4 for e, v in weighted.items()}
        check(f"{dps}: unequal positive durations cannot cancel the static scale seam",
              abs(2*mp.fsum(unequal_seam.values())-4*mp.pi*(t1+t2))/(4*mp.pi*(t1+t2)) < gate)
    RECORD["scope"] = (
        "DERIVED NUMERICAL fixed-boundary internal stationarity at two supplied durations, "
        "two schedules and two precisions. Identical static geometry does not glue on shell. "
        "No free-particle equations, physical time, evolving background, convergence or waves. "
        "The formal zero-curvature assembly control is not a flat metric on this closed S3 carrier.")


if __name__ == "__main__":
    try:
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
