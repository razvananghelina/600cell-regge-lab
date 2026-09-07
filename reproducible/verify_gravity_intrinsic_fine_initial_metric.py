#!/usr/bin/env python3
"""Fixed-material initial constraints on sd^2(K600), not a 4D solution."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb
from pathlib import Path
import traceback

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_intrinsic_fine_initial_metric.json"
PROTOCOL_COMMIT = "54bcfb3"
FROZEN = {
    "docs/gravity/gravity_intrinsic_fine_initial_metric_protocol.md":
        "e40b09cde3e5d4b7cec6ac54fdc0e116da11691d55dfb5516823971b66a7fa6b",
    "reproducible/gravity_prescribed_dust_initial_geometry.json":
        "9a76e48a042a7d3e0c7e2c17f62e2249727fd5d22c6d55bfdd4f3db9c3d377f1",
    "reproducible/gravity_600cell_refined_canonical_map_feasibility.json":
        "ab6209bc745b4c988b59b8c0416522dd2e4a434f17f4cfd596df817bb48ff02e",
}
SUBSETS = tuple(s for k in range(1, 5) for s in combinations(range(4), k))
INDEX = {s: i for i, s in enumerate(SUBSETS)}
EDGES = tuple((i, j) for i, s in enumerate(SUBSETS)
              for j, t in enumerate(SUBSETS) if set(s) < set(t))
EDGE_INDEX = {e: k for k, e in enumerate(EDGES)}
CHAINS = tuple(tuple(INDEX[tuple(sorted(p[:k]))] for k in range(1, 5))
               for p in permutations(range(4)))
PAIRS = tuple(combinations(range(4), 2))
PARENTS = 14400
CHECKS = {}
RECORD = {"protocol_commit": PROTOCOL_COMMIT, "runs": [], "selected": {}}


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate check label")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def fmt(value):
    return mp.nstr(value, mp.mp.dps - 5, strip_zeros=False)


def norm(values):
    return max(abs(v) for v in values)


def label(i):
    return "".join(map(str, SUBSETS[i]))


def edge_label(e):
    return f"{label(e[0])}|{label(e[1])}"


def tetrahedron(q, derivative=False):
    gram = mp.matrix([[(q[0, i]+q[0, j]-q[i, j])/2
                      for j in range(1, 4)] for i in range(1, 4)])
    minors = [mp.det(gram[:k, :k]) for k in (1, 2, 3)]
    if min(minors) <= 0 or any(mp.im(v) for v in minors):
        raise ValueError("outside positive tetrahedral Gram domain")
    inv = gram**-1
    b = mp.matrix([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    n = b*inv*b.T
    angles = []
    slopes = mp.matrix(6, 4)
    dns = []
    if derivative:
        for s in range(4):
            dq = mp.matrix(4)
            for a, c in PAIRS:
                dq[a, c] = dq[c, a] = q[a, c]*int(s in (a, c))
            dg = mp.matrix([[(dq[0, i]+dq[0, j]-dq[i, j])/2
                             for j in range(1, 4)] for i in range(1, 4)])
            dns.append(-b*inv*dg*inv*b.T)
    for row, (a, c) in enumerate(PAIRS):
        i, j = [v for v in range(4) if v not in (a, c)]
        den = mp.sqrt(n[i, i]*n[j, j])
        cosine = -n[i, j]/den
        if not -1 < cosine < 1:
            raise ValueError("noninterior dihedral; no cosine clamping")
        angles.append(mp.acos(cosine))
        for s, dn in enumerate(dns):
            dc = (-dn[i, j]/den + n[i, j]/(2*den)
                  * (dn[i, i]/n[i, i]+dn[j, j]/n[j, j]))
            slopes[row, s] = -dc/mp.sqrt(1-cosine**2)
    return angles, slopes, minors, mp.sqrt(minors[2])/6


def reference_squared(old):
    result = []
    for i, j in EDGES:
        s, t = SUBSETS[i], SUBSETS[j]
        c = [mp.mpf(int(a in s))/len(s)-mp.mpf(int(a in t))/len(t)
             for a in range(4)]
        # For zero-sum affine differences: |sum c_i x_i|^2=-sum_i<j c_i c_j d_ij^2.
        value = -mp.fsum(c[a]*c[b]*old[f"{a}-{b}"]**2 for a, b in PAIRS)
        if value <= 0:
            raise ValueError("nonpositive reference barycentric length")
        result.append(value)
    return result


def evaluate(u, reference, populations, derivative=False):
    lengths = [mp.sqrt(q)*mp.exp((u[i]+u[j])/2)
               for q, (i, j) in zip(reference, EDGES)]
    if any(not mp.isfinite(v) or mp.im(v) or v <= 0 for v in lengths):
        raise ValueError("nonreal or nonpositive fine edge")
    sums = [mp.mpf(0)]*50
    dsums = mp.matrix(50, 15)
    volumes, gram_minors, triangles = [], [], []
    for chain in CHAINS:
        q = mp.matrix(4)
        local_edges = []
        for a, b in PAIRS:
            e = EDGE_INDEX[(chain[a], chain[b])]
            local_edges.append(e)
            q[a, b] = q[b, a] = lengths[e]**2
        angles, slopes, minors, volume = tetrahedron(q, derivative)
        volumes.append(volume)
        gram_minors.append(minors)
        triangles.extend(mp.sqrt(q[a, b])+mp.sqrt(q[b, c])-mp.sqrt(q[a, c])
                         for a, b, c in permutations(range(4), 3))
        for row, e in enumerate(local_edges):
            sums[e] += angles[row]
            for local, vertex in enumerate(chain):
                dsums[e, vertex] += slopes[row, local]
    brackets = [2*mp.pi*populations[j]-PARENTS*sums[e]
                for e, (i, j) in enumerate(EDGES)]
    edge_curvature = [lengths[e]*brackets[e] for e in range(50)]
    curvature = mp.matrix(15, 1)
    jac = mp.matrix(15)
    for e, (i, j) in enumerate(EDGES):
        for v in (i, j):
            curvature[v] += edge_curvature[e]/2
            if derivative:
                for w in range(15):
                    jac[v, w] += (edge_curvature[e]*int(w in (i, j))/2
                                  - lengths[e]*PARENTS*dsums[e, w])/2
    targets = [8*mp.pi/(4*comb(4, len(s))) for s in SUBSETS]
    residual = mp.matrix([curvature[i]/targets[i]-1 for i in range(15)])
    normalized_jac = mp.matrix([[jac[i, j]/targets[i] for j in range(15)]
                                for i in range(15)])
    return {
        "lengths": lengths, "deficits": [brackets[e]/populations[j]
                                         for e, (i, j) in enumerate(EDGES)],
        "curvature": curvature, "targets": targets, "residual": residual,
        "jac": jac, "normalized_jac": normalized_jac,
        "volumes": volumes, "gram_minors": gram_minors,
        "triangle_margin": min(triangles),
    }


def solve(seed, reference, populations, gate):
    u = mp.matrix(seed)
    history, halvings_record = [], []
    for iteration in range(41):
        data = evaluate(u, reference, populations, True)
        residual = norm(data["residual"])
        history.append(fmt(residual))
        print(f"  Newton {iteration}: residual {mp.nstr(residual, 6)}", flush=True)
        if residual < gate:
            return u, data, history, halvings_record, None
        if iteration == 40:
            return u, data, history, halvings_record, "maximum Newton updates reached"
        step = mp.lu_solve(data["normalized_jac"], -data["residual"])
        for halvings in range(31):
            candidate = u+step/(mp.mpf(2)**halvings)
            try:
                trial = evaluate(candidate, reference, populations)
                if norm(trial["residual"]) < residual:
                    u = candidate
                    halvings_record.append(halvings)
                    break
            except (ValueError, ZeroDivisionError):
                pass
        else:
            return u, data, history, halvings_record, "no admissible descending step"


def main():
    hashes = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = hashes
    check("frozen protocol and original data hashes", hashes == FROZEN)
    if hashes != FROZEN:
        raise ValueError("frozen input changed")
    metadata = json.loads((HERE/"gravity_600cell_refined_canonical_map_feasibility.json").read_text())
    layer = metadata["levels"]["projected_barycentric"]
    populations = [layer["colour_class_sizes"][s[0]] if len(s) == 1 else
                   layer["colour_pair_edge_populations"][f"{s[0]}-{s[1]}"] if len(s) == 2 else
                   7200 if len(s) == 3 else 14400 for s in SUBSETS]
    masses = [Fraction(1, 4*comb(4, len(s))*n) for s, n in zip(SUBSETS, populations)]
    check("complete 15 vertex, 50 edge, 24 tetrahedron types",
          len(SUBSETS) == 15 and len(EDGES) == 50 and len(set(CHAINS)) == 24)
    check("fine f-vector and exact edge population count",
          sum(populations) == 62880 and sum(populations[j] for i, j in EDGES) == 408480
          and 24*PARENTS == 345600 and 2*24*PARENTS == 691200)
    star_counts = [sum(i in c for c in CHAINS)*PARENTS//populations[i] for i in range(15)]
    check("every nodal P1 mass agrees with its complete child star",
          all(Fraction(star_counts[i], 4*24*PARENTS) == masses[i] for i in range(15))
          and all(sum(i in c for c in CHAINS)*PARENTS % populations[i] == 0 for i in range(15)))
    check("fixed material total one and quarter per barycentric rank",
          all(sum(masses[i]*populations[i] for i, s in enumerate(SUBSETS) if len(s) == k)
              == Fraction(1, 4) for k in range(1, 5)))
    RECORD["types"] = [{"label": label(i), "ranks": list(s), "population": populations[i],
                         "mass_per_vertex": str(masses[i]), "child_star": star_counts[i]}
                        for i, s in enumerate(SUBSETS)]
    RECORD["edge_types"] = [{"label": edge_label(e), "population": populations[e[1]]} for e in EDGES]
    RECORD["chains"] = [[label(i) for i in c] for c in CHAINS]
    saved = json.loads((HERE/"gravity_prescribed_dust_initial_geometry.json").read_text())
    old_strings = saved["selected"]["120"]["edge_lengths"]
    roots = {}
    for dps in (80, 120):
        mp.mp.dps = dps
        gate = mp.mpf("1e-60" if dps == 80 else "1e-100")
        old = {k: mp.mpf(v) for k, v in old_strings.items()}
        reference = reference_squared(old)
        regular = mp.matrix([[int(i != j) for j in range(4)] for i in range(4)])
        angles, _, _, volume = tetrahedron(regular, True)
        check(f"{dps}: regular tetrahedron calibration before solve",
              norm(a-mp.acos(mp.mpf(1)/3) for a in angles) < gate
              and abs(volume-mp.sqrt(2)/12) < gate)
        initial = evaluate(mp.matrix(15, 1), reference, populations, True)
        rank_residual = [mp.fsum(initial["curvature"][i]-initial["targets"][i]
                                for i, s in enumerate(SUBSETS) if len(s) == k)/(8*mp.pi)
                         for k in range(1, 5)]
        check(f"{dps}: unchanged reference reproduces nonzero fine obstruction",
              norm(a-b for a, b in zip(rank_residual, map(mp.mpf, (".25", ".25", "-.25", "-.25")))) < gate)
        direction = mp.matrix([mp.mpf((-1)**i)/(i+1) for i in range(15)])
        h = mp.mpf("1e-15")
        plus = evaluate(h*direction, reference, populations)["curvature"]
        minus = evaluate(-h*direction, reference, populations)["curvature"]
        expected = initial["jac"]*direction
        diff_error = norm((plus-minus)/(2*h)-expected)/max(1, norm(expected))
        check(f"{dps}: analytic Jacobian independently differenced before solve", diff_error < mp.mpf("1e-20"))
        for seed_name in ("zero", "alternating"):
            seed = [mp.mpf(0) if seed_name == "zero" else mp.mpf((-1)**len(s))/1000 for s in SUBSETS]
            u, data, history, halves, failure = solve(seed, reference, populations, gate)
            run = {"dps": dps, "seed": seed_name, "status": "ROOT" if failure is None else "FAILED",
                   "failure": failure, "updates": len(history)-1, "residual_history": history,
                   "halvings": halves, "u": list(map(fmt, u))}
            RECORD["runs"].append(run)
            check(f"{dps} {seed_name}: complete fine constraints solved", failure is None and norm(data["residual"]) < gate)
            if failure is not None:
                continue
            roots[(dps, seed_name)] = u
            if str(dps) in RECORD["selected"]:
                continue
            singular = list(mp.svd(data["normalized_jac"], compute_uv=False))
            symmetry = norm(data["jac"]-data["jac"].T)/max(1, norm(data["jac"]))
            scaling = norm(data["jac"]*mp.matrix([1]*15)-data["curvature"])/max(1, norm(data["curvature"]))
            check(f"{dps}: full curvature Jacobian symmetry and common scaling", max(symmetry, scaling) < gate)
            check(f"{dps}: every child tetrahedron and triangle admissible",
                  min(v for m in data["gram_minors"] for v in m) > 0 and data["triangle_margin"] > 0)
            coarse = {}
            for a, b in PAIRS:
                ia, ib, im = INDEX[(a,)], INDEX[(b,)], INDEX[(a, b)]
                path = data["lengths"][EDGE_INDEX[(ia, im)]]+data["lengths"][EDGE_INDEX[(ib, im)]]
                coarse[f"{a}-{b}"] = {"length": fmt(path), "ratio_to_reference": fmt(path/old[f"{a}-{b}"])}
            densities = [1/(24*PARENTS*v) for v in data["volumes"]]
            RECORD["selected"][str(dps)] = {
                "seed": seed_name, "u": {label(i): fmt(u[i]) for i in range(15)},
                "relative_residuals": {label(i): fmt(data["residual"][i]) for i in range(15)},
                "curvature_per_vertex": {label(i): fmt(data["curvature"][i]/populations[i]) for i in range(15)},
                "edge_lengths": {edge_label(e): fmt(data["lengths"][k]) for k, e in enumerate(EDGES)},
                "deficits": {edge_label(e): fmt(data["deficits"][k]) for k, e in enumerate(EDGES)},
                "child_volumes": list(map(fmt, data["volumes"])),
                "gram_minors": [list(map(fmt, m)) for m in data["gram_minors"]],
                "triangle_margin": fmt(data["triangle_margin"]), "jacobian_symmetry_error": fmt(symmetry),
                "jacobian_scaling_error": fmt(scaling), "initial_derivative_error": fmt(diff_error),
                "jacobian_singular_values": list(map(fmt, singular)),
                "jacobian_condition": fmt(max(singular)/min(singular)),
                "total_volume": fmt(PARENTS*mp.fsum(data["volumes"])),
                "density_min": fmt(min(densities)), "density_max": fmt(max(densities)),
                "coarse_marked_edges": coarse,
            }
    mp.mp.dps = 120
    check("two fixed seeds agree at each precision, not a uniqueness proof",
          len(roots) == 4 and all(norm(roots[d, "zero"]-roots[d, "alternating"]) < mp.mpf("1e-55" if d == 80 else "1e-95") for d in (80, 120)))
    check("80 and 120 digit roots agree without changing supplied mass",
          len(roots) == 4 and norm(roots[80, "zero"]-roots[120, "zero"]) < mp.mpf("1e-55"))
    RECORD["scope"] = "Spatial initial-constraint compatibility only; full 4D, free matter, evolution and waves OPEN."


if __name__ == "__main__":
    try:
        main()
    except Exception:
        RECORD["exception"] = traceback.format_exc()
        print(RECORD["exception"], flush=True)
        CHECKS["execution completed without exception"] = False
    RECORD["checks"] = CHECKS
    RECORD["passed"] = sum(CHECKS.values())
    RECORD["total"] = len(CHECKS)
    OUTPUT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}", flush=True)
    raise SystemExit(0 if all(CHECKS.values()) else 1)
