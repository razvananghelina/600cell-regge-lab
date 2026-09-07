#!/usr/bin/env python3
"""Cartesian/star corroboration; no primary geometry or solver imports."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import traceback

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_intrinsic_fine_initial_metric_adversarial.json"
FROZEN = {
    "docs/gravity/gravity_intrinsic_fine_initial_metric_protocol.md":
        "e40b09cde3e5d4b7cec6ac54fdc0e116da11691d55dfb5516823971b66a7fa6b",
    "reproducible/gravity_intrinsic_fine_initial_metric.json":
        "af41dc5073d6c41801aacb123afa25e7942daeb652d959299b2b1fd4887e9c4f",
    "reproducible/gravity_prescribed_dust_initial_geometry.json":
        "9a76e48a042a7d3e0c7e2c17f62e2249727fd5d22c6d55bfdd4f3db9c3d377f1",
    "reproducible/gravity_600cell_refined_canonical_map_feasibility.json":
        "ab6209bc745b4c988b59b8c0416522dd2e4a434f17f4cfd596df817bb48ff02e",
}
MASKS = tuple(range(1, 16))
CHECKS = {}
RECORD = {"protocol_commit": "54bcfb3", "primary_commit": "ef2a7e4", "precisions": {}}


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate check")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def fmt(v):
    return mp.nstr(v, mp.mp.dps-5, strip_zeros=False)


def norm(v):
    return max(abs(x) for x in v)


def name(mask):
    return "".join(str(i) for i in range(4) if mask & (1 << i))


def chains(prefix=(), current=0):
    if current == 15:
        return [prefix]
    result = []
    for bit in (1, 2, 4, 8):
        if not current & bit:
            result.extend(chains(prefix+(current | bit,), current | bit))
    return result


def dot(a, b):
    return mp.fsum(x*y for x, y in zip(a, b))


def cross(a, b):
    return mp.matrix([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])


def cartesian(distances, mirror=False):
    a, b, c = distances[0, 1], distances[0, 2], distances[0, 3]
    x2 = (a*a+b*b-distances[1, 2]**2)/(2*a)
    y2sq = b*b-x2*x2
    if y2sq <= 0:
        raise ValueError("degenerate Cartesian triangle")
    y2 = mp.sqrt(y2sq)
    x3 = (a*a+c*c-distances[1, 3]**2)/(2*a)
    y3 = ((b*b+c*c-distances[2, 3]**2)/2-x2*x3)/y2
    z3sq = c*c-x3*x3-y3*y3
    if z3sq <= 0:
        raise ValueError("degenerate Cartesian tetrahedron")
    z3 = mp.sqrt(z3sq)*(-1 if mirror else 1)
    return [mp.matrix(v) for v in ((0, 0, 0), (a, 0, 0), (x2, y2, 0), (x3, y3, z3))]


def angles_volume(points):
    normals = []
    for omit in range(4):
        a, b, c = [i for i in range(4) if i != omit]
        n = cross(points[b]-points[a], points[c]-points[a])
        if dot(n, points[omit]-points[a]) > 0:
            n = -n
        normals.append(n/mp.sqrt(dot(n, n)))
    angles = {}
    for i in range(4):
        for j in range(i+1, 4):
            a, b = [v for v in range(4) if v not in (i, j)]
            cosine = -dot(normals[a], normals[b])
            if not -1 < cosine < 1:
                raise ValueError("noninterior Cartesian angle")
            angles[i, j] = mp.acos(cosine)
    volume = abs(dot(points[1]-points[0], cross(points[2]-points[0], points[3]-points[0])))/6
    return angles, volume


def assemble(u, reference_points, sizes, flags, mirror=False):
    bary = {}
    for mask in MASKS:
        points = [reference_points[i] for i in range(4) if mask & (1 << i)]
        bary[mask] = sum(points, mp.matrix([0, 0, 0]))/len(points)
    ell = {}
    for s in MASKS:
        for t in MASKS:
            if s != t and s & t == s:
                delta = bary[s]-bary[t]
                ell[s, t] = mp.sqrt(dot(delta, delta))*mp.exp((u[s]+u[t])/2)
    # Start each individual vertex star with its 2*pi contribution.
    curvature = {s: mp.mpf(0) for s in MASKS}
    for (s, t), length in ell.items():
        curvature[s] += mp.pi*length*mp.mpf(sizes[t])/sizes[s]
        curvature[t] += mp.pi*length
    sums = {e: mp.mpf(0) for e in ell}
    volumes = {}
    for flag in flags:
        lengths = {(i, j): ell[flag[i], flag[j]] for i in range(4) for j in range(i+1, 4)}
        points = cartesian(lengths, mirror)
        angles, volume = angles_volume(points)
        volumes[flag] = volume
        for (i, j), theta in angles.items():
            edge = flag[i], flag[j]
            sums[edge] += theta
            for s in edge:
                # A chamber incidence is repeated 14400/N_s times per vertex.
                curvature[s] -= mp.mpf(14400)/sizes[s]*lengths[i, j]*theta/2
    deficits = {e: 2*mp.pi-mp.mpf(14400)/sizes[e[1]]*angle for e, angle in sums.items()}
    ehr = mp.fsum(sizes[e[1]]*ell[e]*deficits[e] for e in ell)
    return curvature, ell, deficits, volumes, ehr


def main():
    hashes = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = hashes
    check("frozen primary and reference artifacts", hashes == FROZEN)
    if hashes != FROZEN:
        raise ValueError("frozen input mismatch")
    saved = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    previous = json.loads((HERE/"gravity_prescribed_dust_initial_geometry.json").read_text())
    meta = json.loads((HERE/"gravity_600cell_refined_canonical_map_feasibility.json").read_text())["levels"]["projected_barycentric"]
    flags = chains()
    sizes = {}
    for s in MASKS:
        ranks = [i for i in range(4) if s & (1 << i)]
        if len(ranks) == 1:
            sizes[s] = meta["colour_class_sizes"][ranks[0]]
        elif len(ranks) == 2:
            sizes[s] = meta["colour_pair_edge_populations"][f"{ranks[0]}-{ranks[1]}"]
        else:
            sizes[s] = 14400//(2 if len(ranks) == 3 else 1)
    masses = {s: Fraction(sum(s in f for f in flags), 96*sizes[s]) for s in MASKS}
    check("independent recursive flag and material-star census",
          len(flags) == len(set(flags)) == 24 and sum(sizes.values()) == 62880
          and sum(sizes[s]*masses[s] for s in MASKS) == 1)
    check("individual P1 quadrature matches every committed nodal mass",
          all(masses[sum(1 << i for i in row["ranks"])] == Fraction(row["mass_per_vertex"])
              for row in saved["types"]))
    check("type populations match and all local neighbour counts are integral",
          all(sizes[sum(1 << i for i in row["ranks"])] == row["population"] for row in saved["types"])
          and all(sizes[t] % sizes[s] == 0 for s in MASKS for t in MASKS if s != t and s & t == s))
    primary_flags = [tuple(sum(1 << int(i) for i in text) for text in row) for row in saved["chains"]]
    check("recursive child set agrees without borrowing primary ordering", set(primary_flags) == set(flags))
    for dps in (80, 120):
        mp.mp.dps = dps
        gate = mp.mpf("1e-55" if dps == 80 else "1e-95")
        regular = {(i, j): mp.mpf(1) for i in range(4) for j in range(i+1, 4)}
        a, v = angles_volume(cartesian(regular))
        check(f"{dps}: Cartesian regular-tetrahedron calibration",
              norm(t-mp.acos(mp.mpf(1)/3) for t in a.values()) < gate and abs(v-mp.sqrt(2)/12) < gate)
        old = {tuple(map(int, k.split("-"))): mp.mpf(v) for k, v in previous["selected"]["120"]["edge_lengths"].items()}
        points = cartesian(old)
        selected = saved["selected"][str(dps)]
        u = {s: mp.mpf(selected["u"][name(s)]) for s in MASKS}
        kv, ell, deficits, volumes, ehr = assemble(u, points, sizes, flags)
        targets = {s: 8*mp.pi*mp.mpf(masses[s].numerator)/masses[s].denominator for s in MASKS}
        residual = norm(kv[s]/targets[s]-1 for s in MASKS)
        check(f"{dps}: all individual vertex-star equations solved", residual < gate)
        curv_error = norm((kv[s]-mp.mpf(selected["curvature_per_vertex"][name(s)]))/targets[s] for s in MASKS)
        check(f"{dps}: independent nodal curvatures agree", curv_error < gate)
        edge_error = norm(ell[e]/mp.mpf(selected["edge_lengths"][f"{name(e[0])}|{name(e[1])}"])-1 for e in ell)
        deficit_error = norm(deficits[e]-mp.mpf(selected["deficits"][f"{name(e[0])}|{name(e[1])}"]) for e in ell)
        check(f"{dps}: all 50 edge lengths and deficits agree", max(edge_error, deficit_error) < gate)
        volume_error = norm(volumes[f]/mp.mpf(selected["child_volumes"][i])-1 for i, f in enumerate(primary_flags))
        check(f"{dps}: all 24 positive child volumes agree", min(volumes.values()) > 0 and volume_error < gate)
        mirrored = assemble(u, points, sizes, flags, mirror=True)
        mirror_error = norm((mirrored[0][s]-kv[s])/targets[s] for s in MASKS)
        check(f"{dps}: orientation reversal leaves all constraints unchanged", mirror_error < gate)
        direction = {s: mp.mpf((-1)**s)/(s+1) for s in MASKS}
        h = mp.mpf("1e-15")
        plus = assemble({s: u[s]+h*direction[s] for s in MASKS}, points, sizes, flags)[4]
        minus = assemble({s: u[s]-h*direction[s] for s in MASKS}, points, sizes, flags)[4]
        expected = mp.fsum(sizes[s]*kv[s]*direction[s] for s in MASKS)
        gradient_error = abs((plus-minus)/(2*h)-expected)/max(1, abs(expected))
        check(f"{dps}: EHR directional gradient agrees, not a 4D action claim", gradient_error < mp.mpf("1e-20"))
        unchanged = assemble({s: mp.mpf(0) for s in MASKS}, points, sizes, flags)
        unchanged_residual = norm(unchanged[0][s]/targets[s]-1 for s in MASKS)
        check(f"{dps}: unchanged reference is rejected by fine equations", unchanged_residual > 1)
        changed = dict(masses)
        changed[1] += Fraction(1, 10000*sizes[1])
        changed[2] -= Fraction(1, 10000*sizes[2])
        wrong_residual = norm(kv[s]/(8*mp.pi*mp.mpf(changed[s].numerator)/changed[s].denominator)-1 for s in MASKS)
        check(f"{dps}: positive total-mass-preserving redistribution fails local equations",
              min(changed.values()) > 0 and sum(sizes[s]*changed[s] for s in MASKS) == 1 and wrong_residual > mp.mpf("1e-4"))
        coarse_error = []
        for key, row in selected["coarse_marked_edges"].items():
            a, b = map(int, key.split("-"))
            s, t = 1 << a, 1 << b
            path = ell[s, s | t]+ell[t, s | t]
            coarse_error.append(path/mp.mpf(row["length"])-1)
        check(f"{dps}: all coarse lengths are measured outputs", norm(coarse_error) < gate)
        density = [1/(345600*v) for v in volumes.values()]
        check(f"{dps}: conserved child masses reproduce physical density range",
              abs(min(density)/mp.mpf(selected["density_min"])-1) < gate
              and abs(max(density)/mp.mpf(selected["density_max"])-1) < gate)
        RECORD["precisions"][str(dps)] = {"local_relative_residual": fmt(residual),
            "curvature_agreement": fmt(curv_error), "edge_agreement": fmt(edge_error),
            "deficit_agreement": fmt(deficit_error), "volume_agreement": fmt(volume_error),
            "mirror_error": fmt(mirror_error), "ehr_gradient_error": fmt(gradient_error),
            "unchanged_reference_residual": fmt(unchanged_residual),
            "redistributed_mass_residual": fmt(wrong_residual), "total_curvature": fmt(ehr),
            "total_volume": fmt(14400*mp.fsum(volumes.values()))}
    RECORD["scope"] = "Independent spatial nodal constraints only. No full 4D, free fall or evolution certificate."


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
