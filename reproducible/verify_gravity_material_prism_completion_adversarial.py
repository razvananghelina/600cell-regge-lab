#!/usr/bin/env python3
"""Determinant material integral and physical Minkowski clipping, no primary imports."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import traceback

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_prism_completion_adversarial.json"
FROZEN = {
    "docs/gravity/gravity_material_prism_completion_protocol.md":
        "578ce5231e0c44068537a701b47be79f6233bd8238b5ca7c287faf2c66b0d12c",
    "reproducible/gravity_material_prism_completion.json":
        "5af9086d19da7fc0177d7b262277353d26ecd7a3e9cab19114d1383b6a266947",
}
CHECKS = {}
RECORD = {"protocol_commit": "79a67cc", "primary_artifact_commit": "d0163ff",
          "material": [], "controls": []}
R = sp.Rational
ETA = sp.diag(1, 1, 1, -1)
E_TIME = sp.Matrix([0, 0, 0, 1])


def check(name, condition):
    if name in CHECKS:
        raise ValueError("duplicate check")
    CHECKS[name] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {name}", flush=True)


def vanish(v):
    return all(sp.simplify(x) == 0 for x in v)


def paths(prefix=((0, 0),)):
    i, layer = prefix[-1]
    if (i, layer) == (3, 1):
        yield prefix
    else:
        if layer == 0:
            yield from paths(prefix+((i, 1),))
        if i < 3:
            yield from paths(prefix+((i+1, layer),))


def location(vertex, scale=1, duration=1):
    i, layer = vertex
    spatial = [sp.Integer(0)]*3
    if i:
        spatial[i-1] = 1+(scale-1)*layer
    return sp.Matrix(spatial+[duration*layer])


def differences(points):
    return sp.Matrix.hstack(*(v-points[0] for v in points[1:]))


def barycentric(points, query):
    rest = differences(points).inv()*(query-points[0])
    return [1-sum(rest), *rest]


def transport(vertices, point, scale):
    weights = barycentric([location(v) for v in vertices], point)
    return sum((w*location(v, scale, R(1,10)) for w,v in zip(weights,vertices)), sp.zeros(4,1))


def clip(points, start, end):
    """Intersect the physical line with all five affine simplex inequalities."""
    at_start = barycentric(points, start)
    at_end = barycentric(points, end)
    lower, upper = sp.Integer(0), sp.Integer(1)
    for a, final in zip(at_start, at_end):
        b = final-a
        if b > 0:
            lower = max(lower, -a/b)
        elif b < 0:
            upper = min(upper, -a/b)
        elif a < 0:
            return None
    if lower >= upper:
        return None
    return lower, upper


def proper(vector):
    square = sp.factor(-(vector.T*ETA*vector)[0])
    if square <= 0 or vector[3] <= 0:
        raise ValueError("nonfuture or nontimelike segment")
    return sp.sqrt(square)


def matrix_strings(matrix):
    return [[str(sp.simplify(v)) for v in matrix.row(i)] for i in range(matrix.rows)]


def main():
    hashes = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = hashes
    check("preserved protocol and primary artifact hashes", hashes == FROZEN)
    if hashes != FROZEN:
        raise ValueError("input hash mismatch")
    primary = json.loads((HERE/"gravity_material_prism_completion.json").read_text())
    check("primary was completed and preserved before this audit", primary["passed"] == primary["total"] == 53)
    coeff = sp.symbols("a0:4", positive=True)
    mass = sp.Symbol("M", positive=True)
    for order in ((0,1,2,3),(3,2,1,0)):
        tag = "".join(map(str,order))
        cells = [tuple((order[i],layer) for i,layer in p) for p in paths()]
        volume_sum, weights, vertical = 0, {}, []
        for cell in cells:
            counts = Counter(i for i,_ in cell)
            pivot = next(i for i,n in counts.items() if n == 2)
            points = [location(v) for v in cell]
            vol = abs(differences(points).det())/24
            volume_sum += vol
            # Affine reference density integrates by its 4-simplex centroid.
            density_centroid = 24*mass/sum(coeff)*sum(coeff[i] for i,_ in cell)/5
            weights[pivot] = sp.factor(vol*density_centroid)
            repeated = [location(v) for v in cell if v[0] == pivot]
            vertical.append(vanish(repeated[1]-repeated[0]-E_TIME))
        check(f"{tag}: determinant volumes tile the reference prism", len(cells) == 4 and volume_sum == R(1,6))
        check(f"{tag}: duplicated edge IS the reference time vector", all(vertical))
        # Its assigned signed square is -rho_pivot for an arbitrary edge metric;
        # no reconstructed primary metric or product relation is needed.
        check(f"{tag}: centroid material coefficients reproduce all affine weights",
              all(sp.simplify(weights[i]-mass*(sum(coeff)+coeff[i])/(5*sum(coeff))) == 0 for i in range(4)))
        check(f"{tag}: uniform material coefficients and total mass are exact",
              sp.simplify(sum(weights.values())-mass) == 0 and
              all(sp.simplify(w.subs(dict.fromkeys(coeff,1))-mass/4) == 0 for w in weights.values()))
        check(f"{tag}: independent integral agrees with every primary coefficient",
              all(sp.simplify(weights[i]-sp.sympify(primary["affine_material_weights"][i],locals={str(a):a for a in (*coeff,mass)})) == 0 for i in range(4)))
        check(f"{tag}: wrong uniform redistribution is refuted for unequal material",
              any(sp.simplify(w.subs(dict(zip(coeff,(1,2,3,4))))-mass/4) != 0 for w in weights.values()))
        RECORD["material"].append({"order":list(order),"reference_volume":str(volume_sum),
                                    "weights":{str(i):str(w) for i,w in weights.items()}})
        for scale in (sp.Integer(1),R(101,100)):
            label = f"{tag}/{scale}"
            mesh_start = sp.Matrix([R(1,4)]*3+[0])
            mesh_end = sp.Matrix([R(1,4)]*3+[1])
            physical_start = mesh_start
            physical_end = sp.Matrix([scale/4]*3+[R(1,10)])
            broken, straight = [], []
            for cell in cells:
                reference = [location(v) for v in cell]
                physical = [location(v,scale,R(1,10)) for v in cell]
                if differences(physical).det() == 0:
                    raise ValueError("degenerate physical simplex")
                mesh_interval = clip(reference,mesh_start,mesh_end)
                actual_interval = clip(physical,physical_start,physical_end)
                if mesh_interval is None or actual_interval is None:
                    raise ValueError("frozen central fibre failed to cross all four simplices")
                a,b = mesh_interval
                p = transport(cell,mesh_start+a*(mesh_end-mesh_start),scale)
                q = transport(cell,mesh_start+b*(mesh_end-mesh_start),scale)
                broken.append((a,b,cell,p,q,proper(q-p)))
                a,b = actual_interval
                p = physical_start+a*(physical_end-physical_start)
                q = physical_start+b*(physical_end-physical_start)
                midpoint = (p+q)/2
                if not all(w > 0 for w in barycentric(physical,midpoint)):
                    raise ValueError("straight fragment not in strict simplex interior")
                straight.append((a,b,cell,p,q,proper(q-p)))
            broken.sort(key=lambda row:row[0])
            straight.sort(key=lambda row:row[0])
            check(f"{label}: clipped reference and straight paths cover the full interval",
                  all(p[0][0] == 0 and p[-1][1] == 1 and all(a[1] == b[0] for a,b in zip(p,p[1:])) for p in (broken,straight)))
            moving = scale != 1
            jumps, proper_jumps, strict_bounds = [], [], []
            for j,(left,right) in enumerate(zip(broken,broken[1:])):
                check(f"{label}/crossing{j}: broken path is continuous with future unit velocities", vanish(left[4]-right[3]))
                u0, u1 = (left[4]-left[3])/left[5], (right[4]-right[3])/right[5]
                check(f"{label}/crossing{j}: physical unit normalization",
                      sp.simplify((u0.T*ETA*u0)[0]+1) == sp.simplify((u1.T*ETA*u1)[0]+1) == 0)
                common = sorted(set(left[2])&set(right[2]))
                face = [location(v,scale,R(1,10)) for v in common]
                tangents = differences(face)
                jump = sp.simplify(tangents.T*ETA*(u0-u1))
                jumps.append(jump)
                if (tangents.T*ETA*tangents).det() == 0:
                    raise ValueError("null crossed facet")
                hyperbolic_gap = sp.simplify(-(u0.T*ETA*u1)[0]-1)
                strict_bounds.append(sp.ask(sp.Q.positive(hyperbolic_gap)) is True if moving else hyperbolic_gap == 0)
            for left,right in zip(straight,straight[1:]):
                u0, u1 = (left[4]-left[3])/left[5], (right[4]-right[3])/right[5]
                proper_jumps.append(vanish(u0-u1) and vanish(left[4]-right[3]))
            check(f"{label}: all broken-path defects agree with the strict reverse-triangle criterion", all(strict_bounds) and (all(not vanish(v) for v in jumps) if moving else all(vanish(v) for v in jumps)))
            check(f"{label}: the straight path satisfies ALL regular momentum matchings", all(proper_jumps))
            broken_time = sp.simplify(sum(p[5] for p in broken))
            straight_time = sp.simplify(sum(p[5] for p in straight))
            check(f"{label}: clipped straight proper time saturates the endpoint bound", sp.simplify(straight_time-proper(physical_end-physical_start)) == 0)
            gain = sp.simplify(straight_time-broken_time)
            check(f"{label}: the frozen nonstationary control has strictly improvable proper time", sp.ask(sp.Q.positive(gain)) is True if moving else gain == 0)
            saved = next(r for r in primary["controls"] if r["order"] == list(order) and r["dilation"] == str(scale))
            check(f"{label}: physical four-vectors reproduce every saved reference-chart covector",
                  all(vanish(jump-sp.Matrix([[sp.sympify(x) for x in row] for row in r["tangent_jump"]])) for jump,r in zip(jumps,saved["junctions"])) and len(saved["junctions"]) == len(jumps) == 3)
            check(f"{label}: independent proper-time values agree exactly with primary",
                  sp.simplify(broken_time-sp.sympify(saved["reference_fibre_proper_time"])) == 0
                  and sp.simplify(straight_time-sp.sympify(saved["straight_endpoint_proper_time"])) == 0
                  and sp.simplify(gain-sp.sympify(saved["proper_time_gain"])) == 0)
            RECORD["controls"].append({"order":list(order),"dilation":str(scale),
                                        "reference_clip_intervals":[[str(p[0]),str(p[1])] for p in broken],
                                        "physical_straight_clip_intervals":[[str(p[0]),str(p[1])] for p in straight],
                                        "tangential_jumps":[matrix_strings(v) for v in jumps],
                                        "reference_fibre_proper_time":str(broken_time),
                                        "straight_endpoint_proper_time":str(straight_time),"proper_time_gain":str(gain)})
    for scale in ("1","101/100"):
        pair = [r for r in RECORD["controls"] if r["dilation"] == scale]
        check(f"{scale}: staircase order does not change the actual straight endpoint path's proper time", pair[0]["straight_endpoint_proper_time"] == pair[1]["straight_endpoint_proper_time"])
    RECORD["scope"] = "Exact material integral and regular free-path matching controls; no full Regge-fluid history, finite matter truncation, unique completion or physical tick."


if __name__ == "__main__":
    try:
        main()
    except Exception:
        RECORD["exception"] = traceback.format_exc()
        print(RECORD["exception"], flush=True)
        CHECKS["execution completed without exception"] = False
    RECORD["checks"] = CHECKS
    RECORD["passed"], RECORD["total"] = sum(CHECKS.values()), len(CHECKS)
    OUTPUT.write_text(json.dumps(RECORD,indent=2,sort_keys=True)+"\n")
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}",flush=True)
    raise SystemExit(0 if all(CHECKS.values()) else 1)
