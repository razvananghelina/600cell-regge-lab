#!/usr/bin/env python3
"""Independent unfolded Minkowski paths; no particle-action derivatives."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as s

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "gravity_600cell_finite_height_composition.json"
SOURCE_SHA = "d4e36141863bd2ae515b96eeeff4f50eb087016cca8cfb6f4b1e3355d6fba447"
PRIMARY = HERE / "gravity_600cell_particle_junction.json"
PRIMARY_SHA = "7ef935fb70a0014b75d63b955b7a5e3554a2fea4b59e1d1515186a7a4e94bc63"
OUTPUT = HERE / "gravity_600cell_particle_junction_adversarial.json"
checks = {}


def check(name, value):
    checks[name] = bool(value)
    print(f"{'PASS' if value else 'FAIL'}: {name}", flush=True)


def clean(matrix):
    return matrix.applyfunc(s.simplify)


raw = [s.Matrix(v) for v in ((0, 0, 0), (1, 0, 0),
       (s.Rational(1, 2), s.sqrt(3)/2, 0),
       (s.Rational(1, 2), 1/(2*s.sqrt(3)), s.sqrt(s.Rational(2, 3))))]
center = sum(raw, s.zeros(3, 1))/4
verts = [p-center for p in raw]
eta = s.diag(-1, 1, 1, 1)
boost = s.Matrix([[s.Rational(5, 3), s.Rational(4, 3), 0, 0],
                  [s.Rational(4, 3), s.Rational(5, 3), 0, 0],
                  [0, 0, 1, 0], [0, 0, 0, 1]])
check("independent tetrahedron from one edge and two altitudes", all(
    s.simplify((a-b).dot(a-b)) == 1 for i, a in enumerate(verts) for b in verts[:i]
))
check("rational outgoing-frame boost preserves metric and future orientation", (
    clean(boost.T*eta*boost) == eta and boost.det() == 1 and boost[0, 0] > 0
))
frame = s.Matrix.hstack(s.Matrix([1, 0, 0, 0]), *[
    s.Matrix([0, *(verts[i]-verts[0])]) for i in (1, 2, 3)])
check("shared face tangents and future normal fix the unfolded gluing", (
    frame.det() != 0 and clean(boost.inv()*boost*frame) == frame
))

# Direct intervals for an arbitrary vertex-cone displacement.
alpha = s.symbols("a1:4", nonnegative=True)
d = sum((a*(verts[i+1]-verts[0]) for i, a in enumerate(alpha)), s.zeros(3, 1))
r = verts[0]
cone_dot = s.simplify(r.dot(d))
check("complete admissible cone has the exact inward radial sign", cone_dot == -sum(alpha)/2)
T0, T1, delta0, delta1 = s.symbols("T0 T1 delta0 delta1", real=True)
V0, V1 = s.Matrix([T0, *(delta0*r+d)]), s.Matrix([T1, *(delta1*r-d)])
interval0, interval1 = -(V0.T*eta*V0)[0], -(V1.T*eta*V1)[0]
tau02 = T0*T0-delta0*delta0*r.dot(r)
tau12 = T1*T1-delta1*delta1*r.dot(r)
check("four-vectors reproduce both perturbed interval squares", (
    s.simplify(interval0-tau02+2*delta0*cone_dot+d.dot(d)) == 0
    and s.simplify(interval1-tau12-2*delta1*cone_dot+d.dot(d)) == 0
))
check("metric-sign reversal leaves proper intervals unchanged", (
    s.simplify(interval0-(V0.T*(-eta)*V0)[0]) == 0
    and s.simplify(interval1-(V1.T*(-eta)*V1)[0]) == 0
))
U, V = s.symbols("U V", positive=True)
identity = V-U-(V*V-U*U)/(2*U)+(V*V-U*U)**2/(2*U*(V+U)**2)
check("square-root tangent bound has an exact nonpositive remainder", s.factor(identity) == 0)
p0, p1 = s.symbols("tau0 tau1", positive=True)
bound = (-2*delta0*cone_dot-d.dot(d))/(2*p0)+(2*delta1*cone_dot-d.dot(d))/(2*p1)
expected = (delta1/p1-delta0/p0)*cone_dot-(1/(2*p0)+1/(2*p1))*d.dot(d)
check("all-cone proper-time upper bound, without gradient or Hessian", s.simplify(bound-expected) == 0)
check("bound has strictly negative quadratic part away from the vertex", (
    s.simplify(d.dot(d)-(sum(a*a for a in alpha)+sum(alpha[i]*alpha[j] for i in range(3) for j in range(i)))) == 0
))


def numeric_vertices():
    # Rebuild from the edge/altitude construction, not the primary file.
    raw = [mp.matrix(v) for v in ((0, 0, 0), (1, 0, 0),
           (mp.mpf(1)/2, mp.sqrt(3)/2, 0),
           (mp.mpf(1)/2, 1/(2*mp.sqrt(3)), mp.sqrt(mp.mpf(2)/3)))]
    c = sum(raw, mp.matrix(3, 1))/4
    return [p-c for p in raw]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def evaluate(L0, L1, L2, time0, time1, fraction):
    vv = numeric_vertices()
    base = mp.matrix([[vv[j][i] for j in range(4)] for i in range(3)]+[[1]*4])
    def bary(y):
        return mp.lu_solve(base, mp.matrix([*(y/L1), 1]))
    results = {}
    for label, u in (("center", mp.matrix(3, 1)), ("interior", vv[0]/2), ("vertex", vv[0])):
        A, B, C = L0*u, L1*u, L2*u
        straight = (time1*A+time0*C)/(time0+time1)
        moved = B-fraction*L1*u if label == "vertex" else B+fraction*(straight-B)
        def duration(Y):
            ds0 = time0*time0-dot(Y-A, Y-A)
            ds1 = time1*time1-dot(C-Y, C-Y)
            if ds0 <= 0 or ds1 <= 0:
                raise ValueError("Protocol variation is not timelike")
            return mp.sqrt(ds0)+mp.sqrt(ds1)
        original, changed = duration(B), duration(moved)
        total_interval = mp.sqrt((time0+time1)**2-dot(C-A, C-A))
        straight_duration = duration(straight)
        # Outgoing-coordinate boost is undone only after its interval is
        # measured in the transformed frame; this also attacks conventions.
        B4 = mp.matrix([time0, *B])
        C4 = mp.matrix([time0+time1, *C])
        Q = mp.matrix([[mp.mpf(5)/3, mp.mpf(4)/3, 0, 0],
                       [mp.mpf(4)/3, mp.mpf(5)/3, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
        transformed = Q*C4-Q*B4
        lorentz_proper2 = transformed[0]**2-sum(transformed[i]**2 for i in (1, 2, 3))
        outgoing_proper2 = time1*time1-dot(C-B, C-B)
        results[label] = {"gap": changed-original,
                          "bary_min": min(bary(moved)),
                          "straight_error": abs(straight_duration-total_interval),
                          "boost_error": abs(lorentz_proper2-outgoing_proper2),
                          "straight_shift": mp.sqrt(dot(straight-B, straight-B))}
    return results


mp.mp.dps = 90
controls = []
for name, L2 in (("increasing", mp.mpf(7)/4), ("decreasing", mp.mpf(11)/8),
                 ("equal_nonstatic", mp.mpf(3)/2), ("turnaround", mp.mpf(1))):
    rows = evaluate(mp.mpf(1), mp.mpf(5)/4, L2, mp.mpf(1)/2, mp.mpf(1)/2, mp.mpf(1)/1000)
    tol = mp.mpf("1e-70")
    increasing = name == "increasing"
    equal = name == "equal_nonstatic"
    check(f"{name}: known proper-time and containment controls", (
        all(row["bary_min"] >= -tol and row["straight_error"] < tol and row["boost_error"] < tol for row in rows.values())
        and abs(rows["center"]["gap"]) < tol
        and ((abs(rows["interior"]["gap"]) < tol) if equal else rows["interior"]["gap"] > tol)
        and ((rows["vertex"]["gap"] < -tol) if increasing or equal else rows["vertex"]["gap"] > tol)
    ))
    controls.append({"case": name, "proper_time_gaps": {label: mp.nstr(row["gap"], 18) for label, row in rows.items()}})

source_bytes = SOURCE.read_bytes()
check("inherited root artifact unchanged", hashlib.sha256(source_bytes).hexdigest() == SOURCE_SHA)
data = json.loads(source_bytes)
first = {row["v"]: row for row in data["first_slab_images"]}
physical = [(row["v"], root) for row in data["composition"] for root in row["roots"] if root["physical"]]
check("all and only four stored admissible second slabs", len(physical) == 4)
numeric = []
for digits in (90, 140):
    mp.mp.dps = digits
    tol = mp.mpf("1e-40")
    rows = []
    for v, root in physical:
        old = first[v]
        L0, L1 = mp.mpf(1), mp.mpf(old["l1"])
        L2 = L1*mp.mpf(root["scale_ratio"])
        proper0, proper1 = mp.mpf(old["h1"]), L1*mp.mpf(root["h2"])
        delta0, delta1 = L1-L0, L2-L1
        time0 = mp.sqrt(proper0*proper0+mp.mpf(3)*delta0*delta0/8)
        time1 = mp.sqrt(proper1*proper1+mp.mpf(3)*delta1*delta1/8)
        measured = evaluate(L0, L1, L2, time0, time1, mp.mpf("1e-8"))
        grows = delta1/proper1 > delta0/proper0
        check(f"{digits} digits/v={v}/q2={root['q2'][:7]}: direct proper-time decision", (
            all(row["bary_min"] >= -tol and row["straight_error"] < tol and row["boost_error"] < tol for row in measured.values())
            and abs(measured["center"]["gap"]) < tol and measured["interior"]["gap"] > tol
            and abs(measured["vertex"]["gap"]) > tol
            and (measured["vertex"]["gap"] < 0) == grows
        ))
        rows.append({"incoming_v": v, "q1": root["q2"][:17],
                     "interior_stationary": False, "vertex_restricted_minimum": grows,
                     "proper_time_gaps": {label: mp.nstr(row["gap"], 16) for label, row in measured.items()}})
    numeric.append({"digits": digits, "rows": rows})
check("higher precision preserves the direct proper-time gaps", numeric[0]["rows"] == numeric[1]["rows"])

# Compare only now; nothing decisive above read or imported the primary.
primary_bytes = PRIMARY.read_bytes()
check("primary artifact frozen before independent calculation", hashlib.sha256(primary_bytes).hexdigest() == PRIMARY_SHA)
primary = json.loads(primary_bytes)
p_rows = primary["precision_records"][0]["rows"]
check("independent duration and primary action decisions agree", all(
    p["incoming_v"] == a["incoming_v"] and p["interior_stationary"] == a["interior_stationary"]
    and p["vertex_restricted_minimum"] == a["vertex_restricted_minimum"]
    for p, a in zip(p_rows, numeric[0]["rows"])
))
result = {"outcome": "PARTICLE_JUNCTION_DISTINCTION_CORROBORATED" if all(checks.values()) else "OPEN",
          "passed": sum(checks.values()), "total": len(checks), "checks": checks,
          "source_sha256": SOURCE_SHA, "primary_sha256": PRIMARY_SHA,
          "controls": controls, "precision_records": numeric,
          "method": "Four-vector intervals, unfolded straight path, square-root bound; no action derivatives",
          "full_singular_geodesic_theorem": False, "matter_replacement_selected": False}
OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
print(f"Result: {result['passed']}/{result['total']} -- {result['outcome']}")
sys.exit(0 if all(checks.values()) else 1)
