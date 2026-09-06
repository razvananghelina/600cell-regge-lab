#!/usr/bin/env python3
"""Fixed-background particle corners: interior and singular vertex cones."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as s

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "gravity_600cell_finite_height_composition.json"
EXPECTED_SHA = "d4e36141863bd2ae515b96eeeff4f50eb087016cca8cfb6f4b1e3355d6fba447"
OUTPUT = HERE / "gravity_600cell_particle_junction.json"
checks = {}


def check(name, value):
    checks[name] = bool(value)
    print(f"{'PASS' if value else 'FAIL'}: {name}", flush=True)


def zero(value):
    return s.simplify(value) == 0


def zero_matrix(value):
    return all(zero(x) for x in value)


verts = [s.Matrix(v)/(2*s.sqrt(2)) for v in
         ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
check("unit tetrahedron and outward vertex radii", (
    all(zero((a-b).dot(a-b)-1) for i, a in enumerate(verts) for b in verts[:i])
    and all(zero(v.dot(v)-s.Rational(3, 8)) for v in verts)
    and zero_matrix(sum(verts, s.zeros(3, 1)))
))

# Differentiate one segment in its displacement vector; sum two copies.
z = s.Matrix(s.symbols("z0:3", real=True))
h = s.Matrix(s.symbols("h0:3", real=True))
T, mass = s.symbols("T m", positive=True)
proper = s.sqrt(T*T-z.dot(z))
segment = -mass*proper
gradient = s.Matrix([s.diff(segment, x) for x in z])
hessian = s.hessian(segment, list(z))
expected_hessian = mass*(s.eye(3)/proper+z*z.T/proper**3)
check("proper-time action yields its three-dimensional gradient", zero_matrix(gradient-mass*z/proper))
check("Hessian is the positive identity plus positive rank-one form", zero_matrix(hessian-expected_hessian))
check("strict convexity is analytic on the open timelike ball", zero(
    (h.T*hessian*h)[0]-mass*(h.dot(h)/proper+(h.dot(z))**2/proper**3)
))

w, radius2 = s.symbols("w radius_squared", real=True)
F = w/s.sqrt(1-radius2*w*w)
check("radial momentum is strictly monotone on its timelike interval", zero(
    s.diff(F, w)-(1-radius2*w*w)**s.Rational(-3, 2)
))
q = s.symbols("q", real=True)
wq = q/s.sqrt(1+s.Rational(3, 8)*q*q)
check("clock transformation is injective and recovers vertex momentum", (
    zero(wq/s.sqrt(1-s.Rational(3, 8)*wq*wq)-q)
    and zero(s.diff(wq, q)-(1+s.Rational(3, 8)*q*q)**s.Rational(-3, 2))
))
check("all twelve vertex cone generators point strictly inward", all(
    zero(a.dot(b-a)+s.Rational(1, 2))
    for i, a in enumerate(verts) for j, b in enumerate(verts) if i != j
))

L0, L1, duration = s.Integer(1), s.Rational(5, 4), s.Rational(1, 2)
cases = {"increasing": s.Rational(7, 4), "decreasing": s.Rational(11, 8),
         "equal_nonstatic": s.Rational(3, 2), "turnaround": s.Integer(1)}
y = s.Matrix(s.symbols("y0:3", real=True))
rotation = s.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
exact_records = []
for name, L2 in cases.items():
    w0, w1 = (L1-L0)/duration, (L2-L1)/duration
    record = {"case": name, "w0": str(w0), "w1": str(w1)}
    for label, u in (("center", s.zeros(3, 1)), ("interior", verts[0]/2), ("vertex", verts[0])):
        X0, X1, X2 = L0*u, L1*u, L2*u
        v0, v1 = (X1-X0)/duration, (X2-X1)/duration
        r0, r1 = s.sqrt(1-v0.dot(v0)), s.sqrt(1-v1.dot(v1))
        action = -s.sqrt(duration**2-(y-X0).dot(y-X0))-s.sqrt(duration**2-(X2-y).dot(X2-y))
        G = s.Matrix([s.diff(action, coord) for coord in y]).subs(dict(zip(y, X1)))
        expected = v0/r0-v1/r1
        check(f"{name}/{label}: direct crossing derivative and timelike domain", (
            zero_matrix(G-expected) and (1-v0.dot(v0)) > 0 and (1-v1.dot(v1)) > 0
        ))
        is_zero = zero_matrix(G)
        check(f"{name}/{label}: regular residual zero criterion", is_zero == (label == "center" or w0 == w1))
        # A relabeling rotates both velocities. Time reversal exchanges their
        # order and reverses each; the spatial action gradient is unchanged.
        check(f"{name}/{label}: relabeling and full time reversal", (
            zero_matrix(rotation*expected-(rotation*v0/r0-rotation*v1/r1))
            and zero_matrix(expected-((-v1)/r1-(-v0)/r0))
        ))
        row = {"formal_gradient_zero": is_zero, "gradient_norm_squared": str(s.simplify(G.dot(G)))}
        if label == "vertex":
            q0, q1 = w0/r0, w1/r1
            derivatives = [s.simplify(G.dot(v-verts[0])) for v in verts[1:]]
            check(f"{name}: full vertex cone criterion", (
                all(zero(d-(q1-q0)/2) for d in derivatives)
                and all(bool(d >= 0) == bool(w1 >= w0) for d in derivatives)
            ))
            row.update({"cone_derivative": str(derivatives[0]),
                        "restricted_minimum": bool(w1 >= w0),
                        "complete_singular_geodesic_claim": False})
        record[label] = row
    exact_records.append(record)

check("nonstatic off-center inertial control rejects an overbroad failure", (
    next(r for r in exact_records if r["case"] == "equal_nonstatic")["interior"]["formal_gradient_zero"]
))
inc = next(r for r in exact_records if r["case"] == "increasing")["vertex"]
dec = next(r for r in exact_records if r["case"] == "decreasing")["vertex"]
check("nonzero vertex gradient does not refute a one-sided minimum", not inc["formal_gradient_zero"] and inc["restricted_minimum"])
check("decelerating vertex has a proper-time-increasing allowed variation", not dec["restricted_minimum"])

source_bytes = SOURCE.read_bytes()
source_sha = hashlib.sha256(source_bytes).hexdigest()
check("frozen composition artifact unchanged", source_sha == EXPECTED_SHA)
data = json.loads(source_bytes)
first = {row["v"]: row for row in data["first_slab_images"]}
physical = [(row["v"], root) for row in data["composition"] for root in row["roots"] if root["physical"]]
check("complete stored positive-height physical census, no root search", (
    len(physical) == 4 and sorted(v for v, _ in physical) == ["1.5", "1.5", "3.0", "3.0"]
    and all(root["passed"] and mp.mpf(root["h2"]) > 0 for _, root in physical)
))
numeric = []
for digits in (80, 120):
    mp.mp.dps = digits
    tol = mp.mpf("1e-45")
    rows = []
    for v, root in physical:
        q0, q1 = mp.mpf(first[v]["q1"]), mp.mpf(root["q2"])
        W = lambda Q: Q/mp.sqrt(1+mp.mpf(3)*Q*Q/8)
        w0, w1 = W(q0), W(q1)
        Ri = lambda W: W/mp.sqrt(1-mp.mpf(3)*W*W/32)
        mismatch = Ri(w0)-Ri(w1)
        vertex_momentum = lambda W: W/mp.sqrt(1-mp.mpf(3)*W*W/8)
        cone = (vertex_momentum(w1)-vertex_momentum(w0))/2
        match = abs(cone-(q1-q0)/2) < tol
        check(f"{digits} digits/v={v}/q2={root['q2'][:7]}: exact sign dictionary", (
            match and abs(mismatch) > tol and abs(cone) > tol
            and (cone > 0) == (q1 > q0) and (mismatch < 0) == (q1 > q0)
        ))
        rows.append({"incoming_v": v, "q0": mp.nstr(q0, 16), "q1": mp.nstr(q1, 16),
                     "w0": mp.nstr(w0, 16), "w1": mp.nstr(w1, 16),
                     "interior_radial_residual_per_mass": mp.nstr(mismatch, 16),
                     "vertex_cone_derivative_per_mass": mp.nstr(cone, 16),
                     "interior_stationary": False,
                     "vertex_restricted_minimum": cone > 0,
                     "full_particle_equations_certified": False})
    numeric.append({"digits": digits, "rows": rows})
check("precision change preserves all four qualitative outcomes", numeric[0]["rows"] == numeric[1]["rows"])

result = {"outcome": "INTERIOR_AND_VERTEX_CRITERIA_DIFFER" if all(checks.values()) else "OPEN",
          "passed": sum(checks.values()), "total": len(checks), "checks": checks,
          "source_sha256": source_sha, "exact_controls": exact_records, "precision_records": numeric,
          "claim_scope": "Fixed geometry, shared-tetrahedron crossing variation, each segment in its corresponding cell",
          "all_singular_paths_certified": False, "central_matter_selected": False,
          "branch_b_closed_dust_no_go_repaired": False,
          "acceptance": "PENDING_MECHANICALLY_DISTINCT_CORROBORATION"}
OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
print(f"Result: {result['passed']}/{result['total']} -- {result['outcome']}")
sys.exit(0 if all(checks.values()) else 1)
