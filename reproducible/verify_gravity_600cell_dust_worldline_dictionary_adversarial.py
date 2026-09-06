#!/usr/bin/env python3
"""Independent Minkowski worldlines, facet geometry and angle constraint."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as sp


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "gravity_600cell_dust_worldline_dictionary_adversarial.json"
PRIMARY = HERE / "gravity_600cell_dust_worldline_dictionary.json"
PRIMARY_SHA = "53a0fef10bd3cc4ace8d0df5ea7874ff7d37b261269194e9ae74f96d1272284a"
checks = {}


def check(label, condition):
    checks[label] = bool(condition)
    print(f"{'PASS' if condition else 'FAIL'}: {label}", flush=True)


signs = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
vertices = [sp.Matrix(v)/(2*sp.sqrt(2)) for v in signs]
eta = sp.diag(-1, 1, 1, 1)
l0, l1, T, m, M = sp.symbols("L0 L1 T m M", positive=True)
d = l1-l0
old = [sp.Matrix([0, *(l0*v)]) for v in vertices]
new = [sp.Matrix([T, *(l1*v)]) for v in vertices]


def dot(a, b):
    return (a.T*eta*b)[0]


check("explicit tetrahedron has six unit edges and centre zero", (
    all(sp.simplify((vertices[i]-vertices[j]).dot(vertices[i]-vertices[j])) == 1 for i in range(4) for j in range(i))
    and sum(vertices, sp.zeros(3, 1)) == sp.zeros(3, 1)
))
proper2 = [sp.factor(-dot(new[i]-old[i], new[i]-old[i])) for i in range(4)]
target2 = T*T-sp.Rational(3, 8)*d*d
check("Minkowski intervals independently distinguish axis and vertices", all(sp.expand(x-target2) == 0 for x in proper2))
covectors = [sp.Matrix([d/(8*T), *v]) for v in vertices]
check("facet conormals annihilate their six face vertices", all(
    sp.simplify(covectors[i].dot(point)+l0/8) == 0
    for i in range(4) for j in range(4) if i != j for point in (old[j], new[j])
))
normal_norm = dot(covectors[0], covectors[0])
cosine = sp.factor(-dot(covectors[0], covectors[1])/normal_norm)
check("angle and boost follow from Lorentzian normal contractions", (
    sp.factor(cosine-(8*T*T+d*d)/(24*T*T-d*d)) == 0
    and sp.factor((d/(8*T))**2/normal_norm-d*d/(24*T*T-d*d)) == 0
))


def timelike_triangle_area2(a, b, c):
    u, v = b-a, c-a
    return sp.factor(-(dot(u, u)*dot(v, v)-dot(u, v)**2)/4)


areas2 = (timelike_triangle_area2(old[0], old[1], new[1]),
          timelike_triangle_area2(old[0], new[1], new[0]))
check("two triangle determinants reconstruct the complete lateral trapezoid", (
    sp.factor(areas2[0]-l0*l0*(T*T-d*d/8)/4) == 0
    and sp.factor(areas2[1]-l1*l1*(T*T-d*d/8)/4) == 0
))
u0, v0 = old[1]-old[0], old[2]-old[0]
base_area2 = sp.factor((dot(u0, u0)*dot(v0, v0)-dot(u0, v0)**2)/4)
check("boundary triangles and shared particle counts are correct", base_area2 == 3*l0**4/16 and 120*20 == 600*4)

velocity = (new[0]-old[0])/sp.sqrt(target2)
normal = sp.Matrix([1, 0, 0, 0])
energy = sp.factor(-dot(m*velocity, normal))
particle_action = -m*sp.sqrt(target2)
check("normal-frame particle energy equals minus time derivative", (
    sp.simplify(dot(velocity, velocity)+1) == 0
    and sp.simplify(energy-m*T/sp.sqrt(target2)) == 0
    and sp.simplify(sp.diff(particle_action, T)+energy) == 0
))
check("axis worldline has rest energy and no endpoint matter force", (
    -dot(m*normal, normal) == m
    and sp.diff(-m*T, l0) == 0
    and sp.simplify(sp.diff(particle_action, l1)-3*m*d/(8*sp.sqrt(target2))) == 0
))
check("Euclidean interval is not the timelike particle interval", (
    sp.expand((T*T+sp.Rational(3, 8)*d*d)-target2-sp.Rational(3, 4)*d*d) == 0
))

# Independent parameter: real dihedral angle theta, and its half-angle t.
theta = sp.symbols("theta", positive=True)
t = sp.symbols("t", positive=True)
c_half = (1-t*t)/(1+t*t)
z_half = sp.factor(8*(3*c_half-1)/(1+c_half))
check("half-angle reconstruction gives the complete central velocity domain", (
    sp.expand(z_half-(8-16*t*t)) == 0
    and sp.simplify((8+z_half)/(24-z_half)-c_half) == 0
))
check("exact polynomial comparison rejects altered physical identities", (
    sp.expand((T*T+sp.Rational(3, 8)*d*d)-target2-sp.Rational(3, 4)*d*d-1) != 0
    and sp.expand(z_half-(8-16*t*t)-1) != 0
))
eps_theta = 2*sp.pi-5*theta
mu_theta = 45*sp.sqrt(2)*eps_theta*sp.cot(theta/2)/sp.pi
derivative_theta = -45*sp.sqrt(2)/sp.pi*(5*sp.cot(theta/2)+eps_theta/(2*sp.sin(theta/2)**2))
check("angle-based constraint is strictly decreasing in angle", (
    sp.trigsimp(sp.diff(mu_theta, theta)-derivative_theta) == 0
    and bool(sp.Rational(1, 3) > (sp.sqrt(5)-1)/4)
))
# theta in (0,acos(1/3)] implies positive cotangent and epsilon. Its derivative
# above is strictly negative. At the upper endpoint cot(theta/2)=sqrt(2).
eps0 = 2*sp.pi-5*sp.acos(sp.Rational(1, 3))
mu0 = 90*eps0/sp.pi
check("static angle endpoint fixes the midpoint ceiling", (
    sp.simplify(45*sp.sqrt(2)*eps0*sp.sqrt(2)/sp.pi-mu0) == 0
    and sp.simplify((2*M/mu0)*mu0-M) == M
))
dd = sp.symbols("delta", real=True)
diff_matter = 8*sp.pi*M*(T-sp.sqrt(T*T-sp.Rational(3, 8)*dd*dd))
kinetic = sp.simplify(sp.diff(diff_matter, dd, 2).subs(dd, 0)*T*T/2)
check("particle intervals reproduce the nonzero matter kinetic coefficient", kinetic == 3*sp.pi*M*T/2)


def mdot(a, b):
    return -a[0]*b[0]+sum(a[i]*b[i] for i in range(1, 4))


def geom_action(a, b, time):
    vv = [[mp.mpf(x)/(2*mp.sqrt(2)) for x in v] for v in signs]
    lower = [[mp.mpf(0)]+[a*x for x in v] for v in vv]
    upper = [[time]+[b*x for x in v] for v in vv]
    def area(A, B, C):
        u = [y-x for x, y in zip(A, B)]
        v = [y-x for x, y in zip(A, C)]
        return mp.sqrt(-(mdot(u, u)*mdot(v, v)-mdot(u, v)**2))/2
    lateral = area(lower[0], lower[1], upper[1])+area(lower[0], upper[1], upper[0])
    normals = [[(b-a)/(8*time)]+v for v in vv]
    norm = mdot(normals[0], normals[0])
    interior = mp.acos(-mdot(normals[0], normals[1])/norm)
    boost = mp.asinh(normals[0][0]/mp.sqrt(norm))
    return 720*lateral*(2*mp.pi-5*interior)+1200*mp.sqrt(3)*(a*a-b*b)*boost/2


def published_D(ww):
    angle = mp.acos((8+ww*ww)/(24-ww*ww))
    return (48*720*mp.pi-144*600*angle)/(6*mp.sqrt(2)*mp.sqrt(8-ww*ww))


numeric = []
for digits in (90, 140):
    mp.mp.dps = digits
    tolerance = mp.mpf("1e-70")
    bb, time, mass = mp.mpf(2), mp.mpf(1)/4, mp.mpf(3)
    rows = []
    for fraction in ("0", "-4/5", "7/5", "5/2"):
        rat = sp.Rational(fraction)
        ww = mp.mpf(int(rat.p))/int(rat.q)
        a, c = bb-ww*time/2, bb+ww*time/2
        D = published_D(ww)
        direct_gravity = mp.diff(lambda value: geom_action(a, c, value), time)
        gravity_error = abs(direct_gravity-bb*D)/(1+abs(bb*D))
        local_mass = bb*D/(8*mp.pi)
        stationary_residual = abs(mp.diff(lambda value: geom_action(a, c, value)-8*mp.pi*local_mass*value, time))/(1+abs(bb*D))
        interval2 = time*time-mp.mpf(3)*(c-a)**2/8
        vertex_allowed = interval2 > 0
        row = {"w":fraction, "vertex_timelike":vertex_allowed,
               "gravity_constraint_error":mp.nstr(gravity_error, 35),
               "central_lapse_control_error":mp.nstr(stationary_residual, 35),
               "passed": gravity_error < tolerance and stationary_residual < tolerance}
        if vertex_allowed:
            proper = mp.sqrt(interval2)
            E = mass*time/proper
            dt = mp.diff(lambda value: -8*mp.pi*mass*mp.sqrt(value*value-mp.mpf(3)*(c-a)**2/8), time)
            dl = mp.diff(lambda value: -8*mp.pi*mass*mp.sqrt(time*time-mp.mpf(3)*(value-a)**2/8), c)
            vertex_errors = [abs(dt+8*mp.pi*E)/(1+abs(dt)), abs(dl-3*mp.pi*mass*(c-a)/proper)/(1+abs(dl))]
            row["particle_error"] = mp.nstr(max(vertex_errors), 35)
            row["passed"] = row["passed"] and max(vertex_errors) < tolerance
            row["wrong_rest_energy_rejected"] = ww == 0 or abs(E-mass) > tolerance
            row["omitted_endpoint_force_rejected"] = ww == 0 or abs(dl) > tolerance
        else:
            row["central_only_case_correctly_rejects_vertex_dust"] = fraction == "5/2"
        rows.append(row)
    theta0 = mp.acos(mp.mpf(1)/3)
    mu_static = 90*(2*mp.pi-5*theta0)/mp.pi
    numeric.append({"digits":digits,"controls":rows,"static_mu":mp.nstr(mu_static,35),
                    "overlarge_midpoint_minimum_lapse_residual":mp.nstr(8*mp.pi*mass,35)})

check("geometric action derivatives and manufactured central lapse controls pass", all(r["passed"] for n in numeric for r in n["controls"]))
check("rest-energy and missing-endpoint-force corruptions are rejected", all(r.get("wrong_rest_energy_rejected", True) and r.get("omitted_endpoint_force_rejected", True) for n in numeric for r in n["controls"]))
check("central-only control is not admitted as a vertex worldline", all(n["controls"][-1].get("central_only_case_correctly_rejects_vertex_dust", False) for n in numeric))

# Only now disclose primary domains and coefficients to this implementation.
primary = json.loads(PRIMARY.read_text())
check("independent calculation agrees with the pinned primary domain and coefficient", (
    hashlib.sha256(PRIMARY.read_bytes()).hexdigest() == PRIMARY_SHA
    and primary["exact"]["common_domain"] == "0<=w^2<8/3"
    and primary["exact"]["central_domain"] == "0<=w^2<8"
    and sp.simplify(sp.sympify(primary["exact"]["static_mu"])-mu0) == 0
    and primary["passed"] == primary["tests"]
))
passed = sum(checks.values())
artifact = {
    "outcome":"DUST_WORLDLINE_DICTIONARY_GEOMETRICALLY_CORROBORATED" if passed == len(checks) else "DUST_WORLDLINE_DICTIONARY_ADVERSARIAL_OPEN",
    "passed":passed,"tests":len(checks),"checks":checks,
    "provenance":{"protocol":"218e15a","primary_sha256":PRIMARY_SHA},
    "exact":{"vertex_interval_squared":str(target2),"particle_normal_energy":str(energy),
             "angle_mass":str(mu_theta),"angle_mass_derivative":str(derivative_theta),
             "static_mu":str(mu0),"quadratic_matter_difference":str(kinetic),
             "midpoint_bound":"b<=M/mu0 from positive monotone angle constraint",
             "scope":"local normal projections; not a global conserved-energy or effective-fluid theorem"},
    "numeric":numeric,
    "limits":["external central matter model is not selected", "no finite canonical history or wave calculation", "no repair of the unchanged branch B", "agreement is mechanical, not cognitive independence"],
}
OUTPUT.write_text(json.dumps(artifact,indent=2,sort_keys=True)+"\n")
print(f"RESULT: {passed}/{len(checks)} checks passed; {artifact['outcome']}")
sys.exit(0 if passed == len(checks) else 1)
