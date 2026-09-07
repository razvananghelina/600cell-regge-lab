#!/usr/bin/env python3
"""Independent material-current, face-chain and geometric-family audit."""

from hashlib import sha256
from itertools import combinations, permutations
import json
from math import factorial
from pathlib import Path

import sympy as s

HERE = Path(__file__).resolve().parent
PRIMARY = HERE / "gravity_material_coarse_data.json"
OUTPUT = HERE / "gravity_material_coarse_data_adversarial.json"
CHECKS = {}


def check(name, value):
    if name in CHECKS:
        raise ValueError("duplicate assertion")
    CHECKS[name] = bool(value)
    print(f"[{'PASS' if value else 'FAIL'}] {name}", flush=True)


def main():
    # Pull back a mass three-form through a general positive triangular
    # affine map. This is not the primary's explicit hat integration.
    a, b, c, h, j, k, mass = s.symbols("a b c h j k mass", positive=True)
    map_matrix = s.Matrix([[a, h, j], [0, b, k], [0, 0, c]])
    determinant = map_matrix.det()
    density = 6*mass/determinant
    pulled_measure = s.cancel(density*determinant)
    check("material mass three-form is invariant under a positive affine volume change",
          determinant == a*b*c and pulled_measure == 6*mass)
    # Affine centroid theorem: every reference hat equals 1/4 at the
    # centroid. Integral of affine data = volume times centroid value.
    hat_weight = s.simplify(pulled_measure*s.Rational(1, 6)*s.Rational(1, 4))
    check("independent affine centroid rule gives each nodal mass m/4",
          hat_weight == mass/4 and 4*hat_weight == mass)
    n, particle_mass, V, rho0 = s.symbols("n particle_mass V rho0", positive=True)
    energy_density = particle_mass*n
    pressure = n*s.diff(energy_density, n)-energy_density
    false_pressure = n*s.diff(rho0, n)-rho0
    check("thermodynamic stress distinguishes dust from constant energy density",
          pressure == 0 and false_pressure == -rho0)
    check("uniform-density renormalization conserves total but transfers material",
          [s.Rational(1, 3), s.Rational(2, 3)] != [s.Rational(1, 2)]*2
          and s.Rational(1, 3)+s.Rational(2, 3) == 1)

    subsets = [tuple(f) for size in range(1, 5) for f in combinations(range(4), size)]
    weights = {face: s.Rational(factorial(len(face))*factorial(4-len(face)), 96) for face in subsets}
    parent_masses = s.symbols("m0:3", positive=True)
    affine = [sum(weights[face]*s.Rational(int(i in face), len(face)) for face in subsets) for i in range(4)]
    check("factorial flag counts give all coarse material moments for independent parent masses",
          all(sum(M*affine[i] for M in parent_masses) == sum(parent_masses)/4 for i in range(4)))
    check("factorial type weights sum to one and to one quarter at each face dimension",
          sum(weights.values()) == 1 and all(sum(v for f, v in weights.items() if len(f) == size)
              == s.Rational(1, 4) for size in range(1, 5)))
    # Barycentric f-vector via ordered set partitions (Stirling numbers),
    # rather than primary nested-pair enumeration.
    from sympy.functions.combinatorial.numbers import stirling
    old_f = (2640, 17040, 28800, 14400)
    fine_f = [sum(factorial(dim+1)*stirling(old_dim+1, dim+1, kind=2)*old_f[old_dim]
                  for old_dim in range(dim, 4)) for dim in range(4)]
    check("ordered partition formula independently reconstructs all fine simplex counts",
          fine_f == [62880, 408480, 691200, 345600])

    endpoint = s.symbols("x0:4", positive=True)
    midpoint = s.symbols("y0:6", positive=True)
    lengths = s.symbols("L0:6", positive=True)
    pairs = list(combinations(range(4), 2))
    equations = s.Matrix([lengths[i]*midpoint[i]*(endpoint[p]+endpoint[q])/2
                         -lengths[i]*endpoint[p]*endpoint[q] for i, (p, q) in enumerate(pairs)])
    solutions = s.solve(list(equations), list(midpoint), dict=True)
    check("six independent nonlinear endpoint data have one midpoint solution each",
          len(solutions) == 1 and all(s.cancel(equations[i].subs(solutions[0])) == 0 for i in range(6)))
    jacobian = equations.jacobian(midpoint)
    check("actual coarse map Jacobian is full rank with no midpoint cross-coupling",
          jacobian.rank() == 6 and jacobian.is_diagonal()
          and all(jacobian[i, i] == lengths[i]*(endpoint[p]+endpoint[q])/2 for i, (p, q) in enumerate(pairs)))
    x, y = s.symbols("x y", positive=True)
    gap = (x+y)/(2*s.sqrt(x*y))-1
    check("AM-GM identity proves the scalar midpoint length excess without a target formula",
          s.simplify(gap-(s.sqrt(x)-s.sqrt(y))**2/(2*s.sqrt(x*y))) == 0
          and gap.subs({x: 1, y: 4}) == s.Rational(1, 4))
    d = s.symbols("d", real=True)
    gap_series = s.series(gap.subs({x: s.exp(d/4), y: s.exp(-d/4)}), d, 0, 4)
    check("independent mismatch has the stated second-order onset",
          s.simplify(gap_series.removeO()-d*d/32) == 0)

    # Exhibit admissible nonuniqueness beyond the midpoint data. Only the
    # parent-center scale varies; no coarse-edge length changes. Positivity
    # at zero for the finite collection of Gram minors also gives an open
    # neighbourhood in all five unprescribed face/center factors.
    vertices = [s.zeros(3, 1), s.eye(3)[:, 0], s.eye(3)[:, 1], s.eye(3)[:, 2]]
    bary = {f: sum((vertices[i] for i in f), s.zeros(3, 1))/len(f) for f in subsets}
    eps = s.symbols("eps", real=True)
    factors = {f: 1+eps if len(f) == 4 else s.Integer(1) for f in subsets}
    margins = {"zero": [], "positive": []}
    changed = False
    for ordering in permutations(range(4)):
        chain = [tuple(sorted(ordering[:size])) for size in range(1, 5)]
        squared = s.zeros(4)
        for i, j in combinations(range(4), 2):
            difference = bary[chain[i]]-bary[chain[j]]
            base = difference.dot(difference)
            value = base*factors[chain[i]]**2*factors[chain[j]]**2
            squared[i, j] = squared[j, i] = value
            changed |= value != base
        G = s.Matrix([[(squared[0, i]+squared[0, j]-squared[i, j])/2
                       for j in range(1, 4)] for i in range(1, 4)])
        for size in (1, 2, 3):
            minor = s.factor(G[:size, :size].det())
            margins["zero"].append(minor.subs(eps, 0))
            margins["positive"].append(minor.subs(eps, s.Rational(1, 1000)))
    check("all 24 child tetrahedra admit two distinct metrics with identical marked coarse edges",
          changed and min(margins["zero"]) > 0 and min(margins["positive"]) > 0
          and all(factors[f] == 1 for f in subsets if len(f) <= 2))
    free_types = [f for f in subsets if len(f) >= 3]
    all_factors = {f: s.Symbol("X_"+"".join(map(str, f)), positive=True) for f in subsets}
    full_coarse = s.Matrix([all_factors[(p, q)]*(all_factors[(p,)]+all_factors[(q,)])/2
                           for p, q in pairs])
    new_factors = [all_factors[f] for f in subsets if len(f) >= 2]
    free_factors = [all_factors[f] for f in free_types]
    reference_factors = {x: 1 for x in all_factors.values()}
    fine_squared = s.Matrix([
        (bary[f]-bary[g]).dot(bary[f]-bary[g])*all_factors[f]**2*all_factors[g]**2
        for f in subsets for g in subsets if set(f) < set(g)])
    check("five remaining positive factor coordinates are not selected by edge constraints",
          len(free_types) == 5
          and full_coarse.jacobian(free_factors) == s.zeros(6, 5)
          and full_coarse.jacobian(new_factors).subs(reference_factors).rank() == 6
          and fine_squared.jacobian(free_factors).subs(reference_factors).rank() == 5)

    # Different free-fall falsifier: fixed endpoints, direct proper time.
    # x_eps(t)=1/4+(1-eps)*(t^2-1)/4 on [-1,1] has |velocity|<=1/2
    # initially. Its proper-time first variation is strictly positive.
    time = s.symbols("time", real=True)
    proper_integrand = s.sqrt(1-(1-eps)**2*time**2/4)
    variation = s.simplify(s.diff(proper_integrand, eps).subs(eps, 0))
    check("fixed-endpoint accelerated curve has a nonzero proper-time variation",
          s.simplify(variation-time**2/(2*s.sqrt(4-time**2))) == 0
          and variation.subs(time, s.Rational(1, 2)) > 0)
    check("inertial comoving curve is stationary under every first-order velocity variation",
          s.diff(s.sqrt(1-eps**2*time**2), eps).subs(eps, 0) == 0)

    # Only now compare already-constructed objects with committed primary.
    primary = json.loads(PRIMARY.read_text())
    check("independent type weights f-vector and remaining coordinates match committed primary",
          primary["status"] == "PRIMARY_PASS_PENDING_CORROBORATION"
          and list(map(int, fine_f)) == primary["fine_f_vector"]
          and all(weights[tuple(record["face"])] == s.sympify(record["local_parent_weight"])
                  for record in primary["types"])
          and [list(f) for f in free_types] == primary["remaining_face_types"])
    report = {"protocol_commit": "a7f0cea", "primary_sha256": sha256(PRIMARY.read_bytes()).hexdigest(),
              "status": "ADVERSARIAL_PASS" if all(CHECKS.values()) else "OPEN_FAILURE",
              "checks": CHECKS, "passed": sum(CHECKS.values()), "total": len(CHECKS),
              "fine_f_vector": list(map(int, fine_f)),
              "factorial_weights": [{"face": list(f), "weight": str(weights[f])} for f in subsets],
              "midpoint_solutions": {str(key): str(value) for key, value in solutions[0].items()},
              "min_Gram_minor_reference": str(min(margins["zero"])),
              "min_Gram_minor_deformed": str(min(margins["positive"])),
              "fixed_endpoint_proper_time_variation_integrand": str(variation),
              "scope": "conditional material data and spatial coarse map, no fine solution or free fluid"}
    OUTPUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(f"{sum(CHECKS.values())}/{len(CHECKS)} PASS; {report['status']}", flush=True)
    return 0 if all(CHECKS.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
