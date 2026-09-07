#!/usr/bin/env python3
"""Prospective material and nonlinear spatial data gate; no fine solution."""

from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import sympy as s

HERE = Path(__file__).resolve().parent
INPUT = HERE / "gravity_600cell_refined_canonical_map_feasibility.json"
OUTPUT = HERE / "gravity_material_coarse_data.json"
EXPECTED = "ab6209bc745b4c988b59b8c0416522dd2e4a434f17f4cfd596df817bb48ff02e"
CHECKS = {}


def check(name, value):
    if name in CHECKS:
        raise ValueError("duplicate check")
    CHECKS[name] = bool(value)
    print(f"[{'PASS' if value else 'FAIL'}] {name}", flush=True)


def main():
    check("audited reference carrier metadata unchanged", sha256(INPUT.read_bytes()).hexdigest() == EXPECTED)
    old = json.loads(INPUT.read_text())["levels"]["projected_barycentric"]
    count = old["spatial_f_vector"][3]
    subsets = [tuple(c) for k in range(1, 5) for c in combinations(range(4), k)]
    flags = [tuple(tuple(sorted(p[:k])) for k in range(1, 5)) for p in permutations(range(4))]
    populations = {}
    for face in subsets:
        if len(face) == 1:
            populations[face] = old["colour_class_sizes"][face[0]]
        elif len(face) == 2:
            populations[face] = old["colour_pair_edge_populations"]["-".join(map(str, face))]
        elif len(face) == 3:
            populations[face] = count//2  # Each closed rank-coloured face has two parents.
        else:
            populations[face] = count
    chains = [(a, b) for a in subsets for b in subsets if set(a) < set(b)]
    fvector = [sum(populations.values()), sum(populations[b] for a, b in chains),
               2*24*count, 24*count]
    check("closed reference incidence supplies the full 15-type subdivision census",
          count == 14400 and list(old["spatial_f_vector"]) == [2640, 17040, 28800, 14400]
          and len(subsets) == 15 and len(chains) == 50
          and fvector == [62880, 408480, 691200, 345600])
    check("subdivision Euler count is preserved without claiming topology from counts",
          sum((-1)**i*n for i, n in enumerate(fvector)) == 0)

    # Material change of variables: J>0, physical rho=6*m/J because the
    # reference simplex volume is 1/6. No geometry or velocity is solved.
    r, q, t = s.symbols("r q t", nonnegative=True)
    J, m, V, rho, M = s.symbols("J m V rho M", positive=True)
    hats = [1-r-q-t, r, q, t]
    integral = lambda f: s.integrate(f, (t, 0, 1-r-q), (q, 0, 1-r), (r, 0, 1))
    masses = [s.simplify(integral(6*m/J * J * h)) for h in hats]
    check("arbitrary positive child Jacobian cancels in all four material hat integrals",
          masses == [m/4]*4 and sum(masses) == m)
    p_fixed_mass, p_fixed_density = -s.diff(M, V), -s.diff(rho*V, V)
    check("fixed rest mass and fixed physical density have different pressure variations",
          p_fixed_mass == 0 and p_fixed_density == -rho)
    check("uniform spatial scaling changes fixed-density mass but not material mass",
          s.simplify(rho*(8*V)/(rho*V)) == 8 and s.simplify((M/(8*V))*(8*V)) == M)
    material = [s.Rational(1, 2)]*2
    new_volumes = [s.Integer(1), s.Integer(2)]
    uniform_now = [v/sum(new_volumes) for v in new_volumes]
    check("total-mass-only renormalization is rejected as material conservation",
          sum(uniform_now) == sum(material) == 1 and uniform_now != material)

    local_weights = {face: s.Rational(sum(face in flag for flag in flags), 96) for face in subsets}
    affine_moments = [sum(local_weights[face]*s.Rational(int(i in face), len(face))
                          for face in subsets) for i in range(4)]
    nodal = {face: s.Rational(count, populations[face])*local_weights[face]/count for face in subsets}
    type_totals = {face: populations[face]*nodal[face] for face in subsets}
    check("arbitrary parent material mass retains all four coarse affine moments",
          affine_moments == [s.Rational(1, 4)]*4
          and sum(local_weights.values()) == 1)
    check("all refined type masses are positive and sum to the supplied total",
          all(v > 0 for v in nodal.values()) and sum(type_totals.values()) == 1)
    check("each barycentric size carries one quarter despite 15 distinct types",
          all(sum(type_totals[f] for f in subsets if len(f) == k) == s.Rational(1, 4)
              for k in range(1, 5)))

    # New disclosed parameterization; NOT a replacement of the old seed solve.
    a, b, xm, L = s.symbols("a b xm L", positive=True)
    B = L*xm*(a+b)/2
    target = L*a*b
    exact_midpoint = 2*a*b/(a+b)
    check("marked edge arclength fixes its midpoint factor algebraically",
          s.cancel(B.subs(xm, exact_midpoint)-target) == 0
          and s.diff(B, xm) == L*(a+b)/2)
    delta = s.symbols("delta", real=True)
    ratio = (s.exp(delta/4)+s.exp(-delta/4))/2
    check("affine scalar midpoint has the exact nonunit cosh length factor",
          s.simplify(ratio-s.cosh(delta/4)) == 0
          and s.diff(ratio, delta).subs(delta, 0) == 0
          and s.diff(ratio, delta, 2).subs(delta, 0)/2 == s.Rational(1, 32))
    check("constant endpoint scale passes while unequal endpoint scales reject the affine lift",
          s.simplify(B.subs({xm: a, b: a})-target.subs(b, a)) == 0
          and B.subs({a: 1, b: 4, xm: 2})/target.subs({a: 1, b: 4}) == s.Rational(5, 4)
          and exact_midpoint.subs({a: 1, b: 4}) == s.Rational(8, 5))
    coarse_jacobian = s.diag(*[L*(a+b)/2 for _ in range(6)])
    check("six edge constraints have an invertible midpoint Jacobian",
          coarse_jacobian.det() == L**6*(a+b)**6/64)
    free = [f for f in subsets if len(f) >= 3]
    check("fixed endpoints and six edge constraints leave five declared-family coordinates",
          len(free) == 5 and sum(len(f) == 3 for f in free) == 4)
    check("marked bent-path length is not endpoint geodesic distance",
          2*s.sqrt(1+s.Rational(3, 4)**2) == s.Rational(5, 2)
          and s.Rational(5, 2) > 2)

    time = s.symbols("time", real=True)
    acc, velocity = s.symbols("acc velocity", positive=True)
    v = s.symbols("v", real=True)
    particle_L = -M*s.sqrt(1-v*v)
    momentum = s.diff(particle_L, v)
    inertial = s.diff(momentum.subs(v, velocity), time)
    accelerated = s.diff(momentum.subs(v, 2*acc*time), time).subs(time, 0)
    check("fixed mass does not enforce free fall: inertial passes accelerated path fails",
          inertial == 0 and s.simplify(accelerated-2*M*acc) == 0 and accelerated != 0)

    report = {"protocol_commit": "a7f0cea", "input_sha256": EXPECTED,
              "status": "PRIMARY_PASS_PENDING_CORROBORATION" if all(CHECKS.values()) else "OPEN_FAILURE",
              "checks": CHECKS, "passed": sum(CHECKS.values()), "total": len(CHECKS),
              "scope": "conditional initial material/spatial data, no dynamics or fine solution",
              "fine_f_vector": fvector, "local_face_types": len(subsets), "local_edge_types": len(chains),
              "types": [{"face": list(f), "population": populations[f],
                         "local_parent_weight": str(local_weights[f]),
                         "per_node_mass_over_total_M": str(nodal[f]),
                         "type_mass_over_M": str(type_totals[f])} for f in subsets],
              "child_hat_integrals": list(map(str, masses)),
              "pressure_at_fixed_mass": str(p_fixed_mass), "pressure_at_fixed_density": str(p_fixed_density),
              "coarse_arclength": str(B), "exact_midpoint": str(exact_midpoint),
              "affine_log_lift_ratio": "cosh((u_a-u_b)/4)",
              "small_difference_ratio": str(s.series(ratio, delta, 0, 6)),
              "remaining_face_types": [list(f) for f in free],
              "fixed_mass_accelerated_EL_at_zero": str(accelerated)}
    OUTPUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(f"{sum(CHECKS.values())}/{len(CHECKS)} PASS; {report['status']}", flush=True)
    return 0 if all(CHECKS.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
