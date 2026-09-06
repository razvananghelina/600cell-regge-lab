#!/usr/bin/env python3
"""Exact flat Regge Hessian, curvature, gauge, and Einstein-symbol control."""

from collections import defaultdict
from itertools import combinations, permutations
import json
from pathlib import Path
import sys

import sympy as s
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "gravity_flat_regge_wave_control.json"
EDGES = tuple(combinations(range(5), 2))
HINGES = tuple(combinations(range(5), 3))
METRIC_COMPONENTS = tuple((i, j) for i in range(4) for j in range(i, 4))
K_COMPONENTS = METRIC_COMPONENTS
BITS = {mask: tuple((mask >> i) & 1 for i in range(4)) for mask in range(16)}
checks = {}


def check(name, value):
    checks[name] = bool(value)
    print(f"{'PASS' if value else 'FAIL'}: {name}", flush=True)


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(matrix).rank()


def gram_from_lengths(values, vertices):
    lengths = {edge: value for edge, value in zip(EDGES, values)}
    def length(i, j):
        return 0 if i == j else lengths[tuple(sorted((i, j))) ]
    base = vertices[0]
    return s.Matrix([[(length(base, i)+length(base, j)-length(i, j))/2
                      for j in vertices[1:]] for i in vertices[1:]])


def local_geometry(values):
    G = gram_from_lengths(values, tuple(range(5)))
    inverse = G.inv()
    det = G.det()
    volume_factor = s.sqrt(abs(det))
    B = s.Matrix.hstack(-s.ones(4, 1), s.eye(4))
    C = B.T*inverse*B
    DG = [gram_from_lengths([s.Integer(i == j) for i in range(10)], tuple(range(5))) for j in range(10)]
    DC = [-B.T*inverse*dg*inverse*B for dg in DG]
    H = s.zeros(10)
    K = s.zeros(10)
    identities = []
    areas2 = []
    for hidx, hinge in enumerate(HINGES):
        a, b = [v for v in range(5) if v not in hinge]
        area2 = gram_from_lengths(values, hinge).det()/4
        areas2.append(area2)
        identities.append(s.factor(C[a, a]*C[b, b]-C[a, b]**2-4*area2/det) == 0)
        numerators = [s.factor(-dc[a, b]+C[a, b]*(dc[a, a]/C[a, a]+dc[b, b]/C[b, b])/2) for dc in DC]
        for col, numerator in enumerate(numerators):
            # For spacelike hinges K is the real boost derivative (-i*dtheta);
            # for timelike hinges it is the real rotation-angle derivative.
            K[hidx, col] = s.simplify(numerator*volume_factor/(2*s.sqrt(abs(area2))))
        edge_indices = [EDGES.index(e) for e in combinations(hinge, 2)]
        for row in edge_indices:
            qsum = sum(values[e] for e in edge_indices if e != row)-values[row]
            for col, numerator in enumerate(numerators):
                H[row, col] += qsum*numerator*volume_factor/(32*area2)
    leading = [G[:n, :n].det() for n in range(1, 5)]
    signs = [1]+[s.sign(x) for x in leading]
    signature = sum(signs[i] != signs[i+1] for i in range(4))
    return H, K, areas2, {
        "minor_identity": all(identities), "reciprocal": H == H.T,
        "nonzero_minors": all(x != 0 for x in leading+areas2+list(C.diagonal())),
        "negative_directions": signature,
    }


def clean_stencil(stencil):
    return {key: s.simplify(value) for key, value in stencil.items() if s.simplify(value) != 0}


def assemble(weights):
    H, K = defaultdict(lambda: s.S.Zero), defaultdict(lambda: s.S.Zero)
    cache, hinge_area2 = {}, {}
    for permutation in permutations(range(4)):
        chain = [0]
        for axis in permutation:
            chain.append(chain[-1] | (1 << axis))
        masks = [chain[j]^chain[i] for i, j in EDGES]
        anchors = [BITS[chain[i]] for i, j in EDGES]
        values = tuple(sum(weights[i]*BITS[mask][i] for i in range(4)) for mask in masks)
        if values not in cache:
            cache[values] = local_geometry(values)
        localH, localK, areas2, _ = cache[values]
        for i in range(10):
            for j in range(10):
                offset = tuple(anchors[j][a]-anchors[i][a] for a in range(4))
                H[masks[i], masks[j], offset] += localH[i, j]
        for hidx, (a, b, c) in enumerate(HINGES):
            htype = chain[b]^chain[a], chain[c]^chain[b]
            if htype in hinge_area2 and hinge_area2[htype] != areas2[hidx]:
                raise ValueError("Translation-equivalent hinge areas disagree")
            hinge_area2[htype] = areas2[hidx]
            for j in range(10):
                offset = tuple(anchors[j][axis]-BITS[chain[a]][axis] for axis in range(4))
                K[htype, masks[j], offset] += localK[hidx, j]
    return clean_stencil(H), clean_stencil(K), hinge_area2, cache


def gauge_product(stencil, weights):
    result = defaultdict(lambda: s.S.Zero)
    for (row, edge, offset), value in stencil.items():
        bit = BITS[edge]
        for mu in range(4):
            if not bit[mu]:
                continue
            coefficient = 2*weights[mu]*value
            shifted = tuple(offset[i]+bit[i] for i in range(4))
            result[row, mu, shifted] += coefficient
            result[row, mu, offset] -= coefficient
    return clean_stencil(result)


def evaluate(stencil, rows, phases):
    result = s.zeros(len(rows), 15)
    locations = {row: i for i, row in enumerate(rows)}
    phase_cache = {}
    for (row, col, offset), value in stencil.items():
        if offset not in phase_cache:
            phase_cache[offset] = s.expand(s.prod(phases[i]**offset[i] for i in range(4)))
        result[locations[row], col-1] += value*phase_cache[offset]
    return result.applyfunc(s.simplify)


def metric_basis():
    bases = []
    for i, j in METRIC_COMPONENTS:
        basis = s.zeros(4)
        basis[i, j] = basis[j, i] = 1
        bases.append(basis)
    return bases


def metric_coefficients(H, steps):
    P = {}
    for mask in range(1, 16):
        edge = [steps[i]*BITS[mask][i] for i in range(4)]
        P[mask] = {index: edge[i]*edge[j]*(1 if i == j else 2)
                   for index, (i, j) in enumerate(METRIC_COMPONENTS) if edge[i]*edge[j] != 0}
    constant = s.zeros(10)
    linear = [s.zeros(10) for _ in range(4)]
    quadratic = [s.zeros(10) for _ in K_COMPONENTS]
    for (row, col, offset), value in H.items():
        bi, bj = BITS[row], BITS[col]
        D = [offset[i]+s.Rational(bj[i]-bi[i], 2) for i in range(4)]
        terms2 = [-(D[i]*D[j])/(2 if i == j else 1)
                  -s.Rational((bi[i]*bi[j]+bj[i]*bj[j])*(1 if i == j else 2), 24)
                  for i, j in K_COMPONENTS]
        for a, pa in P[row].items():
            for b, pb in P[col].items():
                coefficient = value*pa*pb
                constant[a, b] += coefficient
                for mu in range(4):
                    linear[mu][a, b] += coefficient*s.I*D[mu]
                for i, term in enumerate(terms2):
                    quadratic[i][a, b] += coefficient*term
    return constant, linear, quadratic


def einstein_symbol(eta, steps):
    k = s.symbols("k0:4", real=True)
    p = s.Matrix([k[i]/steps[i] for i in range(4)])
    raised = eta*p
    p2 = (p.T*raised)[0]
    volume = s.prod(steps)
    bases = metric_basis()
    out = s.zeros(10)
    for col, h in enumerate(bases):
        trace = s.trace(eta*h)
        hp = h*raised
        G = (p2*h+(p*p.T)*trace-p*hp.T-hp*p.T
             -eta*(p2*trace-(raised.T*h*raised)[0]))/2
        Gup = eta*G*eta
        for row, test in enumerate(bases):
            out[row, col] = s.expand(-volume*s.trace(test.T*Gup)/2)
    coefficients = []
    for i, j in K_COMPONENTS:
        monomial = tuple(int(a == i)+int(a == j) for a in range(4))
        coefficients.append(out.applyfunc(lambda x: s.Poly(x, *k).coeff_monomial(monomial)))
    return k, out, coefficients


def linear_riemann(h, p):
    return s.Matrix([(-p[mu]*p[b]*h[a, nu]-p[nu]*p[a]*h[b, mu]
                      +p[nu]*p[b]*h[a, mu]+p[mu]*p[a]*h[b, nu])/2
                     for a in range(4) for b in range(4) for mu in range(4) for nu in range(4)])


def serialize_stencil(stencil):
    return [[list(row) if isinstance(row, tuple) else row, col, list(offset), str(value)]
            for (row, col, offset), value in sorted(stencil.items())]


models = {}
phases = tuple(s.Rational(a, c)+s.I*s.Rational(b, c)
               for a, b, c in ((3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25)))
for name, weights, steps in (
    ("euclidean", (s.Integer(1),)*4, (s.Integer(1),)*4),
    ("lorentzian", (s.Rational(-1, 4), s.Integer(1), s.Integer(1), s.Integer(1)),
     (s.Rational(1, 2), s.Integer(1), s.Integer(1), s.Integer(1))),
):
    print(f"Building exact {name} translation stencil", flush=True)
    H, K, areas, cache = assemble(weights)
    stats = [item[3] for item in cache.values()]
    check(f"{name}: complete local geometric identities and signatures", all(
        row["minor_identity"] and row["nonzero_minors"] and row["reciprocal"]
        and row["negative_directions"] == (name == "lorentzian") for row in stats
    ))
    check(f"{name}: all 15 edge and 50 hinge translation types retained", (
        len(areas) == 50 and set(i for h, i, o in K) == set(range(1, 16))
    ))
    check(f"{name}: exact global reciprocity", all(H.get((j, i, tuple(-x for x in offset)), 0) == value
          for (i, j, offset), value in H.items()))
    HY, KY = gauge_product(H, weights), gauge_product(K, weights)
    check(f"{name}: exact H times all four displacement stencils is zero", not HY)
    check(f"{name}: exact curvature times displacement stencils is zero", not KY)
    check(f"{name}: hyperbody Hessian null has nonzero curvature response", (
        not any(i == 15 or j == 15 for i, j, o in H)
        and any(j == 15 for i, j, o in K)
    ))
    numericH = evaluate(H, list(range(1, 16)), phases)
    # Positive, geometry-fixed row normalization removes radicals without
    # changing any curvature kernel or rank.
    normalizedK = {key: s.simplify(value*s.sqrt(abs(areas[key[0]]))) for key, value in K.items()}
    numericK = evaluate(normalizedK, sorted(areas), phases)
    Y = s.Matrix([[2*weights[mu]*BITS[b][mu]*(s.prod(phases[i]**BITS[b][i] for i in range(4))-1)
                   for mu in range(4)] for b in range(1, 16)]).applyfunc(s.simplify)
    ranks = {"gauge": exact_rank(Y), "Hessian": exact_rank(numericH), "curvature": exact_rank(numericK)}
    check(f"{name}: exact generic ranks distinguish gauge and accidental null", ranks == {"gauge": 4, "Hessian": 10, "curvature": 11})
    const, linear, quadratic = metric_coefficients(H, steps)
    metric = s.diag(*[s.sign(w) for w in weights])
    k, target, expected = einstein_symbol(metric, steps)
    check(f"{name}: metric pullback has no constant or linear term", const == s.zeros(10) and all(x == s.zeros(10) for x in linear))
    differences = [a-b for a, b in zip(quadratic, expected)]
    check(f"{name}: all ten quadratic coefficient matrices equal Einstein normalization", all(x == s.zeros(10) for x in differences))
    models[name] = {"weights": list(map(str, weights)), "steps": list(map(str, steps)),
                    "local_patterns": len(cache), "hinge_types": len(areas), "ranks": ranks,
                    "H_stencil": serialize_stencil(H), "K_stencil": serialize_stencil(K),
                    "metric_quadratic_coefficients": [[list(pair), [[str(x) for x in row] for row in matrix.tolist()]]
                                                       for pair, matrix in zip(K_COMPONENTS, quadratic)],
                    "Einstein_difference_nonzero_entries": sum(sum(x != 0 for x in m) for m in differences)}
    if name == "lorentzian":
        # All components retained in the leading continuum control.
        records = []
        for pname, momentum, rank in (("timelike", (1, 0, 0, 0), 6), ("spacelike", (0, 1, 0, 0), 6),
                                      ("null", (1, 1, 0, 0), 4), ("zero", (0, 0, 0, 0), 0)):
            p = s.Matrix(momentum)
            substitutions = {k[i]: steps[i]*p[i] for i in range(4)}
            wave_matrix = sum((quadratic[n]*s.prod(substitutions[k[i]] for i in pair)
                               for n, pair in enumerate(K_COMPONENTS)), s.zeros(10))
            gauge_tensors = [p*s.eye(4)[:, i].T+s.eye(4)[:, i]*p.T for i in range(4)]
            field_gauge = s.Matrix([[h[i, j] for h in gauge_tensors] for i, j in METRIC_COMPONENTS])
            actual_rank = exact_rank(wave_matrix)
            check(f"leading {pname}: full rank and coordinate-displacement kernel", (
                actual_rank == rank and wave_matrix*field_gauge == s.zeros(10, 4)
                and all(linear_riemann(h, p) == s.zeros(256, 1) for h in gauge_tensors)
            ))
            records.append({"covector": list(momentum), "rank": actual_rank, "gauge_rank": exact_rank(field_gauge)})
            if pname == "null":
                plus, cross = s.zeros(4), s.zeros(4)
                plus[2, 2], plus[3, 3] = 1, -1
                cross[2, 3] = cross[3, 2] = 1
                polarizations = s.Matrix([[plus[i, j], cross[i, j]] for i, j in METRIC_COMPONENTS])
                curvature = s.Matrix.hstack(linear_riemann(plus, p), linear_riemann(cross, p))
                check("leading null: two tensor polarizations are independent modulo gauge", (
                    wave_matrix*polarizations == s.zeros(10, 2)
                    and exact_rank(field_gauge.row_join(polarizations)) == 6 and exact_rank(curvature) == 2
                ))
                check("a mass term and a curvature-carrying gauge impostor are rejected", (
                    (wave_matrix+s.eye(10))*polarizations != s.zeros(10, 2)
                    and exact_rank(field_gauge.row_join(polarizations[:, :1])) == 5
                ))
        models[name]["leading_momentum_controls"] = records

result = {"outcome": "FLAT_REGGE_PRIMARY_CALIBRATION_PASSED" if all(checks.values()) else "OPEN",
          "passed": sum(checks.values()), "total": len(checks), "checks": checks, "models": models,
          "metric_components": [list(pair) for pair in METRIC_COMPONENTS],
          "finite_frequency_dispersion_computed": False,
          "physical_600cell_waves_derived": False,
          "acceptance": "PENDING_MECHANICALLY_DIFFERENT_CORROBORATION"}
OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
print(f"Result: {result['passed']}/{result['total']} -- {result['outcome']}")
sys.exit(0 if all(checks.values()) else 1)
