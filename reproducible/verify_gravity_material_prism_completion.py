#!/usr/bin/env python3
"""Exact restricted material action and its missing regular facet equations."""

from itertools import combinations
import json
from math import factorial
from pathlib import Path
import traceback

import sympy as s

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "gravity_material_prism_completion.json"
CHECKS = {}
RECORD = {"protocol_commit": "79a67cc", "orders": [], "controls": []}
ETA = s.diag(1, 1, 1, -1)
TIME = s.Matrix([0, 0, 0, 1])
R = s.Rational
SPACE = [s.zeros(3, 1)] + [s.eye(3)[:, i] for i in range(3)]


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate check")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def zero(v):
    return all(s.simplify(x) == 0 for x in v)


def coord(vertex):
    i, layer = vertex
    return SPACE[i].col_join(s.Matrix([layer]))


def prism(order):
    return [tuple([(i, 0) for i in order[:j+1]] + [(i, 1) for i in order[j:]])
            for j in range(4)]


def frame(points):
    return s.Matrix.hstack(*(p-points[0] for p in points[1:]))


def signed_symbol(a, b):
    i, t = a
    j, u = b
    if a == b:
        return s.Integer(0)
    if i == j:
        return -s.Symbol(f"rho{i}", positive=True)
    i, j = sorted((i, j))
    kind = ("old" if t == 0 else "new") if t == u else "cross"
    return s.Symbol(f"{kind}{i}{j}", real=True)


def symbolic_metric(vertices):
    q = lambda i, j: signed_symbol(vertices[i], vertices[j])
    gram = s.Matrix(4, 4, lambda i, j: (q(0, i+1)+q(0, j+1)-q(i+1, j+1))/2)
    inv = frame(list(map(coord, vertices))).inv()
    return inv.T*gram*inv


def integral(poly, variables):
    result = 0
    for powers, coefficient in s.Poly(s.expand(poly), *variables).terms():
        weight = R(1, factorial(3+sum(powers)))
        for power in powers:
            weight *= factorial(power)
        result += coefficient*weight
    return s.factor(result)


def physical(vertex, dilation):
    i, layer = vertex
    return ((1+layer*(dilation-1))*SPACE[i]).col_join(s.Matrix([R(layer, 10)]))


def flat_geometry(vertices, dilation):
    reference = list(map(coord, vertices))
    target = [physical(v, dilation) for v in vertices]
    jac = frame(target)*frame(reference).inv()
    offset = target[0]-jac*reference[0]
    return jac.T*ETA*jac, jac, offset


def encoded(matrix):
    return [[str(s.simplify(v)) for v in matrix.row(i)] for i in range(matrix.rows)]


def main():
    x = s.symbols("x1:4", nonnegative=True)
    lam = (1-sum(x),)+x
    coeff = s.symbols("a0:4", positive=True)
    mass = s.Symbol("M", positive=True)
    density = 24*mass*sum(a*b for a, b in zip(coeff, lam))/sum(coeff)
    weights = [integral(density*b, x) for b in lam]
    expected = [mass*(sum(coeff)+a)/(5*sum(coeff)) for a in coeff]
    check("exact affine material weights and total mass", zero(s.Matrix(weights)-s.Matrix(expected)) and s.simplify(sum(weights)-mass) == 0)
    check("uniform density gives M/4 without changing the supplied mass", all(s.simplify(w.subs(dict.fromkeys(coeff, 1))-mass/4) == 0 for w in weights))
    check("forcing uniform weights on unequal material is rejected", any(s.simplify(w.subs(dict(zip(coeff, (1, 2, 3, 4))))-mass/4) != 0 for w in weights))
    RECORD["affine_material_weights"] = list(map(str, weights))
    for order in ((0, 1, 2, 3), (3, 2, 1, 0)):
        tag = "".join(map(str, order))
        cells = prism(order)
        metrics = [symbolic_metric(c) for c in cells]
        check(f"{tag}: unrestricted edge metric has g_ss=-rho_pivot",
              all(s.simplify(g[3, 3]+s.Symbol(f"rho{order[j]}", positive=True)) == 0 for j, g in enumerate(metrics)))
        symbols = set().union(*(g.free_symbols for g in metrics))
        check(f"{tag}: all 22 independent signed edge coordinates are retained", len(symbols) == 22)
        theta = s.Symbol("theta", nonnegative=True)
        intervals, reconstruction = [], []
        for j, cell in enumerate(cells):
            pivot = order[j]
            left = sum(lam[i] for i in order[j+1:])
            right = left+lam[pivot]
            bary = [lam[i]*(1-theta if t == 0 else theta) if i == pivot else lam[i] for i, t in cell]
            point = sum((b*coord(v) for b, v in zip(bary, cell)), s.zeros(4, 1))
            target = s.Matrix([*x, left+theta*lam[pivot]])
            reconstruction.append(zero(point-target) and s.simplify(sum(bary)-1) == 0)
            intervals.append((left, right))
        check(f"{tag}: every symbolic material fibre has pivot duration lambda_i", all(reconstruction) and all(s.simplify(b-a-lam[order[j]]) == 0 for j, (a,b) in enumerate(intervals)))
        integrated = -sum(integral(density*(b-a), x)*s.sqrt(s.Symbol(f"rho{order[j]}", positive=True)) for j,(a,b) in enumerate(intervals))
        old = -sum(w*s.sqrt(s.Symbol(f"rho{i}", positive=True)) for i,w in enumerate(weights))
        check(f"{tag}: material path action equals old source for unrestricted geometry", s.simplify(integrated-old) == 0)
        check(f"{tag}: all 22 fixed-flow geometry derivatives agree", all(s.simplify(s.diff(integrated-old,q)) == 0 for q in symbols))
        RECORD["orders"].append({"order": list(order), "g_ss": [str(g[3,3]) for g in metrics],
                                 "reference_intervals": [[str(a),str(b)] for a,b in intervals],
                                 "restricted_action_divided_by_8pi": str(s.factor(integrated))})
        for dilation in (s.Integer(1), R(101, 100)):
            label = f"{tag}/{dilation}"
            data = [flat_geometry(c, dilation) for c in cells]
            check(f"{label}: all four flat metrics nondegenerate and reference paths future timelike",
                  all(j.det() != 0 and g[3,3] < 0 and (j*TIME)[3] > 0 for g,j,_ in data))
            jumps, derivative_errors, facet_determinants, junctions = [], [], [], []
            for later in range(2, -1, -1):
                earlier = later+1
                common = sorted(set(cells[earlier]) & set(cells[later]))
                reference = [coord(v) for v in common]
                tangent = frame(reference)
                g0, g1 = data[earlier][0], data[later][0]
                induced = tangent.T*g0*tangent
                facet_determinants.append(s.factor(induced.det()))
                check(f"{label}/facet{later}: common metric and nonnull crossing facet",
                      zero(induced-tangent.T*g1*tangent) and induced.det() != 0)
                jump = s.simplify(tangent.T*(g0*TIME/s.sqrt(-g0[3,3])-g1*TIME/s.sqrt(-g1[3,3])))
                jumps.append(jump)
                crossing_time = R(3-later, 4)
                point = s.Matrix([R(1,4)]*3+[crossing_time])
                check(f"{label}/facet{later}: crossing lies strictly inside the shared facet",
                      zero(point-sum(reference,s.zeros(4,1))/4))
                variations = s.symbols("z0:3", real=True)
                y = point+tangent*s.Matrix(variations)
                before, after = point-TIME/8, point+TIME/8
                a, b = y-before, after-y
                action = -s.sqrt(-(a.T*g0*a)[0])-s.sqrt(-(b.T*g1*b)[0])
                derivative = s.Matrix([s.diff(action,z).subs(dict.fromkeys(variations,0)) for z in variations])
                derivative_errors.append(zero(derivative-jump))
                junctions.append({"reference_time": str(crossing_time),"tangent_jump": encoded(jump)})
            check(f"{label}: direct path variation equals all tangential momentum jumps", all(derivative_errors))
            moving = dilation != 1
            check(f"{label}: frozen regular-matter stationarity classifier", all(not zero(j) for j in jumps) if moving else all(zero(j) for j in jumps))
            proper = sum(s.sqrt(-g[3,3])/4 for g,_,_ in data)
            bottom = s.Matrix([R(1,4)]*3+[0])
            top = s.Matrix([dilation/4]*3+[R(1,10)])
            displacement = top-bottom
            straight = s.sqrt(-(displacement.T*ETA*displacement)[0])
            gap = s.simplify(straight-proper)
            check(f"{label}: proper-time comparison is strict only in the moving control", s.ask(s.Q.positive(gap)) is True if moving else gap == 0)
            RECORD["controls"].append({"order":list(order),"dilation":str(dilation),
                                        "facet_determinants":list(map(str,facet_determinants)),
                                        "junctions":junctions,
                                        "reference_fibre_proper_time":str(s.simplify(proper)),
                                        "straight_endpoint_proper_time":str(straight),
                                        "proper_time_gain":str(gap),"reference_flow_stationary":not moving})
    RECORD["scope"] = "Exact restricted material action and regular facet equations; explicit flat controls, not a coupled Regge-fluid solution, unique completion or new physics."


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
