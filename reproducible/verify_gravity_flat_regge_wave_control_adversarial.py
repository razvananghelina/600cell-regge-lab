#!/usr/bin/env python3
"""Finite-star volume/log-angle reconstruction, independent of exact normals."""

import ast
from collections import defaultdict
import hashlib
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as s

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "verify_gravity_600cell_dust_full_anisotropic_legendre_rank.py"
SOURCE_SHA = "834b97c85e386def853b6308e65e831c52d62d7cbcc4b23118602120d6c676e5"
PRIMARY = HERE / "gravity_flat_regge_wave_control.json"
PRIMARY_SHA = "b8f9e42e581c69a1b2fc99c9a65e7960ab543670af689ec084e8fc3285744d2d"
OUTPUT = HERE / "gravity_flat_regge_wave_control_adversarial.json"
LOCAL_EDGES = tuple(combinations(range(5), 2))
LOCAL_HINGES = tuple(combinations(range(5), 3))
LOCAL_HINGE_INDEX = {h: i for i, h in enumerate(LOCAL_HINGES)}
COMPONENTS = tuple((i, j) for i in range(4) for j in range(i, 4))
ZERO = (0, 0, 0, 0)
I = mp.mpc(0, 1)
checks = {}


def check(name, value):
    checks[name] = bool(value)
    print(f"{'PASS' if value else 'FAIL'}: {name}", flush=True)


check("old angle source is the frozen audited implementation", hashlib.sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_SHA)
wanted = {"log_minus", "signed_volume_square", "angle_record", "area_data"}
nodes = [n for n in ast.parse(SOURCE.read_text()).body if isinstance(n, ast.FunctionDef) and n.name in wanted]
check("only four geometry functions are loaded without upstream execution", {n.name for n in nodes} == wanted)
exec(compile(ast.Module(body=nodes, type_ignores=[]), str(SOURCE), "exec"), globals())


def mask(vector):
    if not all(v in (0, 1) for v in vector):
        raise ValueError("Not a positive unit-cube direction")
    return sum(v*(1 << i) for i, v in enumerate(vector))


def edge_record(a, b):
    a, b = sorted((a, b))
    return a, mask(tuple(b[i]-a[i] for i in range(4)))


def area_square(q):
    a, b, c = q
    return (2*(a*b+a*c+b*c)-a*a-b*b-c*c)/16


def build_star(weights, step):
    cache = {}
    H = defaultdict(lambda: mp.mpc(0))
    K = defaultdict(lambda: mp.mpc(0))
    deficits = defaultdict(lambda: 2*mp.pi)
    signatures = []
    for origin in product((-1, 0), repeat=4):
        for order in permutations(range(4)):
            vertices = [origin]
            for axis in order:
                vertex = list(vertices[-1])
                vertex[axis] += 1
                vertices.append(tuple(vertex))
            vertices.reverse()
            global_edges = [edge_record(vertices[a], vertices[b]) for a, b in LOCAL_EDGES]
            values = tuple(sum(weights[i]*(vertices[a][i]-vertices[b][i])**2 for i in range(4)) for a, b in LOCAL_EDGES)
            if values not in cache:
                angles, branch = angle_record(values)
                signatures.append(branch["negative_directions"])
                derivative = mp.matrix(10)
                for col in range(10):
                    plus, minus = list(values), list(values)
                    plus[col] *= mp.exp(step)
                    minus[col] *= mp.exp(-step)
                    aa, ba = angle_record(plus)
                    ab, bb = angle_record(minus)
                    signatures.extend((ba["negative_directions"], bb["negative_directions"]))
                    for row in range(10):
                        derivative[row, col] = (aa[row]-ab[row])/(2*step*values[col])
                area_records = []
                for hinge in LOCAL_HINGES:
                    indices = [LOCAL_EDGES.index(e) for e in combinations(hinge, 2)]
                    q = [values[i] for i in indices]
                    area, log_gradient, _ = area_data(q)
                    gradient = [g/v for g, v in zip(log_gradient, q)]
                    area_records.append((indices, gradient, area_square(q)))
                cache[values] = angles, derivative, area_records
            angles, derivative, areas = cache[values]
            prefactor = -I if weights[0] < 0 else mp.mpf(1)
            for hi, hinge in enumerate(LOCAL_HINGES):
                indices, gradient, area2 = areas[hi]
                points = sorted(vertices[i] for i in hinge)
                if points[0] == ZERO:
                    middle = mask(points[1])
                    end = mask(points[2])
                    row = middle, middle ^ end
                    deficits[row] += angles[hi]
                    curvature_factor = -I if weights[0] < 0 and area2 > 0 else mp.mpf(1)
                    for col, (anchor, direction) in enumerate(global_edges):
                        K[row, direction, anchor] += curvature_factor*derivative[hi, col]
                for local_edge, ag in zip(indices, gradient):
                    anchor, row = global_edges[local_edge]
                    if anchor != ZERO:
                        continue
                    for col, (offset, direction) in enumerate(global_edges):
                        H[row, direction, offset] += prefactor*ag*derivative[hi, col]
    return H, K, deficits, signatures, len(cache)


def frobenius(matrix):
    return mp.sqrt(sum(abs(x)**2 for x in matrix))


def symbol(stencil, rows, k):
    result = mp.matrix(len(rows), 15)
    location = {v: i for i, v in enumerate(rows)}
    phase = {}
    for (row, col, offset), value in stencil.items():
        if offset not in phase:
            phase[offset] = mp.exp(I*sum(k[i]*offset[i] for i in range(4)))
        result[location[row], col-1] += value*phase[offset]
    return result


def metric_pullback(stencil, steps, epsilon):
    k = [epsilon*n for n in (1, 2, 3, 4)]
    H = symbol(stencil, list(range(1, 16)), k)
    P = mp.matrix(15, 10)
    for b in range(1, 16):
        bits = [(b >> i) & 1 for i in range(4)]
        phase = sum(k[i]*bits[i] for i in range(4))/2
        factor = mp.exp(I*phase)*(mp.sin(phase)/phase if phase else 1)
        for col, (i, j) in enumerate(COMPONENTS):
            P[b-1, col] = steps[i]*steps[j]*bits[i]*bits[j]*(1 if i == j else 2)*factor
    return P.H*H*P


def expected_einstein(steps, signature):
    # Independent target construction: contract the full Riemann tensor.
    p = [mp.mpf(i+1)/steps[i] for i in range(4)]
    volume = mp.fprod(steps)
    result = mp.matrix(10)
    for col, (a, b) in enumerate(COMPONENTS):
        h = mp.matrix(4)
        h[a, b] = h[b, a] = 1
        def riemann(r, t, mu, nu):
            return (-p[mu]*p[t]*h[r, nu]-p[nu]*p[r]*h[t, mu]
                    +p[nu]*p[t]*h[r, mu]+p[mu]*p[r]*h[t, nu])/2
        ricci = mp.matrix([[sum(signature[r]*riemann(r, i, r, j) for r in range(4)) for j in range(4)] for i in range(4)])
        scalar = sum(signature[i]*ricci[i, i] for i in range(4))
        einstein = ricci-mp.diag(signature)*scalar/2
        for row, (i, j) in enumerate(COMPONENTS):
            result[row, col] = -volume*signature[i]*signature[j]*einstein[i, j]*(1 if i == j else 2)/2
    return result


independent = []
for digits, delta, tolerance in ((90, "1e-18", "1e-32"), (130, "1e-22", "1e-40")):
    mp.mp.dps = digits
    for name in ("euclidean", "lorentzian"):
        weights = [mp.mpf(1)]*4
        steps = [mp.mpf(1)]*4
        signature = [1]*4
        if name == "lorentzian":
            weights[0], steps[0], signature[0] = -mp.mpf(1)/4, mp.mpf(1)/2, -1
        print(f"Independent {name} finite star at {digits} digits", flush=True)
        H, K, deficits, signatures, patterns = build_star(weights, mp.mpf(delta))
        background_error = max(abs(v) for v in deficits.values())
        check(f"{name}/{digits}: complete background flatness and causal branch", (
            len(deficits) == 50 and background_error < mp.mpf("1e-70")
            and all(n == (name == "lorentzian") for n in signatures)
        ))
        k = [mp.arg(mp.mpc(a, b)) for a, b in ((3, 4), (5, 12), (8, 15), (7, 24))]
        hmat, kmat = symbol(H, list(range(1, 16)), k), symbol(K, sorted(deficits), k)
        Y = mp.matrix([[2*weights[mu]*((b >> mu) & 1)*(mp.exp(I*sum(k[i]*((b >> i) & 1) for i in range(4)))-1)
                        for mu in range(4)] for b in range(1, 16)])
        gauge_error = max(frobenius(hmat*Y), frobenius(kmat*Y))
        allowance = (len(H)+len(K))*10*mp.mpf(tolerance)
        check(f"{name}/{digits}: numerical stars distinguish gauge and accidental null", (
            gauge_error < allowance and max(abs(hmat[i, 14]) for i in range(15)) < allowance
            and max(abs(kmat[i, 14]) for i in range(50)) > 1
        ))
        target = expected_einstein(steps, signature)
        Q0 = metric_pullback(H, steps, mp.mpf(0))
        normalization = []
        for epsilon_text in ("1e-8", "1e-12"):
            epsilon = mp.mpf(epsilon_text)
            pulled = (metric_pullback(H, steps, epsilon)+metric_pullback(H, steps, -epsilon)-2*Q0)/(2*epsilon*epsilon)
            error = frobenius(pulled-target)/(1+frobenius(target))
            limit = 100*epsilon*epsilon+mp.mpf("1e-30")
            check(f"{name}/{digits}/epsilon={epsilon_text}: full independent Einstein normalization", error < limit)
            normalization.append({"epsilon": epsilon_text, "relative_error": mp.nstr(error, 25), "allowance": mp.nstr(limit, 25)})
        check(f"{name}/{digits}: wrong action sign and added mass are rejected", (
            frobenius(-pulled-target)/(1+frobenius(target)) > mp.mpf("0.1")
            and frobenius(pulled+mp.eye(10)-target)/(1+frobenius(target)) > mp.mpf("1e-4")
        ))
        independent.append({"name": name, "digits": digits, "tolerance": tolerance,
                            "H": H, "K": K, "patterns": patterns,
                            "background_error": mp.nstr(background_error, 25),
                            "gauge_error": mp.nstr(gauge_error, 25), "normalization": normalization})

# Only now load the independent target coefficient artifact.
primary_bytes = PRIMARY.read_bytes()
check("primary coefficient artifact retains frozen provenance", hashlib.sha256(primary_bytes).hexdigest() == PRIMARY_SHA)
primary = json.loads(primary_bytes)
records = []
for entry in independent:
    mp.mp.dps = entry["digits"]
    model = primary["models"][entry["name"]]
    evaluation_cache = {}
    errors = {}
    for label in ("H", "K"):
        exact = {}
        for row, col, offset, value in model[f"{label}_stencil"]:
            if value not in evaluation_cache:
                evaluation_cache[value] = mp.mpf(str(s.N(s.sympify(value), entry["digits"])))
            exact[tuple(row) if isinstance(row, list) else row, col, tuple(offset)] = evaluation_cache[value]
        measured = entry[label]
        errors[label] = max(abs(measured.get(key, 0)-exact.get(key, 0)) for key in set(measured)|set(exact))
        check(f"{entry['name']}/{entry['digits']}: every {label} stencil coefficient agrees", errors[label] < mp.mpf(entry["tolerance"]))
    records.append({key: value for key, value in entry.items() if key not in ("H", "K")}
                   | {"H_max_error": mp.nstr(errors["H"], 25), "K_max_error": mp.nstr(errors["K"], 25)})

result = {"outcome": "FLAT_REGGE_CALIBRATION_CORROBORATED" if all(checks.values()) else "OPEN",
          "passed": sum(checks.values()), "total": len(checks), "checks": checks,
          "angle_source_sha256": SOURCE_SHA, "primary_sha256": PRIMARY_SHA,
          "records": records, "finite_dispersion_computed": False, "physical_600cell_waves_derived": False}
OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
print(f"Result: {result['passed']}/{result['total']} -- {result['outcome']}")
sys.exit(0 if all(checks.values()) else 1)
