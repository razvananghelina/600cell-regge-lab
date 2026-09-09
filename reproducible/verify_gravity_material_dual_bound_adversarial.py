#!/usr/bin/env python3
"""Independent facet-integral / edge-equation / positive-matrix dual audit."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import subprocess
import time
import traceback

import mpmath as mp
import sympy as s

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_dual_bound_adversarial.json"
PROTOCOL = "docs/gravity/gravity_material_dual_bound_adversarial_protocol.md"
FROZEN = {
    "reproducible/gravity_material_dual_bound.json":
        "d7ed98e91a63cbabf24449ff58c9d112acadba71b73bf515252be795bf0e4691",
    "reproducible/verify_gravity_material_dual_bound.py":
        "4e34c3e10c41dfaf963f6b0e83884f651e8d682228e62ea47c6da3acbcfd9571",
    "docs/gravity/gravity_material_dual_bound_protocol.md":
        "1eb554ace2b419de10d1699d13699d58b95496dab70e0ab4663e33475572672b",
    "reproducible/gravity_joint_turning_pair.json":
        "20c523f2130e69fad456966c5fdedc928b05e8110ca5ed1a60da286bed9ce145",
    "reproducible/gravity_intrinsic_fine_initial_metric.json":
        "af41dc5073d6c41801aacb123afa25e7942daeb652d959299b2b1fd4887e9c4f",
    "reproducible/gravity_material_current_carrier.json":
        "28746b4f66161d1ed05c0f64960049fa76d8bbf541cf126b2e4a6487ee30e8cb",
    "reproducible/gravity_material_canonical_boundary.json":
        "26f3cee4f2516fc961087b696785f748f5789d2d9a23b81aed5589a84e779de9",
}
checks = {}
record = {"scope":"Independent validation of objective bounds, not physical states",
          "orders":[], "interval_dps":140, "primary_preservation_commit":"1f6f3ae",
          "uses_inverse_metric":False, "uses_primary_reference_cells":False,
          "new_primal_states":0, "coupled_solutions_accepted":0,
          "execution_completed":False}


def check(label, condition):
    if label in checks:
        raise ValueError("duplicate check")
    checks[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)
    if not condition:
        raise AssertionError(label)


def I(x):
    x = s.Rational(str(x))
    return mp.iv.mpf(str(x.p))/mp.iv.mpf(str(x.q))


def endpoint(x, side):
    sign, mantissa, exponent, _ = x._mpi_[side]
    return Fraction((-1)**sign*mantissa)*Fraction(2)**exponent


def box(x):
    return [str(endpoint(x, 0)), str(endpoint(x, 1))]


def inside(x, outer):
    return Fraction(outer[0]) <= endpoint(x, 0) <= endpoint(x, 1) <= Fraction(outer[1])


def positive(x):
    return endpoint(x, 0) > 0


def ldl(A):
    n = len(A)
    L = [[I(int(i == j)) for j in range(n)] for i in range(n)]
    d = []
    for i in range(n):
        d.append(A[i][i]-sum((L[i][k]**2*d[k] for k in range(i)), I(0)))
        for j in range(i+1, n):
            L[j][i] = (A[j][i]-sum((L[j][k]*L[i][k]*d[k] for k in range(i)), I(0)))/d[i]
    return d


def xpoint(v):
    mask, t = v
    count = sum((mask >> b) & 1 for b in range(4))
    return s.Matrix([s.Rational((mask >> b) & 1, count) for b in (1, 2, 3)]+[t])


def normal(points):
    T = s.Matrix.hstack(*(p-points[0] for p in points[1:]))
    return s.Matrix([(-1)**i*T.extract([j for j in range(4) if j != i], range(3)).det()/6
                     for i in range(4)])


def controls():
    G, j = s.diag(1, 1, 1, -4), s.Matrix([0, 0, 0, 1])
    p = s.Matrix([0, 0, 0, 2])
    Q = G+p*p.T
    check("CONTROL rest certificate is PSD with exact zero objective gap",
          Q == s.diag(1, 1, 1, 0) and (p.T*j)[0] == 2)
    check("CONTROL negative certificate fails orientation despite identical PSD matrix",
          G+(-p)*(-p).T == Q and ((-p).T*j)[0] < 0)
    check("CONTROL undernorm certificate fails the positive-matrix condition",
          (G+(p/2)*(p/2).T).det() < 0)
    bad = s.Matrix([1, 0, 0, 4])
    check("CONTROL steep but nonannihilating covector is rejected",
          all((G+bad*bad.T)[:n, :n].det() > 0 for n in range(1, 5)) and bad[0] != 0)
    C = s.Matrix([[2, 1, 0, 0], [0, 1, 0, 1], [0, 0, 3, 0], [0, 0, 0, 1]])
    pp, jj = C.T*bad, C.inv()*j
    M = C.T*(G+bad*bad.T)*C
    check("CONTROL nonorthogonal coordinate convention preserves pairing and positivity",
          (pp.T*jj)[0] == (bad.T*j)[0] and all(M[:n, :n].det() > 0 for n in range(1, 5)))
    pts = [s.zeros(4, 1)]+[s.eye(4)[:, k] for k in range(4)]
    normals = [normal(pts[:k]+pts[k+1:]) for k in range(5)]
    N = s.Matrix.vstack(*(n.T for n in normals[:4]))
    v = s.Matrix([2, -3, 5, 7])
    flux = s.Matrix([(n.T*v)[0] for n in normals])
    check("CONTROL facet integration reconstructs a known constant four-vector",
          N.inv()*flux[:4, :] == v and sum((-1)**k*flux[k] for k in range(5)) == 0)
    root = mp.iv.sqrt(I(2))
    check("CONTROL interval arithmetic encloses the known radical exactly",
          endpoint(root, 0)**2 <= 2 <= endpoint(root, 1)**2
          and endpoint(mp.iv.exp(I(0)), 0) == endpoint(mp.iv.exp(I(0)), 1) == 1)


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def unpack(tag):
    nested = [(a, b) for a in range(1, 16) for b in range(1, 16) if a != b and a & b == a]
    variables = sorted([(kind, a, b) for kind in ("old", "new", "cross") for a, b in nested]
                       +[("rho", a) for a in range(1, 16)])
    unknown = ([i for i, v in enumerate(variables) if v[0] in ("cross", "rho")]
               +[i for i, v in enumerate(variables) if v[0] == "new"]+list(range(188, 296)))
    saved = next(r for r in read("gravity_joint_turning_pair")["orders"] if r["tag"] == tag)
    state = saved["precisions"][0]["steps"][-1]
    full = dict(zip(unknown, map(s.Rational, state["unknowns"][:223])))
    a = s.Rational(state["unknowns"][-1])
    initial = read("gravity_intrinsic_fine_initial_metric")["selected"]["120"]["edge_lengths"]
    lengths = {tuple(sum(2**int(c) for c in v) for v in key.split("|")):s.Rational(value)
               for key, value in initial.items()}
    q = {v:(I(lengths[v[1:]]**2)*mp.iv.exp(I(2*a)) if v[0] == "old" else mp.iv.exp(I(full[k])))
         for k, v in enumerate(variables)}
    y = s.Matrix([full[k] for k in range(188, 296)])
    carrier = next(r for r in read("gravity_material_current_carrier")["carriers"] if r["tag"] == tag)
    boundary = next(r for r in read("gravity_material_canonical_boundary")["orders"] if r["tag"] == tag)
    columns = boundary["boundary_lift_columns"][23:]+carrier["kernel_columns"]
    B = s.zeros(len(carrier["facets"]), 108)
    for k, col in enumerate(columns):
        for f, value in col:
            B[f, k] = s.Rational(value)
    facets = [tuple(map(tuple, f)) for f in carrier["facets"]]
    normals = [normal([xpoint(v) for v in f]) for f in facets]
    F0 = s.Matrix([6*n[3] for n in normals])
    flux = F0+B*y
    return carrier, facets, normals, B, F0, flux, q


def edge_metric(cell, q):
    coords = list(combinations_with_replacement(range(4), 2))
    rows, values = [], []
    points = [xpoint(v) for v in cell]
    for i, j in combinations(range(5), 2):
        d = points[i]-points[j]
        rows.append([d[a]*d[b]*(1 if a == b else 2) for a, b in coords])
        (a, t), (b, u) = cell[i], cell[j]
        if t == u:
            key, sign = ("old" if t == 0 else "new", min(a, b), max(a, b)), 1
        elif a == b:
            key, sign = ("rho", a), -1
        else:
            key, sign = ("cross", min(a, b), max(a, b)), 1
        values.append(sign*q[key])
    E = s.Matrix(rows).inv()
    solution = [sum((I(E[i, k])*values[k] for k in range(10)), I(0)) for i in range(10)]
    G = [[I(0) for _ in range(4)] for _ in range(4)]
    for (a, b), value in zip(coords, solution):
        G[a][b] = G[b][a] = value
    return G


def audit_order(primary):
    tag = primary["tag"]
    carrier, facets, normals, basis, F0, flux, q = unpack(tag)
    ids = {f:k for k, f in enumerate(facets)}
    cells = [tuple(map(tuple, c)) for c in carrier["cells"]]
    check(tag+": incoming and wall variations vanish without restricting outgoing freedom",
          basis.extract(carrier["bottom"]+carrier["lateral"], range(108)) == s.zeros(96, 108)
          and all(flux[k] == F0[k] and abs(flux[k]) == s.Rational(1, 24) for k in carrier["bottom"])
          and all(flux[k] == 0 for k in carrier["lateral"]))
    primary_cells = {tuple(map(tuple, r["cell"])):r for r in primary["cells"]}
    annihilator, total_time, dual, primal = s.zeros(108, 1), s.Rational(0), s.Rational(0), I(0)
    trace_ok, current_ok, geometry_ok, steep_ok, reverse_fails, norm_enclosed = True, True, True, True, True, True
    tamper = None
    out = []
    for cell in cells:
        fs = [ids[cell[:k]+cell[k+1:]] for k in range(5)]
        N = s.Matrix.vstack(*(normals[k].T for k in fs[:4]))
        Ni = N.inv()
        j = Ni*flux[fs[:4], :]
        B = Ni*basis[fs[:4], :]
        trace_ok &= ((normals[fs[4]].T*j)[0] == flux[fs[4]]
                     and normals[fs[4]].T*B == basis[fs[4], :]
                     and Ni*F0[fs[:4], :] == s.Matrix([0, 0, 0, 6]))
        pts = [xpoint(v) for v in cell]
        V = abs(s.Matrix.hstack(*(x-pts[0] for x in pts[1:])).det())/24
        row = primary_cells[cell]
        p = s.Matrix(list(map(s.Rational, row["p"])))
        current_ok &= list(j) == list(map(s.Rational, row["current"])) and V == s.Rational(row["volume"])
        annihilator += V*B.T*p
        if tamper is None:
            exposed = next((i for i in range(4) if any(B[i, :])), None)
            if exposed is not None:
                tamper = V*B[exposed, :].T
        G = edge_metric(cell, q)
        geom_pivots = ldl(G)
        geometry_ok &= all(positive(v) for v in geom_pivots[:3]) and positive(-geom_pivots[3])
        speed2 = -sum((I(j[i]*j[k])*G[i][k] for i in range(4) for k in range(4)), I(0))
        geometry_ok &= j[3] > 0 and positive(speed2)
        speed = mp.iv.sqrt(speed2)
        Q = [[G[i][k]+I(p[i]*p[k]) for k in range(4)] for i in range(4)]
        cert_pivots = ldl(Q)
        pairing = (p.T*j)[0]
        steep_ok &= all(positive(v) for v in cert_pivots) and pairing > 0
        reverse_fails &= -pairing < 0
        norm_enclosed &= inside(speed, row["speed"])
        primal -= I(V)*speed
        dual -= V*6*p[3]
        total_time += V*j[3]
        out.append({"cell":cell, "positive_matrix_LDL_pivots":[box(v) for v in cert_pivots],
                    "speed":box(speed), "pairing_exact":str(pairing)})
    check(tag+": all 96 currents and all fifth-facet variations independently match", trace_ok and current_ok)
    check(tag+": exact flux-integral annihilator and Stokes mass identities hold", annihilator == s.zeros(108, 1) and total_time == 1)
    check(tag+": rational certificate tampering violates the exact annihilator", tamper is not None and annihilator+tamper != s.zeros(108, 1))
    check(tag+": all 96 rebuilt metrics and currents are strictly admissible", geometry_ok)
    check(tag+": positive-matrix certificate passes without inverse metric or primary projection", steep_ok)
    check(tag+": negating all certificate covectors is rejected in every cell", reverse_fails)
    check(tag+": all independently computed proper norms lie inside primary enclosures", norm_enclosed)
    gap, relative = primal-I(dual), (primal-I(dual))/(-primal)
    check(tag+": exact dual value and all objective enclosures corroborate the primary",
          dual == s.Rational(primary["dual_exact"]) and inside(primal, primary["primal"])
          and inside(gap, primary["gap"]) and inside(relative, primary["relative_gap"]) and positive(gap))
    record["orders"].append({"tag":tag, "cells":out, "primal":box(primal), "dual_exact":str(dual),
                              "gap":box(gap), "relative_gap":box(relative)})


def main():
    start = time.monotonic()
    mp.iv.dps = 140
    record["execution_commit"] = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    record["input_hashes"] = {p:sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    record["source_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    record["protocol_sha256"] = sha256((ROOT/PROTOCOL).read_bytes()).hexdigest()
    try:
        check("binding follows preserved first primary and all input hashes match", record["input_hashes"] == FROZEN)
        controls()
        primary = read("gravity_material_dual_bound")
        check("primary contains exactly the two preregistered final failed states",
              primary["execution_completed"] and primary["passed"] == primary["total"] == 24
              and [r["tag"] for r in primary["orders"]] == ["subdivided/forward", "subdivided/reverse"])
        for row in primary["orders"]:
            audit_order(row)
        record["execution_completed"] = True
    except Exception:
        record["error"] = traceback.format_exc()
        print(record["error"], flush=True)
    record.update(checks=checks, passed=sum(checks.values()), total=len(checks), elapsed_seconds=time.monotonic()-start)
    if not OUTPUT.exists():
        OUTPUT.write_text(json.dumps(record, indent=2, sort_keys=True)+"\n")
    else:
        print("[PRESERVED] first artifact not overwritten", flush=True)
    print(f"RESULT {record['passed']}/{record['total']}; completed={record['execution_completed']}", flush=True)
    return 0 if record["execution_completed"] and all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
