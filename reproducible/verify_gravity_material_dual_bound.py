#!/usr/bin/env python3
"""Prospective weak-dual certificates on two immutable failed endpoints.

No primal optimization, geometry search, angle assembly or old verifier run.
Interval endpoints in the artifact are exact rational bounds.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
import time
import traceback

import mpmath as mp
import sympy as sp
from sympy.polys.matrices import DomainMatrix
import verify_gravity_joint_current_legendre as joint

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_dual_bound.json"
PROTOCOL = "docs/gravity/gravity_material_dual_bound_protocol.md"
FROZEN = {
    "reproducible/gravity_joint_turning_pair.json":
        "20c523f2130e69fad456966c5fdedc928b05e8110ca5ed1a60da286bed9ce145",
    "reproducible/gravity_intrinsic_fine_initial_metric.json":
        "af41dc5073d6c41801aacb123afa25e7942daeb652d959299b2b1fd4887e9c4f",
    "reproducible/gravity_material_current_carrier.json":
        "28746b4f66161d1ed05c0f64960049fa76d8bbf541cf126b2e4a6487ee30e8cb",
    "reproducible/gravity_material_canonical_boundary.json":
        "26f3cee4f2516fc961087b696785f748f5789d2d9a23b81aed5589a84e779de9",
    "reproducible/verify_gravity_joint_current_legendre.py":
        "a2671f9fa17c369f584cae14baa129bec81d4365ea66440ac37e567da7cbfa0d",
    "reproducible/verify_gravity_intrinsic_fine_product_action.py":
        "726e07906f5dd374eb4e4f9d95e83b9dde62337b349855d1992b34f78c02b667",
}
checks = {}
record = {"scope": "Primary fixed-geometry weak-dual bounds; independent audit pending",
          "orders": [], "interval_dps": 100, "raw_work_dps": 120,
          "raw_significant_digits": 90, "shift_grid_digits": 40,
          "new_primal_states": 0, "coupled_solutions_accepted": 0,
          "execution_completed": False}


def check(label, condition):
    if label in checks:
        raise ValueError("duplicate assertion")
    checks[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)
    if not condition:
        raise AssertionError(label)


def rational(x):
    return sp.Rational(str(x))


def iv(x):
    x = rational(x)
    return mp.iv.mpf(str(x.p))/mp.iv.mpf(str(x.q))


def bound(x, side):
    sign, man, exponent, _ = x._mpi_[side]
    return Fraction((-1)**sign*man)*Fraction(2)**exponent


def enclosure(x):
    return [str(bound(x, 0)), str(bound(x, 1))]


def positive(x):
    return bound(x, 0) > 0


def midpoint(x):
    z = (bound(x, 0)+bound(x, 1))/2
    return mp.mpf(z.numerator)/z.denominator


def dot(x, y):
    return sum((a*b for a, b in zip(x, y)), iv(0))


def matvec(A, x):
    return [dot(row, x) for row in A]


def minor(A, row, col):
    return [[v for j, v in enumerate(r) if j != col]
            for i, r in enumerate(A) if i != row]


def det(A):
    if len(A) == 1:
        return A[0][0]
    return sum(((-1)**k*A[0][k]*det(minor(A, 0, k)) for k in range(len(A))), iv(0))


def inverse(A):
    d = det(A)
    return [[(-1)**(i+j)*det(minor(A, j, i))/d for j in range(len(A))]
            for i in range(len(A))]


def controls():
    G = sp.diag(1, 1, 1, -4)
    j = sp.Matrix([0, 0, 0, 1])
    p = sp.Matrix([0, 0, 0, 2])
    norm = lambda q: -(q.T*G.inv()*q)[0]
    check("CONTROL flat rest is an exact zero-gap optimum",
          norm(p) == 1 and (p.T*j)[0] == sp.sqrt(-(j.T*G*j)[0]) == 2)
    check("CONTROL reversed covector rejected despite its unit norm",
          norm(-p) == 1 and ((-p).T*j)[0] < 0)
    check("CONTROL undernorm covector gives an invalid bound and is rejected",
          norm(p/2) < 1 and -(p.T*j)[0]/2 > -2)
    bad = sp.Matrix([1, 0, 0, 4])
    B = sp.Matrix([1, 0, 0, 0])
    check("CONTROL local steepness cannot replace the annihilator equation",
          norm(bad) > 1 and (bad.T*j)[0] > 0 and (B.T*bad)[0] != 0)
    root = mp.iv.sqrt(iv(2))
    lo, hi = bound(root, 0), bound(root, 1)
    exponential = mp.iv.exp(iv(0))
    check("CONTROL interval endpoints enclose exact sqrt and exp values",
          lo*lo <= 2 <= hi*hi and bound(exponential, 0) <= 1 <= bound(exponential, 1)
          and hi-lo < Fraction(1, 10**95))


def inputs(tag):
    read = lambda name: json.loads((HERE/(name+".json")).read_text())
    saved = next(r for r in read("gravity_joint_turning_pair")["orders"] if r["tag"] == tag)
    series = saved["precisions"][0]
    state = series["steps"][-1]
    check(tag+": frozen final state is the original failed iteration 24",
          series["dps"] == 60 and state["iteration"] == 24 and not series["converged"])
    current = next(r for r in read("gravity_material_current_carrier")["carriers"] if r["tag"] == tag)
    boundary = next(r for r in read("gravity_material_canonical_boundary")["orders"] if r["tag"] == tag)
    initial = read("gravity_intrinsic_fine_initial_metric")
    ref = joint.reference_cells(current, boundary)
    unknown = joint.INTERNAL + joint.NEW + list(range(211, 296))
    full = {i:rational(v) for i, v in zip(unknown, state["unknowns"][:223])}
    a = rational(state["unknowns"][223])
    lengths = {tuple(joint.fine.mask(t) for t in k.split("|")): rational(v)
               for k, v in initial["selected"]["120"]["edge_lengths"].items()}
    q = {v:(iv(lengths[v[1:]]**2)*mp.iv.exp(iv(2*a)) if v[0] == "old"
            else mp.iv.exp(iv(full[i]))) for i, v in enumerate(joint.GEO)}
    y = sp.Matrix([full[165+k] for k in range(23, 131)])
    return current, ref, q, y


def metric(cell, q, E):
    squared = [[iv(0) for _ in range(5)] for _ in range(5)]
    for i, j in combinations(range(5), 2):
        (a, t), (b, u) = cell[i], cell[j]
        key = (("old" if t == 0 else "new",)+tuple(sorted((a, b))) if t == u
               else (("rho", a) if a == b else ("cross",)+tuple(sorted((a, b)))))
        squared[i][j] = squared[j][i] = (-1 if t != u and a == b else 1)*q[key]
    gram = [[(squared[0][i+1]+squared[0][j+1]-squared[i+1][j+1])/2
             for j in range(4)] for i in range(4)]
    return [[sum((iv(E[k, i]*E[l, j])*gram[k][l] for k in range(4) for l in range(4)), iv(0))
             for j in range(4)] for i in range(4)]


def run_order(tag):
    current, ref, q, y = inputs(tag)
    cells = [tuple(map(tuple, c)) for c in current["cells"]]
    Bs, Vs, js, Gs, Hs, speeds, raw = [], [], [], [], [], [], []
    for cell in cells:
        r = ref[cell]
        B = sp.zeros(4, 108)
        for k, active in enumerate(r["active"]):
            if active >= 23:
                B[:, active-23] = r["B"][:, k]
        j = sp.Matrix([0, 0, 0, 6])+B*y
        G = metric(cell, q, r["Einv"])
        s = -dot([iv(v) for v in j], matvec(G, [iv(v) for v in j]))
        if not (all(positive(det([row[:n] for row in G[:n]])) for n in (1, 2, 3))
                and positive(-det(G)) and j[3] > 0 and positive(s)):
            check(tag+": strict Lorentzian current domain in every cell", False)
        speed = mp.iv.sqrt(s)
        Gm = mp.matrix([[midpoint(v) for v in row] for row in G])
        jm = mp.matrix([mp.mpf(str(v.p))/int(v.q) for v in j])
        raw.extend(rational(mp.nstr(v, 90)) for v in -Gm*jm/mp.sqrt(-(jm.T*Gm*jm)[0]))
        Bs.append(B); Vs.append(r["V"]); js.append(j)
        Gs.append(G); Hs.append(inverse(G)); speeds.append(speed)
    check(tag+": strict Lorentzian current domain in every cell", len(cells) == 96)
    A = sp.Matrix.hstack(*(V*B.T for V, B in zip(Vs, Bs)))
    reduced, pivots = DomainMatrix.from_Matrix(A).convert_to(sp.QQ).rref()
    R = reduced.to_Matrix()
    check(tag+": all 108 material coordinates retained by exact annihilator", len(pivots) == 108)
    n = sp.Matrix([int(i % 4 == 3) for i in range(384)])
    check(tag+": uniform dt annihilates every material variation exactly", A*n == sp.zeros(108, 1))
    p0 = sp.Matrix(raw)
    nonpivots = [k for k in range(384) if k not in pivots]
    for row, pivot in enumerate(pivots):
        p0[pivot] = -sum(R[row, k]*p0[k] for k in nonpivots)
    check(tag+": rational projection annihilates every material variation exactly", A*p0 == sp.zeros(108, 1))
    roots = []
    for k, H in enumerate(Hs):
        p = [iv(p0[4*k+i]) for i in range(4)]
        a, b, c = -H[3][3], -matvec(H, p)[3], -dot(p, matvec(H, p))
        roots.append((-b+mp.iv.sqrt(b*b+a*(1-c)))/a)
    U = max(Fraction(0), *(bound(v, 1) for v in roots))
    z = U*10**40
    ceiling = -(-z.numerator//z.denominator)
    shift = sp.Rational(ceiling+1, 10**40)
    p = p0+shift*n
    check(tag+": final rational certificate satisfies all 108 equalities", A*p == sp.zeros(108, 1))
    norms, pairings, rows = [], [], []
    for k, (cell, G, H, j, V, speed) in enumerate(zip(cells, Gs, Hs, js, Vs, speeds)):
        pc = [iv(p[4*k+i]) for i in range(4)]
        norm = -dot(pc, matvec(H, pc))
        pairing = dot(pc, [iv(v) for v in j])
        norms.append(norm-1); pairings.append(pairing)
        rows.append({"cell": cell, "p": [str(p[4*k+i]) for i in range(4)],
                     "current": [str(v) for v in j], "volume": str(V),
                     "speed": enclosure(speed), "dual_norm_squared": enclosure(norm),
                     "pairing": enclosure(pairing)})
    check(tag+": all 96 dual covectors are strictly steep and correctly oriented",
          all(positive(v) for v in norms+pairings))
    primal = -sum((iv(V)*s for V, s in zip(Vs, speeds)), iv(0))
    dual = -sum(6*V*p[4*k+3] for k, V in enumerate(Vs))
    gap = primal-iv(dual)
    check(tag+": certified global weak-duality interval has nonnegative gap", positive(gap))
    check(tag+": affine Stokes preserves total incoming mass exactly", sum(V*j[3] for V, j in zip(Vs, js)) == 1)
    row = {"tag":tag, "iteration":24, "pivots":list(pivots), "shift":str(shift),
           "cells":rows, "primal":enclosure(primal), "dual_exact":str(dual),
           "gap":enclosure(gap), "relative_gap":enclosure(gap/(-primal)),
           "minimum_dual_norm_margin_lower":str(min(bound(v, 0) for v in norms)),
           "display":{"primal":mp.nstr(midpoint(primal), 10), "dual":mp.nstr(midpoint(iv(dual)), 10),
                      "gap":mp.nstr(midpoint(gap), 10), "relative_gap":mp.nstr(midpoint(gap/(-primal)), 10)}}
    record["orders"].append(row)
    print("[BOUND] "+tag+" "+json.dumps(row["display"]), flush=True)


def main():
    start = time.monotonic()
    mp.mp.dps, mp.iv.dps = 120, 100
    record["execution_commit"] = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    record["input_hashes"] = {p:sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    record["protocol_sha256"] = sha256((ROOT/PROTOCOL).read_bytes()).hexdigest()
    record["source_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    try:
        check("all frozen endpoints and reference inputs retain their hashes", record["input_hashes"] == FROZEN)
        controls()
        for tag in ("subdivided/forward", "subdivided/reverse"):
            run_order(tag)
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
