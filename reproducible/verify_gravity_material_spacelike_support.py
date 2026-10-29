#!/usr/bin/env python3
"""Certify nonzero causal-current support by spacelike facet connectivity."""
from collections import deque
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
import time
import traceback

import mpmath as mp
import sympy as s
import verify_gravity_material_dual_bound as base

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_spacelike_support.json"
PROTOCOL = "docs/gravity/gravity_material_spacelike_support_protocol.md"
GATE = "docs/gravity/gravity_material_spacelike_support_prior_art.md"
FROZEN = dict(base.FROZEN)
FROZEN.update({
    "reproducible/verify_gravity_material_dual_bound.py": "4e34c3e10c41dfaf963f6b0e83884f651e8d682228e62ea47c6da3acbcfd9571",
    "reproducible/gravity_material_dual_bound.json": "d7ed98e91a63cbabf24449ff58c9d112acadba71b73bf515252be795bf0e4691",
    "reproducible/gravity_material_dual_bound_adversarial.json": "4aeeb82db7cd62e4b1d228b7f24be1106fd61c1a58ff0dfef15e77690a10a9c1",
    "reproducible/gravity_material_global_convexity_corrected.json": "0d27537613a1f9538e49b22076c996a464b50576b3b6d74c4cfe01a469f81d6d",
    "reproducible/gravity_material_global_convexity_adversarial.json": "9af8497319b4105689adf9faa60149a8fc10904b7e91b48e9f6d16f60c1aa7e7",
})
checks = {}
record = {"scope": "Fixed-metric causal support only; independent audit pending",
          "orders": [], "interval_dps": 100, "execution_completed": False,
          "new_primal_states": 0, "coupled_solutions_accepted": 0}


def check(label, ok):
    if label in checks:
        raise ValueError("duplicate assertion")
    checks[label] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}", flush=True)
    if not ok:
        raise AssertionError(label)


def forest(count, edges, seeds):
    adjacency = [[] for _ in range(count)]
    for a, b, fid in edges:
        adjacency[a].append((b, fid))
        adjacency[b].append((a, fid))
    parent = {i: [None, None] for i in sorted(seeds)}
    queue = deque(sorted(seeds))
    while queue:
        a = queue.popleft()
        for b, fid in sorted(adjacency[a]):
            if b not in parent:
                parent[b] = [a, fid]
                queue.append(b)
    return parent


def point(v):
    mask, t = v
    n = mask.bit_count()
    return s.Matrix([s.Rational((mask >> k) & 1, n) for k in (1, 2, 3)] + [t])


def flux_normal(f):
    p = [point(v) for v in f]
    T = s.Matrix.hstack(*(v-p[0] for v in p[1:]))
    return s.Matrix([[(-1)**k*T.extract([a for a in range(4) if a != k], range(3)).det()/6
                      for k in range(4)]])


def controls():
    eta = s.diag(1, 1, 1, -1)
    e = s.eye(4)
    T = e[:, :3]
    n = s.Matrix([[0, 0, 0, 1]])
    check("CONTROL spacelike tangent metric positive and normal annihilates it",
          T.T*eta*T == s.eye(3) and n*T == s.zeros(1, 3))
    timelike = e[:, 1:]
    check("CONTROL timelike interface admits nonzero timelike zero-flux current",
          (timelike.T*eta*timelike).det() < 0 and (e[:, 0].T*e[:, 3])[0] == 0
          and (e[:, 3].T*eta*e[:, 3])[0] < 0)
    null = s.Matrix.hstack(e[:, 1], e[:, 2], e[:, 0]+e[:, 3])
    check("CONTROL null interface admits nonzero null zero-flux current",
          (null.T*eta*null).det() == 0 and (s.Matrix([[1, 0, 0, -1]])*null) == s.zeros(1, 3))
    C = s.Matrix([[2, 1, 0, 1], [0, 1, 0, 0], [0, 0, 3, 0], [0, 0, 0, 1]])
    TT, nn, GG = C.inv()*T, n*C, C.T*eta*C
    check("CONTROL rational change of coordinates preserves tangent positivity",
          TT.T*GG*TT == s.eye(3) and nn*TT == s.zeros(1, 3))
    edges = [(0, 1, 10), (1, 2, 11)]
    check("CONTROL seeded path propagates support", len(forest(3, edges, {0})) == 3)
    check("CONTROL removed bridge leaves an uncovered cell", len(forest(3, edges[:1], {0})) == 2)
    check("CONTROL unseeded component is not certified", len(forest(4, edges, {0})) == 3)
    check("CONTROL no incoming seed gives no certificate", not forest(3, edges, set()))


def squared_edge(v, w, q):
    (a, t), (b, u) = v, w
    if t == u:
        return q[("old" if t == 0 else "new", min(a, b), max(a, b))]
    if a == b:
        return -q[("rho", a)]
    return q[("cross", min(a, b), max(a, b))]


def run_order(tag):
    carrier, reference, q, _ = base.inputs(tag)
    cells = [tuple(map(tuple, c)) for c in carrier["cells"]]
    facets = [tuple(map(tuple, f)) for f in carrier["facets"]]
    lookup = {f: i for i, f in enumerate(facets)}
    stars = [[] for _ in facets]
    for ci, cell in enumerate(cells):
        for f in combinations(cell, 4):
            stars[lookup[f]].append(ci)
    check(tag+": exact full cell/facet incidence and incoming seed inventory",
          len(cells) == 96 and len(facets) == 300
          and sum(len(a) == 2 for a in stars) == 180
          and all(len(a) in (1, 2) for a in stars) and len(carrier["bottom"]) == 24)
    seed_fluxes = []
    seeds = set()
    for fid in carrier["bottom"]:
        check_facet = facets[fid]
        assert all(v[1] == 0 for v in check_facet) and len(stars[fid]) == 1
        ci = stars[fid][0]
        r = reference[cells[ci]]
        B = s.zeros(4, 108)
        for k, active in enumerate(r["active"]):
            if active >= 23:
                B[:, active-23] = r["B"][:, k]
        n = flux_normal(check_facet)
        assert n*B == s.zeros(1, 108) and abs(6*n[3]) == s.Rational(1, 24)
        seeds.add(ci)
        seed_fluxes.append({"facet": fid, "cell": ci, "fixed_flux": str(6*n[3])})
    check(tag+": all incoming masses fixed nonzero on full 108-coordinate space",
          len(seed_fluxes) == len(seeds) == 24)
    face_rows, edges = [], []
    for fid, f in enumerate(facets):
        d0 = [squared_edge(f[0], f[k], q) for k in range(1, 4)]
        gram = [[(d0[i]+d0[j]-(base.iv(0) if i == j else squared_edge(f[i+1], f[j+1], q)))/2
                 for j in range(3)] for i in range(3)]
        minors = [base.det([row[:k] for row in gram[:k]]) for k in (1, 2, 3)]
        spacelike = all(base.positive(v) for v in minors)
        classification = ("spacelike" if spacelike else "not_spacelike"
                          if any(base.bound(v, 1) < 0 for v in minors) else "unresolved")
        face_rows.append({"facet": fid, "vertices": f, "star": stars[fid],
                          "leading_minors": [base.enclosure(v) for v in minors],
                          "classification": classification})
        if spacelike and len(stars[fid]) == 2:
            edges.append((*stars[fid], fid))
    check(tag+": every facet classified without a floating tolerance", len(face_rows) == 300)
    parent = forest(96, edges, seeds)
    allowed = {(min(a, b), max(a, b), f) for a, b, f in edges}
    check(tag+": every nonseed witness uses a certified shared spacelike facet",
          all(ci in seeds if a is None else (min(ci, a), max(ci, a), fid) in allowed
              for ci, (a, fid) in parent.items()))
    components = []
    unseen = set(range(96))
    while unseen:
        component = sorted(forest(96, edges, {min(unseen)}))
        components.append(component)
        unseen.difference_update(component)
    row = {"tag": tag, "facets": face_rows, "seed_fluxes": seed_fluxes,
           "spacelike_internal_count": len(edges), "components": components,
           "forest": {str(k): v for k, v in sorted(parent.items())},
           "covered_cells": sorted(parent), "uncovered_cells": sorted(set(range(96))-set(parent)),
           "all_cells_nonzero_certified": len(parent) == 96}
    record["orders"].append(row)
    print(f"[SUPPORT] {tag}: {len(parent)}/96 cells; {len(edges)} spacelike internal facets; {len(components)} components", flush=True)


def main():
    if OUTPUT.exists():
        raise SystemExit("Refusing to rerun or overwrite the first artifact")
    started = time.monotonic()
    mp.mp.dps, mp.iv.dps = 120, 100
    record["execution_commit"] = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    record["input_hashes"] = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    record["source_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    record["protocol_sha256"] = sha256((ROOT/PROTOCOL).read_bytes()).hexdigest()
    record["prior_art_sha256"] = sha256((ROOT/GATE).read_bytes()).hexdigest()
    try:
        check("all reused scientific inputs and loader have frozen hashes", record["input_hashes"] == FROZEN)
        for filename, count in (("gravity_material_dual_bound.json", 24),
                                ("gravity_material_dual_bound_adversarial.json", 27),
                                ("gravity_material_global_convexity_corrected.json", 22),
                                ("gravity_material_global_convexity_adversarial.json", 24)):
            data = json.loads((HERE/filename).read_text())
            check("accepted prerequisite "+filename, data["passed"] == data["total"] == count)
        controls()
        for tag in ("subdivided/forward", "subdivided/reverse"):
            run_order(tag)
        record["both_metrics_material_existence_candidate"] = all(r["all_cells_nonzero_certified"] for r in record["orders"])
        record["execution_completed"] = True
    except Exception:
        record["error"] = traceback.format_exc()
        print(record["error"], flush=True)
    record.update(checks=checks, passed=sum(checks.values()), total=len(checks), elapsed_seconds=time.monotonic()-started)
    with OUTPUT.open("x") as stream:
        stream.write(json.dumps(record, indent=2, sort_keys=True)+"\n")
    print(f"RESULT {record['passed']}/{record['total']}; completed={record['execution_completed']}", flush=True)
    if not record["execution_completed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
