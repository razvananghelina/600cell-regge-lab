#!/usr/bin/env python3
"""Independent inverse-metric normals and explicit staircase support proof."""
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import subprocess
import time
import traceback

import mpmath as mp
import sympy as s
import verify_gravity_material_dual_bound_adversarial as base

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_spacelike_support_adversarial_corrected.json"
PROTOCOL = "docs/gravity/gravity_material_spacelike_support_adversarial_protocol.md"
CORRECTION = "docs/gravity/gravity_material_spacelike_support_indexing_correction.md"
FROZEN = dict(base.FROZEN)
FROZEN.update({
    "reproducible/gravity_material_spacelike_support_adversarial.json": "71c42d7d880004ec2068f1b69b718c165df05b016d4147ca01dfece1c4e49140",
    "reproducible/verify_gravity_material_dual_bound_adversarial.py": "df16877eff6dcd5a0b70d17cca5e2b27059cb7f0d11d78d4dd032775c012dd4f",
    "reproducible/gravity_material_spacelike_support.json": "e4877463d45c981517009060e3b939de0be20358161d0eb84123ff547bb6794b",
    "reproducible/verify_gravity_material_spacelike_support.py": "6b59856084487fdb471fdc02f1aada3098a7f433461be58e002e32421b6b1657",
    "docs/gravity/gravity_material_spacelike_support_protocol.md": "ad7eb536f6d4b085df3c4288b72842b9dd7596a7f81667983ff5923b0f14dfc4",
})
checks = {}
record = {"scope": "Independent fixed-metric support audit; no coupled solution",
          "orders": [], "interval_dps": 140, "execution_completed": False,
          "primary_preservation_commit": "5ab997d", "imports_new_primary": False,
          "uses_primary_gram_test": False, "uses_primary_graph_search": False,
          "new_primal_states": 0, "coupled_solutions_accepted": 0}


def check(label, ok):
    if label in checks:
        raise ValueError("duplicate assertion")
    checks[label] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}", flush=True)
    if not ok:
        raise AssertionError(label)


def determinant(A):
    result = base.I(0)
    for p in permutations(range(len(A))):
        value = base.I((-1)**sum(p[i] > p[j] for i in range(len(p)) for j in range(i+1, len(p))))
        for i, j in enumerate(p):
            value *= A[i][j]
        result += value
    return result


def inverse(A):
    denominator = determinant(A)
    return [[(-1)**(i+j)*determinant([[A[a][b] for b in range(4) if b != i]
                                    for a in range(4) if a != j])/denominator
             for j in range(4)] for i in range(4)]


def normal_norm(n, H):
    return sum((base.I(n[i]*n[j])*H[i][j] for i in range(4) for j in range(4)), base.I(0))


def chain_coverage(good):
    covered = {3}
    for k in (2, 1, 0):
        if k+1 in covered and good[k]:
            covered.add(k)
    return covered


def controls():
    G = s.diag(1, 1, 1, -1)
    rest = s.Matrix([0, 0, 0, 1])
    n = s.Matrix([0, 0, 0, 1])
    check("CONTROL temporal normal is timelike and pairs nontrivially", (n.T*G.inv()*n)[0] < 0 and (n.T*rest)[0] == 1)
    spatial = s.Matrix([1, 0, 0, 0])
    check("CONTROL spacelike normal rejected despite nonzero timelike tangent current", (spatial.T*G.inv()*spatial)[0] > 0 and (spatial.T*rest)[0] == 0)
    null = s.Matrix([1, 0, 0, 1])
    ray = s.Matrix([-1, 0, 0, 1])
    check("CONTROL null normal rejected with nonzero null zero-flux ray", (null.T*G.inv()*null)[0] == 0 and (null.T*ray)[0] == 0 and (ray.T*G*ray)[0] == 0)
    tilted = s.Matrix([s.Rational(3, 5), 0, 0, 1])
    check("CONTROL tilted timelike normal has strict causal pairing lower bound", (tilted.T*G.inv()*tilted)[0] == -s.Rational(16, 25) and 1-s.sqrt(sum(x*x for x in tilted[:3])) == s.Rational(2, 5))
    check("CONTROL normal orientation does not change causal character", ((-tilted).T*G.inv()*(-tilted))[0] == (tilted.T*G.inv()*tilted)[0])
    C = s.Matrix([[1, 2, 0, 0], [0, 3, 0, 1], [0, 0, 2, 0], [0, 0, 0, 1]])
    nn = C.T*tilted
    GG = C.T*G*C
    check("CONTROL nonorthogonal coordinate change preserves conormal norm", (nn.T*GG.inv()*nn)[0] == (tilted.T*G.inv()*tilted)[0])
    points = [s.zeros(4, 1)] + [s.eye(4)[:, k] for k in range(3)]
    check("CONTROL reversing facet order changes only normal sign", base.normal([points[0], points[2], points[1], points[3]]) == -base.normal(points))
    H = inverse([[base.I(v) for v in row] for row in GG.tolist()])
    check("CONTROL interval cofactor inverse encloses exact rational inverse", all(base.inside(base.I(GG.inv()[i, j]), base.box(H[i][j])) for i in range(4) for j in range(4)))
    check("CONTROL complete chain reaches each of its four cells", chain_coverage([True]*3) == {0, 1, 2, 3})
    check("CONTROL broken chain cannot certify cells beyond the break", chain_coverage([True, False, True]) == {2, 3})
    mixed = [(1, 1), (3, 1), (7, 1), (15, 0), (15, 1)]
    check("CONTROL cell identity ignores mask-first versus time-first storage order",
          tuple(sorted(mixed)) != tuple(sorted(mixed, key=lambda v: (v[1], v[0])))
          and frozenset(sorted(mixed)) == frozenset(sorted(mixed, key=lambda v: (v[1], v[0]))))


def audit_order(tag):
    carrier, facets, normals, B, F0, _, q = base.unpack(tag)
    cells = [tuple(map(tuple, c)) for c in carrier["cells"]]
    cids = {frozenset(c): i for i, c in enumerate(cells)}
    fids = {frozenset(f): i for i, f in enumerate(facets)}
    stars = [[] for _ in facets]
    normal_rows = [[] for _ in facets]
    all_norms = []
    trace_ok = True
    for ci, cell in enumerate(cells):
        fs = [fids[frozenset(cell[:k]+cell[k+1:])] for k in range(5)]
        N = s.Matrix.vstack(*(normals[k].T for k in fs[:4]))
        Ni = N.inv()
        BB = Ni*B[fs[:4], :]
        j0 = Ni*F0[fs[:4], :]
        trace_ok &= j0 == s.Matrix([0, 0, 0, 6])
        trace_ok &= (normals[fs[4]].T*BB == B[fs[4], :]
                     and (normals[fs[4]].T*j0)[0] == F0[fs[4]])
        G = base.edge_metric(cell, q)
        H = inverse(G)
        assert base.endpoint(determinant(G), 1) < 0
        for fid in fs:
            stars[fid].append(ci)
            norm = normal_norm(normals[fid], H)
            normal_rows[fid].append({"cell": ci, "conormal_norm": base.box(norm)})
            all_norms.append((fid, ci, norm))
    check(tag+": full affine normal-trace matching independently reconstructed", trace_ok)
    check(tag+": prescribed bottom masses are nonzero and all variations vanish", len(carrier["bottom"]) == 24
          and B.extract(carrier["bottom"], range(108)) == s.zeros(24, 108)
          and all(abs(F0[i]) == s.Rational(1, 24) for i in carrier["bottom"]))
    spacelike = set()
    classified = True
    for fid, rows in enumerate(normal_rows):
        lows = [s.Rational(r["conormal_norm"][0]) for r in rows]
        highs = [s.Rational(r["conormal_norm"][1]) for r in rows]
        if all(v < 0 for v in highs):
            spacelike.add(fid)
        elif not all(v > 0 for v in lows):
            classified = False
    check(tag+": every facet conormal has matching strict sign in all incident cells", classified and len(all_norms) == 480)
    chains, covered = [], set()
    for p in permutations(range(4)):
        masks = [sum(1 << j for j in p[:k]) for k in range(1, 5)]
        if tag.endswith("reverse"):
            masks.reverse()
        cc = [tuple(sorted([(m, 0) for m in masks[:k+1]]+[(m, 1) for m in masks[k:]])) for k in range(4)]
        ids = [cids[frozenset(c)] for c in cc]
        interfaces = [fids[frozenset(cc[k]) & frozenset(cc[k+1])] for k in range(3)]
        bottom = fids[frozenset((m, 0) for m in masks)]
        assert bottom in carrier["bottom"] and stars[bottom] == [ids[3]]
        assert all(set(stars[fid]) == {ids[k], ids[k+1]} for k, fid in enumerate(interfaces))
        reached = chain_coverage([f in spacelike for f in interfaces])
        covered.update(ids[k] for k in reached)
        chains.append({"permutation": p, "cells_from_top": ids, "interfaces": interfaces,
                       "incoming_facet": bottom, "covered_cells": sorted(ids[k] for k in reached)})
    check(tag+": 24 independently enumerated staircases partition the 96 cells", len(chains) == 24 and sorted(ci for r in chains for ci in r["cells_from_top"]) == list(range(96)))
    check(tag+": every chain interface has a timelike conormal in both metrics", all(fid in spacelike for chain in chains for fid in chain["interfaces"]))
    check(tag+": direct backwards zero propagation covers all cells", covered == set(range(96)))
    primary = next(r for r in base.read("gravity_material_spacelike_support")["orders"] if r["tag"] == tag)
    check(tag+": independent full facet classification agrees with saved primary", spacelike == {r["facet"] for r in primary["facets"] if r["classification"] == "spacelike"})
    check(tag+": independent chain certificate agrees with primary coverage", sorted(covered) == primary["covered_cells"] and primary["all_cells_nonzero_certified"])
    record["orders"].append({"tag": tag, "facets": [{"facet": i, "incident_norms": r, "spacelike": i in spacelike} for i, r in enumerate(normal_rows)],
                             "chains": chains, "covered_cells": sorted(covered),
                             "all_cells_nonzero_certified": covered == set(range(96))})
    print(f"[AUDIT] {tag}: {len(covered)}/96 cells via {len(chains)} explicit staircases", flush=True)


def main():
    if OUTPUT.exists():
        raise SystemExit("Refusing to rerun or overwrite the first artifact")
    started = time.monotonic()
    mp.mp.dps, mp.iv.dps = 160, 140
    record["execution_commit"] = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    record["input_hashes"] = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    record["source_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    record["protocol_sha256"] = sha256((ROOT/PROTOCOL).read_bytes()).hexdigest()
    record["correction_sha256"] = sha256((ROOT/CORRECTION).read_bytes()).hexdigest()
    try:
        check("all frozen inputs and primary artifact preserved", record["input_hashes"] == FROZEN)
        controls()
        for tag in ("subdivided/forward", "subdivided/reverse"):
            audit_order(tag)
        record["both_metrics_material_existence_corroborated"] = True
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
