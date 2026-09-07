#!/usr/bin/env python3
"""Independent physical-coordinate and dual-cycle finite current audit."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
import traceback

import networkx as nx
import sympy as s

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_current_carrier_adversarial.json"
FROZEN = {
    "docs/gravity/gravity_material_current_carrier_protocol.md":
        "2921356c6df5880da14812c99f87d2317b2896acb457b57f815b114f054e22e1",
    "reproducible/gravity_material_current_carrier.json":
        "28746b4f66161d1ed05c0f64960049fa76d8bbf541cf126b2e4a6487ee30e8cb",
}
R = s.Rational
ETA = s.diag(1, 1, 1, -1)
U = s.Matrix([R(1, 10), 0, 0, 1])
CHECKS = {}
RECORD = {"protocol_commit": "549ce32", "primary_artifact_commit": "10f1a20", "carriers": [], "controls": []}


def check(label, value):
    if label in CHECKS:
        raise ValueError("duplicate check")
    CHECKS[label] = bool(value)
    print(f"[{'PASS' if value else 'FAIL'}] {label}", flush=True)


def canon(vs):
    return tuple(sorted(vs, key=lambda v: (v[1], v[0])))


def spatial(mask):
    ids = [i for i in range(4) if mask & (1 << i)]
    return s.Matrix([R(sum(i == j for i in ids), len(ids)) for j in (1, 2, 3)])


def xphysical(v, dilation):
    return (spatial(v[0])*(dilation if v[1] else 1)).col_join(s.Matrix([R(v[1], 10)]))


def cellset(refined, reverse):
    spatial_cells = set()
    if refined:
        for p in permutations((1, 2, 4, 8)):
            spatial_cells.add(tuple(sum(p[:k]) for k in range(1, 5)))
    else:
        spatial_cells.add((1, 2, 4, 8))
    cells = set()
    for chain in spatial_cells:
        sequence = chain[::-1] if reverse else chain
        position = {m: i for i, m in enumerate(sequence)}
        eight = [(m, t) for m in chain for t in (0, 1)]
        for five in combinations(eight, 5):
            lo = [position[m] for m, t in five if t == 0]
            hi = [position[m] for m, t in five if t == 1]
            if lo and hi and max(lo) <= min(hi) and len({m for m, _ in five}) == 4:
                cells.add(canon(five))
    return sorted(cells)


def cycles(D, free, stars):
    """Fundamental cycles from a dual spanning tree, not a matrix nullspace."""
    graph = nx.Graph()
    graph.add_nodes_from(range(D.rows))
    for f in free:
        a, b = stars[f]
        graph.add_edge(a, b, facet=f)
    assert nx.is_connected(graph)
    tree = nx.bfs_tree(graph, 0).to_undirected()
    tree_edges = {frozenset(e) for e in tree.edges}
    cols = []
    for f in free:
        a, b = stars[f]
        if frozenset((a, b)) in tree_edges:
            continue
        z = s.zeros(D.cols, 1)
        z[f] = 1
        # Travel from b back to a, cancelling the column's divergence at b.
        path = nx.shortest_path(tree, b, a)
        amount = D[b, f]
        for u, v in zip(path, path[1:]):
            e = graph[u][v]["facet"]
            z[e] = -amount / D[u, e]
        cols.append(z)
    return s.Matrix.hstack(*cols) if cols else s.zeros(D.cols, 0)


def build(refined, reverse, primary):
    tag = ("subdivided" if refined else "single") + ("/reverse" if reverse else "/forward")
    cells = cellset(refined, reverse)
    facets = sorted({c[:i]+c[i+1:] for c in cells for i in range(5)})
    lookup = {f: k for k, f in enumerate(facets)}
    D = s.zeros(len(cells), len(facets))
    stars = defaultdict(list)
    for k, c in enumerate(cells):
        points = [xphysical(v, 1) for v in c]
        determinant = s.Matrix.hstack(*(v-points[0] for v in points[1:])).det()
        for i in range(5):
            f = lookup[c[:i]+c[i+1:]]
            D[k, f] = s.sign(determinant)*(-1)**i
            stars[f].append(k)
    internal = [f for f in range(len(facets)) if len(stars[f]) == 2]
    C = cycles(D, internal, stars)
    top = [f for f in range(len(facets)) if len(stars[f]) == 1 and all(t == 1 for _, t in facets[f])]
    augmented = D.col_join(s.zeros(1, D.cols))
    augstars = {f: list(nodes) for f, nodes in stars.items()}
    for f in top:
        augmented[-1, f] = -D[stars[f][0], f]
        augstars[f].append(len(cells))
    Ct = cycles(augmented, internal+top, augstars)
    p = next(r for r in primary["carriers"] if r["tag"] == tag)
    Z = s.zeros(len(facets), len(p["kernel_columns"]))
    for j, col in enumerate(p["kernel_columns"]):
        for i, value in col:
            Z[i, j] = s.Rational(value)
    if Z.cols:
        rows = Z.T.rref()[1]
        W = Z[list(rows), :].inv()*C[list(rows), :]
    else:
        W = s.zeros(0, 0)
    check(f"{tag}: independent five-of-eight cells and complete facets agree",
          cells == [tuple(map(tuple, c)) for c in p["cells"]]
          and facets == [tuple(map(tuple, f)) for f in p["facets"]])
    check(f"{tag}: dual graph cycle count and all conservation equations",
          C.cols == (85 if refined else 0) and C.rank() == C.cols
          and D*C == s.zeros(D.rows, C.cols))
    check(f"{tag}: independent cycle basis spans exactly the primary variation space", Z*W == C and W.rank() == C.cols)
    check(f"{tag}: outgoing redistribution has fixed total and expected independent count",
          Ct.cols == (108 if refined else 0) and Ct.rank() == Ct.cols
          and augmented*Ct == s.zeros(augmented.rows, Ct.cols)
          and Ct[top, :].rank() == (23 if refined else 0))
    RECORD["carriers"].append({"tag": tag, "cycle_dimension": C.cols,
                               "top_free_dimension": Ct.cols, "redistribution_dimension": Ct[top, :].rank()})
    return {"tag": tag, "cells": cells, "facets": facets, "lookup": lookup, "D": D, "C": C, "W": W}


def test(comb, dilation, kind, primary):
    tag = f"{comb['tag']}/scale={dilation}/{kind}"
    raw_gradient = s.zeros(len(comb["facets"]), 1)
    flux = {}
    actions = []
    reconstruction = True
    future = True
    for k, cell in enumerate(comb["cells"]):
        vertices = [xphysical(v, dilation) for v in cell]
        affine = s.Matrix.hstack(*(s.Matrix([1]).col_join(v) for v in vertices))
        barycentric = affine.inv()
        volume = abs(affine.det())/24
        fids = [comb["lookup"][cell[:i]+cell[i+1:]] for i in range(5)]
        normals = [-4*volume*barycentric[i, 1:] for i in range(5)]
        out = []
        for i, f in enumerate(fids):
            sign = comb["D"][k, f]
            if kind == "physical_constant":
                canonical_flux = sign*(normals[i]*U)[0]
            else:
                # Reference current density is 6*d/ds: integrate -6 dx1 dx2 dx3.
                p = [spatial(v[0]) for v in comb["facets"][f]]
                canonical_flux = -s.Matrix.hstack(*(v-p[0] for v in p[1:])).det()
            reconstruction &= f not in flux or flux[f] == canonical_flux
            flux[f] = canonical_flux
            out.append(sign*canonical_flux)
        # RT0's outward unit-flux field is (x-v_i)/(4*V).
        # Closure makes the reconstructed field constant, so its x term drops.
        J = -sum((v*value for v, value in zip(vertices, out)), s.zeros(4, 1))/(4*volume)
        reconstruction &= sum(out) == 0 and all((normal*J)[0] == value for normal, value in zip(normals, out))
        if kind == "physical_constant":
            reconstruction &= J == U
        speed2 = -(J.T*ETA*J)[0]
        future &= speed2 > 0 and J[3] > 0
        inverse_speed = s.radsimp(1/s.sqrt(speed2))
        for i, f in enumerate(fids):
            raw_gradient[f] += -comb["D"][k, f]*(vertices[i].T*ETA*J)[0]*inverse_speed/4
        actions.append(-volume*s.sqrt(speed2))
    grad = (comb["C"].T*raw_gradient).applyfunc(s.expand)
    p = next(r for r in primary["controls"] if r["tag"] == tag)
    primary_grad = s.Matrix([s.sympify(v) for v in p["reduced_gradient"]]) if comb["C"].cols else s.zeros(0, 1)
    expected = (comb["W"].T*primary_grad).applyfunc(s.expand)
    check(f"{tag}: physical barycentric-volume reconstruction and strict future domain", reconstruction and future)
    check(f"{tag}: independently integrated signed flux equals primary data", list(map(str, (flux[i] for i in range(len(comb["facets"])))) == p["flux"])
    check(f"{tag}: physical action equals reference action", s.expand(sum(actions)-s.sympify(p["action_over_8pi"])) == 0)
    check(f"{tag}: every cycle derivative agrees after exact basis transport", (grad-expected).applyfunc(s.expand) == s.zeros(grad.rows, 1))
    nonzero = [i for i, v in enumerate(grad) if v != 0]
    check(f"{tag}: full independent stationarity and vacuity classifier", (not nonzero) == p["stationary"] and (not comb["C"].cols) == p["vacuous"])
    if kind == "physical_constant" or dilation == 1:
        check(f"{tag}: known freely moving control passes", not nonzero)
    elif comb["C"].cols:
        check(f"{tag}: actual refined carrier detects the known artificial flow", bool(nonzero))
    witness = None
    if nonzero:
        i = nonzero[0]
        # A finite nonzero derivative at an interior future-timelike point
        # yields a descent with one sign of this closed current variation.
        witness = {"cycle": i, "derivative": str(grad[i]), "display_only": str(grad[i].evalf(15))}
    RECORD["controls"].append({"tag": tag, "nonzero_cycle_equations": len(nonzero),
                               "cycle_gradient": list(map(str, grad)), "witness": witness,
                               "stationary": not nonzero, "vacuous": not comb["C"].cols})


def main():
    actual = {f: sha256((ROOT/f).read_bytes()).hexdigest() for f in FROZEN}
    check("frozen protocol and primary artifact", actual == FROZEN)
    if actual != FROZEN:
        raise ValueError("frozen input mismatch")
    primary = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    check("primary was completed and preserved before independent execution", primary["passed"] == primary["total"] == 121)
    for refined in (False, True):
        for reverse in (False, True):
            comb = build(refined, reverse, primary)
            for dilation, kind in ((s.Integer(1), "reference"), (s.Integer(1), "physical_constant"),
                                   (R(101, 100), "physical_constant"), (R(101, 100), "reference")):
                test(comb, dilation, kind, primary)
    RECORD["scope"] = "Independent local current-space and physical action variation audit; no coupled Regge solve or equivalence of weak stationarity and exact free paths."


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
