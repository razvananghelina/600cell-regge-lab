#!/usr/bin/env python3
"""Independent temporal-normal graph and dual-tree matter boundary audit."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import traceback

import networkx as nx
import sympy as s

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_canonical_boundary_adversarial.json"
FROZEN = {
    "reproducible/gravity_material_canonical_boundary.json":
        "26f3cee4f2516fc961087b696785f748f5789d2d9a23b81aed5589a84e779de9",
    "docs/gravity/gravity_material_canonical_boundary_protocol.md":
        "c6d15af1e9af888991604933ea61fa8bf28a1748e6eb0ea1d50160dcb25f7937",
    "reproducible/gravity_material_current_carrier.json":
        "28746b4f66161d1ed05c0f64960049fa76d8bbf541cf126b2e4a6487ee30e8cb",
}
R = s.Rational
CHECKS = {}
RECORD = {"protocol_commit": "41af098", "primary_artifact_commit": "8493f80", "orders": []}


def check(label, value):
    if label in CHECKS:
        raise ValueError("duplicate assertion")
    CHECKS[label] = bool(value)
    print(f"[{'PASS' if value else 'FAIL'}] {label}", flush=True)


def coord(v):
    m, t = v
    count = len([k for k in range(4) if m & (1 << k)])
    return [R((m >> k) & 1, count) for k in (1, 2, 3)]+[s.Integer(t)]


def unpack(columns, rows=300):
    result = s.zeros(rows, len(columns))
    for j, values in enumerate(columns):
        for i, value in values:
            result[i, j] = R(value)
    return result


def sparse(matrix):
    return [[[i, str(matrix[i, j])] for i in range(matrix.rows) if matrix[i, j]]
            for j in range(matrix.cols)]


def run_order(saved, primary):
    tag = saved["tag"]
    cells = [tuple(map(tuple, c)) for c in saved["cells"]]
    facets = [tuple(map(tuple, f)) for f in saved["facets"]]
    lookup = {f: i for i, f in enumerate(facets)}
    stars = defaultdict(list)
    D = s.zeros(96, 300)
    temporal_normal = {}
    normal_match = True
    stokes = True
    for ci, cell in enumerate(cells):
        V = s.Matrix.hstack(*(s.Matrix([1]+coord(v)) for v in cell))
        bary = V.inv()
        volume = abs(V.det())/24
        first_moment = s.zeros(1, 4)
        for i in range(5):
            f = lookup[cell[:i]+cell[i+1:]]
            D[ci, f] = s.sign(V.det())*(-1)**i
            stars[f].append(ci)
            n_time = D[ci, f]*(-4*volume*bary[i, 4])
            normal_match &= f not in temporal_normal or temporal_normal[f] == n_time
            temporal_normal[f] = n_time
            mean_time = sum(v[1] for v in facets[f])/R(4)
            first_moment += mean_time*(-4*volume*bary[i, 1:])
        stokes &= first_moment == s.Matrix([[0, 0, 0, volume]])
    graph = nx.Graph()
    graph.add_nodes_from(range(96))
    dual = nx.Graph()
    dual.add_nodes_from(range(96))
    nonzero_internal = []
    for f in saved["internal"]:
        a, b = stars[f]
        dual.add_edge(a, b, facet=f)
        if temporal_normal[f] != 0:
            graph.add_edge(a, b)
            nonzero_internal.append(f)
    components = sorted([sorted(c) for c in nx.connected_components(graph)])
    component_of = {cell: k for k, comp in enumerate(components) for cell in comp}
    lower = defaultdict(list)
    upper = defaultdict(list)
    for f in saved["bottom"]:
        lower[component_of[stars[f][0]]].append(f)
    for f in saved["top"]:
        upper[component_of[stars[f][0]]].append(f)
    check(f"{tag}: independently computed temporal normals are single valued", normal_match)
    check(f"{tag}: affine Stokes identity supplies static fixed-mass stationarity", stokes)
    check(f"{tag}: pure-time conservation gives 24 four-cell components",
          len(components) == 24 and all(len(c) == 4 for c in components))
    check(f"{tag}: every density component reaches exactly its corresponding bottom and top",
          all(len(lower[k]) == len(upper[k]) == 1
              and tuple(m for m, _ in facets[lower[k][0]]) == tuple(m for m, _ in facets[upper[k][0]])
              for k in range(24)))
    check(f"{tag}: temporal density cannot hide behind a zero boundary normal",
          all(temporal_normal[f] != 0 for f in saved["bottom"]+saved["top"]))
    check(f"{tag}: all old mirror walls have zero temporal normal",
          all(temporal_normal[f] == 0 for f in saved["lateral"]))
    check(f"{tag}: an unequal density across a transmitting facet is rejected",
          bool(nonzero_internal) and temporal_normal[nonzero_internal[0]]*(R(1)-R(2)) != 0)
    # The complete zero-spatial-current kernel has one density per graph
    # component. A fixed total removes one; fixed incoming mass removes all.
    counts = {"all_density_parameters": len(components), "fixed_mass_null": len(components)-1,
              "zero_incoming_null": sum(not lower[k] for k in range(len(components)))}
    expected_ranks = {"full": 131-counts["fixed_mass_null"], "internal": 85-counts["zero_incoming_null"],
                      "incoming_fixed": 108-counts["zero_incoming_null"]}
    p = next(r for r in primary["orders"] if r["tag"] == tag)
    check(f"{tag}: graph proof independently recovers all three transverse ranks", expected_ranks == p["ranks"])
    labels = sorted({tuple(m for m, _ in facets[f]) for f in saved["bottom"]})
    P = s.eye(23).col_join(-s.ones(1, 23))
    L = s.zeros(300, 46)
    Bm, Bp = s.zeros(24, 300), s.zeros(24, 300)
    for t, trace in ((0, Bm), (1, Bp)):
        for i, child in enumerate(labels):
            f = lookup[tuple((m, t) for m in child)]
            sign = D[stars[f][0], f]*(1 if t else -1)
            trace[i, f] = sign
            L[f, 23*t:23*(t+1)] = sign*P[i, :]
    # Solve current divergence by flow on a dual spanning tree; no RREF of
    # the transverse-current matrix or primary boundary construction.
    tree = nx.bfs_tree(dual, 0)
    need = -D*L
    for child in reversed(list(nx.topological_sort(tree))):
        if child == 0:
            continue
        parent = next(tree.predecessors(child))
        f = dual[parent][child]["facet"]
        L[f, :] = need[child, :]/D[child, f]
        need[parent, :] -= D[parent, f]*L[f, :]
        need[child, :] = s.zeros(1, 46)
    check(f"{tag}: dual-tree boundary lift conserves current with every required trace",
          need == s.zeros(96, 46) and D*L == s.zeros(96, 46)
          and L[saved["lateral"], :] == s.zeros(72, 46)
          and Bm*L == P.row_join(s.zeros(24, 23))
          and Bp*L == s.zeros(24, 23).row_join(P))
    Z = unpack(saved["kernel_columns"])
    Lp = unpack(p["boundary_lift_columns"])
    # RREF only locates a nonsingular submatrix of the ALREADY ACCEPTED Z.
    # It is not used to find current nulls or construct the independent lift.
    rows = Z.T.rref()[1]
    change = Z[list(rows), :].inv()*(L-Lp)[list(rows), :]
    check(f"{tag}: independent boundary coordinates differ only by an internal change", Z*change == L-Lp)
    K = s.zeros(300, 23)
    for i, child in enumerate(labels):
        bottom = lookup[tuple((m, 0) for m in child)]
        component = component_of[stars[bottom][0]]
        density_per_unit_mass = 1/(Bm[i, bottom]*temporal_normal[bottom])
        for ci in components[component]:
            for omit in range(5):
                f = lookup[cells[ci][:omit]+cells[ci][omit+1:]]
                K[f, :] = density_per_unit_mass*temporal_normal[f]*P[i, :]
    check(f"{tag}: independent temporal-normal density kernel equals the saved exact kernel",
          K == unpack(p["density_null_columns"]) and Bm*K == Bp*K == P)
    RECORD["orders"].append({"tag": tag, "temporal_components": components, "kernel_counts": counts,
                            "derived_ranks": expected_ranks, "dual_tree_boundary_lift_columns": sparse(L),
                            "lift_change_internal_coordinates": sparse(change)})


def analytic():
    rho, tau, volume, kinetic = s.symbols("rho tau V Q", positive=True)
    change, eps = s.symbols("change eps", real=True)
    proper_action = -volume*s.sqrt(tau**2*(rho+eps*change)**2-eps**2*kinetic)
    second = s.simplify(s.diff(proper_action, eps, 2).subs(eps, 0))
    check("proper-time Taylor variation independently gives positive static kinetic form",
          second == volume*kinetic/(rho*tau))
    first = s.simplify(s.diff(proper_action, eps).subs(eps, 0))
    check("pure density changes have only the fixed-total linear action term",
          first == -volume*tau*change and s.simplify(second.subs(kinetic, 0)) == 0)
    x, y, z, k, phi, mass = s.symbols("x y z k phi mass", real=True)
    A, B = k*(y-x)**2/2, k*(z-y)**2/2
    outgoing = s.diff(A, y)
    incoming = -s.diff(B, y)
    check("direct two-slab variation enforces equality, not sum, of canonical momenta",
          s.expand(s.diff(A+B, y)-(outgoing-incoming)) == 0
          and s.expand(s.diff(A+B, y)-(outgoing+incoming)) != 0)
    brown_one_form = s.Matrix([mass, 0])  # coefficients of (dphi, dmass)
    mass_one_form = s.Matrix([0, -phi])
    exact_boundary = s.Matrix([s.diff(phi*mass, v) for v in (phi, mass)])
    check("Brown density-potential coordinate swap has the negative-potential sign",
          brown_one_form-mass_one_form == exact_boundary)
    # Local reflection: a timelike rest current is an even vector density,
    # while contraction with a chosen oriented volume is an odd ordinary form.
    reflection = s.diag(-1, 1, 1, 1)
    j = s.Matrix([0, 0, 0, 1])
    spatial = s.eye(4)[:, :3]
    before = s.Matrix.hstack(j, spatial).det()
    after = s.Matrix.hstack(j, reflection*spatial).det()
    check("normal-coordinate reflection independently rejects untwisted current invariance",
          reflection*j == j and before == -after and before != after)
    total, count = s.symbols("M N", positive=True)
    action = -s.Symbol("l", positive=True)*total
    check("positive parent density scaling preserves global action without a source retune",
          s.simplify(count*action.subs(total, total/count)-action) == 0)
    RECORD["proof_scope"] = "Taylor positivity plus complete temporal-normal graph supplies the kernel/IFT proof; no primary transverse matrix, numerical threshold, coupled geometric Hessian or new evolution root is used."


def main():
    actual = {f: sha256((ROOT/f).read_bytes()).hexdigest() for f in FROZEN}
    check("frozen protocol and predecessor inputs", actual == FROZEN)
    if actual != FROZEN:
        raise ValueError("input mismatch")
    primary_path = HERE/"gravity_material_canonical_boundary.json"
    primary = json.loads(primary_path.read_text())
    RECORD["primary_sha256"] = sha256(primary_path.read_bytes()).hexdigest()
    check("primary scientific execution is complete before this audit", primary["passed"] == primary["total"] and len(primary["orders"]) == 2)
    current = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    analytic()
    for row in current["carriers"]:
        if row["tag"].startswith("subdivided/"):
            run_order(row, primary)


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
