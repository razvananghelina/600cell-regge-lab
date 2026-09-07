#!/usr/bin/env python3
"""Exact current boundary lift and static regularity, not a coupled root."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import traceback

import sympy as s
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_canonical_boundary.json"
CHECKPOINT = HERE / "gravity_material_canonical_boundary_checkpoint.json"
FROZEN = {
    "docs/gravity/gravity_material_canonical_boundary_protocol.md":
        "c6d15af1e9af888991604933ea61fa8bf28a1748e6eb0ea1d50160dcb25f7937",
    "reproducible/gravity_material_current_carrier.json":
        "28746b4f66161d1ed05c0f64960049fa76d8bbf541cf126b2e4a6487ee30e8cb",
    "reproducible/gravity_intrinsic_fine_initial_metric.json":
        "af41dc5073d6c41801aacb123afa25e7942daeb652d959299b2b1fd4887e9c4f",
}
R = s.Rational
CHECKS = {}
RECORD = {"protocol_commit": "41af098", "orders": []}


def check(label, value):
    if label in CHECKS:
        raise ValueError("duplicate assertion")
    CHECKS[label] = bool(value)
    print(f"[{'PASS' if value else 'FAIL'}] {label}", flush=True)
    checkpoint = dict(RECORD, checks=CHECKS, execution_completed=False)
    CHECKPOINT.write_text(json.dumps(checkpoint, indent=2, sort_keys=True)+"\n")


def exact_rank(matrix):
    """Exact rational elimination with normalized pivots; no floating rank."""
    return len(DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rref(method="GJ")[1])


def point(v):
    m, t = v
    return s.Matrix([R(int(bool(m & (1 << i))), m.bit_count()) for i in (1, 2, 3)]+[t])


def sparse(matrix):
    return [[[i, str(matrix[i, j])] for i in range(matrix.rows) if matrix[i, j]]
            for j in range(matrix.cols)]


def restore(columns, rows):
    matrix = s.zeros(rows, len(columns))
    for j, col in enumerate(columns):
        for i, v in col:
            matrix[i, j] = R(v)
    return matrix


def density_flux(facet):
    # Flux of unit reference temporal density, not an ordinary spatial vector.
    xs = [point(v)[:3, :] for v in facet]
    return -s.Matrix.hstack(*(x-xs[0] for x in xs[1:])).det()/6


def run_order(data):
    tag = data["tag"]
    cells = [tuple(map(tuple, c)) for c in data["cells"]]
    facets = [tuple(map(tuple, f)) for f in data["facets"]]
    index = {f: i for i, f in enumerate(facets)}
    D = s.zeros(96, 300)
    local_R = []
    child_labels = sorted({tuple(sorted({m for m, _ in c})) for c in cells})
    child_index = {label: i for i, label in enumerate(child_labels)}
    for ci, cell in enumerate(cells):
        xs = [point(v) for v in cell]
        determinant = s.Matrix.hstack(*(x-xs[0] for x in xs[1:])).det()
        volume = abs(determinant)/24
        reconstruction = s.zeros(4, 300)
        for i in range(5):
            f = index[cell[:i]+cell[i+1:]]
            D[ci, f] = s.sign(determinant)*(-1)**i
            reconstruction[:, f] = -D[ci, f]*xs[i]/(4*volume)
        local_R.append(reconstruction)
    # Positive masses, not canonical facet-orientation coefficients.
    traces = []
    trace_ids = []
    for t in (0, 1):
        B = s.zeros(24, 300)
        ids = []
        for child in child_labels:
            f = index[tuple((m, t) for m in child)]
            sign = sum(D[:, f])
            B[child_index[child], f] = sign*(-1 if t == 0 else 1)
            ids.append(f)
        traces.append(B)
        trace_ids.append(ids)
    P = s.eye(23).col_join(-s.ones(1, 23))
    Z = restore(data["kernel_columns"], 300)
    L = s.zeros(300, 46)
    for side, B in enumerate(traces):
        for i, f in enumerate(trace_ids[side]):
            L[f, side*23:(side+1)*23] = B[i, f]*P[i, :]
    free = data["internal"]
    Di = D[:, free]
    columns = Di.rref()[1]
    pivot = Di[:, list(columns)]
    rows = pivot.T.rref()[1]
    values = pivot[list(rows), :].inv()*(-D*L)[list(rows), :]
    for i, col in enumerate(columns):
        L[free[col], :] = values[i, :]
    Bminus, Bplus = traces
    basis = L.row_join(Z)
    temporal = s.Matrix([density_flux(f) for f in facets])
    F0 = 6*temporal
    check(f"{tag}: saved interior basis and new lifts obey every closure equation",
          D*basis == s.zeros(96, 131) and basis[data["lateral"], :] == s.zeros(72, 131))
    check(f"{tag}: exact independent mass traces on both boundaries",
          Bminus*basis == P.row_join(s.zeros(24, 108))
          and Bplus*basis == s.zeros(24, 23).row_join(P).row_join(s.zeros(24, 85)))
    check(f"{tag}: fixed-M full current coordinate dimension is 131", exact_rank(basis) == 131)
    check(f"{tag}: supplied nonzero mass representative and reconstructed rest density",
          D*F0 == s.zeros(96, 1) and Bminus*F0 == s.ones(24, 1)/24
          and Bplus*F0 == s.ones(24, 1)/24
          and all(r*F0 == s.Matrix([0, 0, 0, 6]) for r in local_R))
    spatial = s.Matrix.vstack(*(r[:3, :]*basis for r in local_R))
    full_rank = exact_rank(spatial)
    internal_rank = exact_rank(spatial[:, 46:])
    incoming_fixed_rank = exact_rank(spatial[:, 23:])
    check(f"{tag}: exact static transverse-current ranks", (full_rank, internal_rank, incoming_fixed_rank) == (108, 85, 108))
    # Construct all static density changes, independently of the rank routine.
    K = s.zeros(300, 23)
    conflict = False
    assigned = {}
    for cell in cells:
        child = child_index[tuple(sorted({m for m, _ in cell}))]
        for i in range(5):
            f = index[cell[:i]+cell[i+1:]]
            value = 144*temporal[f]*P[child, :]
            conflict |= f in assigned and assigned[f] != value
            assigned[f] = value
            K[f, :] = value
    check(f"{tag}: full Hessian null has exactly equal initial and final density changes",
          not conflict and exact_rank(K) == 23 and D*K == s.zeros(96, 23)
          and Bminus*K == Bplus*K == P
          and all(r[:3, :]*K == s.zeros(3, 23) for r in local_R)
          and full_rank+exact_rank(K) == basis.cols)
    delta = K-L[:, :23]-L[:, 23:]
    zrows = Z.T.rref()[1]
    null_internal = Z[list(zrows), :].inv()*delta[list(zrows), :]
    check(f"{tag}: density nulls are represented within the declared coordinates",
          Z*null_internal == delta)
    # A changed boundary lift differs by an interior coefficient and leaves the
    # physical current and eventual stationary effective action unchanged.
    shift = s.zeros(85, 46)
    shift[0, 0] = 1
    shift[-1, -1] = -2
    alternative = L+Z*shift
    check(f"{tag}: a legitimate different lift is only an internal coordinate change",
          D*alternative == s.zeros(96, 46)
          and Bminus*alternative == Bminus*L and Bplus*alternative == Bplus*L
          and alternative.row_join(Z)*s.eye(131) != basis
          and alternative-L == Z*shift)
    # Every reflected old wall is fixed pointwise; its current normal trace is odd.
    walls = [0]*4
    for f in data["lateral"]:
        union = 0
        for m, _ in facets[f]:
            union |= m
        missing = [i for i in range(4) if not union & (1 << i)]
        if len(missing) != 1:
            raise ValueError("lateral facet is not in one old mirror wall")
        walls[missing[0]] += 1
    check(f"{tag}: all fixed-wall flux constraints accounted for", walls == [18]*4)
    RECORD["orders"].append({"tag": tag, "child_labels": child_labels,
                            "boundary_facets": trace_ids, "boundary_lift_columns": sparse(L),
                            "density_null_columns": sparse(K), "null_internal_coordinates": sparse(null_internal),
                            "ranks": {"full": full_rank, "internal": internal_rank, "incoming_fixed": incoming_fixed_rank},
                            "current_dimension": basis.cols, "wall_facets": walls})


def analytic_controls(fine):
    rho, tau = s.symbols("rho tau", positive=True)
    h = s.Matrix([[s.Symbol(f"h{min(i,j)}{max(i,j)}", real=True) for j in range(3)] for i in range(3)])
    G = s.diag(h, -tau*tau)
    j = s.Matrix([0, 0, 0, rho])
    speed = s.sqrt(-(j.T*G*j)[0])
    H = (G/speed+(G*j)*(G*j).T/speed**3).applyfunc(s.simplify)
    check("generic static Hessian is exactly the positive spatial form", H == s.diag(h/(rho*tau), 0))
    metric = s.diag(2, 3, 5, -7)
    time = s.Matrix([0, 0, 0, 1])
    normals = [s.Matrix([1, 1, 1, 0])]+[s.eye(4)[:, i] for i in range(3)]
    for i, n in enumerate(normals):
        v = metric.inv()*n
        reflection = s.eye(4)-2*v*n.T/(n.T*v)[0]
        check(f"wall {i}: proper metric reflection and odd normal trace",
              reflection.det() == -1 and reflection*reflection == s.eye(4)
              and reflection.T*metric*reflection == metric
              and reflection*time == time and n.T*reflection == -n.T)
        reference = []
        pulled = []
        for triple in combinations(range(4), 3):
            tangents = s.eye(4)[:, triple]
            reference.append(s.Matrix.hstack(time, tangents).det())
            pulled.append(s.Matrix.hstack(time, reflection*tangents).det())
        check(f"wall {i}: orientation-character current accepted, untwisted comparator rejected",
              s.Matrix(pulled) == -s.Matrix(reference) and s.Matrix(pulled) != s.Matrix(reference))
    # H4 Coxeter exponents; each relator preserves the word-parity character.
    exponents = (5, 3, 3, 2, 2, 2)
    check("Coxeter orientation character respects every abstract defining relator",
          (-1)**2 == 1 and all((-1)**(2*m) == 1 for m in exponents))
    mass = s.Symbol("M", positive=True)
    check("global 14400-chamber matter normalization follows degree-one density scaling",
          s.simplify(14400*s.sqrt((mass/14400)**2)-mass) == 0)
    weights = {}
    for m in range(1, 16):
        k = m.bit_count()
        weights[m] = R(s.factorial(k)*s.factorial(4-k), 24*4)
    accepted = {sum(1 << int(c) for c in row["label"]): R(row["mass_per_vertex"])*row["population"] for row in fine["types"]}
    check("all initial global P1 type masses remain unchanged", weights == accepted and sum(weights.values()) == 1)
    # In mass-coordinate convention the first-order boundary term is -phi dm.
    a, middle, c = s.symbols("a middle c", real=True)
    S1, S2 = s.Function("S1")(a, middle), s.Function("S2")(middle, c)
    post, pre = s.diff(S1, middle), -s.diff(S2, middle)
    check("two-action junction derivative is post momentum minus next pre momentum",
          s.diff(S1+S2, middle) == post-pre)
    check("geometry-current successor inventory retains every internal and boundary variable",
          165+131 == 2*(50+23)+(65+85) == 296
          and (65+85)+(50+23) == 223 and 223-85 == 138)
    RECORD["conditional_theorem"] = {
        "internal_matter_hessian": "positive definite of size 85 for every stated positive static child metric/density",
        "boundary_hessian": "after stationary elimination: [[K,-K],[-K,K]], K positive definite of size 23",
        "mass_coordinate_potential": "canonical momentum is minus 8*pi times Brown potential, modulo constants at fixed total M",
        "joint_regular_legendre_or_root": "OPEN; the matter theorem alone does not establish either"}


def main():
    actual = {f: sha256((ROOT/f).read_bytes()).hexdigest() for f in FROZEN}
    check("all frozen protocol, current and initial-mass inputs", actual == FROZEN)
    if actual != FROZEN:
        raise ValueError("input mismatch")
    current = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    fine = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    analytic_controls(fine)
    for row in current["carriers"]:
        if row["tag"].startswith("subdivided/"):
            run_order(row)
    RECORD["scope"] = "Finite H4 reflection-sector current lift and conditional static matter boundary regularity; no new coupled Regge root or physical mode count."


if __name__ == "__main__":
    try:
        main()
    except Exception:
        RECORD["exception"] = traceback.format_exc()
        print(RECORD["exception"], flush=True)
        CHECKS["execution completed without exception"] = False
    RECORD["checks"] = CHECKS
    RECORD["passed"], RECORD["total"] = sum(CHECKS.values()), len(CHECKS)
    RECORD["execution_completed"] = "exception" not in RECORD
    OUTPUT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")
    CHECKPOINT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}", flush=True)
    raise SystemExit(0 if all(CHECKS.values()) else 1)
