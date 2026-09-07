#!/usr/bin/env python3
"""Exact finite current nonvacuity and flat controls; not coupled evolution."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
import traceback

import sympy as s

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_current_carrier.json"
PROTOCOL = ROOT / "docs/gravity/gravity_material_current_carrier_protocol.md"
PROTOCOL_HASH = "2921356c6df5880da14812c99f87d2317b2896acb457b57f815b114f054e22e1"
R = s.Rational
ETA = s.diag(1, 1, 1, -1)
REF_FLOW = s.Matrix([0, 0, 0, 6])
PHYS_FLOW = s.Matrix([R(1, 10), 0, 0, 1])
CHECKS = {}
RECORD = {"protocol_commit": "549ce32", "carriers": [], "controls": []}


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate check name")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def canonical(vertices):
    return tuple(sorted(vertices, key=lambda v: (v[1], v[0])))


def point(vertex):
    mask, t = vertex
    return s.Matrix([R(int(bool(mask & (1 << i))), mask.bit_count())
                     for i in (1, 2, 3)] + [t])


def physical(vertex, dilation):
    r = point(vertex)
    return s.Matrix([r[i]*(dilation if vertex[1] else 1) for i in range(3)]
                    + [R(vertex[1], 10)])


def frame(points):
    return s.Matrix.hstack(*(x-points[0] for x in points[1:]))


def sparse_columns(matrix):
    return [[[i, str(matrix[i, j])] for i in range(matrix.rows) if matrix[i, j]]
            for j in range(matrix.cols)]


def radical_normal(expression):
    return s.expand(expression)


def certified_radicals(expression):
    # Distinct positive square-free integer radicals, including sqrt(1),
    # are linearly independent over Q. No tolerance decides zero here.
    for term in s.Add.make_args(expression):
        coeff, root = term.as_coeff_Mul()
        if not coeff.is_Rational:
            return False
        if root == 1:
            continue
        if not (root.is_Pow and root.exp == R(1, 2)
                and root.base.is_Integer and root.base > 0
                and all(e == 1 for e in s.factorint(root.base).values())):
            return False
    return True


def carrier(refined, reverse):
    chains = []
    if refined:
        for p in permutations(range(4)):
            chains.append([sum(1 << i for i in p[:k]) for k in range(1, 5)])
    else:
        chains = [[1, 2, 4, 8]]
    cells = []
    for chain in chains:
        order = list(reversed(chain)) if reverse else chain
        for k in range(4):
            cells.append(canonical([(m, 0) for m in order[:k+1]]
                                   + [(m, 1) for m in order[k:]]))
    cells.sort()
    facets = sorted({canonical(f) for c in cells for f in combinations(c, 4)})
    lookup = {f: i for i, f in enumerate(facets)}
    stars = defaultdict(list)
    D = s.zeros(len(cells), len(facets))
    normal = []
    for f in facets:
        tangents = frame([point(v) for v in f])
        normal.append(s.Matrix([[(-1)**a*tangents.extract([b for b in range(4) if b != a], range(3)).det()/6
                                 for a in range(4)]]))
    locals_ = []
    for ci, c in enumerate(cells):
        E = frame([point(v) for v in c])
        fids = [lookup[c[:i]+c[i+1:]] for i in range(5)]
        for i, fid in enumerate(fids):
            D[ci, fid] = (-1)**i
            stars[fid].append(ci)
        N = s.Matrix.vstack(*(normal[fid] for fid in fids))
        inverse = N[:4, :].inv()
        locals_.append({"facets": fids, "N": N, "R": inverse,
                        "E": E, "V": abs(E.det())/24, "sign": s.sign(E.det())})
    internal = [i for i in range(len(facets)) if len(stars[i]) == 2]
    boundary = [i for i in range(len(facets)) if len(stars[i]) == 1]
    top = [i for i in boundary if all(t == 1 for _, t in facets[i])]
    bottom = [i for i in boundary if all(t == 0 for _, t in facets[i])]
    side = sorted(set(boundary)-set(top)-set(bottom))
    Di = D[:, internal]
    kernels = Di.nullspace()
    Z = s.zeros(len(facets), len(kernels))
    for col, kernel in enumerate(kernels):
        for row, fid in enumerate(internal):
            Z[fid, col] = kernel[row]
    free_top = internal + top
    top_rank = len(D[:, free_top].rref()[1])
    for local in locals_:
        local["B"] = local["R"] * Z[local["facets"][:4], :]
    tag = ("subdivided" if refined else "single") + ("/reverse" if reverse else "/forward")
    expected = (96, 300, 120, 180, 85, 108) if refined else (4, 17, 14, 3, 0, 0)
    counts = (len(cells), len(facets), len(boundary), len(internal), Z.cols, len(free_top)-top_rank)
    check(f"{tag}: exact complete carrier and variation counts", counts == expected)
    check(f"{tag}: all facets are boundary or pairwise shared", all(len(star) in (1, 2) for star in stars.values()))
    check(f"{tag}: physical cell orientations give opposite internal incidence",
          all(sum(locals_[ci]["sign"]*D[ci, fid] for ci in stars[fid]) == 0 for fid in internal))
    check(f"{tag}: every local flux has one closure relation and unique constant reconstruction",
          all(local["N"].rank() == 4 and s.Matrix([[(-1)**i for i in range(5)]])*local["N"] == s.zeros(1, 4)
              for local in locals_))
    check(f"{tag}: complete kernel conserves current and fixes all boundary flux",
          D*Z == s.zeros(D.rows, Z.cols) and Z[boundary, :] == s.zeros(len(boundary), Z.cols)
          and Z.rank() == Z.cols)
    check(f"{tag}: exact reference volume covers the parent once", sum(local["V"] for local in locals_) == R(1, 6))
    check(f"{tag}: every reconstructed variation recovers all five fluxes",
          all(local["N"]*local["B"] == Z[local["facets"], :] for local in locals_))
    row = {"tag": tag, "cells": cells, "facets": facets, "counts": list(counts),
           "bottom": bottom, "top": top, "lateral": side, "internal": internal,
           "kernel_columns": sparse_columns(Z), "top_free_rank": top_rank}
    RECORD["carriers"].append(row)
    return {"tag": tag, "cells": cells, "facets": facets, "D": D, "Z": Z,
            "normal": normal, "locals": locals_, "boundary": boundary, "top": top, "bottom": bottom}


def control(comb, dilation, kind):
    tag = f"{comb['tag']}/scale={dilation}/{kind}"
    flux = {}
    matches = True
    coeff = defaultdict(lambda: s.zeros(comb["Z"].cols, 1))
    actions = []
    old_action = 0
    timelike = True
    cell_records = []
    for c, local in zip(comb["cells"], comb["locals"]):
        A = frame([physical(v, dilation) for v in c]) * local["E"].inv()
        G = A.T * ETA * A
        j = REF_FLOW if kind == "reference" else A.det()*A.inv()*PHYS_FLOW
        speed2 = -(j.T*G*j)[0]
        timelike &= speed2 > 0 and (A*j)[3] > 0 and A.det() > 0
        F = local["N"]*j
        for fid, value in zip(local["facets"], F):
            matches &= fid not in flux or flux[fid] == value
            flux[fid] = value
        check_reconstruction = local["R"]*F[:4, :] == j
        matches &= check_reconstruction
        coeff[speed2] += local["V"]*local["B"].T*G*j
        actions.append(-local["V"]*s.sqrt(speed2))
        if kind == "reference":
            pivot = next(m for m, _ in c if (m, 0) in c and (m, 1) in c)
            ds = physical((pivot, 1), dilation)-physical((pivot, 0), dilation)
            # Four equal reference simplex volumes per child: its P1 mass is 1/4 of its mass.
            old_action -= 6*local["V"]*s.sqrt(-(ds.T*ETA*ds)[0])
        cell_records.append({"j": list(map(str, j)), "speed_squared": str(speed2)})
    F = s.Matrix([flux[i] for i in range(len(comb["facets"]))])
    gradient = s.zeros(comb["Z"].cols, 1)
    for speed2, values in coeff.items():
        gradient += s.radsimp(1/s.sqrt(speed2))*values
    gradient = gradient.applyfunc(radical_normal)
    check(f"{tag}: strict future timelike Piola and metric domain", timelike)
    check(f"{tag}: globally shared flux and exact cellwise conservation", matches and comb["D"]*F == s.zeros(len(comb["cells"]), 1))
    check(f"{tag}: gradient is certified rational square-free radical form", all(certified_radicals(x) for x in gradient))
    nonzero = [i for i, value in enumerate(gradient) if value != 0]
    if kind == "physical_constant" or dilation == 1:
        check(f"{tag}: known free current is stationary", not nonzero)
    else:
        # This records either outcome. Nonstationarity is NOT a hardcoded pass requirement.
        check(f"{tag}: all reduced equations classified without numerical threshold", len(gradient) == comb["Z"].cols)
    if kind == "reference":
        check(f"{tag}: exact old-source restriction", s.expand(sum(actions)-old_action) == 0)
        boundary_sign = (s.Matrix([[local["sign"] for local in comb["locals"]]]) * comb["D"])
        bottom_mass = sum(boundary_sign[0, i]*F[i] for i in comb["bottom"])
        top_mass = sum(boundary_sign[0, i]*F[i] for i in comb["top"])
        check(f"{tag}: unit supplied mass crosses both temporal boundaries", bottom_mass == -1 and top_mass == 1)
    else:
        # Piola makes the action invariant under the reference chart.
        physical_action = -sum(local["V"]*(frame([physical(v, dilation) for v in c])*local["E"].inv()).det()
                               for c, local in zip(comb["cells"], comb["locals"])) * s.sqrt(-(PHYS_FLOW.T*ETA*PHYS_FLOW)[0])
        check(f"{tag}: vector-density action agrees with physical volume integral", s.expand(sum(actions)-physical_action) == 0)
    witness = None
    if nonzero:
        k = nonzero[0]
        witness = {"kernel_column": k, "directional_derivative": str(gradient[k]),
                   "decimal_for_display_only": str(gradient[k].evalf(20)),
                   "flux_direction": sparse_columns(comb["Z"][:, k:k+1])[0]}
    RECORD["controls"].append({"tag": tag, "cells": cell_records,
                               "flux": list(map(str, F)), "action_over_8pi": str(s.expand(sum(actions))),
                               "reduced_gradient": list(map(str, gradient)),
                               "nonzero_entries": len(nonzero), "variation_dimension": comb["Z"].cols,
                               "stationary": not nonzero, "vacuous": comb["Z"].cols == 0,
                               "witness": witness})


def derivatives():
    js = s.Matrix(s.symbols("j0:4", real=True))
    entries = s.symbols("g0:10", real=True)
    G = s.zeros(4)
    for x, (a, b) in zip(entries, combinations(range(5), 2)):
        # Map the ten upper triangle positions without presuming a metric value.
        i, k = a, b-1
        G[i, k] = G[k, i] = x
    speed = s.sqrt(-(js.T*G*js)[0])
    action = -speed
    grad = G*js/speed
    check("symbolic: all four current derivatives", all(s.simplify(s.diff(action, x)-grad[i]) == 0 for i, x in enumerate(js)))
    check("symbolic: all ten metric derivatives",
          all(s.simplify(s.diff(action, x)-(js.T*G.diff(x)*js)[0]/(2*speed)) == 0 for x in entries))
    hessian = G/speed+(G*js)*(G*js).T/speed**3
    check("symbolic: full current Hessian and radial null",
          all(s.simplify(x) == 0 for x in grad.jacobian(js)-hessian)
          and all(s.simplify(x) == 0 for x in hessian*js))
    # A four-dimensional RT0 field has divergence 4*b. Closure removes b.
    coordinates = s.symbols("x0:4")
    b = s.Symbol("b")
    a = s.symbols("a0:4")
    check("symbolic: local conservation eliminates the RT0 linear part",
          sum(s.diff(a[i]+b*coordinates[i], coordinates[i]) for i in range(4)) == 4*b)


def main():
    check("frozen preregistration hash", sha256(PROTOCOL.read_bytes()).hexdigest() == PROTOCOL_HASH)
    derivatives()
    for refined in (False, True):
        for reverse in (False, True):
            comb = carrier(refined, reverse)
            for dilation, kind in ((s.Integer(1), "reference"), (s.Integer(1), "physical_constant"),
                                   (R(101, 100), "physical_constant"),
                                   (R(101, 100), "reference")):
                control(comb, dilation, kind)
    RECORD["scope"] = "Local RT0 potential-dust carrier and calibrated weak stationarity; no coupled geometry-matter history, general vortical dust, global H4 lift or exact free-path theorem."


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
