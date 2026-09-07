#!/usr/bin/env python3
"""Independent first-gradient differences of every coupled Hessian block."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import traceback

import mpmath as mp
import numpy as np
import sympy as sp
import verify_gravity_intrinsic_fine_product_action as fine

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_joint_current_legendre_adversarial.json"
CHECKPOINT = HERE / "gravity_joint_current_legendre_adversarial_checkpoint.json"
FROZEN = {
    "reproducible/gravity_joint_current_legendre.json":
        "1190f37b5238a5c3d3b730e66668b5c31f35dd8515eb65cbee277efb89421467",
    "docs/gravity/gravity_joint_current_legendre_protocol.md":
        "357cc057b7c60a9637ae6e21cddbba73ae3c9461df5f10aecc70b77e25c4ad4d",
    "reproducible/verify_gravity_intrinsic_fine_product_action.py":
        "726e07906f5dd374eb4e4f9d95e83b9dde62337b349855d1992b34f78c02b667",
    "reproducible/verify_gravity_600cell_refined_h4_stationary_fill.py":
        "89aab727792e20a81e7577e0425f8fa4b1e84e2a7ae66caa9e79a4aebf3581e7",
    "reproducible/gravity_intrinsic_fine_initial_metric.json":
        "af41dc5073d6c41801aacb123afa25e7942daeb652d959299b2b1fd4887e9c4f",
    "reproducible/gravity_material_current_carrier.json":
        "28746b4f66161d1ed05c0f64960049fa76d8bbf541cf126b2e4a6487ee30e8cb",
    "reproducible/gravity_material_canonical_boundary.json":
        "26f3cee4f2516fc961087b696785f748f5789d2d9a23b81aed5589a84e779de9",
}
GEO = fine.VARIABLES
INDEX = {key: i for i, key in enumerate(GEO)}
CHECKS = {}
RECORD = {"protocol_commit": "058b000", "primary_artifact_commit": "b3aea55",
          "independent_scope_commit": "ff2442f", "orders": [],
          "execution_completed": False, "dps": 90, "steps": ["1e-16", "5e-17"]}


def txt(x):
    return mp.nstr(x, 75)


def checkpoint():
    RECORD["checks"] = CHECKS
    RECORD["passed"], RECORD["total"] = sum(CHECKS.values()), len(CHECKS)
    CHECKPOINT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate check")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)
    checkpoint()
    if not condition:
        raise AssertionError(label)


def frob(A):
    return mp.sqrt(mp.fsum(abs(x)**2 for x in A))


def relative(A, B):
    return max(abs(a-b)/max(1, abs(b)) for a, b in zip(A, B))


def rational(x):
    return mp.mpf(int(sp.numer(x)))/int(sp.denom(x))


def convert(A):
    return mp.matrix([[rational(A[i, j]) for j in range(A.cols)] for i in range(A.rows)])


def point(vertex):
    mask, t = vertex
    return sp.Matrix([sp.Rational(int(bool(mask & (1 << k))), mask.bit_count())
                      for k in (1, 2, 3)]+[t])


def reconstruct(current, boundary):
    facets = [tuple(map(tuple, f)) for f in current["facets"]]
    index = {f: i for i, f in enumerate(facets)}
    columns = boundary["boundary_lift_columns"]+current["kernel_columns"]
    basis = sp.zeros(300, 131)
    for j, col in enumerate(columns):
        for i, v in col:
            basis[i, j] = sp.Rational(v)
    normals = []
    for f in facets:
        xs = [point(v) for v in f]
        tangent = sp.Matrix.hstack(*(x-xs[0] for x in xs[1:]))
        normals.append([(-1)**a*tangent.extract([i for i in range(4) if i != a], range(3)).det()/6
                        for a in range(4)])
    result = {}
    recovered = True
    for saved in current["cells"]:
        cell = tuple(map(tuple, saved))
        ids = [index[cell[:i]+cell[i+1:]] for i in range(5)]
        N = sp.Matrix([normals[i] for i in ids])
        B = N[:4, :].inv()*basis[ids[:4], :]
        recovered &= N*B == basis[ids, :]
        xs = [point(v) for v in cell]
        E = sp.Matrix.hstack(*(x-xs[0] for x in xs[1:]))
        active = [i for i in range(131) if any(B[:, i])]
        result[cell] = (convert(E.inv()), rational(abs(E.det())/24),
                        convert(B[:, active]), active)
    check(f"{current['tag']}: independent normal-flux reconstruction recovers all five traces", recovered)
    return result


def differenced_jacobian(function, x, scales):
    columns = []
    for i, scale in enumerate(scales):
        estimates = []
        for relative_step in (mp.mpf("1e-16"), mp.mpf("5e-17")):
            h = relative_step*scale
            plus, minus = x.copy(), x.copy()
            plus[i] += h
            minus[i] -= h
            estimates.append((function(plus)-function(minus))/(2*h))
        columns.append((4*estimates[1]-estimates[0])/3)
    return mp.matrix([[col[i] for col in columns] for i in range(len(columns[0]))])


def calibrate():
    # Gradient of 2*x^2 + 3*x*y + y^4 has known mixed and nonlinear derivatives.
    def gradient(x):
        a, b = x
        return mp.matrix([4*a+3*b, 3*a+4*b**3])
    x = mp.matrix([mp.mpf(2)/7, mp.mpf(3)/5])
    expected = mp.matrix([[4, 3], [3, 12*x[1]**2]])
    error = relative(differenced_jacobian(gradient, x, [1, 1]), expected)
    RECORD["polynomial_calibration_error"] = txt(error)
    check("known polynomial mixed-gradient difference control", error < mp.mpf("1e-50"))


def local_first_gradient(cell, qbase, reference):
    Einv, V, B, active = reference
    keys = [fine.p["edge_coordinate"](cell[a], cell[b])[0] for a, b in combinations(range(5), 2)]
    where = {key: i for i, key in enumerate(keys)}
    cached = {}

    def metric(q):
        squared = fine.p["simplex_squared"](cell, q)
        gram = mp.matrix([[(squared[0][i]+squared[0][j]-squared[i][j])/2
                           for j in range(1, 5)] for i in range(1, 5)])
        return Einv.T*gram*Einv

    baseG = metric(qbase)
    Q = []
    for key in keys:
        changed = qbase.copy()
        changed[key] += 1
        Q.append(metric(changed)-baseG)

    def first(args):
        signature = tuple(args[:10])
        if signature not in cached:
            q = dict(zip(keys, signature))
            squared = fine.p["simplex_squared"](cell, q)
            theta = fine.p["angle_record"](squared)[0]
            gg = mp.matrix(10, 1)
            for hinge, angle in theta.items():
                states = tuple(cell[i] for i in hinge)
                _, derivative = fine.p["triangle_area_and_derivatives"](states, q)
                for key, value in derivative:
                    gg[where[key]] += -mp.j*14400*angle*value
            cached[signature] = (gg, metric(q))
        gg, G = cached[signature]
        j = mp.matrix(args[10:])
        speed = mp.sqrt(-(j.T*G*j)[0])
        if not (mp.im(speed) == 0 and speed > 0):
            raise ValueError("independent difference left timelike current domain")
        result = mp.matrix(14, 1)
        for i in range(10):
            result[i] = gg[i]+8*mp.pi*V*(j.T*Q[i]*j)[0]/(2*speed)
        for i, value in enumerate(8*mp.pi*V*G*j/speed):
            result[10+i] = value
        return result

    x = mp.matrix([qbase[k] for k in keys]+[0, 0, 0, 6])
    return keys, first, x, B, active


def independent_hessian(comb, q, reference):
    gradient, H = mp.matrix(296, 1), mp.matrix(296, 296)
    for count, cell in enumerate(comb["simplices"], 1):
        keys, first, x, B, active = local_first_gradient(cell, q, reference[cell])
        local = differenced_jacobian(first, x, [abs(q[k]) for k in keys]+[6]*4)
        g = first(x)
        # Exact fixed linear scatter into all 296 global coordinates.
        rows = [INDEX[k] for k in keys]+[165+i for i in active]
        pullback = mp.matrix(14, len(rows))
        for i in range(10):
            pullback[i, i] = 1
        for i in range(4):
            for j in range(len(active)):
                pullback[10+i, 10+j] = B[i, j]
        block = pullback.T*local*pullback
        vector = pullback.T*g
        for a, ia in enumerate(rows):
            gradient[ia] += vector[a]
            for b, ib in enumerate(rows):
                H[ia, ib] += block[a, b]
        if count % 8 == 0:
            RECORD["live_stage"] = {"order": list(comb["order"]), "local_blocks": count, "total": 96}
            checkpoint()
            print(f"[INFO] independent order={comb['order']}: {count}/96 complete first-gradient blocks", flush=True)
    # The per-simplex angles do not include hinge base angles; retain them all.
    for row in comb["triangles"]:
        states = row["states"]
        keys = [fine.p["edge_coordinate"](states[a], states[b])[0] for a, b in combinations(range(3), 2)]
        base = mp.pi if len({t for _, t in states}) == 1 else 2*mp.pi

        def first(args):
            _, derivative = fine.p["triangle_area_and_derivatives"](states, dict(zip(keys, args)))
            return mp.matrix([-mp.j*row["count"]*base*v for _, v in derivative])

        x = mp.matrix([q[k] for k in keys])
        block = differenced_jacobian(first, x, list(map(abs, x)))
        g = first(x)
        for a, ka in enumerate(keys):
            ia = INDEX[ka]
            gradient[ia] += g[a]
            for b, kb in enumerate(keys):
                H[ia, INDEX[kb]] += block[a, b]
    scales = [q[k] for k in GEO]+[mp.mpf(1)]*131
    for i in range(296):
        for j in range(296):
            H[i, j] *= scales[i]*scales[j]
        gradient[i] *= scales[i]
        if i < 165:
            H[i, i] += gradient[i]
    return gradient, H


def main():
    mp.mp.dps = 90
    actual = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = actual
    check("all frozen primary and independent inputs", actual == FROZEN)
    fine.p = fine.primitives()
    calibrate()
    initial = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    carrier = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    boundaries = json.loads((HERE/"gravity_material_canonical_boundary.json").read_text())
    primary = json.loads((HERE/"gravity_joint_current_legendre.json").read_text())
    check("primary execution is terminal and complete", primary["execution_completed"] and primary["passed"] == primary["total"] == 28)
    populations = {fine.mask(r["label"]): r["population"] for r in initial["types"]}
    lengths = {tuple(fine.mask(t) for t in k.split("|")): mp.mpf(v)
               for k, v in initial["selected"]["120"]["edge_lengths"].items()}
    q = fine.product(lengths, mp.mpf("0.001"))
    for order, tag in zip(fine.ORDERS, ("subdivided/forward", "subdivided/reverse")):
        current = next(r for r in carrier["carriers"] if r["tag"] == tag)
        boundary = next(r for r in boundaries["orders"] if r["tag"] == tag)
        comparison = next(r for r in primary["orders"] if r["tag"] == tag)
        comb = fine.incidence(order, populations)
        ref = reconstruct(current, boundary)
        gradient, H = independent_hessian(comb, q, ref)
        expected = mp.matrix(comparison["full_hessian"])
        gexpected = mp.matrix(comparison["gradient"])
        column_errors = [relative(H[:, i], expected[:, i]) for i in range(296)]
        entry_error = max(column_errors)
        row = {"tag": tag, "every_column_relative_errors": list(map(txt, column_errors)),
               "all_entry_relative_error": txt(entry_error),
               "gradient_relative_error": txt(relative(gradient, gexpected)),
               "reciprocity_relative_error": txt(relative(H, H.T))}
        RECORD["orders"].append(row)
        checkpoint()
        check(f"{tag}: independent full first gradient and every Hessian entry", max(entry_error, relative(gradient, gexpected)) < mp.mpf("1e-28"))
        check(f"{tag}: independently assembled coupled Hessian reciprocal", relative(H, H.T) < mp.mpf("1e-28"))
        H = H.apply(mp.re)
        reduced = H[:211, :211]-H[:211, 211:]*(H[211:, 211:]**-1)*H[211:, :211]
        internal = [i for i, k in enumerate(GEO) if k[0] in ("cross", "rho")]
        old = [i for i, k in enumerate(GEO) if k[0] == "old"]+list(range(165, 188))
        new = [i for i, k in enumerate(GEO) if k[0] == "new"]+list(range(188, 211))
        rows, cols = internal+old, internal+new
        J = mp.matrix([[(1 if a < 65 else -1)*reduced[i, j] for j in cols] for a, i in enumerate(rows)])
        primaryJ = mp.matrix(comparison["reduced_canonical_matrix"])
        schur_error = relative(J, primaryJ)
        row["schur_all_entry_relative_error"] = txt(schur_error)
        row["reduced_canonical_matrix"] = [[txt(J[i, j]) for j in range(138)] for i in range(138)]
        check(f"{tag}: every current-eliminated canonical entry agrees", schur_error < mp.mpf("1e-28"))
        rscale = [max(abs(J[i, j]) for j in range(138)) or mp.mpf(1) for i in range(138)]
        cscale = [max(abs(J[i, j]/rscale[i]) for i in range(138)) or mp.mpf(1) for j in range(138)]
        A = mp.matrix([[J[i, j]/rscale[i]/cscale[j] for j in range(138)] for i in range(138)])
        array = np.array(A.tolist(), dtype=float)
        candidate = np.linalg.inv(array)
        R = mp.matrix([[mp.mpf(float(v)) for v in r] for r in candidate])
        defect = frob(mp.eye(138)-R*A)
        scaled_diff = mp.matrix([[(J[i, j]-primaryJ[i, j])/rscale[i]/cscale[j]
                                 for j in range(138)] for i in range(138)])
        row["inverse_residual_frobenius"] = txt(defect)
        row["inverse_times_primary_difference_bound"] = txt(frob(R)*frob(scaled_diff))
        checkpoint()
        check(f"{tag}: independent stored inverse resolves beyond derivative disagreement",
              defect < mp.mpf("0.1") and frob(R)*frob(scaled_diff) < mp.mpf("1e-8"))
    RECORD["scope"] = "Independent numerical first-gradient derivative audit, not interval certification, nonlinear evolution, waves or a selected clock."


if __name__ == "__main__":
    try:
        main()
        RECORD["execution_completed"] = True
    except Exception:
        RECORD["exception"] = traceback.format_exc()
        CHECKS["execution completed without exception"] = False
        print(RECORD["exception"], flush=True)
    checkpoint()
    OUTPUT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}", flush=True)
    raise SystemExit(0 if RECORD["execution_completed"] and all(CHECKS.values()) else 1)
