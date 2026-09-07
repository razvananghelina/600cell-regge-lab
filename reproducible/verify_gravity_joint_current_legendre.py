#!/usr/bin/env python3
"""Full joint Regge-current derivative; primary evidence, not evolution."""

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
OUTPUT = HERE / "gravity_joint_current_legendre.json"
CHECKPOINT = HERE / "gravity_joint_current_legendre_checkpoint.json"
FROZEN = {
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
    "reproducible/gravity_material_canonical_boundary_adversarial.json":
        "a09b922c2d3c10d299888698d34f7cbcf5a413f4858fe2a87bed25bb039a6bd3",
}
CHECKS = {}
RECORD = {"scope": "Primary joint static Legendre derivative; independent acceptance pending.",
          "tau": "0.001", "mass": "1", "orders": [], "execution_completed": False}
PAIRS5 = tuple(combinations(range(5), 2))
GEO = fine.VARIABLES
INDEX = {v: i for i, v in enumerate(GEO)}
OLD = [i for i, v in enumerate(GEO) if v[0] == "old"] + list(range(165, 188))
NEW = [i for i, v in enumerate(GEO) if v[0] == "new"] + list(range(188, 211))
INTERNAL = [i for i, v in enumerate(GEO) if v[0] in ("cross", "rho")]


def checkpoint():
    RECORD["checks"] = CHECKS
    RECORD["passed"], RECORD["total"] = sum(CHECKS.values()), len(CHECKS)
    CHECKPOINT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate assertion")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)
    checkpoint()
    if not condition:
        raise AssertionError(label)


def text(x):
    return mp.nstr(x, 75)


def maxabs(A):
    return max((abs(x) for x in A), default=mp.mpf(0))


def frob(A):
    return mp.sqrt(mp.fsum(abs(x)**2 for x in A))


def submatrix(A, rows, columns):
    return mp.matrix([[A[i, j] for j in columns] for i in rows])


def rational_mp(x):
    return mp.mpf(int(sp.numer(x)))/int(sp.denom(x))


def matrix_mp(A):
    return mp.matrix([[rational_mp(A[i, j]) for j in range(A.cols)] for i in range(A.rows)])


def restore(columns):
    B = sp.zeros(300, len(columns))
    for j, column in enumerate(columns):
        for i, value in column:
            B[i, j] = sp.Rational(value)
    return B


def point(vertex):
    mask, t = vertex
    return sp.Matrix([sp.Rational(int(bool(mask & (1 << k))), mask.bit_count())
                      for k in (1, 2, 3)]+[t])


def gram(squared):
    return mp.matrix([[(squared[0][a]+squared[0][b]-squared[a][b])/2
                       for b in range(1, 5)] for a in range(1, 5)])


def gram_derivative(pair):
    return mp.matrix([[(int(set(pair) == {0, a})+int(set(pair) == {0, b})
                       -int(a != b and set(pair) == {a, b}))/mp.mpf(2)
                      for b in range(1, 5)] for a in range(1, 5)])


def angle_jacobian(squared):
    angles, identity, argument = fine.p["angle_record"](squared)
    G = gram(squared)
    inverse = G**-1
    N = mp.matrix([[-1]*4]+[[int(i == j) for j in range(4)] for i in range(4)])
    W = N*inverse*N.T
    v4 = mp.det(G)/576
    changes = {edge: -N*inverse*gram_derivative(edge)*inverse*N.T for edge in PAIRS5}
    result = {}
    cosine_error = mp.mpf(0)
    for a, b in PAIRS5:
        hinge = tuple(i for i in range(5) if i not in (a, b))
        denominator = mp.sqrt(mp.mpc(16*v4*W[a, a]))*mp.sqrt(mp.mpc(16*v4*W[b, b]))
        factor = -16*v4/denominator
        cosine_error = max(cosine_error, abs(factor*W[a, b]-mp.cos(angles[hinge])))
        sine = mp.sin(angles[hinge])
        if not sine:
            raise ValueError("zero angle sine")
        result[hinge] = {}
        for edge, dW in changes.items():
            dc = factor*(dW[a, b]-W[a, b]*(dW[a, a]/W[a, a]+dW[b, b]/W[b, b])/2)
            result[hinge][edge] = -dc/sine
    return angles, result, max(identity, cosine_error), argument


def calibrate():
    mp.mp.dps = 90
    pts = [mp.matrix(v) for v in ((0, 0, 0, 0), (2, 0, 0, 0), (1, 3, 0, 0),
           (mp.mpf(1)/5, mp.mpf(2)/5, 4, 0),
           (mp.mpf(3)/10, mp.mpf(7)/10, mp.mpf(2)/5, mp.mpf(1)/2))]
    eta = mp.diag([1, 1, 1, -1])
    squared = [[((a-b).T*eta*(a-b))[0] for b in pts] for a in pts]
    _, jac, error, _ = angle_jacobian(squared)
    max_error = mp.mpf(0)
    for edge in PAIRS5:
        step = abs(squared[edge[0]][edge[1]])*mp.mpf("1e-18")
        estimates = []
        for h in (step, step/2):
            values = []
            for sign in (1, -1):
                changed = [row[:] for row in squared]
                a, b = edge
                changed[a][b] = changed[b][a] = squared[a][b]+sign*h
                values.append(fine.p["angle_record"](changed)[0])
            estimates.append({k: (values[0][k]-values[1][k])/(2*h) for k in jac})
        for k in jac:
            fd = (4*estimates[1][k]-estimates[0][k])/3
            max_error = max(max_error, abs(fd-jac[k][edge])/max(1, abs(jac[k][edge])))
    RECORD["calibration"] = {"angle_relative_error": text(max_error), "cosine_identity": text(error)}
    check("generic Minkowski calibration: all 100 angle derivatives", max(max_error, error) < mp.mpf("1e-35"))
    good = np.array([[1., 0.], [0., 1e-9]])
    bad = np.array([[1., 2.], [2., 4.]])
    check("known regular and singular matrix controls precede target spectrum",
          np.linalg.svd(good, compute_uv=False)[-1] > 0
          and np.linalg.matrix_rank(bad) == 1
          and np.linalg.norm(np.eye(2)-np.linalg.inv(good)@good) < 1e-12)


def reference_cells(current, boundary):
    cells = [tuple(map(tuple, c)) for c in current["cells"]]
    facets = [tuple(map(tuple, f)) for f in current["facets"]]
    fids = {facet: i for i, facet in enumerate(facets)}
    basis = restore(boundary["boundary_lift_columns"]).row_join(restore(current["kernel_columns"]))
    result = {}
    for cell in cells:
        xs = [point(v) for v in cell]
        E = sp.Matrix.hstack(*(x-xs[0] for x in xs[1:]))
        V = abs(E.det())/24
        R = sp.zeros(4, 5)
        ids = []
        for i in range(5):
            ids.append(fids[cell[:i]+cell[i+1:]])
            R[:, i] = -sp.sign(E.det())*(-1)**i*xs[i]/(4*V)
        B = R*basis[ids, :]
        active = [k for k in range(131) if any(B[:, k])]
        result[cell] = {"Einv": E.inv(), "V": V,
                        "B": B[:, active], "active": active}
    return result


def action_derivatives(comb, q, ref):
    """Raw q and linear current derivatives, then full log-q conversion."""
    H = mp.matrix(296, 296)
    g = mp.matrix(296, 1)
    angles, derivatives = {}, {}
    max_identity, min_argument = mp.mpf(0), mp.inf
    matter_g = mp.matrix(165, 1)
    matter_action = mp.mpf(0)
    for count, cell in enumerate(comb["simplices"], 1):
        squared = fine.p["simplex_squared"](cell, q)
        theta, jac, error, argument = angle_jacobian(squared)
        max_identity, min_argument = max(max_identity, error), min(min_argument, argument)
        edgekeys = {edge: fine.p["edge_coordinate"](*(cell[i] for i in edge)) for edge in PAIRS5}
        for local_hinge in theta:
            key = cell, fine.canonical(cell[i] for i in local_hinge)
            angles[key] = theta[local_hinge]
            derivatives[key] = {INDEX[edgekeys[e][0]]: edgekeys[e][1]*value
                                for e, value in jac[local_hinge].items()}
        r = ref[cell]
        Einv, B, V = matrix_mp(r["Einv"]), matrix_mp(r["B"]), rational_mp(r["V"])
        G = Einv.T*gram(squared)*Einv
        j = mp.matrix([0, 0, 0, 6])
        Gj = G*j
        speed = mp.sqrt(-(j.T*Gj)[0])
        if not (mp.im(speed) == 0 and speed > 0):
            raise ValueError("reference current outside timelike cone")
        factor = 8*mp.pi*V
        matter_action -= factor*speed
        Hjj = G/speed+(Gj*Gj.T)/speed**3
        cy = B.T*Gj/speed
        yy = B.T*Hjj*B
        for a, ka in enumerate(r["active"]):
            g[165+ka] += factor*cy[a]
            for b, kb in enumerate(r["active"]):
                H[165+ka, 165+kb] += factor*yy[a, b]
        local = []
        for edge, (v, sign) in edgekeys.items():
            Q = sign*Einv.T*gram_derivative(edge)*Einv
            Qj = Q*j
            scalar = (j.T*Qj)[0]
            k = INDEX[v]
            first = factor*scalar/(2*speed)
            g[k] += first
            matter_g[k] += first
            mixed = factor*B.T*(Qj/speed+scalar*Gj/(2*speed**3))
            for a, ka in enumerate(r["active"]):
                H[k, 165+ka] += mixed[a]
                H[165+ka, k] += mixed[a]
            local.append((k, scalar))
        for a, va in local:
            for b, vb in local:
                H[a, b] += factor*va*vb/(4*speed**3)
        if count % 24 == 0:
            print(f"[INFO] {mp.mp.dps} digits order={comb['order']}: {count}/96 local geometry-current blocks", flush=True)
    gravity = mp.mpc(0)
    for row in comb["triangles"]:
        states, population = row["states"], row["count"]
        curvature = (mp.pi if len({t for _, t in states}) == 1 else 2*mp.pi)
        dc = {}
        for cell, multiplicity in row["star"]:
            key = cell, states
            curvature += int(multiplicity)*angles[key]
            for v, value in derivatives[key].items():
                dc[v] = dc.get(v, 0)+int(multiplicity)*value
        area, first = fine.p["triangle_area_and_derivatives"](states, q)
        records = [fine.p["edge_coordinate"](*(states[i] for i in edge)) for edge in combinations(range(3), 2)]
        coeff = -mp.j*population
        gravity += coeff*area*curvature
        for a, (v, da) in enumerate(first):
            ia = INDEX[v]
            g[ia] += coeff*curvature*da
            for ib, value in dc.items():
                H[ia, ib] += coeff*da*value
            for b, (w, db) in enumerate(first):
                dQ2 = (-1 if a == b else 1)*records[a][1]*records[b][1]/8
                darea2 = dQ2/(2*area)-da*db/area
                H[ia, INDEX[w]] += coeff*curvature*darea2
    # q=reference_q*exp(x). The diagonal term is essential off boundary stationarity.
    scale = [q[v] for v in GEO]+[mp.mpf(1)]*131
    for a in range(296):
        for b in range(296):
            H[a, b] *= scale[a]*scale[b]
        g[a] *= scale[a]
        if a < 165:
            H[a, a] += g[a]
    return g, H, {"identity": max_identity, "argument": min_argument,
                  "matter_gradient": [matter_g[i]*q[v] for i, v in enumerate(GEO)],
                  "matter_action": matter_action, "action": gravity+matter_action}


def canonical_matrix(H, internal):
    cols = internal+NEW
    rows = internal+OLD
    return mp.matrix([[H[i, j]*(1 if a < len(internal) else -1)
                       for j in cols] for a, i in enumerate(rows)])


def inverse_diagnostic(J):
    row = [max(abs(J[i, j]) for j in range(J.cols)) or mp.mpf(1) for i in range(J.rows)]
    once = mp.matrix([[J[i, j]/row[i] for j in range(J.cols)] for i in range(J.rows)])
    col = [max(abs(once[i, j]) for i in range(J.rows)) or mp.mpf(1) for j in range(J.cols)]
    A = mp.matrix([[once[i, j]/col[j] for j in range(J.cols)] for i in range(J.rows)])
    array = np.array(A.tolist(), dtype=float)
    _, values, vh = np.linalg.svd(array)
    result = {"row_scales": list(map(text, row)), "column_scales": list(map(text, col)),
              "singular_values_binary64_diagnostic": values.tolist(),
              "weakest_right_scaled_vector": vh[-1].tolist(),
              "stored_matrix_inverse_resolved": False}
    try:
        candidate = np.linalg.inv(array)
        R = mp.matrix([[mp.mpf(float(x)) for x in r] for r in candidate])
        defect = frob(mp.eye(A.rows)-R*A)
        result["inverse_defect_frobenius_90digits"] = text(defect)
        result["stored_matrix_inverse_resolved"] = bool(defect < mp.mpf("0.1"))
        if defect < 1:
            result["stored_matrix_inverse_norm_bound"] = text(frob(R)/(1-defect))
    except np.linalg.LinAlgError:
        result["inverse_candidate_failure"] = "binary64 inverse failed; not an exact singularity proof"
    return result


def main():
    actual = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = actual
    check("all frozen scientific inputs and protocol", actual == FROZEN)
    fine.p = fine.primitives()
    calibrate()
    initial = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    carrier = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    boundary = json.loads((HERE/"gravity_material_canonical_boundary.json").read_text())
    populations = {fine.mask(r["label"]): r["population"] for r in initial["types"]}
    masses = {fine.mask(r["label"]): sp.Rational(r["mass_per_vertex"])*r["population"] for r in initial["types"]}
    check("full canonical inventory, no omitted boundary or current coordinates",
          len(INTERNAL) == 65 and len(OLD) == len(NEW) == 73
          and sorted(INTERNAL+OLD+NEW+list(range(211, 296))) == list(range(296)))
    for order, tag in zip(fine.ORDERS, ("subdivided/forward", "subdivided/reverse")):
        saved = next(r for r in carrier["carriers"] if r["tag"] == tag)
        lift = next(r for r in boundary["orders"] if r["tag"] == tag)
        ref = reference_cells(saved, lift)
        comb = fine.incidence(order, populations)
        check(f"{tag}: identical complete current/geometric simplex carrier", set(ref) == set(comb["simplices"]))
        values = []
        for dps in (60, 90):
            mp.mp.dps = dps
            tau = mp.mpf(RECORD["tau"])
            lengths = {tuple(fine.mask(t) for t in k.split("|")): mp.mpf(v)
                       for k, v in initial["selected"]["120"]["edge_lengths"].items()}
            q = fine.product(lengths, tau)
            gradient, H, meta = action_derivatives(comb, q, ref)
            gate = mp.mpf("1e-40")
            norm = max(1, frob(H))
            symmetry = frob(H-H.T)/norm
            imaginary = max(maxabs(mp.matrix([mp.im(x) for x in H])), maxabs(mp.matrix([mp.im(x) for x in gradient])))/norm
            check(f"{tag}/{dps}: signed-angle identities and nonzero branch arguments",
                  meta["identity"] < gate and meta["argument"] > 0)
            check(f"{tag}/{dps}: full coupled Hessian reciprocal and real", max(symmetry, imaginary) < gate)
            mg = mp.matrix(meta["matter_gradient"])
            expected = mp.matrix([-4*mp.pi*tau*rational_mp(masses[v[1]]) if v[0] == "rho" else 0 for v in GEO])
            check(f"{tag}/{dps}: static matter first derivative retains the old fixed source",
                  maxabs(mg-expected) < gate and abs(meta["matter_action"]+8*mp.pi*tau) < gate)
            stationarity = max(abs(gradient[i]) for i in INTERNAL+list(range(165, 296)))/(8*mp.pi*tau)
            check(f"{tag}/{dps}: full internal and fixed-M matter stationarity", stationarity < gate)
            values.append((gradient.apply(mp.re), H.apply(mp.re)))
        gradient, H = values[-1]
        precision_error = frob(H-values[0][1])/max(1, frob(H))
        check(f"{tag}: complete 60/90-digit Hessian agreement", precision_error < mp.mpf("1e-40"))
        print(f"[INFO] {tag}: retaining every mixed term in the 85-current Schur complement", flush=True)
        Hzz = H[211:296, 211:296]
        Hbar = H[:211, :211]-H[:211, 211:296]*(Hzz**-1)*H[211:296, :211]
        Jbar = canonical_matrix(Hbar, INTERNAL)
        J = canonical_matrix(H, INTERNAL+list(range(211, 296)))
        tangent = mp.matrix(296, 1)
        for i, v in enumerate(GEO):
            if v[0] == "rho":
                tangent[i] = 2
            elif v[0] == "cross":
                tangent[i] = -2*tau*tau/q[v]
        expected = gradient.copy()
        # Along static log(tau), every nonzero geometric boundary gradient is linear in tau.
        image_error = maxabs(H*tangent-expected)/max(1, maxabs(gradient))
        check(f"{tag}: full derivative reproduces the known static duration tangent", image_error < mp.mpf("1e-40"))
        check(f"{tag}: Schur reduction keeps 138 canonical equations and reciprocity",
              Jbar.rows == Jbar.cols == 138 and J.rows == J.cols == 223
              and frob(Hbar-Hbar.T)/max(1, frob(Hbar)) < mp.mpf("1e-40"))
        diagnostic = inverse_diagnostic(Jbar)
        RECORD["orders"].append({
            "tag": tag, "dps": 90, "precision_relative_error": text(precision_error),
            "static_tangent_identity_error": text(image_error),
            "gradient": [text(v) for v in gradient],
            "full_hessian": [[text(H[i, j]) for j in range(296)] for i in range(296)],
            "reduced_canonical_matrix": [[text(Jbar[i, j]) for j in range(138)] for i in range(138)],
            "canonical_diagnostic": diagnostic,
            "interpretation": "Stored-matrix regularity diagnostic only; independent derivative audit and coupled successor pending."})
        checkpoint()
        print(f"[INFO] {tag}: stored reduced inverse resolved={diagnostic['stored_matrix_inverse_resolved']}", flush=True)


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
