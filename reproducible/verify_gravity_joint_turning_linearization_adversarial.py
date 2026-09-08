#!/usr/bin/env python3
"""Independent all-column off-static H/A differences and unapplied ray audit."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import traceback
import mpmath as mp
import verify_gravity_joint_turning_pair_adversarial as endpoint

old, fine = endpoint.old, endpoint.fine
GEO, INDEX = endpoint.GEO, endpoint.INDEX
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE/"gravity_joint_turning_linearization_adversarial.json"
CHECKPOINT = HERE/"gravity_joint_turning_linearization_adversarial_checkpoint.json"
FROZEN = dict(endpoint.FROZEN | endpoint.NEW_FROZEN)
FROZEN.update({
    "reproducible/verify_gravity_joint_turning_pair_adversarial.py":
        "3b244f30d9809e66f02b6f53326eb51d24e63e8d8746304e11af821afa2d71af",
    "docs/gravity/gravity_joint_turning_linearization_protocol.md":
        "9898c3b8f0ce6d87e194d650cbd0928e7966ae91c3a412e8f233d526305ab167",
    "reproducible/gravity_joint_turning_pair_adversarial.json":
        "79df6a446eec269094f3e838d3b366730f729bd940026ff1a2293fd1e1ee5b4c",
    "reproducible/gravity_joint_turning_pair_adversarial_checkpoint.json":
        "79df6a446eec269094f3e838d3b366730f729bd940026ff1a2293fd1e1ee5b4c",
})
PRIMARY_HASH = "81a1d691627f5cf741c9324e55296dc6de49e8f109205178d6a1eeecefb408e7"
CHECKS = {}
RECORD = {"scope": "Independent all-entry residual derivative at two fixed failed endpoints",
          "orders": [], "dps": 110, "execution_completed": False}


def txt(v):
    return mp.nstr(v, 100)


def checkpoint():
    RECORD["checks"] = CHECKS
    RECORD["passed"], RECORD["total"] = sum(CHECKS.values()), len(CHECKS)
    CHECKPOINT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate independent check")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)
    checkpoint()
    if not condition:
        raise AssertionError(label)


def maxabs(A):
    return max((abs(v) for v in A), default=mp.mpf(0))


def calibrate():
    def combined(v):
        a, b = v
        return mp.matrix([4*a+3*b, 3*a+4*b**3, 2*a*a+3*a*b+b**4])
    x = mp.matrix([mp.mpf(2)/7, mp.mpf(3)/5])
    expected = mp.matrix([[4, 3], [3, 12*x[1]**2],
                          [4*x[0]+3*x[1], 3*x[0]+4*x[1]**3]])
    estimated = old.differenced_jacobian(combined, x, [1, 1])
    error = old.relative(estimated, expected)
    wrong = expected.copy()
    wrong[0, 1] += mp.mpf(1)/4
    RECORD["polynomial_calibration_error"] = txt(error)
    check("known polynomial mixed Hessian and scalar-action derivative", error < mp.mpf("1e-50"))
    check("deliberately wrong mixed derivative is rejected", maxabs(estimated-wrong) > mp.mpf("0.1"))


def full_derivative(comb, q, y, reference, tag):
    g, mg, H = mp.matrix(296, 1), mp.matrix(296, 1), mp.matrix(296, 296)
    matter_action = mp.mpf(0)
    for count, cell in enumerate(comb["simplices"], 1):
        keys, first, x, B, active = old.local_first_gradient(cell, q, reference[cell])
        j = mp.matrix([0, 0, 0, 6])+B*mp.matrix([y[i] for i in active])
        for a in range(4):
            x[10+a] = j[a]
        Einv, V, _, _ = reference[cell]

        def combined(args):
            gradient = first(args)
            localq = dict(zip(keys, args[:10]))
            squared = fine.p["simplex_squared"](cell, localq)
            gram = mp.matrix([[(squared[0][a]+squared[0][b]-squared[a][b])/2
                               for b in range(1, 5)] for a in range(1, 5)])
            G = Einv.T*gram*Einv
            current = mp.matrix(args[10:])
            if not endpoint.future(current, G):
                raise ValueError("independent local difference left future timelike cone")
            action = -8*mp.pi*V*mp.sqrt(-(current.T*G*current)[0])
            return mp.matrix(list(gradient)+[action])

        derivative = old.differenced_jacobian(combined, x, [abs(q[k]) for k in keys]+[6]*4)
        base = combined(x)
        matter_action += base[14]
        rows = [INDEX[k] for k in keys]+[165+i for i in active]
        P = mp.matrix(14, len(rows))
        for a in range(10):
            P[a, a] = 1
        for a in range(4):
            for b in range(len(active)):
                P[10+a, 10+b] = B[a, b]
        block = P.T*derivative[:14, :]*P
        vector = P.T*base[:14, :]
        matter = P.T*derivative[14, :].T
        for a, ia in enumerate(rows):
            g[ia] += vector[a]
            mg[ia] += matter[a]
            for b, ib in enumerate(rows):
                H[ia, ib] += block[a, b]
        if count % 8 == 0:
            RECORD["live_stage"] = {"tag": tag, "local_blocks": count, "total": 96}
            checkpoint()
            print(f"[INFO] {tag}: {count}/96 complete off-static difference blocks", flush=True)
    for row in comb["triangles"]:
        states = row["states"]
        keys = [fine.p["edge_coordinate"](states[a], states[b])[0] for a, b in combinations(range(3), 2)]
        base = mp.pi if len({t for _, t in states}) == 1 else 2*mp.pi

        def first(args):
            _, derivative = fine.p["triangle_area_and_derivatives"](states, dict(zip(keys, args)))
            return mp.matrix([-mp.j*row["count"]*base*v for _, v in derivative])

        x = mp.matrix([q[k] for k in keys])
        block = old.differenced_jacobian(first, x, list(map(abs, x)))
        vector = first(x)
        for a, ka in enumerate(keys):
            ia = INDEX[ka]
            g[ia] += vector[a]
            for b, kb in enumerate(keys):
                H[ia, INDEX[kb]] += block[a, b]
    scales = [q[k] for k in GEO]+[mp.mpf(1)]*131
    for a in range(296):
        for b in range(296):
            H[a, b] *= scales[a]*scales[b]
        g[a] *= scales[a]
        mg[a] *= scales[a]
        if a < 165:
            H[a, a] += g[a]
    return g, mg, H, matter_action


def residual(g, matter):
    T0 = mp.mpf("0.001")
    return mp.matrix([g[i]/(8*mp.pi*T0) for i in endpoint.UNKNOWN]
                     +[(-matter/(8*mp.pi)-T0)/T0])


def parameter_derivative(H, mg):
    columns = [[(i, 1)] for i in endpoint.UNKNOWN]+[[(i, 2) for i in endpoint.OLD[:50]]]
    scale = 8*mp.pi*mp.mpf("0.001")
    rows = [[mp.fsum(coefficient*H[i, k] for k, coefficient in column)/scale
             for column in columns] for i in endpoint.UNKNOWN]
    rows.append([-mp.fsum(coefficient*mg[k] for k, coefficient in column)/scale for column in columns])
    return mp.matrix(rows)


def main():
    FROZEN["reproducible/gravity_joint_turning_linearization.json"] = PRIMARY_HASH
    actual = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = actual
    check("all independent inputs and preserved primary derivative artifact", actual == FROZEN)
    mp.mp.dps = 110
    fine.p = fine.primitives()
    # Reuse accepted pure mathematical routines, redirecting EVERY log/check
    # callback to this new artifact. No earlier artifact may be overwritten.
    endpoint.check, endpoint.checkpoint, endpoint.RECORD = check, checkpoint, RECORD
    calibrate()
    initial = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    current = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    boundary = json.loads((HERE/"gravity_material_canonical_boundary.json").read_text())
    primary = json.loads((HERE/"gravity_joint_turning_linearization.json").read_text())
    check("primary derivative procedure is terminal with both fixed endpoints", primary["execution_completed"] and len(primary["orders"]) == 2)
    populations = {fine.mask(r["label"]): r["population"] for r in initial["types"]}
    for number, saved in enumerate(primary["orders"]):
        tag = saved["tag"]
        comb = fine.incidence(fine.ORDERS[number], populations)
        ref = endpoint.reconstruct(next(r for r in current["carriers"] if r["tag"] == tag),
                                   next(r for r in boundary["orders"] if r["tag"] == tag))
        q, y = endpoint.coordinates(initial, saved)
        g, mg, H, matter = full_derivative(comb, q, y, ref, tag)
        imaginary = max(maxabs(H.apply(mp.im)), maxabs(g.apply(mp.im)), maxabs(mg.apply(mp.im)))
        check(f"{tag}: independent off-static differences retain the real action branch", imaginary < mp.mpf("1e-35"))
        g, mg, H = g.apply(mp.re), mg.apply(mp.re), H.apply(mp.re)
        A = parameter_derivative(H, mg)
        F = residual(g, matter)
        expectedH = mp.matrix(saved["full_hessian"])
        expectedA = mp.matrix(saved["residual_jacobian"])
        hcols = [old.relative(H[:, i], expectedH[:, i]) for i in range(296)]
        acols = [old.relative(A[:, i], expectedA[:, i]) for i in range(224)]
        row = {"tag": tag, "H_column_errors": list(map(txt, hcols)), "A_column_errors": list(map(txt, acols)),
               "imaginary_difference_error": txt(imaginary),
               "worst_H_error": txt(max(hcols)), "worst_A_error": txt(max(acols)),
               "clock_row_error": txt(old.relative(A[223, :], expectedA[223, :])),
               "residual_jacobian": [[txt(A[i, j]) for j in range(224)] for i in range(224)],
               "gradient": list(map(txt, g)), "residual": list(map(txt, F)), "ray": []}
        RECORD["orders"].append(row)
        checkpoint()
        check(f"{tag}: every off-static Hessian and residual-Jacobian entry independently agrees",
              max(max(hcols), max(acols)) < mp.mpf("1e-35"))
        check(f"{tag}: independent full Hessian reciprocal and full residual matches",
              old.relative(H, H.T) < mp.mpf("1e-35")
              and old.relative(F, mp.matrix(saved["residual"])) < mp.mpf("1e-35"))
        delta = mp.matrix(saved["unapplied_Newton_direction"])
        linear_error = maxabs(A*delta+F)/max(1, maxabs(F))
        row["independent_linear_residual"] = txt(linear_error)
        check(f"{tag}: primary direction satisfies independent full derivative system", linear_error < mp.mpf("1e-30"))
        x = mp.matrix(saved["unknowns"])
        for ray in saved["ray"]:
            if not ray["admissible"]:
                row["ray"].append({"power": ray["power"], "primary_domain_rejection": ray["reason"]})
                continue
            alpha = mp.mpf(ray["alpha"])
            qr, yr = endpoint.coordinates(initial, {"unknowns": list(map(txt, x+alpha*delta))})
            gr, mr, _ = endpoint.evaluate(comb, qr, yr, ref, f"{tag}/ray{ray['power']}")
            Fr = residual(gr, mr)
            error = old.relative(Fr, mp.matrix(ray["residual"]))
            row["ray"].append({"power": ray["power"], "all_component_error": txt(error),
                               "norm": txt(maxabs(Fr)), "remainder_norm": txt(maxabs(Fr-(1-alpha)*F))})
            checkpoint()
            check(f"{tag}/ray{ray['power']}: all diagnostic residual components independently agree", error < mp.mpf("1e-35"))
    check("all earlier scientific artifacts and sources remain byte-identical",
          all(sha256((ROOT/p).read_bytes()).hexdigest() == digest for p, digest in FROZEN.items()))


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
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}; derivative diagnosis, not a root", flush=True)
    raise SystemExit(0 if RECORD["execution_completed"] and all(CHECKS.values()) else 1)
