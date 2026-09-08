#!/usr/bin/env python3
"""Full off-static derivative at failed endpoints; no new accepted iterate."""

from hashlib import sha256
import json
from pathlib import Path
import traceback
import mpmath as mp
import numpy as np
import verify_gravity_joint_turning_pair as previous

nonlinear, joint, fine = previous.nonlinear, previous.joint, previous.fine
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE/"gravity_joint_turning_linearization.json"
CHECKPOINT = HERE/"gravity_joint_turning_linearization_checkpoint.json"
FROZEN = dict(previous.FROZEN | previous.NEW_FROZEN)
FROZEN.update({
    "reproducible/verify_gravity_joint_turning_pair.py":
        "dbba0f325599b43b06b417490c6e1170a25fb43d4a0c56ae1261798213173361",
    "reproducible/gravity_joint_turning_pair.json":
        "20c523f2130e69fad456966c5fdedc928b05e8110ca5ed1a60da286bed9ce145",
    "reproducible/gravity_joint_turning_pair_adversarial.json":
        "79df6a446eec269094f3e838d3b366730f729bd940026ff1a2293fd1e1ee5b4c",
})
PROTOCOL_HASH = "9898c3b8f0ce6d87e194d650cbd0928e7966ae91c3a412e8f233d526305ab167"
CHECKS = {}
RECORD = {"scope": "Two fixed failed endpoints; full residual linearization and unapplied diagnostic rays",
          "starting_commit": "28e81bc", "orders": [], "execution_completed": False}


def txt(x):
    return mp.nstr(x, 100)


def matrix_text(A):
    return [[txt(A[i, j]) for j in range(A.cols)] for i in range(A.rows)]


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


def progress(tag, dps, cells):
    RECORD["live_stage"] = {"tag": tag, "dps": dps, "local_blocks": cells}
    checkpoint()
    print(f"[INFO] {tag}/{dps}: {cells}/96 fixed-endpoint derivative blocks", flush=True)


def diagnostic(A):
    row = [max(abs(A[i, j]) for j in range(A.cols)) for i in range(A.rows)]
    B = mp.matrix([[A[i, j]/row[i] for j in range(A.cols)] for i in range(A.rows)])
    col = [max(abs(B[i, j]) for i in range(B.rows)) for j in range(B.cols)]
    C = np.array([[float(B[i, j]/col[j]) for j in range(B.cols)] for i in range(B.rows)])
    sv = np.linalg.svd(C, compute_uv=False)
    return {"row_scales": list(map(txt, row)), "column_scales": list(map(txt, col)),
            "equilibrated_singular_values_binary64": sv.tolist(),
            "binary64_condition_ratio_diagnostic": float(sv[0]/sv[-1]) if sv[-1] else None}


def main():
    FROZEN["docs/gravity/gravity_joint_turning_linearization_protocol.md"] = PROTOCOL_HASH
    actual = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = actual
    check("all fixed endpoints, accepted implementations and prospective protocol", actual == FROZEN)
    fine.p = fine.primitives()
    mp.mp.dps = 110
    A = mp.matrix([[2, 1], [1, 3]])
    expected = mp.matrix([mp.mpf(2)/7, -mp.mpf(3)/11])
    answer, error = previous.solve_linear(A, A*expected)
    singular_rejected = False
    try:
        previous.solve_linear(mp.matrix([[1, 2], [2, 4]]), mp.matrix([1, 2]))
    except (ValueError, ZeroDivisionError):
        singular_rejected = True
    check("known regular linear solve and rejected singular comparator",
          joint.maxabs(answer-expected) < mp.mpf("1e-90") and singular_rejected)
    initial = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    currents = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    boundaries = json.loads((HERE/"gravity_material_canonical_boundary.json").read_text())
    failed = json.loads((HERE/"gravity_joint_turning_pair.json").read_text())
    check("both endpoints are the completed original capped failures",
          failed["execution_completed"] and len(failed["orders"]) == 2
          and all(r["precisions"][-1]["steps"][-1]["iteration"] == 24 and "pair" not in r
                  for r in failed["orders"]))
    for endpoint in failed["orders"]:
        tag = endpoint["tag"]
        engine = nonlinear.Engine(initial, next(r for r in currents["carriers"] if r["tag"] == tag),
                                  next(r for r in boundaries["orders"] if r["tag"] == tag))
        saved = endpoint["precisions"][-1]["steps"][-1]
        records = []
        for dps in (80, 110):
            mp.mp.dps = dps
            engine.refresh()
            x = mp.matrix(list(map(mp.mpf, saved["unknowns"])))
            q, y = engine.unpack(x)
            g, H, meta = engine.evaluate(q, y, progress=lambda n: progress(tag, dps, n))
            residual, A = engine.residual(g, meta), engine.jacobian(H, meta)
            records.append((g, H, A, residual, meta))
        g, H, A, residual, meta = records[-1]
        Herror, Aerror = previous.relative(records[0][1], H), previous.relative(records[0][2], A)
        row = {"tag": tag, "unknowns": saved["unknowns"], "gradient": list(map(txt, g)),
               "residual": list(map(txt, residual)), "matter_gradient": list(map(txt, meta["matter_gradient"])),
               "full_hessian": matrix_text(H), "residual_jacobian": matrix_text(A),
               "precision_H_error": txt(Herror), "precision_A_error": txt(Aerror), "ray": []}
        RECORD["orders"].append(row)
        checkpoint()
        check(f"{tag}: all off-static H and A entries agree at 80/110 digits",
              max(Herror, Aerror) < mp.mpf("1e-50"))
        check(f"{tag}: reciprocal action Hessian, no symmetry imposed on residual Jacobian",
              previous.relative(H, H.T) < mp.mpf("1e-50") and A.rows == A.cols == 224)
        row["diagnostic"] = diagnostic(A)
        delta, error = previous.solve_linear(A, -residual)
        row["unapplied_Newton_direction"] = list(map(txt, delta))
        row["linear_residual"] = txt(error)
        row["direction_max_norm"] = txt(joint.maxabs(delta))
        checkpoint()
        check(f"{tag}: Newton direction solves the unchanged full linear system", error < mp.mpf("1e-80"))
        for power in range(9):
            alpha = mp.mpf(2)**-power
            trial = {"power": power, "alpha": txt(alpha)}
            row["ray"].append(trial)
            try:
                qtrial, ytrial = engine.unpack(x+alpha*delta)
                gt, _, mt = engine.evaluate(qtrial, ytrial, hessian=False)
                Ft = engine.residual(gt, mt)
                remainder = Ft-(1-alpha)*residual
                trial.update({"admissible": True, "residual": list(map(txt, Ft)),
                              "norm": txt(joint.maxabs(Ft)),
                              "remainder_norm": txt(joint.maxabs(remainder)),
                              "remainder_over_alpha_square": txt(joint.maxabs(remainder)/alpha**2),
                              "decreases_old_norm": bool(joint.maxabs(Ft) < joint.maxabs(residual))})
            except nonlinear.DomainError as exc:
                trial.update({"admissible": False, "reason": str(exc)})
            checkpoint()
            print(f"[INFO] {tag}: unapplied ray alpha=2^-{power}, admissible={trial['admissible']}", flush=True)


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
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}; no root search performed", flush=True)
    raise SystemExit(0 if RECORD["execution_completed"] and all(CHECKS.values()) else 1)
