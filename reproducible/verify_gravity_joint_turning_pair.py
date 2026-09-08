#!/usr/bin/env python3
"""Preregistered 224-equation nonlinear preparation, not an emergent tick."""

from hashlib import sha256
import json
from pathlib import Path
import os
import time
import traceback
import mpmath as mp
import gravity_joint_nonlinear as nonlinear

joint, fine = nonlinear.joint, nonlinear.fine
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_joint_turning_pair.json"
CHECKPOINT = HERE / "gravity_joint_turning_pair_checkpoint.json"
FROZEN = dict(joint.FROZEN)
FROZEN.update({
    "reproducible/verify_gravity_joint_current_legendre.py":
        "a2671f9fa17c369f584cae14baa129bec81d4365ea66440ac37e567da7cbfa0d",
    "reproducible/gravity_joint_current_legendre.json":
        "1190f37b5238a5c3d3b730e66668b5c31f35dd8515eb65cbee277efb89421467",
})
NEW_FROZEN = {
    "reproducible/gravity_joint_nonlinear.py":
        "bbf38dce48dc5fd97449524c77a5f7cd99e93503715307d7a9b25b5c33688888",
    "docs/gravity/gravity_joint_turning_pair_protocol.md":
        "b0e33808d73b38c426ff1913aec568446f4fe5734bdd22a0f899e02c4ab1185a",
}
CHECKS = {}
RECORD = {"scope": "Nonlinear time-symmetric boundary preparation; independent acceptance pending",
          "starting_commit": "e4209f1", "T0": "0.001", "mass": "1",
          "orders": [], "execution_completed": False, "pid": os.getpid()}


def txt(value):
    return mp.nstr(value, 85)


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


def relative(A, B):
    return max(abs(a-b)/max(1, abs(b)) for a, b in zip(A, B))


def state_record(x, g, meta, residual):
    return {"unknowns": [txt(v) for v in x], "gradient": [txt(v) for v in g],
            "normalized_residual": txt(residual), "matter_action": txt(meta["matter_action"]),
            "action": txt(meta["action"]), "min_speed_square": txt(meta["min_speed_square"]),
            "min_future_component": txt(meta["min_future_component"]),
            "min_face_square_abs": txt(meta["min_face_square_abs"])}


def progress(tag, dps, iteration, cells):
    RECORD["live_stage"] = {"tag": tag, "dps": dps, "iteration": iteration,
                            "local_blocks": cells, "total_blocks": 96}
    checkpoint()
    print(f"[INFO] {tag}/{dps} Newton {iteration}: {cells}/96 nonlinear blocks", flush=True)


def solve_linear(A, rhs):
    # Algebraic equilibration only. No equation or mixed block is removed.
    rows = [max(abs(A[i, j]) for j in range(A.cols)) for i in range(A.rows)]
    if min(rows) == 0:
        raise ValueError("zero Newton row")
    once = mp.matrix([[A[i, j]/rows[i] for j in range(A.cols)] for i in range(A.rows)])
    cols = [max(abs(once[i, j]) for i in range(A.rows)) for j in range(A.cols)]
    if min(cols) == 0:
        raise ValueError("zero Newton column")
    scaled = mp.matrix([[once[i, j]/cols[j] for j in range(A.cols)] for i in range(A.rows)])
    b = mp.matrix([rhs[i]/rows[i] for i in range(A.rows)])
    answer = mp.lu_solve(scaled, b)
    answer = mp.matrix([answer[i]/cols[i] for i in range(A.cols)])
    error = joint.maxabs(A*answer-rhs)/max(1, joint.maxabs(rhs))
    if error > mp.power(10, -mp.mp.dps+20):
        raise ValueError(f"Newton linear residual failed: {txt(error)}")
    return answer, error


def solve(engine, row, x, dps, initial_evaluation=None):
    mp.mp.dps = dps
    engine.refresh()
    target = mp.mpf("1e-28" if dps == 60 else "1e-55")
    history = {"dps": dps, "target": txt(target), "steps": [], "converged": False}
    row["precisions"].append(history)
    for iteration in range(25):
        q, y = engine.unpack(x)
        if iteration == 0 and initial_evaluation is not None:
            g, H, meta = initial_evaluation
        else:
            g, H, meta = engine.evaluate(q, y, progress=lambda n: progress(engine.tag, dps, iteration, n))
        residual = engine.residual(g, meta)
        norm = joint.maxabs(residual)
        snapshot = state_record(x, g, meta, norm)
        snapshot["iteration"] = iteration
        history["steps"].append(snapshot)
        checkpoint()
        print(f"[INFO] {engine.tag}/{dps} Newton {iteration}: normalized residual {mp.nstr(norm, 9)}", flush=True)
        if norm < target:
            history["converged"] = True
            checkpoint()
            return x, (g, H, meta)
        if iteration == 24:
            history["failure"] = "frozen 24-iteration cap reached"
            checkpoint()
            return None, None
        A = engine.jacobian(H, meta)
        RECORD["live_stage"] = {"tag": engine.tag, "dps": dps, "iteration": iteration,
                                "stage": "full 224-equation Newton linear solve"}
        checkpoint()
        try:
            delta, error = solve_linear(A, -residual)
        except (ValueError, ZeroDivisionError) as exc:
            history["failure"] = f"Newton linear system unresolved: {exc}"
            checkpoint()
            return None, None
        snapshot["linear_residual"] = txt(error)
        snapshot["trials"] = []
        accepted = False
        for power in range(21):
            step = mp.mpf(2)**-power
            trial = x+step*delta
            tr = {"backtracking_power": power}
            snapshot["trials"].append(tr)
            try:
                tq, ty = engine.unpack(trial)
                tg, _, tm = engine.evaluate(tq, ty, hessian=False)
                tn = joint.maxabs(engine.residual(tg, tm))
                tr["normalized_residual"] = txt(tn)
                if tn < norm:
                    tr["accepted"] = True
                    # Preserve a complete accepted state immediately, before next Hessian.
                    history["latest_accepted"] = state_record(trial, tg, tm, tn)
                    x = trial
                    accepted = True
                    checkpoint()
                    break
                tr["rejection"] = "normalized residual did not strictly decrease"
            except nonlinear.DomainError as exc:
                tr["rejection"] = str(exc)
            checkpoint()
        if not accepted:
            history["failure"] = "all frozen backtracking trials rejected"
            checkpoint()
            return None, None
    raise AssertionError("unreachable iteration exit")


def verify_pair(first, second, q, y, first_eval, row):
    q2, y2, transform = nonlinear.reflected_coordinates(first, second, q, y)
    g1, _, m1 = first_eval
    g2, _, m2 = second.evaluate(q2, y2, hessian=False)
    _, yback, inverse = nonlinear.reflected_coordinates(second, first, q2, y2)
    gate = mp.mpf("1e-55")
    reflection_error = mp.mpf(0)
    R = mp.diag([-1, -1, -1, 1])
    for cell, current in m1["currents"].items():
        other = fine.canonical((mask, 1-t) for mask, t in cell)
        reflection_error = max(reflection_error, joint.maxabs(m2["currents"][other]-R*current))
    check(f"{first.tag}: exact current coordinate involution and future reflection",
          inverse*transform == nonlinear.sp.eye(131)
          and joint.maxabs(yback-y) < gate and reflection_error < gate)
    check(f"{first.tag}: opposite-order action and mean proper duration invariant",
          abs(m1["action"]-m2["action"]) < gate*8*mp.pi*mp.mpf("0.001")
          and abs(m1["matter_action"]-m2["matter_action"]) < gate*8*mp.pi*mp.mpf("0.001"))
    internal = joint.INTERNAL+list(range(211, 296))
    seams = [g1[a]+g2[b] for a, b in zip(joint.NEW, joint.OLD)]
    full_norm = max([abs(g1[i]) for i in internal]+[abs(g2[i]) for i in internal]
                    +[abs(s) for s in seams])/(8*mp.pi*mp.mpf("0.001"))
    check(f"{first.tag}: all 300 internal equations and 73 seam equations", full_norm < gate)
    masses1, masses2 = first.masses(y), second.masses(y2)
    check(f"{first.tag}: same fixed total mass on three positive slices",
          min(v for side in masses1+masses2 for v in side) > 0
          and max(abs(mp.fsum(side)-1) for side in masses1+masses2) < gate
          and max(abs(a-b) for a, b in zip(masses1[1], masses2[0])) < gate)
    change = max(abs(mp.log(q[GEO_NEW]/q[("old",)+GEO_NEW[1:]]))/2
                 for GEO_NEW in (fine.VARIABLES[i] for i in nonlinear.NEW_GEO))
    check(f"{first.tag}: candidate is not a repeated static frame", change > mp.mpf("1e-24"))
    row["pair"] = {"all_equations_normalized_residual": txt(full_norm),
                   "first_q": {fine.label(k): txt(v) for k, v in q.items()},
                   "first_current_coordinates": [txt(v) for v in y],
                   "second_q": {fine.label(k): txt(v) for k, v in q2.items()},
                   "second_current_coordinates": [txt(v) for v in y2],
                   "first_gradient": [txt(v) for v in g1], "second_gradient": [txt(v) for v in g2],
                   "seam": [txt(v) for v in seams], "current_reflection_error": txt(reflection_error),
                   "first_durations": {str(v[1]): txt(mp.sqrt(q[v])) for v in q if v[0] == "rho"},
                   "first_mean_material_duration": txt(-m1["matter_action"]/(8*mp.pi)),
                   "second_mean_material_duration": txt(-m2["matter_action"]/(8*mp.pi)),
                   "outer_volume": txt(first.spatial_volume(q, 0)),
                   "central_volume": txt(first.spatial_volume(q, 1)),
                   "max_log_spatial_length_change": txt(change),
                   "current_coordinate_max_change": txt(joint.maxabs(y)),
                   "three_slice_masses": [[txt(v) for v in side] for side in (masses1[0], masses1[1], masses2[1])],
                   "interpretation": "Primary reflected pair only; independent nonlinear gradient audit required"}
    checkpoint()


def main():
    check("new protocol and nonlinear source hashes are frozen", len(NEW_FROZEN) == 2)
    hashes = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN | NEW_FROZEN}
    RECORD["input_hashes"] = hashes
    check("all accepted inputs plus prospective nonlinear source and protocol", hashes == FROZEN | NEW_FROZEN)
    fine.p = fine.primitives()
    mp.mp.dps = 60
    initial = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    currents = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    boundary = json.loads((HERE/"gravity_material_canonical_boundary.json").read_text())
    saved = json.loads((HERE/"gravity_joint_current_legendre.json").read_text())
    engines = [nonlinear.Engine(initial, next(r for r in currents["carriers"] if r["tag"] == tag),
                next(r for r in boundary["orders"] if r["tag"] == tag))
               for tag in ("subdivided/forward", "subdivided/reverse")]
    for index, engine in enumerate(engines):
        mp.mp.dps = 60
        engine.refresh()
        row = {"tag": engine.tag, "precisions": [], "status": "running"}
        RECORD["orders"].append(row)
        x = engine.initial_unknown()
        q, y = engine.unpack(x)
        evaluated = engine.evaluate(q, y, progress=lambda n: progress(engine.tag, 60, "calibration", n))
        g, H, meta = evaluated
        reference = next(r for r in saved["orders"] if r["tag"] == engine.tag)
        oldg = mp.matrix(list(map(mp.mpf, reference["gradient"])))
        oldH = mp.matrix([[mp.mpf(v) for v in r] for r in reference["full_hessian"]])
        errors = (relative(g, oldg), relative(H, oldH))
        row["engine_reference_errors"] = list(map(txt, errors))
        check(f"{engine.tag}: generalized engine agrees with saved full gradient and Hessian",
              max(errors) < mp.mpf("1e-40"))
        check(f"{engine.tag}: action-defined clock calibrated before Newton",
              abs(-meta["matter_action"]/(8*mp.pi)-mp.mpf("0.001")) < mp.mpf("1e-45"))
        rejected = False
        try:
            engine.evaluate(q, y, hessian=False, reverse_current=True)
        except nonlinear.DomainError as exc:
            rejected = "future timelike" in str(exc)
        check(f"{engine.tag}: deliberately reversed current fails future orientation", rejected)
        answer60, _ = solve(engine, row, x, 60, initial_evaluation=evaluated)
        if answer60 is None:
            row["status"] = "bounded Newton failure, not a universal no-go"
            checkpoint()
            continue
        answer90, answer_eval = solve(engine, row, answer60.copy(), 90)
        if answer90 is None:
            row["status"] = "high-precision refinement failed; unaccepted candidate"
            checkpoint()
            continue
        check(f"{engine.tag}: same nonlinear candidate stable across 60/90 digits",
              relative(answer90, answer60) < mp.mpf("1e-24"))
        q, y = engine.unpack(answer90)
        verify_pair(engine, engines[1-index], q, y, answer_eval, row)
        row["status"] = "primary nonlinear pair; independent acceptance pending"
        checkpoint()
    RECORD["search_outcome"] = {r["tag"]: r["status"] for r in RECORD["orders"]}


if __name__ == "__main__":
    started = time.monotonic()
    try:
        main()
        RECORD["execution_completed"] = True
    except Exception:
        RECORD["exception"] = traceback.format_exc()
        CHECKS["execution completed without exception"] = False
        print(RECORD["exception"], flush=True)
    RECORD["elapsed_seconds"] = time.monotonic()-started
    checkpoint()
    OUTPUT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}; {RECORD.get('search_outcome', 'execution incomplete')}", flush=True)
    raise SystemExit(0 if RECORD["execution_completed"] and all(CHECKS.values()) else 1)
