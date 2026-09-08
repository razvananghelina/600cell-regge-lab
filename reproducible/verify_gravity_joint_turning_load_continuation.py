#!/usr/bin/env python3
"""Bounded auxiliary boundary-load path; only zero load can prepare a history."""

from hashlib import sha256
import json
import os
from pathlib import Path
import time
import traceback
import mpmath as mp
import verify_gravity_joint_turning_pair as previous

nonlinear, joint, fine = previous.nonlinear, previous.joint, previous.fine
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_joint_turning_load_continuation.json"
CHECKPOINT = HERE / "gravity_joint_turning_load_continuation_checkpoint.json"
PROTOCOL = "docs/gravity/gravity_joint_turning_load_continuation_protocol.md"
PROTOCOL_HASH = "7c4577d77abf24f9a8c334d1a737d031df3623889bf450eda12869397778d7f7"
FROZEN = dict(previous.FROZEN | previous.NEW_FROZEN)
FROZEN.update({
    PROTOCOL: PROTOCOL_HASH,
    "reproducible/verify_gravity_joint_turning_pair.py":
        "dbba0f325599b43b06b417490c6e1170a25fb43d4a0c56ae1261798213173361",
    "reproducible/gravity_joint_turning_pair.json":
        "20c523f2130e69fad456966c5fdedc928b05e8110ca5ed1a60da286bed9ce145",
    "reproducible/gravity_joint_turning_linearization.json":
        "81a1d691627f5cf741c9324e55296dc6de49e8f109205178d6a1eeecefb408e7",
    "reproducible/gravity_joint_turning_linearization_adversarial.json":
        "1c3cb07f5acb3d962e79dcb3060a76e8ecc5fcff69d342acfbca533a2a60f4ee",
})
CHECKS = {}
RECORD = {"scope": "Same turning boundary problem, auxiliary fixed-clock load continuation",
          "starting_commit": "0e152f4", "orders": [], "calibrations": [],
          "mass": "1", "T0": "0.001", "pid": os.getpid(),
          "execution_completed": False}
MAX_ATTEMPTS = 64
MAX_CORRECTIONS = 96
NODE_CORRECTIONS = 8
MAX_BACKTRACK_POWER = 12


def txt(value):
    return mp.nstr(value, 85)


def checkpoint():
    RECORD["checks"] = CHECKS
    RECORD["passed"], RECORD["total"] = sum(CHECKS.values()), len(CHECKS)
    temporary = CHECKPOINT.with_suffix(".tmp.json")
    temporary.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")
    temporary.replace(CHECKPOINT)


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate assertion")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)
    checkpoint()
    if not condition:
        raise AssertionError(label)


def snapshot(x, F, load, B, details):
    loaded = F-(1-load)*B
    return {"dps": mp.mp.dps, "lambda": txt(load),
            "unknowns": list(map(txt, x)), "residual": list(map(txt, F)),
            "loaded_residual": list(map(txt, loaded)),
            "normalized_residual": txt(joint.maxabs(F)),
            "loaded_norm": txt(joint.maxabs(loaded)), **details}


def correct(evaluate, x, load, B, tolerance, attempt, path, budget):
    """Newton correction at FIXED load, recording all accepted states immediately."""
    attempt["corrections"] = []
    attempt["full_steps_only"] = True
    used = 0
    for iteration in range(NODE_CORRECTIONS+1):
        RECORD["live_stage"] = {"tag": path["tag"], "lambda": txt(load),
                                "dps": mp.mp.dps, "corrector": iteration}
        checkpoint()
        try:
            F, A, details = evaluate(x, True)
        except nonlinear.DomainError as exc:
            attempt["failure"] = f"corrector left domain: {exc}"
            attempt["rejected_unknowns"] = list(map(txt, x))
            checkpoint()
            return None, None, used
        loaded = F-(1-load)*B
        norm = joint.maxabs(loaded)
        saved = snapshot(x, F, load, B, details)
        saved["iteration"] = iteration
        attempt["corrections"].append(saved)
        path["last_evaluated"] = saved
        checkpoint()
        print(f"[INFO] {path['tag']} lambda={mp.nstr(load, 7)} correction={iteration}: "
              f"loaded={mp.nstr(norm, 7)}, original={saved['normalized_residual'][:11]}", flush=True)
        if norm < tolerance:
            attempt["converged"] = True
            attempt["correction_count"] = used
            return x, A, used
        if iteration == NODE_CORRECTIONS or path["newton_corrections"] >= budget:
            attempt["failure"] = ("total Newton correction budget reached"
                                  if path["newton_corrections"] >= budget
                                  else "eight-correction node budget reached")
            checkpoint()
            return None, None, used
        try:
            delta, error = previous.solve_linear(A, -loaded)
        except (ValueError, ZeroDivisionError) as exc:
            attempt["failure"] = f"corrector linear solve unresolved: {exc}"
            checkpoint()
            return None, None, used
        path["newton_corrections"] += 1
        used += 1
        saved["linear_residual"] = txt(error)
        saved["trials"] = []
        accepted = False
        for power in range(MAX_BACKTRACK_POWER+1):
            trial_x = x+mp.power(2, -power)*delta
            trial = {"power": power}
            saved["trials"].append(trial)
            try:
                Ft, _, dt = evaluate(trial_x, False)
                trial_norm = joint.maxabs(Ft-(1-load)*B)
                trial["loaded_norm"] = txt(trial_norm)
                if trial_norm < norm:
                    trial["accepted"] = True
                    trial_saved = snapshot(trial_x, Ft, load, B, dt)
                    path["last_evaluated"] = trial_saved
                    attempt["latest_accepted_correction"] = trial_saved
                    attempt["full_steps_only"] &= power == 0
                    x = trial_x
                    accepted = True
                    checkpoint()
                    break
                trial["rejection"] = "loaded residual did not strictly decrease"
            except nonlinear.DomainError as exc:
                trial["rejection"] = str(exc)
            checkpoint()
        if not accepted:
            attempt["failure"] = "all thirteen backtracking factors rejected"
            checkpoint()
            return None, None, used
    raise AssertionError("unreachable corrector exit")


def continue_load(evaluate, x0, B, record):
    tolerance = mp.mpf("1e-38")
    hmax, hmin = mp.mpf(1)/8, mp.mpf(1)/1024
    record.update({"load_vector": list(map(txt, B)), "nodes": [], "attempts": [],
                   "newton_corrections": 0, "target_reached": False,
                   "predictor_solves": 0, "node_tolerance": txt(tolerance)})
    x, load, h = x0.copy(), mp.mpf(0), hmax
    RECORD["live_stage"] = {"tag": record["tag"], "lambda": "0", "dps": mp.mp.dps,
                            "stage": "initial loaded node and required tangent matrix"}
    checkpoint()
    F, A, details = evaluate(x, True)
    first = snapshot(x, F, load, B, details)
    record["last_evaluated"] = first
    if joint.maxabs(F-B) >= tolerance:
        record["failure"] = "loaded seed misses frozen node tolerance"
        checkpoint()
        return None
    record["nodes"].append(first)
    checkpoint()
    for number in range(MAX_ATTEMPTS):
        step = min(h, 1-load)
        target = load+step
        attempt = {"attempt": number, "from_lambda": txt(load),
                   "target_lambda": txt(target), "step": txt(step)}
        record["attempts"].append(attempt)
        RECORD["live_stage"] = {"tag": record["tag"], "lambda": txt(load),
                                "stage": "load tangent solve"}
        checkpoint()
        try:
            tangent, error = previous.solve_linear(A, -B)
        except (ValueError, ZeroDivisionError) as exc:
            record["failure"] = f"predictor linear solve unresolved: {exc}"
            checkpoint()
            return None
        record["predictor_solves"] += 1
        attempt["predictor_linear_residual"] = txt(error)
        prediction = x+step*tangent
        attempt["prediction"] = list(map(txt, prediction))
        answer, next_A, used = correct(evaluate, prediction, target, B, tolerance,
                                       attempt, record, MAX_CORRECTIONS)
        if answer is not None:
            x, A, load = answer, next_A, target
            record["nodes"].append(record["last_evaluated"])
            record["last_corrected_lambda"] = txt(load)
            checkpoint()
            if load == 1:
                record["target_reached"] = True
                return x
            if used <= 4 and attempt["full_steps_only"]:
                h = min(hmax, 2*step)
            elif used >= 7:
                h = max(hmin, step/2)
            else:
                h = step
        else:
            if record["newton_corrections"] >= MAX_CORRECTIONS:
                record["failure"] = "total 96-correction path budget reached"
                checkpoint()
                return None
            h = step/2
            if h < hmin:
                record["failure"] = "retry would require load step below 1/1024"
                checkpoint()
                return None
    record["failure"] = "64 attempted load-node budget reached"
    checkpoint()
    return None


def calibrate():
    mp.mp.dps = 60

    def curved(x, need_jacobian):
        u, v = x
        if u <= 0:
            raise nonlinear.DomainError("control u is not positive")
        F = mp.matrix([u*u-1, v-u*u])
        A = mp.matrix([[2*u, 0], [-2*u, 1]]) if need_jacobian else None
        return F, A, {}

    positive = {"tag": "known curved control"}
    RECORD["calibrations"].append(positive)
    answer = continue_load(curved, mp.matrix([2, 4]), mp.matrix([3, 0]), positive)
    error = mp.inf if answer is None else joint.maxabs(answer-mp.matrix([1, 1]))
    for node in positive["nodes"]:
        load = mp.mpf(node["lambda"])
        truth = mp.matrix([mp.sqrt(4-3*load), 4-3*load])
        error = max(error, joint.maxabs(mp.matrix(list(map(mp.mpf, node["unknowns"]))) - truth))
    positive["known_curve_error"] = txt(error)
    check("Euler-Newton driver reproduces every node of known curved load path", error < mp.mpf("1e-35"))

    def no_root(x, need_jacobian):
        if x[0] <= 0:
            raise nonlinear.DomainError("control u is not positive")
        return (mp.matrix([x[0]**2+1]),
                mp.matrix([[2*x[0]]]) if need_jacobian else None, {})

    negative = {"tag": "impossible real target control"}
    RECORD["calibrations"].append(negative)
    answer = continue_load(no_root, mp.matrix([1]), mp.matrix([2]), negative)
    check("same driver rejects analytically impossible real zero-load target",
          answer is None and not negative["target_reached"] and bool(negative.get("failure")))


def evaluator(engine):
    def evaluate(x, need_jacobian):
        q, y = engine.unpack(x)

        def progress(cells):
            RECORD["live_stage"]["local_blocks"] = cells
            checkpoint()
            print(f"[INFO] {engine.tag}: {cells}/96 coupled action blocks", flush=True)

        g, H, meta = engine.evaluate(q, y, hessian=need_jacobian,
                                     progress=progress if need_jacobian else None)
        F = engine.residual(g, meta)
        A = engine.jacobian(H, meta) if need_jacobian else None
        details = {"gradient": list(map(txt, g)), "matter_action": txt(meta["matter_action"]),
                   "action": txt(meta["action"]),
                   "mean_material_duration": txt(-meta["matter_action"]/(8*mp.pi)),
                   "min_speed_square": txt(meta["min_speed_square"]),
                   "min_future_component": txt(meta["min_future_component"]),
                   "min_face_square_abs": txt(meta["min_face_square_abs"])}
        return F, A, details
    return evaluate


def main():
    hashes = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = hashes
    check("original model, negative evidence and new prospective protocol are frozen", hashes == FROZEN)
    calibrate()
    fine.p = fine.primitives()
    initial = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    currents = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    boundary = json.loads((HERE/"gravity_material_canonical_boundary.json").read_text())
    static = json.loads((HERE/"gravity_joint_current_legendre.json").read_text())
    engines = [nonlinear.Engine(initial, next(r for r in currents["carriers"] if r["tag"] == tag),
                                next(r for r in boundary["orders"] if r["tag"] == tag))
               for tag in ("subdivided/forward", "subdivided/reverse")]
    # The old helper has logging callbacks: redirect ALL of them before reuse.
    previous.check, previous.checkpoint, previous.RECORD = check, checkpoint, RECORD
    for index, engine in enumerate(engines):
        mp.mp.dps = 60
        engine.refresh()
        reference = next(r for r in static["orders"] if r["tag"] == engine.tag)
        B = mp.matrix([mp.mpf(reference["gradient"][i])/(8*mp.pi*mp.mpf("0.001"))
                       if i in nonlinear.NEW_GEO else 0 for i in nonlinear.UNKNOWN]+[0])
        check(f"{engine.tag}: auxiliary load has only declared new geometric support",
              len(B) == 224 and all(B[k] == 0 for k, i in enumerate(nonlinear.UNKNOWN)
                                   if i not in nonlinear.NEW_GEO) and B[223] == 0 and joint.maxabs(B) > 0)
        row = {"tag": engine.tag, "status": "running auxiliary load path"}
        RECORD["orders"].append(row)
        answer60 = continue_load(evaluator(engine), engine.initial_unknown(), B, row)
        if answer60 is None:
            row["status"] = "bounded continuation failure; original target unresolved"
            checkpoint()
            continue
        check(f"{engine.tag}: reached original zero-load target at 60 digits",
              row["target_reached"] and mp.mpf(row["nodes"][-1]["normalized_residual"]) < mp.mpf("1e-38"))
        mp.mp.dps = 90
        engine.refresh()
        refinement = {"tag": engine.tag+"/90-digit zero load", "newton_corrections": 0}
        row["refinement"] = refinement
        attempt = {}
        refinement["attempt"] = attempt
        answer90, _, _ = correct(evaluator(engine), answer60.copy(), mp.mpf(1),
                                 mp.matrix(224, 1), mp.mpf("1e-55"), attempt,
                                 refinement, NODE_CORRECTIONS)
        if answer90 is None:
            row["status"] = "90-digit original-target refinement failed; unaccepted"
            checkpoint()
            continue
        agreement = previous.relative(answer90, answer60)
        row["precision_state_error"] = txt(agreement)
        check(f"{engine.tag}: original 24-digit state agreement gate", agreement < mp.mpf("1e-24"))
        q, y = engine.unpack(answer90)
        evaluated = engine.evaluate(q, y, hessian=False)
        previous.verify_pair(engine, engines[1-index], q, y, evaluated, row)
        row["status"] = "primary zero-load nonlinear pair; independent acceptance pending"
        checkpoint()
    check("all earlier artifacts and sources remain byte-identical",
          all(sha256((ROOT/p).read_bytes()).hexdigest() == v for p, v in FROZEN.items()))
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
