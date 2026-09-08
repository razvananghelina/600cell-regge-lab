#!/usr/bin/env python3
"""Independent full loaded-node and zero-load pair audit, not another solve."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import traceback
import mpmath as mp
import verify_gravity_joint_turning_pair_adversarial as endpoint

old, fine = endpoint.old, endpoint.fine
GEO, UNKNOWN = endpoint.GEO, endpoint.UNKNOWN
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_joint_turning_load_continuation_adversarial.json"
CHECKPOINT = HERE / "gravity_joint_turning_load_continuation_adversarial_checkpoint.json"
PRIMARY = "reproducible/gravity_joint_turning_load_continuation.json"
# Bind ONLY after preserving the completed first primary execution in git.
PRIMARY_HASH = "b31aa4a586bf78f0ff93441cc62d2a6cbbfc4b49ddc180f676d46b3ec11b2b73"
FROZEN = dict(endpoint.FROZEN)
FROZEN.update({
    "docs/gravity/gravity_joint_turning_load_continuation_protocol.md":
        "7c4577d77abf24f9a8c334d1a737d031df3623889bf450eda12869397778d7f7",
    "reproducible/verify_gravity_joint_turning_pair_adversarial.py":
        "3b244f30d9809e66f02b6f53326eb51d24e63e8d8746304e11af821afa2d71af",
    "reproducible/verify_gravity_joint_turning_load_continuation.py":
        "ac53b35a4bd13799f44f5f6299e8bdf9255141bd8df8373a7dc5869a50c6496c",
    "reproducible/gravity_joint_current_legendre.json":
        "1190f37b5238a5c3d3b730e66668b5c31f35dd8515eb65cbee277efb89421467",
    "reproducible/gravity_joint_turning_pair_adversarial.json":
        "79df6a446eec269094f3e838d3b366730f729bd940026ff1a2293fd1e1ee5b4c",
    "reproducible/gravity_joint_turning_pair_adversarial_checkpoint.json":
        "79df6a446eec269094f3e838d3b366730f729bd940026ff1a2293fd1e1ee5b4c",
})
CHECKS = {}
RECORD = {"scope": "Independent all-component load-node, failed-endpoint and conditional reflected-pair audit",
          "dps": 100, "orders": [], "execution_completed": False}


def txt(x):
    return mp.nstr(x, 85)


def checkpoint():
    RECORD["checks"] = CHECKS
    RECORD["passed"], RECORD["total"] = sum(CHECKS.values()), len(CHECKS)
    temp = CHECKPOINT.with_suffix(".tmp.json")
    temp.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")
    temp.replace(CHECKPOINT)


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate independent assertion")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)
    checkpoint()
    if not condition:
        raise AssertionError(label)


def vector_norm(v):
    return max(abs(x) for x in v)


def residual(gradient, matter):
    T0 = mp.mpf("0.001")
    return mp.matrix([gradient[i]/(8*mp.pi*T0) for i in UNKNOWN]
                     +[(-matter/(8*mp.pi)-T0)/T0])


def domain(q, y, comb, q0, label):
    positive = min(q.values()) > 0
    for start in (0, 23):
        small = list(y[start:start+23, :])
        positive &= min([mp.mpf(1)/24+v for v in small]
                        +[mp.mpf(1)/24-mp.fsum(small)]) > 0
    same_signs = True
    for cell in comb["simplices"]:
        current = fine.p["simplex_squared"](cell, q)
        base = fine.p["simplex_squared"](cell, q0)
        for n in range(2, 6):
            for face in combinations(range(5), n):
                same_signs &= (fine.p["signed_volume_square"](current, face)
                               *fine.p["signed_volume_square"](base, face) > 0)
    check(f"{label}: positive masses and original nonnull signed-face component",
          positive and same_signs)


def audit_state(initial, saved, B, comb, reference, q0, label, corrected):
    q, y = endpoint.coordinates(initial, saved)
    domain(q, y, comb, q0, label)
    gradient, matter, currents = endpoint.evaluate(comb, q, y, reference, label)
    F = residual(gradient, matter)
    loaded = F-(1-mp.mpf(saved["lambda"]))*B
    expected_g = mp.matrix(list(map(mp.mpf, saved["gradient"])))
    expected_F = mp.matrix(list(map(mp.mpf, saved["residual"])))
    expected_loaded = mp.matrix(list(map(mp.mpf, saved["loaded_residual"])))
    gate = mp.mpf("1e-55" if saved["dps"] == 90 else "1e-35")
    errors = [old.relative(gradient, expected_g), old.relative(F, expected_F),
              old.relative(loaded, expected_loaded)]
    check(f"{label}: all first-gradient and both full residual vectors agree", max(errors) < gate)
    if corrected:
        target_gate = mp.mpf("1e-55" if saved["dps"] == 90 else "1e-28")
        check(f"{label}: every loaded equation including unchanged clock holds",
              vector_norm(loaded) < target_gate)
    result = {"label": label, "lambda": saved["lambda"], "dps": saved["dps"],
              "corrected_node": corrected, "gradient_error": txt(errors[0]),
              "residual_error": txt(errors[1]), "loaded_residual_error": txt(errors[2]),
              "gradient": list(map(txt, gradient)), "residual": list(map(txt, F)),
              "loaded_residual": list(map(txt, loaded)), "original_norm": txt(vector_norm(F)),
              "loaded_norm": txt(vector_norm(loaded)), "matter_action": txt(matter),
              "mean_material_duration": txt(-matter/(8*mp.pi))}
    return result, (q, y, gradient, matter, currents)


def audit_pair(row, first, other_comb, other_reference, q0, result):
    tag, pair = row["tag"], row["pair"]
    q, y, g1, m1, currents1 = first
    q2 = endpoint.decode_q(pair["second_q"])
    y2 = mp.matrix(list(map(mp.mpf, pair["second_current_coordinates"])))
    domain(q2, y2, other_comb, q0, tag+"/reflected")
    g2, m2, currents2 = endpoint.evaluate(other_comb, q2, y2, other_reference, tag+"/reflected")
    gate, divisor = mp.mpf("1e-55"), 8*mp.pi*mp.mpf("0.001")
    check(f"{tag}: all opposite-order first gradients agree",
          old.relative(g2, mp.matrix(list(map(mp.mpf, pair["second_gradient"])))) < gate)
    internal = endpoint.INTERNAL+list(range(211, 296))
    seam = [g1[i]+g2[j] for i, j in zip(endpoint.NEW, endpoint.OLD)]
    full_norm = max([abs(g1[i]) for i in internal]+[abs(g2[i]) for i in internal]
                    +[abs(v) for v in seam])/divisor
    check(f"{tag}: all 300 internal and 73 actual seam equations", full_norm < gate)
    reflection = mp.diag([-1, -1, -1, 1])
    current_error = max(vector_norm(currents2[fine.canonical((m, 1-t) for m, t in cell)]
                                    -reflection*j) for cell, j in currents1.items())
    metric_error = max(abs(q[GEO[i]]-q2[GEO[j]])
                       for i, j in zip(endpoint.NEW[:50], endpoint.OLD[:50]))
    mass_error = vector_norm([y[23+i]-y2[i] for i in range(23)])
    check(f"{tag}: actual metric mass and future-current reflection match",
          max(current_error, metric_error, mass_error) < gate)
    clock = max(abs(-m1/divisor-1), abs(-m2/divisor-1))
    change = max(abs(mp.log(q[GEO[i]]/q[("old",)+GEO[i][1:]]))/2 for i in endpoint.NEW[:50])
    check(f"{tag}: original positive duration and nonstatic spatial change",
          clock < gate and change > mp.mpf("1e-24"))
    result.update({"pair_verified": True, "all_equations_normalized_residual": txt(full_norm),
                   "seam": list(map(txt, seam)), "second_gradient": list(map(txt, g2)),
                   "current_reflection_error": txt(current_error),
                   "max_log_spatial_change": txt(change)})


def main():
    if not len(PRIMARY_HASH) == 64:
        raise RuntimeError("Primary artifact not yet bound; do not execute before preserving it")
    FROZEN[PRIMARY] = PRIMARY_HASH
    actual = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    RECORD["input_hashes"] = actual
    check("preserved completed primary, independent scope and original sources frozen", actual == FROZEN)
    # Reused first-gradient helpers log through these three globals. Never let
    # them write a prior scientific artifact or checkpoint.
    endpoint.check, endpoint.checkpoint, endpoint.RECORD = check, checkpoint, RECORD
    fine.p = fine.primitives()
    mp.mp.dps = 100
    endpoint.calibrate()
    primary = json.loads((ROOT/PRIMARY).read_text())
    initial = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    current = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    boundary = json.loads((HERE/"gravity_material_canonical_boundary.json").read_text())
    static = json.loads((HERE/"gravity_joint_current_legendre.json").read_text())
    check("primary procedure terminal with both mandatory orders",
          primary["execution_completed"] and len(primary["orders"]) == 2)
    populations = {fine.mask(r["label"]): r["population"] for r in initial["types"]}
    references, combs = {}, {}
    for tag, order in zip(("subdivided/forward", "subdivided/reverse"), fine.ORDERS):
        data = next(r for r in current["carriers"] if r["tag"] == tag)
        bd = next(r for r in boundary["orders"] if r["tag"] == tag)
        references[tag] = endpoint.reconstruct(data, bd)
        combs[tag] = fine.incidence(order, populations)
    lengths = {tuple(fine.mask(t) for t in k.split("|")): mp.mpf(v)
               for k, v in initial["selected"]["120"]["edge_lengths"].items()}
    q0 = fine.product(lengths, mp.mpf("0.001"))
    for row in primary["orders"]:
        tag = row["tag"]
        reference = next(r for r in static["orders"] if r["tag"] == tag)
        B = mp.matrix([mp.mpf(reference["gradient"][i])/(8*mp.pi*mp.mpf("0.001"))
                       if i in endpoint.NEW[:50] else 0 for i in UNKNOWN]+[0])
        check(f"{tag}: constant load independently reconstructed with clock and matter support zero",
              old.relative(B, mp.matrix(list(map(mp.mpf, row["load_vector"])))) < mp.mpf("1e-55")
              and B[223] == 0)
        result = {"tag": tag, "primary_status": row["status"], "nodes": [], "pair_verified": False}
        RECORD["orders"].append(result)
        for index, saved in enumerate(row["nodes"][1:], 1):
            audited, _ = audit_state(initial, saved, B, combs[tag], references[tag], q0,
                                      tag+f"/node{index}", True)
            result["nodes"].append(audited)
            checkpoint()
        if not row["target_reached"]:
            saved = row["last_evaluated"]
            audited, _ = audit_state(initial, saved, B, combs[tag], references[tag], q0,
                                      tag+"/failed_endpoint", False)
            result["failed_endpoint"] = audited
            check(f"{tag}: primary retains bounded failure without an original-target claim",
                  bool(row.get("failure")) and "pair" not in row)
        if "refinement" in row:
            saved = row["refinement"]["last_evaluated"]
            corrected = row["refinement"]["attempt"].get("converged", False)
            audited, first = audit_state(initial, saved, B, combs[tag], references[tag], q0,
                                         tag+"/90digit_target", corrected)
            result["refinement"] = audited
            if "pair" in row:
                other = "subdivided/reverse" if tag.endswith("forward") else "subdivided/forward"
                audit_pair(row, first, combs[other], references[other], q0, result)
        checkpoint()
    check("all reused earlier artifacts and sources remain byte-identical",
          all(sha256((ROOT/p).read_bytes()).hexdigest() == v for p, v in FROZEN.items()))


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
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}; pair acceptance is a separate outcome", flush=True)
    raise SystemExit(0 if RECORD["execution_completed"] and all(CHECKS.values()) else 1)
