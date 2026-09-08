#!/usr/bin/env python3
"""Independent full nonlinear first-gradient audit; no Newton or primary engine."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import traceback
import mpmath as mp
import sympy as sp
import verify_gravity_joint_current_legendre_adversarial as old

fine = old.fine
GEO, INDEX = old.GEO, old.INDEX
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_joint_turning_pair_adversarial.json"
CHECKPOINT = HERE / "gravity_joint_turning_pair_adversarial_checkpoint.json"
FROZEN = dict(old.FROZEN)
FROZEN.update({
    "reproducible/verify_gravity_joint_current_legendre_adversarial.py":
        "91fc8da29390de3ad3801b478d9dcd20e751db6ddd2414a2648dfe3ca846e14a",
})
# The completed primary artifact and this prospective scope are frozen before execution.
NEW_FROZEN = {
    "reproducible/gravity_joint_turning_pair.json":
        "20c523f2130e69fad456966c5fdedc928b05e8110ca5ed1a60da286bed9ce145",
    "docs/gravity/gravity_joint_turning_pair_adversarial_protocol.md":
        "ed27ee6ec62f1e04da4429d941e8aa33987eaa245861ab59e716d4b8b8bf2822",
}
CHECKS = {}
RECORD = {"scope": "Independent first-gradient evaluation of saved nonlinear endpoints",
          "dps": 100, "orders": [], "execution_completed": False}
INTERNAL = [i for i, v in enumerate(GEO) if v[0] in ("cross", "rho")]
OLD = [i for i, v in enumerate(GEO) if v[0] == "old"]+list(range(165, 188))
NEW = [i for i, v in enumerate(GEO) if v[0] == "new"]+list(range(188, 211))
UNKNOWN = INTERNAL+NEW+list(range(211, 296))


def txt(v):
    return mp.nstr(v, 85)


def checkpoint():
    RECORD["checks"] = CHECKS
    RECORD["passed"], RECORD["total"] = sum(CHECKS.values()), len(CHECKS)
    CHECKPOINT.write_text(json.dumps(RECORD, indent=2, sort_keys=True)+"\n")


def check(label, value):
    if label in CHECKS:
        raise ValueError("duplicate independent check")
    CHECKS[label] = bool(value)
    print(f"[{'PASS' if value else 'FAIL'}] {label}", flush=True)
    checkpoint()
    if not value:
        raise AssertionError(label)


def future(j, G):
    return j[3] > 0 and -(j.T*G*j)[0] > 0


def calibrate():
    G = mp.diag([1, 1, 1, -1])
    j = mp.matrix([mp.mpf(2)/7, mp.mpf(1)/5, -mp.mpf(3)/11, 2])
    factor = 8*mp.pi/17
    exact = factor*G*j/mp.sqrt(-(j.T*G*j)[0])
    fd = []
    for k in range(4):
        estimates = []
        for h in (mp.mpf("1e-18"), mp.mpf("5e-19")):
            plus, minus = j.copy(), j.copy()
            plus[k] += h
            minus[k] -= h
            estimates.append((-factor*mp.sqrt(-(plus.T*G*plus)[0])
                              +factor*mp.sqrt(-(minus.T*G*minus)[0]))/(2*h))
        fd.append((4*estimates[1]-estimates[0])/3)
    error = max(abs(a-b) for a, b in zip(fd, exact))
    RECORD["minkowski_norm_gradient_control_error"] = txt(error)
    check("known Minkowski current norm derivative before target", error < mp.mpf("1e-55"))
    check("past current rejected despite unchanged proper norm", future(j, G) and not future(-j, G))


def reconstruct(current, boundary):
    facets = [tuple(map(tuple, f)) for f in current["facets"]]
    index = {f: i for i, f in enumerate(facets)}
    basis = sp.zeros(300, 131)
    for k, column in enumerate(boundary["boundary_lift_columns"]+current["kernel_columns"]):
        for i, value in column:
            basis[i, k] = sp.Rational(value)
    normals = []
    for facet in facets:
        xs = [old.point(v) for v in facet]
        T = sp.Matrix.hstack(*(x-xs[0] for x in xs[1:]))
        normals.append([(-1)**a*T.extract([i for i in range(4) if i != a], range(3)).det()/6
                        for a in range(4)])
    result = {}
    recovered = True
    rest = sp.Matrix([0, 0, 0, 6])
    for saved in current["cells"]:
        cell = tuple(map(tuple, saved))
        ids = [index[cell[:i]+cell[i+1:]] for i in range(5)]
        N = sp.Matrix([normals[i] for i in ids])
        B = N[:4, :].inv()*basis[ids[:4], :]
        F0 = sp.Matrix([6*normals[i][3] for i in ids])
        recovered &= N*B == basis[ids, :] and N*rest == F0
        recovered &= N[:4, :].inv()*F0[:4, :] == rest
        xs = [old.point(v) for v in cell]
        E = sp.Matrix.hstack(*(x-xs[0] for x in xs[1:]))
        active = [i for i in range(131) if any(B[:, i])]
        result[cell] = (old.convert(E.inv()), old.rational(abs(E.det())/24),
                        old.convert(B[:, active]), active)
    check(f"{current['tag']}: independent normals recover all five traces and rest flux", recovered)
    return result


def evaluate(comb, q, y, reference, label):
    gradient = mp.matrix(296, 1)
    matter_action = mp.mpf(0)
    currents = {}
    admissible = True
    for count, cell in enumerate(comb["simplices"], 1):
        keys, first, x, B, active = old.local_first_gradient(cell, q, reference[cell])
        j = mp.matrix([0, 0, 0, 6])+B*mp.matrix([y[i] for i in active])
        for k in range(4):
            x[10+k] = j[k]
        squared = fine.p["simplex_squared"](cell, q)
        gram = mp.matrix([[(squared[0][a]+squared[0][b]-squared[a][b])/2
                           for b in range(1, 5)] for a in range(1, 5)])
        Einv, V, _, _ = reference[cell]
        G = Einv.T*gram*Einv
        admissible &= future(j, G) and mp.det(G) < 0
        admissible &= all(mp.det(G[:n, :n]) > 0 for n in (1, 2, 3))
        if not admissible:
            raise ValueError("independent nonlinear endpoint left physical current/metric domain")
        currents[cell] = j
        local = first(x)
        for k, key in enumerate(keys):
            gradient[INDEX[key]] += local[k]
        current_gradient = B.T*local[10:14, :]
        for k, i in enumerate(active):
            gradient[165+i] += current_gradient[k]
        matter_action -= 8*mp.pi*V*mp.sqrt(-(j.T*G*j)[0])
        if count % 24 == 0:
            RECORD["live_stage"] = {"label": label, "cells": count, "total": 96}
            checkpoint()
            print(f"[INFO] {label}: {count}/96 independent nonlinear first gradients", flush=True)
    for row in comb["triangles"]:
        base = mp.pi if len({t for _, t in row["states"]}) == 1 else 2*mp.pi
        _, derivative = fine.p["triangle_area_and_derivatives"](row["states"], q)
        for key, value in derivative:
            gradient[INDEX[key]] -= mp.j*row["count"]*base*value
    for i, key in enumerate(GEO):
        gradient[i] *= q[key]
    imaginary = max(abs(mp.im(v)) for v in gradient)
    check(f"{label}: independent full gradient is real and domain admissible", admissible and imaginary < mp.mpf("1e-70"))
    return gradient.apply(mp.re), matter_action, currents


def coordinates(initial, snapshot):
    lengths = {tuple(fine.mask(t) for t in k.split("|")): mp.mpf(v)
               for k, v in initial["selected"]["120"]["edge_lengths"].items()}
    q = fine.product(lengths, mp.mpf("0.001"))
    x = list(map(mp.mpf, snapshot["unknowns"]))
    y = mp.matrix(131, 1)
    for k, i in enumerate(UNKNOWN):
        if i < 165:
            q[GEO[i]] = mp.exp(x[k])
        else:
            y[i-165] = x[k]
    for i in OLD[:50]:
        q[GEO[i]] = lengths[GEO[i][1:]]**2*mp.exp(2*x[223])
    return q, y


def decode_q(saved):
    result = {}
    for key, value in saved.items():
        kind, *indices = key.split(":")
        result[(kind,)+tuple(map(int, indices))] = mp.mpf(value)
    return result


def main():
    check("completed primary and independent protocol hashes frozen", len(NEW_FROZEN) == 2)
    actual = {p: sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN | NEW_FROZEN}
    RECORD["input_hashes"] = actual
    check("all independent inputs retain exact frozen hashes", actual == FROZEN | NEW_FROZEN)
    fine.p = fine.primitives()
    mp.mp.dps = 100
    calibrate()
    initial = json.loads((HERE/"gravity_intrinsic_fine_initial_metric.json").read_text())
    primary = json.loads((HERE/"gravity_joint_turning_pair.json").read_text())
    current = json.loads((HERE/"gravity_material_current_carrier.json").read_text())
    boundary = json.loads((HERE/"gravity_material_canonical_boundary.json").read_text())
    check("primary procedure completed and both frozen orders recorded",
          primary["execution_completed"] and len(primary["orders"]) == 2)
    populations = {fine.mask(r["label"]): r["population"] for r in initial["types"]}
    refs, combs = {}, {}
    for tag, order in zip(("subdivided/forward", "subdivided/reverse"), fine.ORDERS):
        data = next(r for r in current["carriers"] if r["tag"] == tag)
        bd = next(r for r in boundary["orders"] if r["tag"] == tag)
        refs[tag] = reconstruct(data, bd)
        combs[tag] = fine.incidence(order, populations)
    for row in primary["orders"]:
        tag = row["tag"]
        stage = row["precisions"][-1]
        state = stage["steps"][-1]
        q, y = coordinates(initial, state)
        gradient, matter, currents1 = evaluate(combs[tag], q, y, refs[tag], tag+"/endpoint")
        expected = mp.matrix(list(map(mp.mpf, state["gradient"])))
        error = old.relative(gradient, expected)
        comparison_gate = mp.mpf("1e-35" if stage["dps"] == 60 else "1e-55")
        check(f"{tag}: all 296 nonlinear first gradients independently agree", error < comparison_gate)
        T0 = mp.mpf("0.001")
        residual = max([abs(gradient[i])/(8*mp.pi*T0) for i in UNKNOWN]
                       +[abs(-matter/(8*mp.pi)-T0)/T0])
        check(f"{tag}: full action-defined-clock residual independently agrees",
              abs(residual-mp.mpf(state["normalized_residual"])) < comparison_gate)
        result = {"tag": tag, "primary_status": row["status"], "primary_dps": stage["dps"],
                  "gradient_error": txt(error), "normalized_residual": txt(residual),
                  "gradient": [txt(v) for v in gradient], "matter_action": txt(matter),
                  "pair_verified": False}
        RECORD["orders"].append(result)
        if "pair" in row:
            pair = row["pair"]
            other = "subdivided/reverse" if tag.endswith("forward") else "subdivided/forward"
            q2, y2 = decode_q(pair["second_q"]), mp.matrix(list(map(mp.mpf, pair["second_current_coordinates"])))
            g2, m2, currents2 = evaluate(combs[other], q2, y2, refs[other], tag+"/reflected")
            check(f"{tag}: opposite-order full first gradient agrees", old.relative(
                g2, mp.matrix(list(map(mp.mpf, pair["second_gradient"])))) < mp.mpf("1e-55"))
            seams = [gradient[i]+g2[j] for i, j in zip(NEW, OLD)]
            internal = INTERNAL+list(range(211, 296))
            all_residual = max([abs(gradient[i]) for i in internal]+[abs(g2[i]) for i in internal]
                               +[abs(v) for v in seams])/(8*mp.pi*T0)
            check(f"{tag}: all 300 interior and 73 seam equations hold independently", all_residual < mp.mpf("1e-55"))
            R = mp.diag([-1, -1, -1, 1])
            current_error = max(max(abs(v) for v in currents2[fine.canonical((s, 1-t) for s, t in cell)]-R*j)
                                for cell, j in currents1.items())
            geometric_match = max(abs(q[GEO[i]]-q2[GEO[j]]) for i, j in zip(NEW[:50], OLD[:50]))
            mass_match = max(abs(y[23+i]-y2[i]) for i in range(23))
            positive_mass = True
            for vector in (y, y2):
                for start in (0, 23):
                    entries = list(vector[start:start+23, :])
                    positive_mass &= min([mp.mpf(1)/24+v for v in entries]
                                         +[mp.mpf(1)/24-mp.fsum(entries)]) > 0
            check(f"{tag}: geometric and positive mass seam with direct current reflection",
                  max(current_error, geometric_match, mass_match) < mp.mpf("1e-55") and positive_mass)
            check(f"{tag}: proper duration agrees across reflected halves", abs(matter-m2)/(8*mp.pi*T0) < mp.mpf("1e-55"))
            result.update({"pair_verified": True, "all_equations_normalized_residual": txt(all_residual),
                           "second_gradient": [txt(v) for v in g2], "seam": [txt(v) for v in seams],
                           "current_reflection_error": txt(current_error)})
        checkpoint()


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
    print(f"RESULT: {RECORD['passed']}/{RECORD['total']}; pair acceptance is reported separately", flush=True)
    raise SystemExit(0 if RECORD["execution_completed"] and all(CHECKS.values()) else 1)
