#!/usr/bin/env python3
"""Direct contained Minkowski paths, with no Regge function or derivatives."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp

HERE = Path(__file__).resolve().parent
OUT = HERE/"gravity_centered_vertex_test_adversarial.json"
GEOMETRY_SHA = "eb9f56029023d4d1aa49260e3bfb160e64bc878d47200c648fdcbc713c80aa5b"
REPORT = {"protocol_commit": "54014c1", "checks": {}, "rows": [],
          "new_roots_solved": False, "self_force_computed": False,
          "complete_coupled_matter_computed": False, "spatial_refinement_computed": False}


def check(name, ok):
    REPORT["checks"][name] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}", flush=True)


def sqnorm(vector):
    return sum(value*value for value in vector)


def path_lengths(lower, shared, upper, first_h, second_h, alpha, vertex):
    # Independent normal-time embedding of each homogeneous flat cell.
    rho2 = sqnorm(vertex)
    first_T = mp.sqrt(first_h**2+rho2*(shared-lower)**2)
    second_T = mp.sqrt(second_h**2+rho2*(upper-shared)**2)
    start = [lower*u for u in vertex]
    crossing = [(shared-alpha)*u for u in vertex]
    end = [upper*u for u in vertex]
    first_interval = first_T**2-sqnorm([y-x for x, y in zip(start, crossing)])
    second_interval = second_T**2-sqnorm([z-y for y, z in zip(crossing, end)])
    weights = [1-3*alpha/(4*shared)]+[alpha/(4*shared)]*3
    contained = (lower > 0 and shared > 0 and upper > 0 and alpha >= 0
                 and all(w >= 0 for w in weights) and abs(sum(weights)-1) < mp.mpf("1e-70"))
    timelike = first_h > 0 and second_h > 0 and first_interval > 0 and second_interval > 0
    if not (contained and timelike):
        return {"admissible": False}
    gain = mp.sqrt(first_interval)+mp.sqrt(second_interval)-first_h-second_h
    return {"admissible": True, "gain_value": gain,
            "gain": mp.nstr(gain, 60),
            "minimum_barycentric_weight": mp.nstr(min(weights), 40),
            "minimum_interval_squared": mp.nstr(min(first_interval, second_interval), 40)}


def main():
    raw = (HERE/"gravity_centered_small_step_adversarial.json").read_bytes()
    check("only the independently solved frozen geometry supplies endpoints", hashlib.sha256(raw).hexdigest() == GEOMETRY_SHA)
    geometry = json.loads(raw)
    check("all forty geometry cases have both independent successful seeds",
          len(geometry["numeric"]) == 40 and all(
              len(row["seeds"]) == 2 and all(seed["converged"] for seed in row["seeds"])
              for row in geometry["numeric"]))
    for dps in (90, 140):
        with mp.workdps(dps):
            factor = 2*mp.sqrt(2)
            tetra = [[mp.mpf(x)/factor for x in point] for point in
                     ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
            check(f"{dps} digits: explicit tetrahedron has unit edges and squared circumradius three eighths",
                  abs(sqnorm(tetra[0])-mp.mpf(3)/8) < mp.mpf("1e-70")
                  and all(abs(sqnorm([a-b for a, b in zip(tetra[i], tetra[j])])-1) < mp.mpf("1e-70")
                          for i in range(4) for j in range(i)))
            for q0, q1, expect_gain in ((0, 0, False), (0, mp.mpf(1)/2, False), (0, -mp.mpf(1)/2, True)):
                h = mp.mpf(".01")
                lower, shared, upper = mp.mpf(1), 1+h*q0, 1+h*q0+h*q1
                tests = [path_lengths(lower, shared, upper, h, h, h*h/divisor, tetra[0]) for divisor in (100, 200)]
                check(f"{dps} digits: known slope control ({q0},{q1}) gives the required proper-time direction",
                      all(result["admissible"] and (result["gain_value"] > mp.mpf("1e-45") if expect_gain
                                                   else result["gain_value"] < -mp.mpf("1e-45")) for result in tests))
            current = []
            for geom in geometry["numeric"]:
                lower, shared, h = [mp.mpf(geom[key]) for key in ("l0", "l1", "h")]
                for seed in geom["seeds"]:
                    upper, k = mp.mpf(seed["l2"]), mp.mpf(seed["h2"])
                    baseline = path_lengths(lower, shared, upper, h, k, mp.mpf(0), tetra[0])
                    for divisor in (100, 200):
                        alpha = h*h/divisor
                        forward = path_lengths(lower, shared, upper, h, k, alpha, tetra[0])
                        reverse = path_lengths(upper, shared, lower, k, h, alpha, tetra[0])
                        admissible = baseline["admissible"] and forward["admissible"] and reverse["admissible"]
                        out = {"evaluation_dps": dps, "source_dps": geom["dps"],
                               "velocity": geom["velocity"], "h": geom["h"],
                               "seed": seed["factor"], "displacement_divisor": divisor,
                               "admissible": bool(admissible)}
                        if admissible:
                            bound = mp.mpf("1e-45")*max(1, h, k)
                            out.update({
                                "baseline_is_original_proper_duration": bool(abs(baseline["gain_value"]) < bound),
                                "gain": forward["gain"], "reversed_gain": reverse["gain"],
                                "gain_positive": bool(forward["gain_value"] > bound),
                                "reversal_agrees": bool(reverse["gain_value"] > bound
                                    and abs(reverse["gain_value"]-forward["gain_value"]) < bound),
                                "minimum_barycentric_weight": forward["minimum_barycentric_weight"],
                                "minimum_interval_squared": forward["minimum_interval_squared"],
                            })
                        current.append(out)
                        REPORT["rows"].append(out)
            check(f"{dps} digits: all 160 frozen displaced paths are contained and timelike",
                  len(current) == 160 and all(row["admissible"] for row in current))
            check(f"{dps} digits: direct unperturbed geometry recovers both vertex proper durations",
                  all(row.get("baseline_is_original_proper_duration", False) for row in current))
            check(f"{dps} digits: every frozen inward displacement strictly increases proper time",
                  all(row.get("gain_positive", False) for row in current))
            check(f"{dps} digits: reversing the completed pair changes no decision",
                  all(row.get("reversal_agrees", False) for row in current))
    # The sign-based primary is read only now, after all direct geometry.
    primary = json.loads((HERE/"gravity_centered_vertex_test.json").read_text())
    check("the primary sign audit is complete and passed", primary["passed"] == primary["total"] and len(primary["rows"]) == 40)
    index = {(row["dps"], row["velocity"], row["h"]): row["vertex_test_fails"] for row in primary["rows"]}
    check("all direct length decisions agree with the independently obtained sign criterion",
          len(REPORT["rows"]) == 320 and all(row.get("gain_positive", False) == index[(row["source_dps"], row["velocity"], row["h"])]
                                            for row in REPORT["rows"]))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        REPORT["exception"] = f"{type(exc).__name__}: {exc}"
        check("direct path audit completed without an exception", False)
    REPORT["passed"] = sum(REPORT["checks"].values())
    REPORT["total"] = len(REPORT["checks"])
    ok = bool(REPORT["checks"]) and all(REPORT["checks"].values())
    REPORT["outcome"] = "CENTERED_VERTEX_FREE_PARTICLE_BOUNDED_NO_GO" if ok else "OPEN"
    OUT.write_text(json.dumps(REPORT, indent=2, sort_keys=True)+"\n")
    print(f"{REPORT['passed']}/{REPORT['total']} {REPORT['outcome']}", flush=True)
    sys.exit(0 if ok else 1)
