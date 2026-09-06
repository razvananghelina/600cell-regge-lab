#!/usr/bin/env python3
"""Covariant segment vectors and independent continuous particle variation."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as s

HERE = Path(__file__).resolve().parent
OUT = HERE/"gravity_vertex_temporal_residual_adversarial.json"
GEOMETRY_SHA = "eb9f56029023d4d1aa49260e3bfb160e64bc878d47200c648fdcbc713c80aa5b"
PRIMARY_SHA = "76084ffe9a584cc1f64199d047d9ec55eeee6c1642bf6dbc2e186711da9cb844"
REPORT = {"protocol_commit": "5c2258f", "checks": {}, "rows": [],
          "new_roots_solved": False, "spatial_refinement_computed": False,
          "global_singular_acceleration_claimed": False}


def check(name, ok):
    REPORT["checks"][name] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}", flush=True)


def zero(expression):
    return s.simplify(s.expand(expression)) == 0


def continuum_variation():
    mu, rho = s.symbols("mu rho", positive=True)
    z, w, beta, v, a = s.symbols("z w beta v a", real=True)
    L = -mu*s.sqrt(1-z*z)
    momentum = s.diff(L, z)
    density = s.diff(momentum, z).subs(z, rho*w)*rho*beta/mu
    D = 1-rho*rho*w*w
    check("continuous particle action gives the inward bump density at fixed normal time",
          zero(density-rho*beta/D**s.Rational(3, 2)))
    # Here |rho*w|<1, b_T=w, b_TT=beta, q=db/dtau.
    proper_slope = w/s.sqrt(D)
    proper_acceleration = s.diff(proper_slope, w)*beta/s.sqrt(D)
    check("the normal-to-proper-time derivative dictionary is derived rather than substituted as a clock choice",
          zero(proper_acceleration-beta/D**2))
    gamma = s.sqrt(1+rho*rho*v*v)
    normal_velocity = v/gamma
    density_at_state = s.simplify(density.subs({w: normal_velocity, beta: a/gamma**4}, simultaneous=True))
    check("the continuous inward density equals the independent normal-time limit",
          zero(density_at_state-rho*a/gamma))
    check("converting the integration measure gives the proper-time density",
          zero(gamma*density_at_state-rho*a))
    positive_a = s.symbols("positive_a", positive=True)
    check("a nonnegative inward bump has negative action variation near a concave timelike state",
          density_at_state.subs(a, -positive_a).is_negative is True)
    check("the same bump does not falsely reject inertial or outward-accelerating controls",
          zero(density_at_state.subs(a, 0))
          and density_at_state.subs(a, positive_a).is_positive is True)
    boost = s.Matrix([[s.Rational(5, 4), s.Rational(3, 4), 0, 0],
                      [s.Rational(3, 4), s.Rational(5, 4), 0, 0],
                      [0, 0, 1, 0], [0, 0, 0, 1]])
    metric = s.diag(-1, 1, 1, 1)
    check("the frozen rational boost exactly preserves the Minkowski metric",
          boost.T*metric*boost == metric)
    REPORT["continuum"] = {
        "particle_lagrangian": str(L), "normal_time_density_per_mass": str(density),
        "proper_slope_derivative": str(proper_acceleration),
        "density_at_center": str(density_at_state),
        "hypotheses": "C2 radial scale b(T)>0, |rho*b_T|<1, a fixed flat-cell world tube, fixed endpoints and an admissible inward compactly supported bump. A negative continuous density makes its action variation negative on a sufficiently small interval.",
        "scope": "Local jet/one-sided continuum interpretation, not convergence of an entire finite-time Regge history or a smooth chart through the whole singular star.",
    }


def dot(left, right):
    return -left[0]*right[0]+sum(a*b for a, b in zip(left[1:], right[1:]))


def subtract(left, right):
    return [a-b for a, b in zip(left, right)]


def boost(vector):
    return [(5*vector[0]+3*vector[1])/4, (3*vector[0]+5*vector[1])/4,
            vector[2], vector[3]]


def normalize(displacement):
    proper_length = mp.sqrt(-dot(displacement, displacement))
    return [value/proper_length for value in displacement], proper_length


def observables(first, second, W, N):
    U0, h = normalize(first)
    U1, k = normalize(second)
    normal0, normal1 = -dot(first, N), -dot(second, N)
    j = dot(subtract(U0, U1), W)
    relative_argument = -dot(U0, U1)
    # No clamping: a genuinely inadmissible argument must fail the audit.
    rapidity = mp.acosh(relative_argument)
    dtau, dnormal = (h+k)/2, (normal0+normal1)/2
    return {"j": j, "R_tau": j/dtau, "R_T": j/dnormal,
            "signed_rapidity_rate": mp.sign(j)*rapidity/dtau,
            "relative_argument": relative_argument,
            "future": U0[0] > 0 and U1[0] > 0 and normal0 > 0 and normal1 > 0,
            "frame_error": max(abs(dot(U0, U0)+1), abs(dot(U1, U1)+1),
                               abs(dot(W, W)-1), abs(dot(N, N)+1), abs(dot(W, N)))}


def close(x, y, tolerance):
    return abs(x-y) < tolerance*max(1, abs(x), abs(y))


def direct_geometry():
    raw = (HERE/"gravity_centered_small_step_adversarial.json").read_bytes()
    check("the source geometry comes only from the unchanged independent solve", hashlib.sha256(raw).hexdigest() == GEOMETRY_SHA)
    data = json.loads(raw)
    keys = ("R_tau", "R_T", "signed_rapidity_rate")
    for dps in (90, 140):
        with mp.workdps(dps):
            bound = mp.mpf("1e-60" if dps == 90 else "1e-100")
            # Known-answer kinematic calibration precedes all Regge cases.
            acceleration, separation = mp.mpf(3)/5, mp.mpf(1)/20
            eta0, eta1 = -acceleration*separation/2, acceleration*separation/2
            U0 = [mp.cosh(eta0), mp.sinh(eta0), mp.mpf(0), mp.mpf(0)]
            U1 = [mp.cosh(eta1), mp.sinh(eta1), mp.mpf(0), mp.mpf(0)]
            known = mp.acosh(-dot(U0, U1))/separation
            check(f"{dps} digits: invariant hyperbola calibration gives three fifths",
                  close(known, acceleration, bound))
            rest = [mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)]
            check(f"{dps} digits: inertial calibration gives exactly zero relative rapidity",
                  mp.acosh(-dot(rest, rest)) == 0)
            check(f"{dps} digits: the hyperbola remains calibrated after a common boost",
                  close(mp.acosh(-dot(boost(U0), boost(U1)))/separation, acceleration, bound))
            N = rest
            vertex = [1/(2*mp.sqrt(2))]*3
            radius = mp.sqrt(sum(x*x for x in vertex))
            W = [mp.mpf(0)]+[-x/radius for x in vertex]
            check(f"{dps} digits: boosting the normal but not the displacement fails slice tangency",
                  abs(dot(boost(N), W)) > mp.mpf(".01"))
            check(f"{dps} digits: reversing only one time component fails future orientation",
                  [-U1[0], U1[1], U1[2], U1[3]][0] < 0)
            current = []
            for group in data["numeric"]:
                lower, shared, h = [mp.mpf(group[key]) for key in ("l0", "l1", "h")]
                for seed in group["seeds"]:
                    upper, k = mp.mpf(seed["l2"]), mp.mpf(seed["h2"])
                    delta0, delta1 = shared-lower, upper-shared
                    first = [mp.sqrt(h*h+radius*radius*delta0*delta0)]+[delta0*x for x in vertex]
                    second = [mp.sqrt(k*k+radius*radius*delta1*delta1)]+[delta1*x for x in vertex]
                    original = observables(first, second, W, N)
                    transformed = observables(boost(first), boost(second), boost(W), boost(N))
                    reversed_first = [second[0]]+[-x for x in second[1:]]
                    reversed_second = [first[0]]+[-x for x in first[1:]]
                    reversed_pair = observables(reversed_first, reversed_second, W, N)
                    scale = mp.mpf(3)/2
                    scaled = observables([scale*x for x in first], [scale*x for x in second], W, N)
                    result = {"evaluation_dps": dps, "source_dps": group["dps"],
                              "velocity": group["velocity"], "h": group["h"], "seed": seed["factor"],
                              **{key: mp.nstr(original[key], 60) for key in keys},
                              "j": mp.nstr(original["j"], 60),
                              "future_and_normalized": bool(original["future"] and transformed["future"]
                                  and original["frame_error"] < bound and transformed["frame_error"] < bound),
                              "negative_inward_density": bool(original["R_tau"] < 0 and original["R_T"] < 0),
                              "boost_invariant": bool(all(close(original[key], transformed[key], bound) for key in keys)),
                              "reversal_invariant": bool(all(close(original[key], reversed_pair[key], bound) for key in keys)),
                              "scale_degree": bool(all(close(original[key], scale*scaled[key], bound) for key in keys))}
                    current.append(result)
                    REPORT["rows"].append(result)
            check(f"{dps} digits: all eighty independently solved source geometries were retained", len(current) == 80)
            for field, title in (("future_and_normalized", "unit vectors and slice tangent are admissible"),
                                 ("negative_inward_density", "all covariant inward densities are negative"),
                                 ("boost_invariant", "all observables survive a common Lorentz boost"),
                                 ("reversal_invariant", "completed time reversal preserves the decision"),
                                 ("scale_degree", "the residuals have inverse-length degree")):
                check(f"{dps} digits: "+title, all(row[field] for row in current))


def comparison():
    # No primary quantities supplied the independent continuum or geometry.
    raw = (HERE/"gravity_vertex_temporal_residual.json").read_bytes()
    check("final comparison uses the committed primary residual artifact", hashlib.sha256(raw).hexdigest() == PRIMARY_SHA)
    data = json.loads(raw)
    check("the primary completed all seventy-seven checks", data["passed"] == data["total"] == 77)
    index = {(row["evaluation_dps"], row["source_dps"], row["velocity"], row["h"]): row for row in data["rows"]}
    with mp.workdps(140):
        tolerance = mp.mpf("1e-50")
        for dps in (90, 140):
            decisions = []
            for row in REPORT["rows"]:
                if row["evaluation_dps"] != dps:
                    continue
                primary = index[(dps, row["source_dps"], row["velocity"], row["h"])]
                decisions.append(all(close(mp.mpf(row[key]), mp.mpf(primary[key]), tolerance)
                                     for key in ("R_tau", "R_T", "signed_rapidity_rate")))
            check(f"{dps} digits: every direct invariant agrees with the primary limits diagnostic",
                  len(decisions) == 80 and all(decisions))


if __name__ == "__main__":
    try:
        continuum_variation()
        direct_geometry()
        comparison()
    except Exception as exc:
        REPORT["exception"] = f"{type(exc).__name__}: {exc}"
        check("independent normalized residual audit completed without an exception", False)
    REPORT["passed"] = sum(REPORT["checks"].values())
    REPORT["total"] = len(REPORT["checks"])
    ok = bool(REPORT["checks"]) and all(REPORT["checks"].values())
    REPORT["outcome"] = "VERTEX_TEMPORAL_REFINEMENT_ALONE_BOUNDED_NO_GO" if ok else "OPEN"
    OUT.write_text(json.dumps(REPORT, indent=2, sort_keys=True)+"\n")
    print(f"{REPORT['passed']}/{REPORT['total']} {REPORT['outcome']}", flush=True)
    sys.exit(0 if ok else 1)
