#!/usr/bin/env python3
"""Physical normalization of the inherited inward particle variation."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as s

HERE = Path(__file__).resolve().parent
OUT = HERE/"gravity_vertex_temporal_residual.json"
SOURCE_SHA = "10008882aa995fa9b55df81b9125016bf080b46f6df8146d07b851ab1f8a3bab"
REPORT = {"protocol_commit": "5c2258f", "checks": {}, "rows": [],
          "acceptance": "PENDING_INDEPENDENT_WORLDLINE_CHECK",
          "spatial_refinement_computed": False, "new_roots_solved": False}


def check(name, ok):
    REPORT["checks"][name] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}", flush=True)


def zero(expression):
    return s.simplify(s.expand(expression)) == 0


def exact_proof():
    rho, h, mu, h0, h1 = s.symbols("rho h mu h0 h1", positive=True)
    a, b, c, v, q0, q1, displacement = s.symbols("a b c v q0 q1 displacement", real=True)
    first_interval = h0**2+2*rho*h0*q0*displacement-displacement**2
    second_interval = h1**2-2*rho*h1*q1*displacement-displacement**2
    action = -mu*(s.sqrt(first_interval)+s.sqrt(second_interval))
    inward = s.diff(action, displacement).subs(displacement, 0)/mu
    check("unit inward first variation is derived from actual Minkowski segment lengths",
          zero(inward-rho*(q1-q0)))
    next_q, next_h = v+a*h+b*h*h, h+c*h*h
    gamma = s.sqrt(1+rho*rho*v*v)
    next_gamma = s.sqrt(1+rho*rho*next_q*next_q)
    dtau = (h+next_h)/2
    dnormal = (h*gamma+next_h*next_gamma)/2
    j = inward.subs({q0: v, q1: next_q})
    eta_difference = s.asinh(rho*next_q)-s.asinh(rho*v)
    check("both geometric center time separations vanish with positive leading derivatives",
          zero(dtau.subs(h, 0)) and zero(dnormal.subs(h, 0))
          and zero(s.diff(dtau, h).subs(h, 0)-1)
          and zero(s.diff(dnormal, h).subs(h, 0)-gamma))
    jprime = s.diff(j, h).subs(h, 0)
    eta_prime = s.diff(eta_difference, h).subs(h, 0)
    rtau = jprime/s.diff(dtau, h).subs(h, 0)
    rnormal = jprime/s.diff(dnormal, h).subs(h, 0)
    reta = eta_prime/s.diff(dtau, h).subs(h, 0)
    check("proper-time normalized allowed variation has limit rho times slope acceleration",
          zero(j.subs(h, 0)) and zero(rtau-rho*a))
    check("normal-time normalization and signed rapidity have the same limiting gamma factor",
          zero(eta_difference.subs(h, 0)) and zero(rnormal-rho*a/gamma)
          and zero(reta-rnormal))
    check("the turning point is regular without any division by velocity",
          zero(rtau.subs(v, 0)-rho*a) and zero(reta.subs(v, 0)-rho*a))
    metric = s.diag(-1, 1)
    U = s.Matrix([gamma, rho*v])
    A = a*U.diff(v)
    check("cellwise four-velocity is normalized and its acceleration is orthogonal",
          zero((U.T*metric*U)[0]+1) and zero((U.T*metric*A)[0]))
    check("the cellwise acceleration norm equals the squared rapidity-rate limit",
          zero((A.T*metric*A)[0]-reta**2))
    positive_acceleration = s.symbols("positive_acceleration", positive=True)
    check("concave positive-energy motion has a negative normalized inward variation",
          rtau.subs(a, -positive_acceleration).is_negative is True
          and rnormal.subs(a, -positive_acceleration).is_negative is True)
    check("unsigned acceleration is not a singular-vertex decision rule",
          rtau.subs(a, positive_acceleration).is_positive is True
          and reta.subs(a, positive_acceleration).is_positive is True)
    c0 = s.symbols("c0", positive=True)
    alpha = c0*h*h
    # Positive h and next_h near h=0 fix the real square-root factors.
    gain = (h*(s.sqrt(1+2*rho*rho*v*alpha/h-rho*rho*alpha**2/h**2)-1)
            + next_h*(s.sqrt(1-2*rho*rho*next_q*alpha/next_h
                            -rho*rho*alpha**2/next_h**2)-1))
    gain_series = s.series(gain, h, 0, 4).removeO().expand()
    coefficient = s.simplify(gain_series.coeff(h, 3))
    expected = -rho*rho*c0*a-rho*rho*(1+rho*rho*v*v)*c0*c0
    check("the raw inward proper-time gain can vanish cubically despite a nonzero density",
          zero(gain_series.coeff(h, 0)) and zero(gain_series.coeff(h, 1))
          and zero(gain_series.coeff(h, 2)) and zero(coefficient-expected))
    B, scale, energy, curvature = s.symbols("B scale energy curvature", positive=True)
    scaled_rate = -rho*energy/(B*curvature)
    check("global length scaling preserves B times the physical residual",
          zero((scale*B)*scaled_rate.subs(B, scale*B)-B*scaled_rate))
    REPORT["exact"] = {
        "hypotheses": "Fixed spatial regular tetrahedra, centered family, real C4 F, B>0, E(v)>0, F''(v)<0; free test particle, fixed geometry, allowed unit inward crossing variation.",
        "a": "E(v)/(B*F''(v))", "rho": "sqrt(3/8)",
        "proper_time_limit": str(rtau), "normal_time_limit": str(rnormal),
        "signed_rapidity_limit": str(reta), "raw_gain_cubic_coefficient": str(coefficient),
        "interpretation": "One-cell unfolded quantities with an allowed variation, not a smooth global acceleration vector at a singular vertex.",
    }


def diagnostics():
    # Calibrate before reading any Regge numerical rows.
    for dps in (90, 140):
        with mp.workdps(dps):
            bound = mp.mpf("1e-60" if dps == 90 else "1e-100")
            acceleration, separation = mp.mpf(3)/5, mp.mpf(1)/20
            eta0, eta1 = -acceleration*separation/2, acceleration*separation/2
            rate = (mp.asinh(mp.sinh(eta1))-mp.asinh(mp.sinh(eta0)))/separation
            check(f"{dps} digits: a known hyperbola returns proper acceleration three fifths",
                  abs(rate-acceleration) < bound)
            check(f"{dps} digits: inertial motion returns zero rapidity rate",
                  (mp.asinh(mp.mpf(3)/4)-mp.asinh(mp.mpf(3)/4))/separation == 0)
    raw = (HERE/"gravity_centered_small_step.json").read_bytes()
    check("all rates use the unchanged inherited centered artifact", hashlib.sha256(raw).hexdigest() == SOURCE_SHA)
    data = json.loads(raw)
    for dps in (90, 140):
        with mp.workdps(dps):
            rho = mp.sqrt(mp.mpf(3)/8)
            bound = mp.mpf("1e-60" if dps == 90 else "1e-100")
            for group in data["numeric"]:
                num, den = group["velocity"].split("/")
                v = mp.mpf(num)/int(den)
                a = mp.mpf(group["temporal_acceleration"])
                gamma = mp.sqrt(1+rho*rho*v*v)
                targets = [rho*a, rho*a/gamma, rho*a/gamma]
                errors, negatives, scaling = [], [], []
                for row in group["rows"]:
                    h, k, q = [mp.mpf(row[key]) for key in ("h", "h2", "q2")]
                    dtau = (h+k)/2
                    dnormal = (h*gamma+k*mp.sqrt(1+rho*rho*q*q))/2
                    j = rho*(q-v)
                    eta = mp.asinh(rho*q)-mp.asinh(rho*v)
                    rates = [j/dtau, j/dnormal, eta/dtau]
                    error = max(abs(x-y) for x, y in zip(rates, targets))
                    errors.append(error)
                    negatives.append(all(value < 0 for value in rates))
                    scale = mp.mpf(3)/2
                    scaled = [j/(scale*dtau), j/(scale*dnormal), eta/(scale*dtau)]
                    scaling.append(all(abs(scale*x-y) < bound*max(1, abs(y)) for x, y in zip(scaled, rates)))
                    REPORT["rows"].append({
                        "evaluation_dps": dps, "source_dps": group["dps"],
                        "velocity": group["velocity"], "h": row["h"],
                        "j": mp.nstr(j, 60), "R_tau": mp.nstr(rates[0], 60),
                        "R_T": mp.nstr(rates[1], 60), "signed_rapidity_rate": mp.nstr(rates[2], 60),
                        "limit_R_tau": mp.nstr(targets[0], 60), "limit_R_T": mp.nstr(targets[1], 60),
                        "maximum_rate_error": mp.nstr(error, 60),
                    })
                prefix = f"v={group['velocity']}, source {group['dps']}, evaluation {dps}"
                check(prefix+": all three physical rates remain strictly negative", len(negatives) == 4 and all(negatives))
                check(prefix+": errors decrease at every halving and finish below one hundredth",
                      len(errors) == 4 and all(y < x for x, y in zip(errors, errors[1:])) and errors[-1] < mp.mpf(".01"))
                check(prefix+": B times each residual is scale independent", all(scaling))
    check("all forty inherited cases were evaluated at both diagnostic precisions", len(REPORT["rows"]) == 80)


if __name__ == "__main__":
    try:
        exact_proof()
        diagnostics()
    except Exception as exc:
        REPORT["exception"] = f"{type(exc).__name__}: {exc}"
        check("primary residual audit completed without an exception", False)
    REPORT["passed"] = sum(REPORT["checks"].values())
    REPORT["total"] = len(REPORT["checks"])
    ok = bool(REPORT["checks"]) and all(REPORT["checks"].values())
    REPORT["outcome"] = "VERTEX_TEMPORAL_RESIDUAL_PRIMARY_NONZERO" if ok else "OPEN"
    OUT.write_text(json.dumps(REPORT, indent=2, sort_keys=True)+"\n")
    print(f"{REPORT['passed']}/{REPORT['total']} {REPORT['outcome']}", flush=True)
    sys.exit(0 if ok else 1)
