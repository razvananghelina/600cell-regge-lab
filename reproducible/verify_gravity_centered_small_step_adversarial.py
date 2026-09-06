#!/usr/bin/env python3
"""Coupled blowup proof and unreduced endpoint-action two-slab check.

This does not import the primary verifier, its scalar elimination, its
quadrature or its root finder. The primary artifact is read only after all
independent symbolic and numerical work, for the frozen final comparison.
"""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as s


HERE = Path(__file__).resolve().parent
OUT = HERE / "gravity_centered_small_step_adversarial.json"
ACTION_SHA = "c0226a47607113930a31259d0cbee8ea33df2f7b0ba9416f9dbe5d647cede52d"
PRIMARY_SHA = "10008882aa995fa9b55df81b9125016bf080b46f6df8146d07b851ab1f8a3bab"
REPORT = {
    "protocol_commit": "c8f599f",
    "checks": {}, "exact": {}, "numeric": [],
    "physical_waves_derived": False,
    "full_internal_stationarity_certified": False,
    "first_duration_is_external_resolution": True,
    "independence": "Mechanically different, not a blinded discovery. Primary results were disclosed before this protocol.",
}


def check(name, ok):
    REPORT["checks"][name] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}", flush=True)


def zero(expression):
    return s.cancel(s.expand(expression)) == 0


def symbolic_proof():
    l0, l1, l2, h, k, B = s.symbols("l0 l1 l2 h k B", nonzero=True)
    a, r, v, m = s.symbols("a r v m", real=True)
    f0, f1, f2, f3, e = s.symbols("f0 f1 f2 f3 e", real=True)

    def jet(q):
        return f0 + f1*(q-v) + f2*(q-v)**2/2 + f3*(q-v)**3/6

    def action(lower, upper, duration):
        return duration*(lower+upper)/2*jet((upper-lower)/duration)-m*duration

    first = action(l0, l1, h)
    second = action(l1, l2, k)
    # Differentiate independent physical endpoints BEFORE centering/blowup.
    lapse = s.diff(second, k)
    seam = -s.diff(first+second, l1)
    centered = {
        l0: B-h*v/2, l1: B+h*v/2,
        l2: B+h*v/2+h*r*(v+h*a), k: h*r, m: B*(f0-v*f1),
    }
    cjet = s.cancel(lapse.subs(centered, simultaneous=True))
    jjet = s.cancel(seam.subs(centered, simultaneous=True))
    combo = s.expand(cjet+v*jjet)
    check("direct two-action derivatives remove all lower blowup powers",
          zero(jjet.subs(h, 0)) and zero(cjet.subs(h, 0))
          and zero(combo.subs(h, 0)) and zero(s.diff(combo, h).subs(h, 0)))
    A = s.cancel(jjet/h).subs(h, 0).subs(f0, e+v*f1).expand()
    Q = s.cancel(combo/h**2).subs(h, 0).subs(f0, e+v*f1).expand()
    check("first rescaled endpoint equation has the stated finite limit",
          zero(A-(B*f2*a-e*(1+r)/2)))
    check("second rescaled endpoint equation has the stated finite limit",
          zero(Q-a*(e*r-B*f2*a)/2))
    a_solutions = s.solve(A, a)
    check("nonzero second derivative gives exactly one limiting acceleration at fixed ratio",
          len(a_solutions) == 1 and zero(a_solutions[0]-e*(1+r)/(2*B*f2)))
    remaining = s.factor(Q.subs(a, a_solutions[0]))
    ratios = s.solve(remaining, r)
    check("all finite scaled roots have ratio plus or minus one",
          set(ratios) == {s.Integer(-1), s.Integer(1)}
          and zero(remaining-e**2*(r**2-1)/(8*B*f2)))
    coupled_jacobian = s.Matrix([A, Q]).jacobian([a, r]).det()
    roots = []
    for ratio in ratios:
        acceleration = s.simplify(a_solutions[0].subs(r, ratio))
        determinant = s.simplify(coupled_jacobian.subs({r: ratio, a: acceleration}))
        check(f"ratio {ratio}: coupled Jacobian is nonzero with positive energy",
              zero(determinant-ratio*e**2/4))
        roots.append({"ratio": str(ratio), "scaled_acceleration": str(acceleration),
                      "jacobian": str(determinant)})
    check("zero energy is genuinely excluded from the regular coupled proof",
          zero(coupled_jacobian.subs({a: 0, e: 0, r: 1})))
    check("zero second derivative with positive energy has no positive-ratio limiting root",
          zero(A.subs(f2, 0)+e*(1+r)/2)
          and s.solve(A.subs(f2, 0), r) == [-1])

    # Exact rational control from a second action, with no deflated root.
    def quadratic(lower, upper, duration):
        return duration*(lower+upper)/2*(1-((upper-lower)/duration)**2)-m*duration

    qfirst, qsecond = quadratic(l0, l1, h), quadratic(l1, l2, k)
    qlapse, qseam = s.diff(qsecond, k), s.diff(qfirst+qsecond, l1)
    hv, vv, bv = s.Rational(1, 100), s.Rational(1, 2), s.Integer(1)
    lower, shared = bv-hv*vv/2, bv+hv*vv/2
    fixed = {l0: lower, l1: shared, h: hv, m: bv*(1+vv**2)}
    polys = [s.together(eq.subs(fixed)).as_numer_denom()[0] for eq in (qlapse, qseam)]
    rational_roots = s.solve(polys, [l2, k], dict=True)
    valid = [root for root in rational_roots if root[k] != 0
             and all(zero(eq.subs(fixed).subs(root)) for eq in (qlapse, qseam))]
    forward = [root for root in valid if root[k] > 0 and root[l2] > 0]
    reverse = [root for root in valid if root[k] < 0]
    check("quadratic control solved directly has one positive and one signed reverse root",
          len(forward) == 1 and len(reverse) == 1 and len(valid) == 2
          and zero(reverse[0][k]+hv) and zero(reverse[0][l2]-lower))
    check("quadratic forward control does not prescribe equal successive durations",
          len(forward) == 1 and not zero(forward[0][k]-hv))
    REPORT["exact"] = {
        "rescaled_first_limit": str(A), "rescaled_second_limit": str(Q),
        "eliminated_limiting_polynomial": str(remaining), "finite_scaled_roots": roots,
        "quadratic_roots": [{str(key): str(value) for key, value in root.items()} for root in valid],
        "hypotheses": "Real C4 F near v; B>0, E(v)>0, F''(v)!=0; constant source; positive endpoint scales and positive physical durations.",
        "theorem_scope": "Local positive continuation for sufficiently small h, finite scaled ratio. Not a global uniqueness or finite-time convergence theorem.",
    }


def full_action(lower, upper, duration, mass):
    """Original positive-height Lorentzian frustum action, including boundary."""
    delta = upper-lower
    rho = duration**2
    hinge = (360*(lower+upper)*mp.sqrt(rho+delta**2/4)
             * (2*mp.pi-5*mp.acos((delta**2+2*rho)/(2*(delta**2+3*rho)))))
    boundary = (600*mp.sqrt(3)*(lower**2-upper**2)
                * mp.asinh(delta/mp.sqrt(8*(delta**2+3*rho))))
    return hinge+boundary-8*mp.pi*mass*duration


def shape_from_action(slope):
    # The homogeneous action at unit center and duration yields F directly.
    return full_action(1-slope/2, 1+slope/2, mp.mpf(1), mp.mpf(0))


def textnum(value):
    return mp.nstr(value, 60)


def numerical_proof():
    for dps in (80, 120):
        with mp.workdps(dps):
            residual_bound = mp.mpf("1e-55" if dps == 80 else "1e-90")
            agreement_bound = mp.mpf("1e-50" if dps == 80 else "1e-85")
            for num, den in ((-1, 1), (-1, 2), (0, 1), (1, 2), (1, 1)):
                v = mp.mpf(num)/den
                f = shape_from_action(v)
                fp = mp.diff(shape_from_action, v)
                fpp = mp.diff(shape_from_action, v, 2)
                source = f-v*fp
                mass = source/(8*mp.pi)
                acceleration = source/fpp
                group = []
                for divisor in (100, 200, 400, 800):
                    h = mp.mpf(1)/divisor
                    lower, shared = 1-h*v/2, 1+h*v/2
                    incoming = mp.diff(lambda upper: full_action(lower, upper, h, mass), shared)
                    scale = max(mp.mpf(1), abs(source), abs(incoming))

                    def constraint(upper, duration):
                        return mp.diff(lambda dt: full_action(shared, upper, dt, mass), duration)

                    def junction(upper, duration):
                        return mp.diff(lambda mid: full_action(lower, mid, h, mass)
                                       + full_action(mid, upper, duration, mass), shared)

                    row = {"dps": dps, "velocity": f"{num}/{den}", "h": textnum(h),
                           "source": textnum(source), "l0": textnum(lower), "l1": textnum(shared),
                           "temporal_acceleration": textnum(acceleration), "seeds": []}
                    roots = []
                    for seed_num in (9, 11):
                        factor = mp.mpf(seed_num)/10
                        duration_guess = factor*h
                        slope_guess = v+factor*h*acceleration
                        endpoint_guess = shared+duration_guess*slope_guess
                        result = {"factor": str(seed_num)+"/10", "converged": False}
                        try:
                            upper, duration = mp.findroot(
                                (constraint, junction), (endpoint_guess, duration_guess),
                                tol=mp.power(10, -2*dps+30), maxsteps=40, verify=True)
                            slope = (upper-shared)/duration
                            first_c = mp.diff(lambda dt: full_action(lower, shared, dt, mass), h)
                            second_c, seam = constraint(upper, duration), junction(upper, duration)
                            pre2 = -mp.diff(lambda mid: full_action(mid, upper, duration, mass), shared)
                            log_shared = mp.log(shared**2)
                            log_post1 = mp.diff(lambda z: full_action(lower, mp.exp(z/2), h, mass), log_shared)
                            log_pre2 = -mp.diff(lambda z: full_action(mp.exp(z/2), upper, duration, mass), log_shared)
                            log_error = max(abs(log_post1-shared*incoming/2),
                                            abs(log_pre2-shared*pre2/2), abs(log_post1-log_pre2))/scale
                            reset = mp.diff(lambda dt: full_action(shared, upper, dt, mass*mp.mpf("1.1")), duration)/scale
                            wrong_sign = (pre2+incoming)/scale
                            normalized = max(abs(first_c), abs(second_c), abs(seam))/scale
                            local = (lower > 0 and shared > 0 and upper > 0 and duration > 0
                                     and abs(slope-v) < mp.mpf(1)/4
                                     and mp.mpf(1)/2 < duration/h < mp.mpf(3)/2)
                            result.update({
                                "converged": True, "l2": textnum(upper), "h2": textnum(duration),
                                "q2": textnum(slope), "h2_over_h": textnum(duration/h),
                                "normalized_first_lapse": textnum(first_c/scale),
                                "normalized_second_lapse": textnum(second_c/scale),
                                "normalized_seam": textnum(seam/scale),
                                "normalized_log_momentum_error": textnum(log_error),
                                "normalized_mass_reset": textnum(reset),
                                "normalized_wrong_sign": textnum(wrong_sign),
                                "local_and_positive": bool(local),
                                "gradients_match": bool(normalized < residual_bound),
                                "log_momenta_match": bool(log_error < residual_bound),
                                "corruptions_rejected": bool(abs(reset) > residual_bound and abs(wrong_sign) > residual_bound),
                            })
                            roots.append((upper, duration, slope))
                        except Exception as exc:
                            result["exception"] = f"{type(exc).__name__}: {exc}"
                        row["seeds"].append(result)
                    row["seed_agreement"] = bool(len(roots) == 2 and all(
                        abs(x-y) < agreement_bound*max(1, abs(x), abs(y))
                        for x, y in zip(roots[0], roots[1])))
                    if len(roots) == 2:
                        row["normalized_seed_difference"] = textnum(max(
                            abs(x-y)/max(1, abs(x), abs(y)) for x, y in zip(roots[0], roots[1])))
                    group.append(row)
                    REPORT["numeric"].append(row)
                prefix = f"v={num}/{den} at {dps} digits"
                seeds = [seed for row in group for seed in row["seeds"]]
                complete = len(seeds) == 8 and all(seed["converged"] for seed in seeds)
                check(prefix+": every case converges from both independent endpoint guesses", complete)
                for key, label in (
                    ("local_and_positive", "all solved endpoints and durations are positive and local"),
                    ("gradients_match", "both lapse equations and the unexpanded shared action are stationary"),
                    ("log_momenta_match", "direct logarithmic and ordinary momentum conventions agree"),
                    ("corruptions_rejected", "mass reset and incoming-sign corruption are rejected"),
                ):
                    check(prefix+": "+label, complete and all(seed.get(key, False) for seed in seeds))
                check(prefix+": both seeds agree beyond the frozen precision threshold",
                      complete and all(row["seed_agreement"] for row in group))


def final_primary_comparison():
    # All independent proof, root solving and controls are complete above.
    raw = (HERE/"gravity_centered_small_step.json").read_bytes()
    check("final comparison reads the frozen primary artifact", hashlib.sha256(raw).hexdigest() == PRIMARY_SHA)
    primary = json.loads(raw)
    check("primary reports 79 of 79 with independent acceptance still pending",
          primary["passed"] == primary["total"] == 79
          and primary["acceptance"] == "PENDING_INDEPENDENT_CORROBORATION")
    with mp.workdps(120):
        index = {(group["dps"], group["velocity"], mp.mpf(row["h"])): row
                 for group in primary["numeric"] for row in group["rows"]}
        check("all forty mandatory cases were retained in each implementation",
              len(index) == len(REPORT["numeric"]) == 40)
        for dps in (80, 120):
            compatible = []
            for row in REPORT["numeric"]:
                if row["dps"] != dps:
                    continue
                other = index[(dps, row["velocity"], mp.mpf(row["h"]))]
                ok = all(seed["converged"] and all(
                    abs(mp.mpf(seed[key])-mp.mpf(other[key])) < mp.mpf("1e-50")*max(1, abs(mp.mpf(other[key])))
                    for key in ("l2", "h2", "q2")) for seed in row["seeds"])
                row["primary_agreement"] = bool(ok)
                compatible.append(ok)
            check(f"{dps} digits: every independently solved endpoint matches the primary", len(compatible) == 20 and all(compatible))


def main():
    action_hash = hashlib.sha256((HERE/"gravity_600cell_homothetic_frustum_action.json").read_bytes()).hexdigest()
    check("the original accepted frustum action artifact is unchanged", action_hash == ACTION_SHA)
    if action_hash != ACTION_SHA:
        return
    symbolic_proof()
    numerical_proof()
    final_primary_comparison()


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        REPORT["exception"] = f"{type(exc).__name__}: {exc}"
        check("independent verification completed without an exception", False)
    REPORT["passed"] = sum(REPORT["checks"].values())
    REPORT["total"] = len(REPORT["checks"])
    ok = bool(REPORT["checks"]) and all(REPORT["checks"].values())
    REPORT["outcome"] = "CENTERED_SMALL_STEP_INDEPENDENTLY_CONFIRMED" if ok else "OPEN"
    OUT.write_text(json.dumps(REPORT, indent=2, sort_keys=True)+"\n")
    print(f"{REPORT['passed']}/{REPORT['total']} {REPORT['outcome']}", flush=True)
    sys.exit(0 if ok else 1)
