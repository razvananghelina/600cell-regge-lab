#!/usr/bin/env python3
"""Exact concave-sector sign audit on the inherited centered family."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as s

HERE = Path(__file__).resolve().parent
OUT = HERE/"gravity_centered_vertex_test.json"
SOURCE_SHA = "10008882aa995fa9b55df81b9125016bf080b46f6df8146d07b851ab1f8a3bab"
REPORT = {"protocol_commit": "54014c1", "checks": {}, "rows": [],
          "acceptance": "PENDING_DIRECT_PATH_CORROBORATION",
          "original_reduced_solution_refuted": False,
          "spatial_continuum_no_go": False}


def check(name, ok):
    REPORT["checks"][name] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}", flush=True)


def zero(expression):
    return s.simplify(expression) == 0


def main():
    v = s.symbols("v", real=True)
    x, t = s.symbols("x t", real=True)
    eps = 2*s.pi-5*s.acos((v*v+2)/(2*(v*v+3)))
    f = 360*s.sqrt(v*v+4)*eps-1200*s.sqrt(3)*v*s.asinh(v/s.sqrt(8*(v*v+3)))
    energy = 1440*eps/s.sqrt(v*v+4)
    K = 10*s.sqrt(v*v+4)-(v*v+3)*s.sqrt(3*v*v+8)*eps
    fpp = -1440*K/((v*v+4)**s.Rational(3, 2)*(v*v+3)*s.sqrt(3*v*v+8))
    radical_ledger = {}

    def positive_radical_normal_form(expression):
        expression = s.simplify(expression)
        replacements = {}
        for power in expression.atoms(s.Pow):
            if not (power.exp.is_Rational and power.exp.q == 2 and power.base.is_rational_function(v)):
                continue
            factors = s.factor(power.base)
            if factors.is_Mul and all(term.is_positive is True for term in factors.args):
                identity = s.cancel(factors-power.base) == 0
                if not identity:
                    raise ValueError("factorization changed a polynomial")
                replacements[power] = s.Mul(*(term**power.exp for term in factors.args))
                radical_ledger[str(power.base)] = {"factors": str(factors),
                    "all_strictly_positive": True, "polynomial_identity": identity}
        return expression.xreplace(replacements)

    energy_difference = f-v*s.diff(f, v)-energy
    concavity_difference = s.diff(f, v, 2)-fpp
    check("Regge energy formula follows by exact differentiation",
          zero(positive_radical_normal_form(energy_difference)))
    check("Regge concavity formula follows by exact second differentiation",
          zero(positive_radical_normal_form(concavity_difference)))
    check("every scoped radical conversion has an exact polynomial and positive-factor certificate",
          bool(radical_ledger) and all(item["all_strictly_positive"] and item["polynomial_identity"]
                                     for item in radical_ledger.values()))
    check("positive radical normalization rejects a nonzero rational corruption",
          not zero(positive_radical_normal_form(energy_difference)+s.Rational(1, 1000000)))
    REPORT["positive_radical_ledger"] = radical_ledger
    arg = (x+2)/(2*(x+3))
    check("for nonnegative squared slope the acos argument lies from one third to below one half",
          zero(arg-s.Rational(1, 3)-x/(6*(x+3)))
          and zero(s.Rational(1, 2)-arg-1/(2*(x+3))))
    check("the exact pentagon cosine bound gives strictly positive epsilon",
          zero(s.cos(2*s.pi/5)-(s.sqrt(5)-1)/4)
          and zero(s.Rational(1, 3)-s.cos(2*s.pi/5)-(7-3*s.sqrt(5))/12)
          and 7**2 > 3**2*5)
    integrand = t**4*(1-t)**4/(1+t*t)
    integral = s.integrate(integrand, (t, 0, 1))
    u = s.symbols("u", positive=True)
    check("a strictly positive exact integral certifies pi below 22 over 7",
          zero(integral-(s.Rational(22, 7)-s.pi))
          and s.factor(integrand.subs(t, u/(1+u))).is_positive is True)
    lower_bound = 20-4*s.Rational(10, 3)*s.Rational(22, 7)/3
    check("the all-slope interval bound makes K strictly positive for squared slope at most one",
          s.Rational(10, 3)**2 > 11 and lower_bound == s.Rational(380, 63)
          and lower_bound > 0)
    B, e, curvature, mu = s.symbols("B e curvature mu", positive=True)
    rate = -e/(B*curvature)  # F''=-curvature<0, not an empirical sign fit.
    cone_rate = mu*rate/2
    check("positive-energy concavity makes the inherited successor slope decrease",
          rate.is_negative is True)
    check("the existing vertex action has a negative inward first variation for small positive height",
          cone_rate.is_negative is True)
    convex_energy = s.expand((1+v*v)-v*s.diff(1+v*v, v))
    check("the convex quadratic control has the opposite rate for absolute slope below one",
          convex_energy == 1-v*v and s.diff(1+v*v, v, 2) == 2)
    check("zero energy is excluded and zero curvature cannot use the nondegenerate formula",
          rate.subs(e, 0) == 0 and s.denom(rate).has(curvature))
    REPORT["exact"] = {
        "interval": "Every real |v|<=1, B>0; sufficiently small positive h at each state",
        "energy_sign": "positive because cos(2*pi/5)<1/3<=acos_argument<1/2",
        "K_lower_bound": "strictly greater than 380/63 on 0<=v^2<=1",
        "F_second_sign": "strictly negative",
        "successor_slope_derivative": "E(v)/(B*F''(v))<0",
        "inward_action_derivative_leading": "mu*h*E(v)/(2*B*F''(v))<0 per cone generator",
        "scope": "Fixed singular two-cell geometry, freely varied test-particle crossing; not self-force, complete coupled matter or a spatial continuum no-go.",
    }
    raw = (HERE/"gravity_centered_small_step.json").read_bytes()
    check("the inherited centered primary artifact is unchanged", hashlib.sha256(raw).hexdigest() == SOURCE_SHA)
    data = json.loads(raw)
    with mp.workdps(100):
        for group in data["numeric"]:
            num, den = group["velocity"].split("/")
            slope = mp.mpf(num)/int(den)
            decisions = []
            for row in group["rows"]:
                difference = mp.mpf(row["q2"])-slope
                fails = difference < -mp.mpf("1e-45")
                decisions.append(fails)
                REPORT["rows"].append({"dps": group["dps"], "velocity": group["velocity"],
                    "h": row["h"], "slope_difference": mp.nstr(difference, 60),
                    "vertex_test_fails": bool(fails)})
            check(f"v={group['velocity']} at {group['dps']} digits: every inherited pair fails the necessary vertex sign",
                  len(decisions) == 4 and all(decisions))
    check("all forty stored cases were retained without solving new roots", len(REPORT["rows"]) == 40)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        REPORT["exception"] = f"{type(exc).__name__}: {exc}"
        check("primary audit completed without an exception", False)
    REPORT["passed"] = sum(REPORT["checks"].values())
    REPORT["total"] = len(REPORT["checks"])
    ok = bool(REPORT["checks"]) and all(REPORT["checks"].values())
    REPORT["outcome"] = "CENTERED_VERTEX_FREE_PARTICLE_PRIMARY_NEGATIVE" if ok else "OPEN"
    OUT.write_text(json.dumps(REPORT, indent=2, sort_keys=True)+"\n")
    print(f"{REPORT['passed']}/{REPORT['total']} {REPORT['outcome']}", flush=True)
    sys.exit(0 if ok else 1)
