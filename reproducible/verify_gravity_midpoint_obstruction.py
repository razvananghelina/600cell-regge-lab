#!/usr/bin/env python3
"""Audit the disclosed fixed-state obstruction for arbitrary midpoint F."""

import hashlib
import json
from pathlib import Path
import sys

import sympy as s


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "gravity_midpoint_obstruction.json"
INPUTS = {
    "gravity_600cell_homothetic_frustum_action.json":
        "c0226a47607113930a31259d0cbee8ea33df2f7b0ba9416f9dbe5d647cede52d",
    "gravity_600cell_generic_velocity_cubic.json":
        "1d35b46cd4db20df0af3ed3e6b5de676d69753cf5059e0eb607d1eec949b9103",
    "gravity_600cell_generic_velocity_cubic_adversarial.json":
        "b5167d597a927f8b441a096c31034aa04efa435883284dc2d9bfbd3b9cb3ff0d",
}
REPORT = {
    "prior_art_commit": "b6cd5ea",
    "protocol_commit": "02ad347",
    "checks": {},
    "inputs": INPUTS,
    "discovery_was_blind": False,
    "acceptance": "PENDING_MECHANICALLY_DIFFERENT_CORROBORATION",
    "refinement_computed": False,
    "physical_tick_or_waves_derived": False,
}


def check(name, ok):
    REPORT["checks"][name] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}", flush=True)


def zero(expr):
    return s.simplify(s.expand(expr)) == 0


def main():
    frozen = {}
    for name, digest in INPUTS.items():
        raw = (HERE / name).read_bytes()
        check(f"frozen input {name}", hashlib.sha256(raw).hexdigest() == digest)
        frozen[name] = json.loads(raw)
    if not all(REPORT["checks"].values()):
        return

    q, v, h, u, w = s.symbols("q v h u w", real=True)
    f0, f1, f2, f3, f4 = s.symbols("f0 f1 f2 f3 f4", real=True)
    F = sum(f * (q-v)**j / s.factorial(j)
            for j, f in enumerate((f0, f1, f2, f3, f4)))
    E = F-q*s.diff(F, q)
    m = f0-v*f1
    C = (1+h*q/2)*E-m
    P = (s.diff(F, q)-f1)/2-h*E/4
    path = v+u*h+w*h*h
    Cjet = s.expand(C.subs(q, path))
    Pjet = s.expand(P.subs(q, path))
    check("both zeroth-order residuals vanish", zero(Cjet.coeff(h, 0))
          and zero(Pjet.coeff(h, 0)))
    ustar = m/(2*f2)
    check("complete first-order residuals have the shared jet",
          zero(Cjet.coeff(h, 1).subs(u, ustar))
          and zero(Pjet.coeff(h, 1).subs(u, ustar)))
    check("first-order momentum slope is nonzero on the stated domain",
          zero(s.diff(Pjet.coeff(h, 1), u)-f2/2))
    C2 = s.factor(Cjet.coeff(h, 2).subs(u, ustar))
    P2 = s.factor(Pjet.coeff(h, 2).subs(u, ustar))
    Cc, Pc = s.diff(C2, w), s.diff(P2, w)
    C0, P0 = C2.subs(w, 0), P2.subs(w, 0)
    cross = s.factor(C0*Pc-P0*Cc)
    check("the two second-order coefficients are affine with frozen slopes",
          zero(Cc+v*f2) and zero(Pc-f2/2)
          and zero(s.diff(C2, w, 2)) and zero(s.diff(P2, w, 2)))
    check("the cross-resultant is exactly the source squared over sixteen",
          zero(cross-m*m/16))
    check("a coefficient combination excludes every cubic endpoint jet",
          zero(C2+2*v*P2-m*m/(8*f2)))
    check("the zero-velocity stratum is not lost by division",
          zero(cross.subs(v, 0)-f0*f0/16)
          and zero(C2.subs(v, 0)-f0*f0/(8*f2)))
    check("zero F second derivative gives a direct first-order obstruction",
          zero(Pjet.coeff(h, 1).subs(f2, 0)+m/4))

    a, c = s.symbols("a c", real=True)
    a_star = ustar-v*v/2
    w_exp = c+v*a_star+v**3/6
    Ce, Pe = C2.subs(w, w_exp), P2.subs(w, w_exp)
    cross_exp = Ce.subs(c, 0)*s.diff(Pe, c)-Pe.subs(c, 0)*s.diff(Ce, c)
    check("the exponential endpoint convention has the identical obstruction",
          zero(cross_exp-cross))

    alpha, beta, norm = s.symbols("alpha beta normalization", nonzero=True)
    scaled = (alpha*C0)*(beta*Pc)-(beta*P0)*(alpha*Cc)
    check("independent residual rescalings multiply the resultant",
          zero(scaled-alpha*beta*cross))
    check("raw resultant invariance is rejected by a normalization attack",
          not zero(scaled-cross))
    normed = cross.subs({f0:norm*f0, f1:norm*f1}, simultaneous=True)
    check("overall action scaling is quadratic, not invariant",
          zero(normed-norm*norm*cross))

    lapse_w = -C0/Cc  # Only v*f2 != 0; this is not used at v=0.
    momentum_defect = s.factor(P2.subs(w, lapse_w))
    check("the lapse-jet momentum shift is derived, not chosen",
          zero(momentum_defect-m*m/(16*v*f2)))
    wrongP = (s.diff(F, q)-f1)/2  # Deleted midpoint term.
    check("deleting the midpoint term fails the first-order control",
          not zero(s.expand(wrongP.subs(q, path)).coeff(h, 1).subs(u, ustar)))

    A, B = s.symbols("A B", positive=True)
    quad = {f0:A-B*v*v, f1:-2*B*v, f2:-2*B, f3:0, f4:0}
    check("a nongeometric quadratic function has the same obstruction",
          zero(cross.subs(quad)-(A+B*v*v)**2/16))
    check("zero-source exclusion is essential: a static quadratic path survives",
          zero(C.subs({f0:0, f1:0, f2:2, f3:0, f4:0, v:0, q:0}, simultaneous=True))
          and zero(P.subs({f0:0, f1:0, f2:2, f3:0, f4:0, v:0, q:0}, simultaneous=True)))

    x0, x1, time, energy = s.symbols("x0 x1 time energy", real=True)
    Sfree = (x1-x0)**2/(2*time)+energy*time
    freepath = {x1:x0+v*time, energy:v*v/2}
    check("exact free-particle lapse and ordinary momentum permit every duration",
          zero(s.diff(Sfree, time).subs(freepath))
          and zero((-s.diff(Sfree, x0)-v).subs(freepath)))
    wrongfree = (x1-x0)**2/(2*time)-energy*time
    check("the wrong free-particle energy sign fails away from zero velocity",
          zero(s.diff(wrongfree, time).subs(freepath)+v*v)
          and not zero(s.diff(wrongfree, time).subs(freepath)))

    mu = 180*(2*s.pi-5*s.acos((v*v+2)/(2*(v*v+3))))/(s.pi*s.sqrt(v*v+4))
    old_data = (
        (frozen["gravity_600cell_generic_velocity_cubic.json"], "cubic_census"),
        (frozen["gravity_600cell_generic_velocity_cubic_adversarial.json"], "exact_census"),
    )
    for blob, key in old_data:
        old_delta = s.sympify(blob[key]["cross_resultant"], locals={"v":v})
        old_mu = s.sympify(blob["fixed_state"]["mass"], locals={"v":v})
        check(f"{key} stored resultant equals four pi squared times mass squared",
              zero(old_delta-4*s.pi*s.pi*old_mu*old_mu)
              and zero(old_mu-mu))

    REPORT["exact"] = {key:s.sstr(value) for key, value in {
        "source":m, "first_endpoint_coefficient":ustar,
        "constraint_second":C2, "momentum_second":P2,
        "constraint_slope":Cc, "momentum_slope":Pc,
        "cross_resultant":cross,
        "momentum_on_lapse_jet":momentum_defect,
        "normalized_cross_resultant":s.cancel(cross/(m*m)),
        "old_mass":mu,
    }.items()}
    REPORT["limits"] = [
        "A resultant is not a Hessian eigenvalue or a refinement norm.",
        "F'' nonzero and constant nonzero source, exact leading canonical state.",
        "No assertion that all refined carriers retain this midpoint form.",
        "A derived momentum shift changes the discrete state and is not adopted.",
        "Finite remote roots and physical continuum convergence are not excluded.",
    ]


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        REPORT["exception"] = f"{type(exc).__name__}: {exc}"
        check("execution completed without an exception", False)
    REPORT["passed"] = sum(REPORT["checks"].values())
    REPORT["total"] = len(REPORT["checks"])
    ok = bool(REPORT["checks"]) and all(REPORT["checks"].values())
    REPORT["outcome"] = "MIDPOINT_OBSTRUCTION_PRIMARY_CONFIRMED" if ok else "OPEN"
    OUTPUT.write_text(json.dumps(REPORT, indent=2, sort_keys=True)+"\n")
    print(f"{REPORT['passed']}/{REPORT['total']} {REPORT['outcome']}", flush=True)
    sys.exit(0 if ok else 1)
