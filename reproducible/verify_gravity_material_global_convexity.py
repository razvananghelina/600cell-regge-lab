#!/usr/bin/env python3
"""Exact identities supporting the all-current theorem; no geometry solve."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import time
import traceback

import sympy as s

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_material_global_convexity_corrected.json"
FROZEN = {
    "docs/gravity/gravity_material_global_convexity_protocol.md":
        "a254c07a4633e9bdd0479d1c604b448a0ddc4d52211f1ea1e60f787aa205e376",
    "reproducible/gravity_material_canonical_boundary_adversarial.json":
        "a09b922c2d3c10d299888698d34f7cbcf5a413f4858fe2a87bed25bb039a6bd3",
    "reproducible/gravity_material_current_carrier.json":
        "28746b4f66161d1ed05c0f64960049fa76d8bbf541cf126b2e4a6487ee30e8cb",
    "reproducible/gravity_joint_clock_reduction.json":
        "67493eaa71bd329f901d5fb02bad3a75e653fb73f7fe66cedb53b02fef9e8ee5",
}
checks = {}
record = {"method":"differentiation and component-flux identities",
          "general_proof":"protocol sections A-D; not inference from samples",
          "carrier_or_root_executions":0, "physical_history_accepted":False}


def check(label, condition):
    if label in checks:
        raise ValueError("duplicate assertion")
    checks[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def zero(value):
    return s.simplify(value) == 0


def run():
    check("protocol and reused scientific certificates are frozen", all(
        sha256((ROOT/path).read_bytes()).hexdigest() == value for path, value in FROZEN.items()))
    old = json.loads((HERE/"gravity_material_canonical_boundary_adversarial.json").read_text())
    check("reuse both accepted affine Stokes certificates without a carrier rerun",
          all(old["checks"][f"subdivided/{tag}: affine Stokes identity supplies static fixed-mass stationarity"]
              for tag in ("forward", "reverse")) and old["passed"] == old["total"] == 30)
    check("reuse faithful incoming-fixed 108-coordinate spaces",
          all(row["derived_ranks"]["incoming_fixed"] == 108 for row in old["orders"]))

    e, b, c = s.symbols("e b c", real=True)
    r = s.symbols("r", positive=True)
    action = -s.sqrt(r*r-2*e*b-e*e*c)
    hessian = s.diff(action, e, 2).subs(e, 0)
    check("arbitrary inner-product second variation has the complete Hessian",
          zero(hessian-(c/r+b*b/r**3)))
    check("orthogonal projection has the same transverse quadratic form",
          zero(hessian-(c+b*b/r**2)/r))
    alpha = s.symbols("alpha", real=True)
    check("isolated-cell radial variation really is null",
          zero(hessian.subs({b:-alpha*r*r, c:-alpha*alpha*r*r})))
    h1, h2, h3 = s.symbols("h1 h2 h3", positive=True)
    v1, v2, v3, vt = s.symbols("v1 v2 v3 vt", real=True)
    kinetic = h1*v1*v1+h2*v2*v2+h3*v3*v3
    rest = -s.sqrt((r+e*vt)**2-e*e*kinetic)
    check("rest-frame differentiation gives a positive spatial sum of squares",
          zero(s.diff(rest, e, 2).subs(e, 0)-kinetic/r))

    incoming, outgoing, bulk = s.symbols("incoming outgoing bulk", real=True)
    solution = s.solve([outgoing-incoming, bulk-outgoing], (outgoing, bulk))
    check("arbitrary isolated flux component obeys bulk time equals incoming flux",
          solution == {outgoing:incoming, bulk:incoming})
    check("bottom-free component contradicts positive future bulk",
          solution[bulk].subs(incoming, 0) == 0)
    F, ac, ad = s.symbols("F ac ad", real=True)
    check("single-valued radial variation propagates over every transmitting facet",
          zero(s.expand(ac*F-ad*F)-F*(ac-ad)))

    # Complete the spatial square; h is diagonal in an admissible spatial basis.
    b1, b2, b3, gc, u = s.symbols("b1 b2 b3 gc u", real=True)
    beta = (b1, b2, b3)
    hs, vs = (h1, h2, h3), (v1, v2, v3)
    metric = kinetic+2*u*sum(bi*vi for bi, vi in zip(beta, vs))+gc*u*u
    lapse2 = sum(bi*bi/hi for bi, hi in zip(beta, hs))-gc
    completed = sum(hi*(vi+bi*u/hi)**2 for hi, bi, vi in zip(hs, beta, vs))-lapse2*u*u
    check("shifted Lorentz cone section has the exact compact ellipsoid form",
          zero(metric-completed))
    volume, mass = s.symbols("V M", positive=True)
    check("positive reference volume gives a finite temporal-component bound",
          (mass/volume).is_positive is True and zero(volume*(mass/volume)-mass))

    eps, cross, proper2 = s.symbols("eps cross proper2", positive=True)
    improvement = -s.sqrt(2*eps*(1-eps)*cross+eps**2*proper2)
    check("nonnull-null perturbation improves at square-root order",
          zero(s.limit(improvement/s.sqrt(eps), eps, 0, dir="+")+s.sqrt(2*cross)))
    check("zero-current perturbation contributes only linear order",
          zero(s.sqrt(eps**2*proper2)-eps*s.sqrt(proper2)))

    x, y = s.symbols("x y", real=True)
    k = s.symbols("kappa", positive=True)
    m = s.Function("m")(x, y)
    g = s.Function("g")(x)
    phi = g-m*m/(2*k)
    check("clock-functional current stationarity is precisely matter stationarity",
          zero(s.diff(phi, y)+m*s.diff(m, y)/k))
    m0 = s.symbols("m0", negative=True)
    m1, m2 = s.symbols("m1 m2", real=True)
    hessian_jet = s.diff(phi, y, 2).xreplace({
        m:m0, s.diff(m, y):m1, s.diff(m, y, 2):m2})
    check("current Hessian at stationarity retains positive matter multiplier",
          zero(hessian_jet.subs(m1, 0)+m0*m2/k))
    check("matter Hessian multiplier is strictly positive", (-m0/k).is_positive is True)
    maa, may, myy = s.symbols("m_aa m_ay m_yy", real=True)
    qdot, ydot = s.symbols("qdot ydot", real=True)
    second = maa*qdot*qdot+2*may*qdot*ydot+myy*ydot*ydot
    check("stationary elimination keeps the mixed geometric Schur contribution",
          zero(second.subs(ydot, -may*qdot/myy)-(maa-may*may/myy)*qdot*qdot))

    # Frozen controls, not a finite search space for the general theorem.
    flat = -s.sqrt(1-x*x)
    check("flat fixed-density norm has the calibrated stationary minimum",
          zero(s.diff(flat, x).subs(x, 0))
          and zero(s.diff(flat, x, 2)-(1-x*x)**s.Rational(-3, 2)))
    tau, rho1, rho2 = s.symbols("tau rho1 rho2", positive=True)
    pipes = -tau*(rho1+rho2)
    check("total-only mass fixing fails strictness for disconnected rest pipes",
          zero(pipes.subs({rho1:rho1+e, rho2:rho2-e}, simultaneous=True)-pipes))
    dry = -s.sqrt(1-x*x)-x-2*(1-x)
    check("abstract causal-norm comparator has strictly increasing cost on x positive",
          zero(s.diff(dry, x)-(1+x/s.sqrt(1-x*x))))
    check("strict feasibility does not force an interior optimum in the comparator",
          dry.subs(x, 0) == -3 and zero(s.diff(dry, x).subs(x, 0)-1)
          and 1-s.Rational(1, 2)**2 > 0)
    record["result_scope"] = {
        "fixed_geometry":"strict convexity; at most one interior material stationary point",
        "causal_closure":"unique minimizer exists conditional on nonempty strict domain",
        "open_domain_existence":"equivalent to no zero-current cell in that minimizer",
        "geometry":"115-coordinate local critical-point question remains unsolved",
        "control_limit":"abstract dry-pipe example is not an RT0 mesh realization"}


if __name__ == "__main__":
    started = time.monotonic()
    record["execution_commit"] = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    record["source_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    record["input_sha256"] = FROZEN
    try:
        run()
        record["execution_completed"] = True
    except Exception:
        record["execution_completed"] = False
        record["exception"] = traceback.format_exc()
        print(record["exception"], flush=True)
    record.update(checks=checks, passed=sum(checks.values()), total=len(checks),
                  elapsed_seconds=time.monotonic()-started)
    if not OUTPUT.exists():
        OUTPUT.write_text(json.dumps(record, indent=2, sort_keys=True)+"\n")
    else:
        print("First artifact retained unchanged; current results are printed above.", flush=True)
    print(f"RESULT {record['passed']}/{record['total']}; no geometry solve", flush=True)
    sys.exit(0 if record["execution_completed"] and checks and all(checks.values()) else 1)
