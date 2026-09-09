#!/usr/bin/env python3
"""Exact differentiation audit of a fixed-clock BVP, not a history search."""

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
OUTPUT = HERE / "gravity_joint_clock_reduction.json"
FROZEN = {
    "docs/gravity/gravity_joint_clock_reduction_protocol.md":
        "44137d3cc948fb338ea5c5f9ab7f6aece2815f1994cb8c2eba2ea614545c6069",
    "reproducible/gravity_joint_nonlinear.py":
        "bbf38dce48dc5fd97449524c77a5f7cd99e93503715307d7a9b25b5c33688888",
}
checks = {}
record = {"method": "exact differentiation; generic all-index proof in protocol",
          "physical_solutions_computed": 0, "claims_existence": False}


def check(label, condition):
    if label in checks:
        raise ValueError("duplicate assertion")
    checks[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def zero(expression):
    return s.simplify(expression) == 0


def run():
    check("frozen protocol and engine source unchanged", all(
        sha256((ROOT / path).read_bytes()).hexdigest() == digest
        for path, digest in FROZEN.items()))
    x, y, a = s.symbols("x y a", real=True)
    k, L, r = s.symbols("kappa L r", positive=True)
    g, m = s.Function("g")(x, y), s.Function("m")(x, y)
    variables = (x, y)
    S = L**2*g + L*m
    ell = -k/m
    phi = g - m**2/(2*k)
    C = -s.exp(a)*m/k - 1
    rows = s.Matrix([s.diff(S, v) for v in variables])
    grad = s.Matrix([s.diff(phi, v) for v in variables])
    clock_rows = rows.subs(L, ell)
    check("clock elimination satisfies original duration", zero(-ell*m/k-1))
    check("clock derivative in log scale is C plus one", zero(s.diff(C, a)-C-1))
    check("both arbitrary action rows equal L squared times Phi gradient",
          all(zero(v) for v in clock_rows-ell**2*grad))
    hessian = s.hessian(phi, variables)
    expected = s.Matrix(2, 2, lambda i, j: s.diff(g, variables[i], variables[j])
                        -(s.diff(m, variables[i])*s.diff(m, variables[j])
                          +m*s.diff(m, variables[i], variables[j]))/k)
    check("all diagonal and mixed Hessian entries retain both matter terms",
          all(zero(v) for v in hessian-expected))
    constrained = clock_rows.jacobian(variables)
    correction = 2*grad*s.Matrix([[s.diff(m, v)/m for v in variables]])
    check("off-shell constrained Jacobian has the full rank-one correction",
          all(zero(v) for v in constrained-ell**2*(hessian-correction)))
    check("off-shell Jacobian symmetry is not asserted",
          not zero(constrained[0, 1]-constrained[1, 0]))
    check("naive action substitution has the stated different functional",
          zero(S.subs(L, ell)-(k**2*g/m**2-k)))
    check("naive substituted action gradient differs generically",
          not zero(s.diff(S.subs(L, ell), x)-grad[0]))

    # Arbitrary root two-jet block. The all-n proof is block elimination,
    # not extrapolation of this determinant to a larger sampled matrix.
    m0 = s.symbols("m0", negative=True)
    m1, m2, h11, h12, h22 = s.symbols("m1 m2 h11 h12 h22", real=True)
    lv = -k/m0
    v = s.Matrix([m1, m2])
    H = s.Matrix([[h11, h12], [h12, h22]])
    A = (lv**2*H+lv**2/k*v*v.T).row_join(-lv*v)
    A = A.col_join((v.T/m0).row_join(s.ones(1, 1)))
    schur = A[:2, :2]-A[:2, 2:]*A[2:, :2]
    check("unit clock pivot gives the root Hessian Schur block",
          all(zero(z) for z in schur-lv**2*H))
    check("generic root block determinant has only a positive scale factor",
          zero(A.det()-lv**4*H.det()))
    check("negative matter and positive clock give positive reconstructed scale",
          lv.is_positive is True)
    check("opposite clock sign produces a forbidden negative scale",
          (k/m0).is_negative is True)

    # Local factors used in the analytic homogeneity proof. No old solver runs.
    q1, q2, q3 = s.symbols("q1 q2 q3", real=True)
    area2 = (2*q1*q2+2*q1*q3+2*q2*q3-q1**2-q2**2-q3**2)/16
    check("triangle signed area square has length degree four",
          zero(area2.subs({q1:L**2*q1, q2:L**2*q2, q3:L**2*q3},
                          simultaneous=True)-L**4*area2))
    check("future-current norm has length degree one at fixed reference flux",
          zero(s.sqrt(L**2*r)-L*s.sqrt(r)))
    nij, nii, njj = s.symbols("nij nii njj", real=True)
    cosine2 = nij**2/(nii*njj)
    check("normalized normal contraction is invariant under Gram scaling",
          zero(cosine2.subs({nij:nij/L**2, nii:nii/L**2, njj:njj/L**2},
                            simultaneous=True)-cosine2))

    # Complete coordinate dictionary: 115 free geometry plus 108 currents.
    shift = [2]*115+[0]*108
    check("scale coordinate change is invertible by explicit inverse",
          len(shift) == 223 and all(zero((x+t*a)-t*a-x) for t in set(shift)))
    record["coordinate_dictionary"] = {
        "fixed_old_geometry":50, "free_geometry":115, "free_currents":108,
        "action_rows":223, "shooting_scale":1,
        "mapping":"u_geometry=xi_geometry+2*a; u_current=xi_current",
        "source":"frozen protocol and inspected Engine.unpack; not a new carrier census"}

    toy_g, toy_m = x**2+2, -(x+1)
    toy_S = L**2*toy_g+L*toy_m
    toy_phi = toy_g-toy_m**2/2
    toy_R = s.diff(toy_S, x)
    good = {x:s.Integer(1), L:s.Rational(1, 2)}
    bad = {x:s.Integer(2), L:s.Rational(1, 3)}
    naive = toy_S.subs(L, 1/(x+1))
    check("known original root and its clock both pass exactly",
          zero(toy_R.subs(good)) and zero((-L*toy_m-1).subs(good))
          and zero(s.diff(toy_phi, x).subs(x, 1)))
    scale_force = L*s.diff(toy_S, L)
    check("wrong extra scale stationarity would reject a valid root",
          scale_force.subs(good) == s.Rational(1, 2))
    check("naive substituted-action false root is detected exactly",
          zero(s.diff(naive, x).subs(x, 2)) and toy_R.subs(bad) == s.Rational(1, 9))
    check("naive action excludes the known correct root",
          not zero(s.diff(naive, x).subs(x, 1)))
    no_root_gradient = s.diff(x-(x+1)**2/2, x)
    check("homogeneity plus clock do not guarantee existence on x positive",
          no_root_gradient == -x and s.solveset(no_root_gradient, x,
                                               domain=s.Interval.open(0, s.oo)) == s.EmptySet)
    record["controls"] = {
        "valid_root":{"x":"1", "L":"1/2", "R":"0", "scale_force":"1/2"},
        "naive_false_root":{"x":"2", "L":"1/3", "R":"1/9"},
        "no_root":{"domain":"x>0", "Phi_prime":"-x"}}
    record["identities"] = {
        "scale":"L=-kappa/m", "potential":"Phi=g-m^2/(2*kappa)",
        "rows":"R_i=L^2*Phi_i", "root_schur":"L^2*Hess(Phi)",
        "clock_pivot":"1", "naive_action":"kappa^2*g/m^2-kappa"}


if __name__ == "__main__":
    started = time.monotonic()
    record["source_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    record["input_sha256"] = FROZEN
    record["execution_commit"] = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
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
        # Preserve the preregistered first artifact on later suite executions.
        # Current failures still exit nonzero and are printed, never hidden by it.
        print("First artifact retained unchanged; current results are printed above.", flush=True)
    print(f"RESULT {record['passed']}/{record['total']}; no physical solve", flush=True)
    sys.exit(0 if record["execution_completed"] and checks and all(checks.values()) else 1)
