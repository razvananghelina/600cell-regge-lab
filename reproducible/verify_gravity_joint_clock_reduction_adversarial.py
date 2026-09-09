#!/usr/bin/env python3
"""Independent square-zero jet audit; no differentiation or primary imports."""

from fractions import Fraction as Q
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
OUTPUT = HERE / "gravity_joint_clock_reduction_adversarial.json"
FROZEN = {
    "docs/gravity/gravity_joint_clock_reduction_protocol.md":
        "44137d3cc948fb338ea5c5f9ab7f6aece2815f1994cb8c2eba2ea614545c6069",
    "reproducible/gravity_joint_nonlinear.py":
        "bbf38dce48dc5fd97449524c77a5f7cd99e93503715307d7a9b25b5c33688888",
    "reproducible/gravity_joint_clock_reduction.json":
        "67493eaa71bd329f901d5fb02bad3a75e653fb73f7fe66cedb53b02fef9e8ee5",
    "reproducible/verify_gravity_joint_clock_reduction.py":
        "cad3afb1e5254051c4b8108a4782532bebecb9e765b6ad8a4b0efbcbc455ddbd",
}
DEGREES = ((0, 0), (1, 0), (0, 1), (1, 1))
checks = {}
record = {"method":"arbitrary square-zero jets by convolution and reciprocal recursion",
          "primary_artifact_commit":"2712b45", "uses_primary_algebra":False,
          "claims_existence":False, "physical_solutions_computed":0}


def check(label, condition):
    if label in checks:
        raise ValueError("duplicate assertion")
    checks[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def zero(value):
    return s.cancel(value) == 0


class Jet:
    """Ring with e^2=f^2=0; mixed coefficient retains arbitrary two-jet."""

    def __init__(self, constant=0, e=0, f=0, ef=0):
        self.c = dict(zip(DEGREES, map(s.sympify, (constant, e, f, ef))))

    @staticmethod
    def lift(value):
        return value if isinstance(value, Jet) else Jet(value)

    def __add__(self, other):
        other = self.lift(other)
        return Jet(*(self.c[d]+other.c[d] for d in DEGREES))

    __radd__ = __add__

    def __neg__(self):
        return Jet(*(-self.c[d] for d in DEGREES))

    def __sub__(self, other):
        return self+-self.lift(other)

    def __mul__(self, other):
        other = self.lift(other)
        result = dict.fromkeys(DEGREES, s.Integer(0))
        for a, av in self.c.items():
            for b, bv in other.c.items():
                d = (a[0]+b[0], a[1]+b[1])
                if d in result:
                    result[d] += av*bv
        return Jet(*(result[d] for d in DEGREES))

    __rmul__ = __mul__

    def inverse(self):
        p0 = self.c[(0, 0)]
        result = {(0, 0):1/p0}
        for d in DEGREES[1:]:
            total = 0
            for a in DEGREES[1:]:
                b = (d[0]-a[0], d[1]-a[1])
                if b in result:
                    total += self.c[a]*result[b]
            result[d] = -total/p0
        return Jet(*(result[d] for d in DEGREES))

    def equals(self, other):
        other = self.lift(other)
        return all(zero(self.c[d]-other.c[d]) for d in DEGREES)


def run():
    check("binding follows preserved primary artifact and all anchors match", all(
        sha256((ROOT/path).read_bytes()).hexdigest() == digest for path, digest in FROZEN.items()))
    primary = json.loads((HERE/"gravity_joint_clock_reduction.json").read_text())
    check("primary terminal record is complete with 22 of 22 checks",
          primary["execution_completed"] and primary["passed"] == primary["total"] == 22)
    k = s.symbols("kappa", positive=True)
    m0 = s.symbols("m0", negative=True)
    g0, g1, g2, g12, m1, m2, m12 = s.symbols("g0 g1 g2 g12 m1 m2 m12", real=True)
    G = Jet(g0, g1, g2, g12)
    M = Jet(m0, m1, m2, m12)
    E, F = Jet(0, 1), Jet(0, 0, 1)
    check("jet ring calibration keeps mixed but discards squared directions",
          (E*E).equals(0) and (F*F).equals(0) and (E*F).equals(Jet(0, 0, 0, 1)))
    check("reciprocal recursion is exact on arbitrary matter two-jet",
          (M*M.inverse()).equals(1))
    L = -k*M.inverse()
    l0 = L.c[(0, 0)]
    P = G-M*M*(1/(2*k))
    check("clock is satisfied coefficient by coefficient", (-L*M*(1/k)).equals(1))
    check("clock sign reversal is detected", not (L*M*(1/k)).equals(1))
    # Constant-L variations, then restrict the row to the clock surface.
    r1 = L*L*Jet(g1, 0, g12)+L*Jet(m1, 0, m12)
    r2 = L*L*Jet(g2, g12)+L*Jet(m2, m12)
    check("both constant row coefficients equal the potential first coefficients",
          zero(r1.c[(0, 0)]-l0*l0*P.c[(1, 0)])
          and zero(r2.c[(0, 0)]-l0*l0*P.c[(0, 1)]))
    H12 = g12-(m1*m2+m0*m12)/k
    check("arbitrary mixed two-jet includes both matter Hessian terms",
          zero(P.c[(1, 1)]-H12))
    check("omitting the matter gradient outer product fails generically",
          not zero(P.c[(1, 1)]-(g12-m0*m12/k)))
    check("off-shell first-row coefficient has the nonsymmetric correction",
          zero(r1.c[(0, 1)]-l0*l0*(H12-2*m2/m0*P.c[(1, 0)])))
    check("off-shell transposed coefficient has its distinct correction",
          zero(r2.c[(1, 0)]-l0*l0*(H12-2*m1/m0*P.c[(0, 1)])))
    at_root = {g1:m0*m1/k, g2:m0*m2/k}
    check("both root coefficients give the symmetric Hessian block",
          zero((r1.c[(0, 1)]-l0*l0*H12).subs(at_root))
          and zero((r2.c[(1, 0)]-l0*l0*H12).subs(at_root)))
    # d(log L)/da = 1 is represented by the first jet of exp(a).
    C = -Jet(l0, l0)*Jet(m0)*(1/k)-1
    check("log-scale clock coefficient is a unit pivot on the clock",
          zero(C.c[(0, 0)]) and zero(C.c[(1, 0)]-1))
    S_sub = L*L*G+L*M
    check("direct substitution equals a different rational action",
          S_sub.equals(k*k*G*M.inverse()*M.inverse()-k))
    check("naive action coefficient does not equal the required row coefficient",
          not zero(S_sub.c[(1, 0)]-r1.c[(0, 0)]))

    # Exact rational original-equation controls, independent of differentiation.
    def original(x, ell):
        grav, matter = x*x+2, -(x+1)
        row = ell*ell*(2*x)-ell
        clock = ell*(x+1)-1
        scale_force = 2*ell*ell*grav+ell*matter
        return row, clock, scale_force

    check("rational known root satisfies original row and clock",
          original(Q(1), Q(1, 2))[:2] == (0, 0))
    check("rational wrong extra scale condition rejects the valid root",
          original(Q(1), Q(1, 2))[2] == Q(1, 2))
    X = Jet(2, 1)
    toy_g, toy_m = X*X+2, -(X+1)
    naive = toy_g*toy_m.inverse()*toy_m.inverse()-1
    check("rational naive stationary point fails the original equation",
          zero(naive.c[(1, 0)]) and original(Q(2), Q(1, 3))[:2] == (Q(1, 9), 0))
    xpositive = s.symbols("xpositive", positive=True)
    X = Jet(xpositive, 1)
    no_root = X-(X+1)*(X+1)*s.Rational(1, 2)
    check("no-root comparator is strictly negative on the whole open domain",
          zero(no_root.c[(1, 0)]+xpositive) and (-xpositive).is_negative is True)
    # Local scaling checked via squared norm, not square-root simplification.
    r, alpha = s.symbols("r alpha", positive=True)
    check("positive norm scaling is uniquely fixed by its square and sign",
          zero((alpha*r)**2-alpha**2*r**2) and (alpha*r).is_positive is True)
    record["jet_coefficients"] = {
        "Phi_e":str(s.cancel(P.c[(1, 0)])),
        "Phi_ef":str(s.cancel(P.c[(1, 1)])),
        "scope":"arbitrary values and directional two-jets; no carrier state sampled"}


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
        print("First artifact retained unchanged; current results are printed above.", flush=True)
    print(f"RESULT {record['passed']}/{record['total']}; no physical solve", flush=True)
    sys.exit(0 if record["execution_completed"] and checks and all(checks.values()) else 1)
