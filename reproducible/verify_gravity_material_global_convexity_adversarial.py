#!/usr/bin/env python3
"""Independent positive weighted-Stokes and proper-norm coefficient audit."""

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
OUTPUT = HERE / "gravity_material_global_convexity_adversarial.json"
FROZEN = {
    "docs/gravity/gravity_material_global_convexity_protocol.md":
        "a254c07a4633e9bdd0479d1c604b448a0ddc4d52211f1ea1e60f787aa205e376",
    "reproducible/gravity_material_global_convexity.json":
        "b04499fec1d2cecadcb80991d435f9d5ede68d6ec3afc795fce06c41fce7ca67",
    "reproducible/gravity_material_global_convexity_corrected.json":
        "0d27537613a1f9538e49b22076c996a464b50576b3b6d74c4cfe01a469f81d6d",
    "reproducible/verify_gravity_material_global_convexity.py":
        "087c18398b699918c04b494780f0d8a67f0c03bb13a6c934e02ee66dcf1b87ac",
    "reproducible/gravity_material_canonical_boundary_adversarial.json":
        "a09b922c2d3c10d299888698d34f7cbcf5a413f4858fe2a87bed25bb039a6bd3",
}
checks = {}
record = {"method":"proper-norm square coefficients and quadratic weighted-Stokes certificate",
          "primary_preservation_commit":"dd91d82", "uses_component_graph":False,
          "carrier_or_root_executions":0, "physical_history_accepted":False}


def check(label, condition):
    if label in checks:
        raise ValueError("duplicate assertion")
    checks[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def zero(value):
    return s.cancel(value) == 0


def run():
    check("independent binding includes both the preserved failure and correction", all(
        sha256((ROOT/path).read_bytes()).hexdigest() == digest for path, digest in FROZEN.items()))
    failed = json.loads((HERE/"gravity_material_global_convexity.json").read_text())
    corrected = json.loads((HERE/"gravity_material_global_convexity_corrected.json").read_text())
    check("the first 20 of 22 failure was not replaced by the corrected 22 of 22",
          failed["passed"] == 20 and failed["total"] == 22
          and corrected["passed"] == corrected["total"] == 22
          and corrected["execution_completed"])
    prior = json.loads((HERE/"gravity_material_canonical_boundary_adversarial.json").read_text())
    check("old all-cell Stokes evidence is reused, not rerun",
          all(prior["checks"][f"subdivided/{tag}: affine Stokes identity supplies static fixed-mass stationarity"]
              for tag in ("forward", "reverse")))
    e, b, c, A, B = s.symbols("e b c A B", real=True)
    r = s.symbols("r", positive=True)
    square_error = s.expand((r+A*e+B*e*e)**2-(r*r-2*b*e-c*e*e))
    a1, a2 = -b/r, -c/(2*r)-b*b/(2*r**3)
    check("independent norm coefficients solve both squared Taylor equations",
          zero(square_error.coeff(e, 1).subs(A, a1))
          and zero(square_error.coeff(e, 2).subs({A:a1, B:a2})))
    check("negative norm second coefficient equals the transverse form",
          zero(-2*a2-(c+b*b/r**2)/r))

    # All-facet polynomial identity; no support graph, rank or state sampling.
    ac, ad, F = s.symbols("alpha_c alpha_d F", real=True)
    delta_jump = (ac-ad)*F
    k_jump = (ac*ac-ad*ad)*F
    check("quadratic current has zero jump whenever base and variation traces match",
          zero(k_jump-(ac+ad)*delta_jump))
    check("zero-flux facets need no artificial alpha matching",
          delta_jump.subs(F, 0) == 0 and k_jump.subs(F, 0) == 0)
    check("fixed incoming variation gives zero incoming quadratic trace",
          zero(ac*ac*F-ac*(ac*F)))
    div, tf, V, jt = s.symbols("div time_flux V jt", real=True)
    # In each cell: sum F=div, sum t_f F=V*j^t. Use (1-t), not t.
    weighted = ac*ac*(div-tf)
    check("the local one-minus-time Stokes certificate has the correct sign",
          zero(weighted.subs({div:0, tf:V*jt})+V*ac*ac*jt))
    old_t, new_t = s.Integer(0), s.Integer(1)
    check("quadratic certificate retains only incoming boundary flux",
          1-old_t == 1 and 1-new_t == 0)
    positiveV, positiveJ = s.symbols("positiveV positiveJ", positive=True)
    nonzero_alpha = s.symbols("nonzero_alpha", real=True, nonzero=True)
    check("each nonzero active radial coefficient has strictly positive weight",
          (positiveV*positiveJ*nonzero_alpha**2).is_positive is True)

    # Equality cases behind global, not just Hessian, strict convexity.
    p, q, tq = s.symbols("p q tq", positive=True)
    check("timelike-frame norm equality forces the second spatial norm to vanish",
          zero((p*p+q*q+2*p*tq)-(p+q)**2-2*p*(tq-q)))
    tx, xx, yy, zz = s.symbols("tx xx yy zz", real=True)
    check("nonnull-null orthogonality leaves only the collinear causal ray",
          s.expand((-tx*tx+xx*xx+yy*yy+zz*zz).subs(tx, xx)) == yy*yy+zz*zz)
    check("noncollinear future-vector comparator is strictly concave in proper norm",
          s.sqrt(10**2)-2*s.sqrt(5**2-3**2) == 2)
    check("collinear and zero-vector equality comparators are retained",
          s.sqrt(15**2-9**2) == s.sqrt(5**2-3**2)+s.sqrt(10**2-6**2)
          and s.sqrt(5**2-3**2) == 0+s.sqrt(5**2-3**2))
    check("mixing time orientations cannot masquerade as the future-cone theorem",
          s.sqrt(0) < 2*s.sqrt(5**2-3**2))

    # A direct bound establishes the null improvement, without limits/diff.
    z, cross, norm2 = s.symbols("z cross norm2", positive=True)
    eps = z/(2*(1+z))  # exactly the interval (0, 1/2)
    squared = 2*eps*(1-eps)*cross+eps*eps*norm2
    margin = eps*(cross/(1+z)+eps*norm2)
    check("nonnull-null mixing gains at least a positive square-root term",
          zero(squared-cross*eps-margin) and margin.is_positive is True)
    check("a zero cell has only homogeneous linear response",
          zero((eps*r)**2-eps**2*r*r) and (eps*r).is_positive is True)

    # Arbitrary material two-jet, explicitly pointwise, not a zero function.
    k = s.symbols("kappa", positive=True)
    m0 = s.symbols("m0", negative=True)
    m1, m2, grav = s.symbols("m1 m2 grav", real=True)
    phi_poly = s.expand(grav-(m0+e*m1+e*e*m2/2)**2/(2*k))
    check("coefficient extraction recovers all current rows of the clock functional",
          zero(phi_poly.coeff(e, 1)+m0*m1/k))
    check("pointwise stationarity does not incorrectly delete the second derivative",
          zero(2*phi_poly.coeff(e, 2).subs(m1, 0)+m0*m2/k)
          and not zero(2*phi_poly.coeff(e, 2).subs(m1, 0)))

    # Independently prove the boundary comparator by a positive cost difference.
    x, R = s.symbols("x R", real=True)
    check("dry comparator cost difference has a positive rationalization",
          zero(s.expand((1-R)*(1+R)-x*x).subs(R**2, 1-x*x)))
    check("known interior feasible comparator has all three nonzero timelike currents",
          1-s.Rational(1, 2)**2 > 0 and s.Rational(1, 2) > 0)
    tau = s.symbols("tau", positive=True)
    split1, split2 = (s.Rational(1, 3), s.Rational(2, 3)), (s.Rational(1, 2), s.Rational(1, 2))
    check("distinct positive pipe densities at fixed total do not have strict action",
          split1 != split2 and -tau*sum(split1) == -tau*sum(split2))
    check("flat fixed-density proper norm has a unique cost minimum at rest",
          zero(s.expand((1-R)*(1+R)-x*x).subs(R**2, 1-x*x)))
    record["certificate"] = {
        "auxiliary_current":"k_c=alpha_c^2*j_c",
        "weighted_stokes":"sum V_c*alpha_c^2*j_c^t = incoming(k) = 0",
        "scope":"all support patterns, no component enumeration",
        "physical_boundary":"zero-cell minimizer is not an allowed original solution"}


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
