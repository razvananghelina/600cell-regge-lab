#!/usr/bin/env python3
"""Full-edge Smith audit, without primary Schur blocks or null vectors.

Fixed axial flat Regge control only. All four body diagonals remain in
the polynomial matrix; the curvature-carrying hyperdiagonal stays in its
separate ledger. See the committed protocol and execution ledger.
"""

from hashlib import sha256
import json
from pathlib import Path
import sys
import traceback

import mpmath as mp
import sympy as s
from sympy.polys.domains import QQ_I
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_form

HERE = Path(__file__).resolve().parent
INPUT = HERE / "gravity_flat_regge_wave_control.json"
PRIMARY = HERE / "gravity_flat_regge_finite_frequency.json"
OUTPUT = HERE / "gravity_flat_regge_finite_frequency_adversarial.json"
INPUT_SHA = "b8f9e42e581c69a1b2fc99c9a65e7960ab543670af689ec084e8fc3285744d2d"
z = s.Symbol("z")  # complex nonzero domain, NOT nonzero=True (real)
w0 = s.Rational(3, 5)+4*s.I/5
EXACT_FIELD = QQ_I
CHECKS = {}
REPORT = {"status": "OPEN", "checks": CHECKS, "protocol_commit": "75486dd",
          "input_sha256": INPUT_SHA, "w": str(w0),
          "method": "full 10-variable polynomial Smith form; independent full-edge kernels"}


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate check label")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def save(stage):
    REPORT.update(stage=stage, passed=sum(CHECKS.values()), total=len(CHECKS))
    OUTPUT.write_text(json.dumps(REPORT, indent=2, sort_keys=True,
                                default=lambda v: int(v) if isinstance(v, s.Integer) else str(v))+"\n")
    print(f"Checkpoint: {stage}", flush=True)


def clean(M):
    return M.applyfunc(s.cancel)


def zero(M):
    return all(s.simplify(x) == 0 for x in M)


def enc(M):
    return [[str(x) for x in row] for row in M.tolist()]


def dm(M):
    field = QQ_I.frac_field(z) if M.free_symbols else EXACT_FIELD
    values = {x: field.from_sympy(x) for x in set(M)}
    return DomainMatrix([[values[x] for x in row] for row in M.tolist()], M.shape, field)


def rank(M):
    return dm(clean(M)).rank()


def det(M):
    D = dm(M)
    return s.factor(D.domain.to_sympy(D.det()), extension=s.I)


def adjoint(M):
    return M.conjugate().subs(s.conjugate(z), 1/z).T


def at(M, root):
    return M.subs(z, root).applyfunc(s.simplify)


def nonzero_part(expr):
    p = s.Poly(s.fraction(s.cancel(expr))[0], z, domain=QQ_I)
    exponent = min(monomial[0] for monomial, c in p.terms())
    return s.Poly(p.as_expr()/z**exponent, z, domain=QQ_I).monic().as_expr(), exponent


def numeric(value, digits):
    return mp.mpc(str(s.N(s.re(value), digits)), str(s.N(s.im(value), digits)))


def numerical_residual(stencil, root, basis, digits):
    with mp.workdps(digits):
        zr, wr = numeric(root, digits), numeric(w0, digits)
        H = mp.matrix(15)
        for row, col, offset, coefficient in stencil:
            H[row-1, col-1] += numeric(s.sympify(coefficient), digits)*zr**offset[0]*wr**offset[1]
        B = mp.matrix([[numeric(x, digits) for x in row] for row in basis.tolist()])
        for j in range(B.cols):
            norm = max(abs(B[i, j]) for i in range(15))
            for i in range(15):
                B[i, j] /= norm
        return mp.nstr(max(abs(x) for x in H*B), 15)


def audit_chart_exceptions(H, Y):
    """Check EVERY chart zero, not just the anticipated z=1 exception."""
    fixed = [0, 2, 4, 8]
    F2 = s.eye(14).extract(fixed, range(14))
    T2 = s.eye(14).extract(range(14), [i for i in range(14) if i not in fixed])
    polynomial = s.fraction(s.cancel(det(F2*Y[:14, :])))[0]
    exceptions = s.roots(polynomial, z)
    check("exception census exhausts the entire second-chart polynomial",
          sum(exceptions.values()) == s.degree(polynomial, z)
          and all(point != 0 for point in exceptions))
    T1 = s.zeros(14, 10)
    for j, b in enumerate([1, 4, 5, 8, 9, 12, 7, 11, 13, 14]):
        T1[b-1, j] = 1
    T1[2, 0] = w0
    R1 = clean(adjoint(T1)*H[:14, :14]*T1)
    R2 = clean(T2.T*H[:14, :14]*T2)
    records = []
    for i, (point, power) in enumerate(exceptions.items()):
        Hr, Yr = at(H, point), at(Y, point)
        known = Yr.row_join(s.eye(15)[:, 14])
        hrank, goodrank, badrank = rank(Hr), rank(at(R1, point)), rank(at(R2, point))
        check(f"chart exception {i}: original kernel contains only the four gauge and fixed accidental modes",
              hrank == 10 and rank(Yr) == 4 and rank(known) == 5 and zero(Hr*known))
        check(f"chart exception {i}: good chart is invertible while the bad chart is singular",
              goodrank == 10 and badrank < 10)
        records.append({"point": str(point), "chart_multiplicity": power,
                        "H_rank": hrank, "good_chart_rank": goodrank, "bad_chart_rank": badrank})
    REPORT["complete_chart_exceptions"] = records


def exceptions_only():
    """Focused coverage completion; no repeated Smith or physical-root work."""
    global OUTPUT
    OUTPUT = HERE / "gravity_flat_regge_chart_exceptions.json"
    REPORT["method"] = "focused complete second-chart exception census from original stencil"
    check("exception-only audit uses the frozen audited input", sha256(INPUT.read_bytes()).hexdigest() == INPUT_SHA)
    model = json.loads(INPUT.read_text())["models"]["lorentzian"]
    H = s.zeros(15)
    for i, j, shift, coefficient in model["H_stencil"]:
        H[i-1, j-1] += s.sympify(coefficient)*z**shift[0]*w0**shift[1]
    weights = list(map(s.sympify, model["weights"]))
    Y = s.Matrix([[2*weights[mu]*((b >> mu) & 1)
                   *(z**(b & 1)*w0**((b >> 1) & 1)-1)
                   for mu in range(4)] for b in range(1, 16)])
    audit_chart_exceptions(clean(H), Y)
    REPORT["status"] = "EXCEPTION_AUDIT_PASS" if all(CHECKS.values()) else "OPEN_FAILURE"
    save("all chart exceptions checked without rerunning the completed main audit")
    print(f"{sum(CHECKS.values())}/{len(CHECKS)} PASS; {REPORT['status']}", flush=True)
    return 0 if all(CHECKS.values()) else 1


def main():
    global EXACT_FIELD
    check("immutable previously audited geometry input", sha256(INPUT.read_bytes()).hexdigest() == INPUT_SHA)
    model = json.loads(INPUT.read_text())["models"]["lorentzian"]
    weights = list(map(s.sympify, model["weights"]))
    H = s.zeros(15)
    for i, j, shift, coefficient in model["H_stencil"]:
        H[i-1, j-1] += s.sympify(coefficient)*z**shift[0]*w0**shift[1]
    H = clean(H)
    hinges = sorted({tuple(row) for row, col, shift, coefficient in model["K_stencil"]})
    K = s.zeros(len(hinges), 15)
    divisors = {}
    for row, col, shift, coefficient in model["K_stencil"]:
        key = tuple(row)
        divisors.setdefault(key, s.sympify(coefficient))
        K[hinges.index(key), col-1] += s.simplify(s.sympify(coefficient)/divisors[key])*z**shift[0]*w0**shift[1]
    K = clean(K)
    Y = s.Matrix([[2*weights[mu]*((b >> mu) & 1)
                   *(z**(b & 1)*w0**((b >> 1) & 1)-1)
                   for mu in range(4)] for b in range(1, 16)])
    A = s.eye(15)[:, 14]
    check("full action reciprocal and four geometric gauge identities", zero(H-adjoint(H)) and zero(H*Y) and zero(K*Y))
    check("negative gauge-impostor control rejects the curvature-carrying null", zero(H*A) and not zero(K*A))
    # Calibrate the polynomial-ring mechanism on a known recurrence and
    # a pure Laurent-clearing zero before using it for a physical verdict.
    toy = s.diag(z, z*z-s.Rational(6, 5)*z+1)
    ring = QQ_I.poly_ring(z)
    toy_smith = smith_normal_form(DomainMatrix.from_Matrix(toy).convert_to(ring)).to_Matrix()
    check("Smith known-answer control separates a Laurent unit from two scalar roots",
          s.expand(toy_smith[0, 0]*toy_smith[1, 1]-toy.det()) == 0
          and nonzero_part(toy_smith[1, 1])[0] == z*z-s.Rational(6, 5)*z+1)

    free = [1, 4, 5, 8, 9, 12, 7, 11, 13, 14]
    T = s.zeros(14, 10)
    for j, b in enumerate(free):
        T[b-1, j] = 1
    T[2, 0] = w0
    F = s.zeros(4, 14)
    F[0, 1], F[1, 2], F[1, 0], F[2, 5], F[3, 9] = 1, 1, -w0, 1, 1
    fy = det(F*Y[:14, :])
    check("full-edge chart includes every body variable and excludes no physical direction",
          rank(T) == 10 and zero(F*T) and fy != 0 and z not in fy.free_symbols)
    full = clean(adjoint(T)*H[:14, :14]*T)
    powers = []
    for value in full:
        denominator = s.Poly(s.fraction(s.cancel(value))[1], z, domain=QQ_I)
        if len(denominator.terms()) != 1:
            raise ValueError("non-Laurent denominator would require an exceptional-set audit")
        powers.append(denominator.degree())
    clearing = max(powers)
    polynomial = clean(z**clearing*full)
    P = DomainMatrix.from_Matrix(polynomial).convert_to(ring)
    REPORT["full_reduction"] = {"free_masks": free, "det_FY": str(fy), "T": enc(T),
                                "matrix": enc(full), "Laurent_clearing_power": clearing}
    save("full polynomial construction before Smith or primary comparison")
    diagonal = smith_normal_form(P).to_Matrix()
    invariant_records = []
    product = s.Integer(1)
    roots = {}
    for j in range(10):
        entry = diagonal[j, j]
        if entry == 0:
            raise ValueError("additional all-frequency kernel in full gauge-fixed matrix")
        physical, unit_power = nonzero_part(entry)
        product *= physical
        factorization = s.factor_list(physical, z, extension=s.I)
        invariant_records.append({"index": j, "invariant": str(s.factor(entry, extension=s.I)),
                                  "zero_power": unit_power, "nonzero_part": str(physical)})
        for f, mult in factorization[1]:
            rr = s.roots(f, z)
            if sum(rr.values()) != s.degree(f, z):
                raise ValueError("incomplete Smith-factor root accounting")
            for root, power in rr.items():
                roots[root] = roots.get(root, 0)+power*mult
    product = s.Poly(s.expand(product), z, domain=QQ_I).monic().as_expr()
    REPORT["Smith"] = {"invariants": invariant_records, "nonzero_product": str(product),
                       "roots": [[str(r), m] for r, m in roots.items()]}
    EXACT_FIELD = s.QQ.algebraic_field(s.I, *roots)
    REPORT["root_arithmetic_field"] = str(EXACT_FIELD)
    save("complete Smith factors BEFORE primary comparison")
    # No primary matrices or mode vectors are used anywhere in this file.
    primary = json.loads(PRIMARY.read_text())
    REPORT["primary_sha256"] = sha256(PRIMARY.read_bytes()).hexdigest()
    primary_poly = s.Integer(1)
    for expression, power in primary["frozen_characteristic"]["nonzero_factors"]:
        primary_poly *= s.sympify(expression, locals={"z": z})**power
    primary_poly = s.Poly(s.expand(primary_poly), z, domain=QQ_I).monic().as_expr()
    check("full Smith characteristic agrees with every committed primary nonzero factor",
          primary["status"] == "PRIMARY_PASS_PENDING_CORROBORATION" and product == primary_poly)
    check("each nonzero root is simple within its own Smith invariant",
          all(s.Poly(nonzero_part(diagonal[j, j])[0], z, domain=QQ_I).sqf_part().monic().as_expr()
              == nonzero_part(diagonal[j, j])[0] for j in range(10)))

    O = s.zeros(3, 15)
    O[0, 3], O[0, 7] = s.Rational(1, 2), -s.Rational(1, 2)
    O[1, 11], O[1, 3], O[1, 7] = s.Rational(1, 2), -s.Rational(1, 2), -s.Rational(1, 2)
    O[2, 3] = O[2, 7] = 1
    # Independent second chart: set temporal axis and face diagonals zero.
    fixed2 = [1, 3, 5, 9]
    free2 = [b for b in range(1, 15) if b not in fixed2]
    T2 = s.eye(14).extract(range(14), [b-1 for b in free2])
    F2 = s.eye(14).extract([b-1 for b in fixed2], range(14))
    chart2 = det(F2*Y[:14, :])
    R2 = clean(T2.T*H[:14, :14]*T2)
    det2 = det(R2)
    REPORT["second_chart"] = {"fixed_masks": fixed2, "det_FY": str(chart2),
                              "det_reduced": str(det2)}
    first_det = det(full)
    chart_ratio = s.cancel(chart2/fy)
    check("second-chart characteristic differs only by its declared gauge-volume factor",
          s.cancel(det2/first_det-chart_ratio*s.conjugate(chart_ratio).subs(s.conjugate(z), 1/z)) == 0)
    check("second-chart z=1 zero is a chart failure not an extra full-action root",
          chart2.subs(z, 1) == 0 and rank(at(H, 1)) == 10 and rank(at(Y, 1)) == 4
          and rank(at(full, 1)) == 10)
    audit_chart_exceptions(H, Y)
    save("second gauge chart and exceptional-phase audit")
    records = []
    for number, (root, multiplicity) in enumerate(roots.items()):
        Hr, Kr, Yr = [at(M, root) for M in (H, K, Y)]
        N = dm(Hr).nullspace().to_Matrix().T.applyfunc(s.simplify)
        known = Yr.row_join(A)
        selected = []
        baseline = rank(known)
        span = known
        for j in range(N.cols):
            candidate = span.row_join(N[:, j])
            if rank(candidate) > rank(span):
                selected.append(N[:, j])
                span = candidate
        W = s.Matrix.hstack(*selected) if selected else s.zeros(15, 0)
        curvature = rank(Kr*A.row_join(W))-rank(Kr*A)
        obs = rank(O[:2, :]*W)
        check(f"root {number}: direct original kernel splits into four gauge one accidental two new modes",
              rank(Hr) == 8 and N.cols == 7 and rank(Yr) == 4 and baseline == 5
              and W.cols == 2 and rank(span) == 7 and zero(Hr*span))
        check(f"root {number}: direct modes have two independent transverse curvatures and zero trace",
              curvature == obs == 2 and zero(O[2, :]*W) and zero(O*Yr))
        check(f"root {number}: second legitimate chart preserves the two-mode nullity",
              s.simplify(chart2.subs(z, root)) != 0 and rank(at(R2, root)) == 8)
        check(f"root {number}: all classified roots oscillate and wrong mass destroys the modes",
              root != 0 and s.simplify(root*s.conjugate(root)) == 1
              and not zero((Hr+s.eye(15))*W))
        residuals = {}
        for digits, gate in ((80, "1e-65"), (120, "1e-105")):
            error = numerical_residual(model["H_stencil"], root, N, digits)
            residuals[str(digits)] = error
            check(f"root {number}: raw original-stencil residual at {digits} digits",
                  mp.mpf(error) < mp.mpf(gate))
        records.append({"root": str(root), "Smith_multiplicity": multiplicity,
                        "full_kernel": enc(N), "quotient_representatives": enc(W),
                        "full_kernel_dimension": N.cols, "gauge_rank": rank(Yr),
                        "curvature_mod_accidental": curvature, "transverse_rank": obs,
                        "raw_stencil_residuals": residuals})
        REPORT["direct_kernel_records"] = records
        save(f"direct root {number} corroboration")
    check("off-shell nonunit phase does not acquire physical modes",
          rank(at(H, 2)) == 10 and rank(at(K, 2)) == 11)
    REPORT["limitations"] = ["external flat vacuum calibration only",
        "no claim that the accidental hyperdiagonal mode is nonlinear gauge",
        "no transfer to a curved 600-cell or a selected physical speed"]
    REPORT["status"] = "ADVERSARIAL_PASS" if all(CHECKS.values()) else "OPEN_FAILURE"
    save("complete independent audit")
    print(f"{sum(CHECKS.values())}/{len(CHECKS)} PASS; {REPORT['status']}", flush=True)
    return 0 if all(CHECKS.values()) else 1


if __name__ == "__main__":
    try:
        raise SystemExit(exceptions_only() if "--chart-exceptions-only" in sys.argv else main())
    except Exception:
        REPORT["status"] = "OPEN_EXCEPTION"
        REPORT["exception"] = traceback.format_exc()
        save("exception preserved")
        raise
