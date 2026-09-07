#!/usr/bin/env python3
"""Exact axial finite-frequency reduction of the frozen flat Regge action.

External vacuum control, not a 600-cell calculation. See the prospective
protocol for all hypotheses, exceptional sets, and interpretation limits.
No old verifier is imported or executed.
"""

from hashlib import sha256
import json
from pathlib import Path
import traceback

import sympy as s
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
INPUT = HERE / "gravity_flat_regge_wave_control.json"
OUTPUT = HERE / "gravity_flat_regge_finite_frequency.json"
INPUT_SHA = "b8f9e42e581c69a1b2fc99c9a65e7960ab543670af689ec084e8fc3285744d2d"
# SymPy's nonzero=True implies REAL nonzero. Bloch phases are complex;
# the nonzero Laurent domain is enforced explicitly, not by that assumption.
z, w = s.symbols("z w")
Q = s.Rational
EXACT_FIELD = s.QQ_I
CHECKS = {}
REPORT = {"status": "OPEN", "protocol_commit": "75486dd",
          "scope": "flat vacuum, axial phases, supplied steps (1/2,1,1,1)",
          "checks": CHECKS, "input_sha256": INPUT_SHA}


def check(name, condition):
    if name in CHECKS:
        raise ValueError("duplicate assertion name")
    CHECKS[name] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {name}", flush=True)


def json_default(value):
    if isinstance(value, s.Integer):
        return int(value)
    if isinstance(value, s.Basic):
        return str(value)
    raise TypeError(f"unexpected output type: {type(value).__name__}")


def save(stage):
    REPORT["stage"] = stage
    REPORT["passed"] = sum(CHECKS.values())
    REPORT["total"] = len(CHECKS)
    OUTPUT.write_text(json.dumps(REPORT, indent=2, sort_keys=True, default=json_default) + "\n")
    print(f"Checkpoint: {stage}", flush=True)


def enc(M):
    return [[str(x) for x in row] for row in M.tolist()]


def clean(M):
    return M.applyfunc(s.cancel)


def zero(M):
    return all(s.cancel(x) == 0 for x in M)


def star(M):
    # Stencil coefficients and this symbolic chart are real. Unit-circle
    # adjoint is reciprocal phases plus transpose, never plain transpose.
    return M.subs({z: 1/z, w: 1/w}, simultaneous=True).T


def domain(M):
    symbols = sorted(M.free_symbols, key=str)
    field = s.QQ_I.frac_field(*symbols) if symbols else EXACT_FIELD
    values = {x: field.from_sympy(x) for x in set(M)}
    return DomainMatrix([[values[x] for x in row] for row in M.tolist()], M.shape, field)


def rank(M):
    return domain(clean(M)).rank()


def null(M):
    # DomainMatrix stores basis vectors as rows.
    return domain(clean(M)).nullspace().to_Matrix().T.applyfunc(s.simplify)


def determinant(M):
    D = domain(M)
    return s.factor(D.domain.to_sympy(D.det()))


def at(M, value, spatial):
    return M.subs({z: value, w: spatial}).applyfunc(s.simplify)


def main():
    global EXACT_FIELD
    actual = sha256(INPUT.read_bytes()).hexdigest()
    check("frozen independently audited input hash", actual == INPUT_SHA)
    if actual != INPUT_SHA:
        raise ValueError("input provenance changed")
    model = json.loads(INPUT.read_text())["models"]["lorentzian"]
    weights = list(map(s.sympify, model["weights"]))
    hinges = sorted({tuple(row) for row, col, offset, value in model["K_stencil"]})
    hindex = {h: i for i, h in enumerate(hinges)}
    H, K = s.zeros(15), s.zeros(len(hinges), 15)
    scales = {}
    for row, col, offset, value in model["H_stencil"]:
        H[row-1, col-1] += s.sympify(value)*z**offset[0]*w**offset[1]
    for row, col, offset, value in model["K_stencil"]:
        hinge = tuple(row)
        scales.setdefault(hinge, s.sympify(value))
        K[hindex[hinge], col-1] += s.simplify(s.sympify(value)/scales[hinge])*z**offset[0]*w**offset[1]
    H, K = clean(H), clean(K)
    # Fixed first-nonzero coefficient normalization is only a row basis
    # choice. Record every nonzero scale; it preserves curvature kernels.
    REPORT["curvature_row_divisors"] = [[list(h), str(scales[h])] for h in hinges]
    Y = s.Matrix([[2*weights[mu]*((b >> mu) & 1)
                   *(z**(b & 1)*w**((b >> 1) & 1)-1)
                   for mu in range(4)] for b in range(1, 16)])
    A = s.eye(15)[:, 14]
    check("complete parsed carriers and rational curvature row normalization",
          H.shape == (15, 15) and K.shape == (50, 15)
          and all(s.cancel(x).is_rational_function(z, w) for x in K)
          and all(x != 0 for x in scales.values()))
    check("exact reciprocal action identity", zero(H-star(H)))
    check("all four geometric displacements annihilated by action and curvature",
          zero(H*Y) and zero(K*Y))
    check("hyperdiagonal is an action null but is not gauge", zero(H*A) and not zero(K*A))
    scalar_roots = s.solve(z*z-Q(6, 5)*z+1, z)
    check("known scalar recurrence has exactly its two unit-circle roots",
          set(scalar_roots) == {Q(3, 5)-4*s.I/5, Q(3, 5)+4*s.I/5}
          and all(s.simplify(v*s.conjugate(v)) == 1 for v in scalar_roots))
    REPORT["scalar_control_roots"] = list(map(str, scalar_roots))
    save("parsed identities and known scalar control")

    metric = [b for b in range(1, 16) if b.bit_count() <= 2]
    aux = [b for b in range(1, 16) if b.bit_count() == 3]
    mi, ai = [b-1 for b in metric], [b-1 for b in aux]
    Hmm, Hma = H.extract(mi, mi), H.extract(mi, ai)
    Ham, Haa = H.extract(ai, mi), H.extract(ai, ai)
    detaa = determinant(Haa)
    REPORT["auxiliary"] = {"metric_masks": metric, "body_masks": aux,
                           "Haa": enc(Haa), "det_Haa": str(detaa)}
    save("auxiliary determinant before elimination")
    if detaa == 0:
        raise ValueError("auxiliary block singular: declared Schur route unavailable")
    elimination = clean(-Haa.inv()*Ham)
    correction = clean(Hma*Haa.inv()*Ham)
    E = clean(Hmm-correction)
    C = s.eye(14)
    C[10:, :10] = elimination
    ordered = H.extract(mi+ai, mi+ai)
    check("exact full block congruence eliminates auxiliary equations",
          zero(star(C)*ordered*C-s.diag(E, Haa)))
    check("auxiliary reconstruction preserves every gauge column",
          zero(elimination*Y.extract(mi, range(4))-Y.extract(ai, range(4))))
    check("Schur metric operator has all four exact gauge nulls",
          zero(E*Y.extract(mi, range(4))))
    check("setting body diagonals to zero is not equation-based elimination",
          not zero(correction) and not zero(Hmm-E))

    F = s.zeros(4, 10)
    F[0, metric.index(2)] = 1
    F[1, metric.index(3)], F[1, metric.index(1)] = 1, -w
    F[2, metric.index(6)] = F[3, metric.index(10)] = 1
    chart = determinant(F*Y.extract(mi, range(4)))
    REPORT["gauge_chart"] = {"conditions": ["q2=0", "q3-w*q1=0", "q6=0", "q10=0"],
                             "det_FY": str(chart)}
    save("chart determinant before gauge restriction")
    free = [1, 4, 5, 8, 9, 12]
    Z = s.zeros(10, 6)
    for j, b in enumerate(free):
        Z[metric.index(b), j] = 1
    Z[metric.index(3), free.index(1)] = w
    check("declared gauge section is full and exactly obeys the four conditions",
          zero(F*Z) and rank(Z) == 6 and chart != 0)
    R = clean(star(Z)*E*Z)
    detR = determinant(R)
    numerator, denominator = s.fraction(detR)
    factors = s.factor_list(numerator, z, w)
    REPORT["reduction"] = {"free_metric_masks": free, "E": enc(E), "Z": enc(Z),
                           "R": enc(R), "auxiliary_reconstruction": enc(elimination),
                           "det_R": str(detR), "numerator_unit": str(factors[0]),
                           "numerator_factors": [[str(f), n] for f, n in factors[1]],
                           "denominator": str(s.factor(denominator))}
    save("complete symbolic characteristic BEFORE expected-factor comparison")
    # Only now compare the independently factored determinant to the
    # explicitly disclosed expectation. This cannot alter the operator.
    expected = -4*(2-z-1/z)+(2-w-1/w)
    REPORT["expected_factor_comparison"] = {
        "disclosed_factor": str(expected),
        "det_R_divided_by_expected_squared": str(s.factor(detR/expected**2))}
    spatial = Q(3, 5)+4*s.I/5
    frozen = s.factor(detR.subs(w, spatial), extension=s.I)
    num, den = s.fraction(frozen)
    coeff, frozen_factors = s.factor_list(num, z, extension=s.I)
    units, polynomials, roots = [], [], []
    for factor, multiplicity in frozen_factors:
        if s.Poly(factor, z).monic().as_expr() == z:
            units.append([str(factor), multiplicity])
            continue
        polynomials.append([str(factor), multiplicity])
        found = s.roots(factor, z)
        if sum(found.values()) != s.degree(factor, z):
            raise ValueError("incomplete exact temporal root classification")
        roots.extend((r, multiplicity*m) for r, m in found.items())
    REPORT["frozen_characteristic"] = {
        "w": str(spatial), "det_R": str(frozen), "denominator": str(den),
        "numerator_constant": str(coeff), "Laurent_units": units,
        "nonzero_factors": polynomials,
        "roots": [[str(r), m] for r, m in roots]}
    # Derive the exact arithmetic field from ALL enumerated roots, not a
    # target-selected root. Never fall back to heuristic expression ranks.
    EXACT_FIELD = s.QQ.algebraic_field(s.I, *[r for r, m in roots])
    REPORT["root_arithmetic_field"] = str(EXACT_FIELD)
    check("frozen spatial point is inside the auxiliary and gauge charts",
          chart.subs(w, spatial) != 0 and detaa.subs(w, spatial) != 0)
    check("all temporal numerator roots accounted for including multiplicities",
          sum(m for r, m in roots)+sum(m for f, m in units) == s.degree(num, z))
    save("all exact temporal roots enumerated")

    O = s.zeros(3, 15)
    O[0, 3], O[0, 7] = Q(1, 2), -Q(1, 2)
    O[1, 11], O[1, 3], O[1, 7] = Q(1, 2), -Q(1, 2), -Q(1, 2)
    O[2, 3] = O[2, 7] = 1
    check("transverse plus cross and trace are exact gauge-invariant observables", zero(O*Y))
    records = []
    for number, (root, multiplicity) in enumerate(roots):
        Hr, Kr, Yr, Rr = [at(M, root, spatial) for M in (H, K, Y, R)]
        reduced = null(Rr)
        qm = clean(at(Z, root, spatial)*reduced)
        qa = clean(at(elimination, root, spatial)*qm)
        W = s.zeros(15, reduced.cols)
        for i, b in enumerate(metric):
            W[b-1, :] = qm[i, :]
        for i, b in enumerate(aux):
            W[b-1, :] = qa[i, :]
        W = W.applyfunc(s.simplify)
        basis = Yr.row_join(A).row_join(W)
        ranks = {"H": rank(Hr), "K": rank(Kr), "Y": rank(Yr), "R": rank(Rr),
                 "gauge_plus_accidental": rank(Yr.row_join(A)),
                 "all_null_basis": rank(basis), "new_modes": rank(W),
                 "transverse_observables": rank(O[:2, :]*W),
                 "curvature_mod_accidental": rank(Kr*A.row_join(W))-rank(Kr*A)}
        unit = s.simplify(root*s.conjugate(root)) == 1
        check(f"root {number}: reconstructed modes satisfy all 15 original equations",
              zero(Hr*basis) and ranks["all_null_basis"] == 15-ranks["H"])
        check(f"root {number}: gauge and accidental mode remain distinct",
              ranks["Y"] == 4 and ranks["gauge_plus_accidental"] == 5
              and zero(Kr*Yr) and not zero(Kr*A))
        check(f"root {number}: two additional independent transverse curvature modes",
              ranks["new_modes"] == ranks["transverse_observables"]
              == ranks["curvature_mod_accidental"] == 2 and zero(O[2, :]*W))
        check(f"root {number}: unit-circle phase and mass contamination control",
              unit and root != 0 and not zero((Hr+s.eye(15))*W))
        records.append({"root": str(root), "determinant_multiplicity": multiplicity,
                        "unit_circle": unit, "ranks": ranks, "W": enc(W),
                        "transverse_observables": enc(clean(O*W))})
        REPORT["root_records"] = records
        save(f"root {number} full reconstruction")
    off = {"z": "2", "H_rank": rank(at(H, s.Integer(2), spatial)),
           "K_rank": rank(at(K, s.Integer(2), spatial)),
           "gauge_rank": rank(at(Y, s.Integer(2), spatial))}
    REPORT["off_shell"] = off
    check("off-shell real z=2 has no additional action null beyond the fixed five",
          off["H_rank"] == 10 and off["K_rank"] == 11 and off["gauge_rank"] == 4)

    # A speed formula is licensed only if these are all z-dependent factors.
    quotient = s.factor(detR/expected**2)
    lattice_match = quotient != 0 and z not in quotient.free_symbols
    REPORT["lattice_factor_match"] = bool(lattice_match)
    if lattice_match:
        k = s.symbols("k", real=True)
        Omega = 4*s.asin(s.sin(k/2)/2)
        REPORT["dispersion"] = {
            "equation": "sin(arg(z)/2)^2 = sin(arg(w)/2)^2/4",
            "positive_Omega": str(Omega), "k_domain": "0<k<=pi where recorded charts are valid",
            "Omega_over_k_limit": str(s.limit(Omega/k, k, 0, dir="+")),
            "Omega_series": str(s.series(Omega, k, 0, 6)),
            "group_speed": str(s.simplify(s.diff(Omega, k))),
            "frozen_phase_speed": str(s.N(2*s.acos(Q(9, 10))/s.acos(Q(3, 5)), 12)),
            "frozen_group_speed": str(s.N(4/s.sqrt(19), 12)),
            "interpretation": "supplied Minkowski units, not a selected fundamental speed or tick"}
        check("extracted complete wave factor has the calibrated long-wave speed",
              s.limit(Omega/k, k, 0, dir="+") == 1)
    REPORT["limitations"] = [
        "independent corroboration required before acceptance",
        "hyperdiagonal curvature-carrying quadratic null is not removed as gauge",
        "no 600-cell wave, physical matter, nonlinear stability or absolute scale derived",
        "zero spatial phase chart is excluded; small-k statement is a limit"]
    REPORT["status"] = "PRIMARY_PASS_PENDING_CORROBORATION" if all(CHECKS.values()) else "OPEN_FAILURE"
    save("complete primary reduction")
    print(f"{sum(CHECKS.values())}/{len(CHECKS)} PASS; {REPORT['status']}", flush=True)
    return 0 if all(CHECKS.values()) else 1


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception:
        REPORT["status"] = "OPEN_EXCEPTION"
        REPORT["exception"] = traceback.format_exc()
        save("exception preserved")
        raise
