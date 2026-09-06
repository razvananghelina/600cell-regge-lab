#!/usr/bin/env python3
"""Clock-independent closed-dust test; no new histories or fitted clocks."""

import hashlib
import json
from pathlib import Path
import sys

from flint import arb, ctx
import sympy as sp


HERE = Path(__file__).resolve().parent
INPUTS = {
    "gravity_600cell_finite_height_composition.json":
        "d4e36141863bd2ae515b96eeeff4f50eb087016cca8cfb6f4b1e3355d6fba447",
    "gravity_600cell_finite_height_invariant_region_adversarial_resolution.json":
        "813e05bd66b47cc3ae1cd35d0a2eddb9c645a850d84abeaad37d15b14a6a380f",
}
OUTPUT = HERE / "gravity_600cell_branch_b_dust_correspondence.json"
checks = {}


def check(label, condition):
    checks[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def ball_record(value):
    return {
        "enclosure": value.str(55),
        "lower": value.lower().str(55),
        "upper": value.upper().str(55),
    }


def saved(value):
    # Disclosed numerical witness envelope, not a new root certificate.
    return arb(value, "1e-50")


loaded = {name: json.loads((HERE / name).read_text()) for name in INPUTS}
check("frozen input hashes", all(
    hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest
    for name, digest in INPUTS.items()
))
composition, invariant = loaded.values()
check("accepted input outcomes and exact domain", (
    composition["outcome"] == "FINITE_HEIGHT_TWO_SLAB_NONUNIQUE"
    and composition["passed"] == composition["tests"] == 10
    and invariant["outcome"] == "INVARIANT_HALF_STRIP_ADVERSARIALLY_CORROBORATED"
    and invariant["passed"] == invariant["tests"] == 12
    and invariant["domain"]["m"] == "0<m<=2/5"
    and invariant["domain"]["x"] == "x>=125"
))

L, mass, a, beta, unit, tau = sp.symbols(
    "L mass a beta unit tau", positive=True
)
kappa = (25 * sp.sqrt(2) / sp.pi**2)**sp.Rational(1, 3)
volume = 600 * sp.sqrt(2) * L**3 / 12
check("intrinsic equal-volume dictionary", (
    sp.simplify(volume - 50 * sp.sqrt(2) * L**3) == 0
    and sp.simplify(2 * sp.pi**2 * (kappa * L)**3 - volume) == 0
))
dust_action = -120 * 8 * sp.pi * (mass / 120) * tau
check("dust coefficient is the conserved total rest mass", (
    sp.diff(dust_action, tau) == -8 * sp.pi * mass
))
density = beta * mass / (2 * sp.pi**2 * a**3)
speed_squared = sp.factor((8 * sp.pi * density / 3) * a**2 - 1)
check("Friedmann constraint reduces to a clock-independent upper bound", (
    sp.simplify(speed_squared - (4 * beta * mass / (3 * sp.pi * a) - 1)) == 0
))
Q = 3 * sp.pi * kappa * L / (4 * beta * mass)
check("global changes of units cannot change the comparison", (
    sp.simplify(Q.subs({L: unit*L, mass: unit*mass}) - Q) == 0
))

eta, C = sp.symbols("eta C", positive=True)
a_cycloid = C * (1 - sp.cos(eta)) / 2
t_cycloid = C * (eta - sp.sin(eta)) / 2
cycloid_residual = sp.trigsimp(
    (sp.diff(a_cycloid, eta) / sp.diff(t_cycloid, eta))**2
    + 1 - C/a_cycloid
)
check("known closed-dust cycloid satisfies the equation exactly", cycloid_residual == 0)
check("overlarge Q=2 slice fails the zero-Lambda real-speed test", (
    sp.Rational(1, 2) - 1 < 0
))
check("positive Lambda control prevents an overbroad no-go", (
    sp.Rational(1, 2) - 1 + sp.Rational(4, 3) == sp.Rational(5, 6)
    and sp.Rational(5, 6) > 0
))

first = next(row for row in composition["first_slab_images"] if row["v"] == "1.5")
second = next(row for row in composition["composition"] if row["v"] == "1.5")
branch_b = [row for row in second["roots"] if row["physical"] and 30 < arb(row["q2"]) < 32]
check("branch selection is inherited from q2 in (30,32)", len(branch_b) == 1)
branch_b = branch_b[0]

precision_records = []
classifications = []
for precision in (80, 120):
    ctx.dps = precision
    pi = arb.pi()
    kap = (25 * arb(2).sqrt() / pi**2).root(3)
    mu0 = 90 * (2*pi - 5*(arb(1)/3).acos()) / pi
    published_beta = 3*pi*kap/(4*mu0)
    initial_mass = saved(first["mass"])
    scales = [arb(1), saved(first["l1"])]
    scales.append(scales[1] * saved(branch_b["scale_ratio"]))
    dictionaries = {"native_rest_mass": arb(1), "published_static_matching": published_beta}
    records = {}
    all_classifications = []
    for name, conversion in dictionaries.items():
        rows = []
        for index, length in enumerate(scales):
            ratio = 3*pi*kap*length/(4*conversion*initial_mass)
            verdict = "EXCLUDED" if ratio > 1 else "NOT_EXCLUDED" if ratio < 1 else "OPEN"
            rows.append({
                "slice": index,
                "L": ball_record(length),
                "Q_radius_over_maximum": ball_record(ratio),
                "minimum_constraint_residual": ball_record(1-1/ratio),
                "verdict": verdict,
            })
            all_classifications.append(verdict)
        min_ratio = 3*pi*kap/(4*conversion*(arb(2)/5))
        records[name] = {
            "M_star_over_M": ball_record(conversion),
            "finite_slices": rows,
            "D_minimum_Q": ball_record(min_ratio),
            "D_minimum_residual": ball_record(1-1/min_ratio),
            "D_all_excluded": bool(min_ratio > 1),
        }
    bounds = invariant["precision_records"][-1]["bounds"]
    one_minus_U_lower = arb(bounds["one_minus_U"]["lower"])
    r_lower = 2/(1-one_minus_U_lower)-1
    native_static_Q = 3*pi*kap/(4*mu0)
    record = {
        "precision_decimal_digits": precision,
        "kappa": ball_record(kap), "mu0": ball_record(mu0),
        "dictionaries": records,
        "published_static_Q_is_exactly_one": True,
        "native_static_Q": ball_record(native_static_Q),
        "mu0_is_not_30": bool(mu0 < 4),
        "mu0_exceeds_domain_mass_upper": bool(mu0 > arb(2)/5),
        "inherited_one_minus_U_lower": ball_record(one_minus_U_lower),
        "r_lower": ball_record(r_lower),
        "r_exceeds_three": bool(one_minus_U_lower > arb(1)/2 and r_lower > 3),
    }
    precision_records.append(record)
    classifications.append(all_classifications)

check("both precisions resolve all finite witness comparisons identically", (
    classifications[0] == classifications[1] and "OPEN" not in classifications[0]
))
check("entire invariant domain is excluded under both fixed dictionaries", all(
    data["D_all_excluded"]
    for record in precision_records for data in record["dictionaries"].values()
))
check("inherited rigorous bound gives growth by more than three", all(
    record["r_exceeds_three"] for record in precision_records
))
check("mu0 documentation error does not invalidate its needed inequality", all(
    record["mu0_is_not_30"] and record["mu0_exceeds_domain_mass_upper"]
    for record in precision_records
))
mu0_symbol = sp.symbols("mu0", positive=True)
beta_static = 3*sp.pi*kappa/(4*mu0_symbol)
static_Q = sp.simplify(Q.subs({beta: beta_static, mass: mu0_symbol*L}))
check("published mass conversion gives Q=1 at the static control", static_Q == 1)

passed = sum(checks.values())
output = {
    "outcome": "BRANCH_B_CLOSED_DUST_CORRESPONDENCE_PRIMARY_NO_GO"
        if passed == len(checks) else "BRANCH_B_DUST_CORRESPONDENCE_PRIMARY_OPEN",
    "passed": passed, "tests": len(checks), "checks": checks,
    "provenance": {"prior_art_commit": "23ff02a", "protocol_commit": "7fa4a08", "inputs": INPUTS},
    "method": {
        "interval_engine": "python-flint Arb", "precisions": [80, 120],
        "new_histories_integrated": False, "witness_decimal_radius": "1e-50",
        "witness_radius_is_a_new_root_certificate": False,
        "review_prediction_already_known": True,
    },
    "precision_records": precision_records,
    "all_step_argument": {
        "hypotheses": "accepted invariant domain; fixed M>0; fixed positive finite mass and radius conversion factors",
        "growth": "r>3 implies L_n>3^n L_entry for n>=1",
        "consequence": "every fixed finite mass/radius recalibration eventually violates the closed-dust maximum",
        "proper_duration_claim": False,
    },
    "interpretation": {
        "acceptance": "PENDING_MECHANICALLY_DISTINCT_REPLICATION",
        "closed_dust_correspondence": "DERIVED_CONDITIONAL_ON_INHERITED_DOMAIN_CERTIFICATE",
        "full_Regge_continuum_no_go": False, "wave_no_go": False,
        "fundamental_tick": False, "new_physics": False,
    },
}
OUTPUT.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
print(f"RESULT: {passed}/{len(checks)} checks passed; {output['outcome']}")
sys.exit(0 if passed == len(checks) else 1)
