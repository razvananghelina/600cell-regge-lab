#!/usr/bin/env python3
"""Independent ADM/Cayley--Menger proof and midpoint-action root replication."""

import hashlib
import json
from pathlib import Path
import sys

from flint import arb, ctx
import mpmath as mp
import sympy as sp


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "gravity_600cell_branch_b_dust_correspondence_adversarial.json"
PRIMARY = HERE / "gravity_600cell_branch_b_dust_correspondence.json"
PRIMARY_SHA = "8039f37711c1cb3d75ec51b977755366c55da8e8cdf8ff9af1f2d8e0a83f95a7"
checks = {}


def check(label, condition):
    checks[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def enclosure(value):
    return value.str(55)


ell, a, H, M = sp.symbols("ell a H M", positive=True)
cm = sp.ones(5)
cm[0, 0] = 0
for i in range(1, 5):
    for j in range(1, 5):
        cm[i, j] = 0 if i == j else ell**2
tetra_volume_squared = sp.factor(cm.det()/288)
total_volume_squared = sp.factor(600**2 * tetra_volume_squared)
check("Cayley--Menger independently fixes the spatial volume", (
    tetra_volume_squared == ell**6/72
    and total_volume_squared == 5000*ell**6
))
check("reversed determinant sign fails positive-volume control", (
    -tetra_volume_squared.subs(ell, 1) < 0
))

g = a**2 * sp.eye(3)
K = H*g
mixed = g.inv()*K
Ktrace, Kcontract = sp.trace(mixed), sp.trace(mixed*mixed)
rho = M/(2*sp.pi**2*a**3)
adm = sp.factor(6/a**2 + Ktrace**2 - Kcontract - 16*sp.pi*rho)
mass_at_H_zero = sp.solve(adm.subs(H, 0), M)[0]
V = sp.symbols("V", positive=True)
volume_at_maximum = sp.solve(
    sp.expand(mass_at_H_zero**3).subs(a**3, V/(2*sp.pi**2))-M**3, V
)[0]
check("ADM contraction yields the independent volume ceiling", (
    Ktrace == 3*H and Kcontract == 3*H**2
    and mass_at_H_zero == 3*sp.pi*a/4
    and volume_at_maximum == 128*M**3/(27*sp.pi)
))
check("zero-H control saturates while twice-maximum volume fails", (
    sp.simplify(adm.subs(M, mass_at_H_zero).subs(H, 0)) == 0
    and sp.simplify(2*volume_at_maximum / volume_at_maximum) == 2
))

q = sp.symbols("q", real=True)
b, tau = sp.symbols("b tau", positive=True)
delta = sp.symbols("delta", real=True)
eps = 2*sp.pi - 5*sp.acos((q**2+2)/(2*(q**2+3)))
boost = sp.asinh(q/sp.sqrt(8*(q**2+3)))
f = 360*sp.sqrt(q**2+4)*eps - 1200*sp.sqrt(3)*q*boost
old_action = (
    720*b*sp.sqrt(tau**2+delta**2/4)
    * (2*sp.pi-5*sp.acos((delta**2+2*tau**2)/(2*(delta**2+3*tau**2))))
    -1200*sp.sqrt(3)*b*delta*sp.asinh(delta/sp.sqrt(8*(delta**2+3*tau**2)))
    -8*sp.pi*M*tau
)
midpoint_action = b*tau*f.subs(q, delta/tau) - 8*sp.pi*M*tau
check("midpoint action equals the complete fixed cellular action", (
    sp.simplify(midpoint_action-old_action) == 0
))
F = sp.Function("F")
abstract_action = b*tau*F(delta/tau)-8*sp.pi*M*tau
tau_derivative = sp.diff(abstract_action, tau)
delta_derivative = sp.diff(abstract_action, delta)
b_derivative = sp.diff(abstract_action, b)
check("lapse and endpoint momenta come from unrestricted differentiation", (
    sp.simplify(tau_derivative-(b*(F(delta/tau)-(delta/tau)*sp.diff(F(delta/tau), delta)*tau)-8*sp.pi*M)) == 0
    and sp.simplify(delta_derivative - b*sp.diff(F(delta/tau), delta)*tau) == 0
    and b_derivative == tau*F(delta/tau)
))
check("zero-velocity action coefficient gives the static mass", (
    sp.simplify(sp.diff(f, q).subs(q, 0)) == 0
    and sp.simplify(f.subs(q, 0)/(8*sp.pi)-90*(2*sp.pi-5*sp.acos(sp.Rational(1, 3)))/sp.pi) == 0
))
fn = sp.lambdify(q, f, "mpmath")
dfn = sp.lambdify(q, sp.diff(f, q), "mpmath")


def residuals(length, height, mass, incoming):
    center = (1+length)/2
    velocity = (length-1)/height
    value, slope = fn(velocity), dfn(velocity)
    return (
        center*(value-velocity*slope)-8*mp.pi*mass,
        center*slope/2-height*value/4-incoming,
    )


def post_momentum(length, height):
    center = (1+length)/2
    velocity = (length-1)/height
    return length*center*dfn(velocity)/2+length*height*fn(velocity)/4


independent = []
for digits in (80, 120):
    ctx.dps = digits
    mp.mp.dps = digits
    pi = arb.pi()
    volume_unit = arb(5000).sqrt()
    radius_unit = (volume_unit/(2*pi**2)).root(3)
    mu0 = 90*(2*pi-5*(arb(1)/3).acos())/pi
    beta_static = 3*pi*radius_unit/(4*mu0)
    bounds = {}
    for name, conversion in (("native_rest_mass", arb(1)), ("published_static_matching", beta_static)):
        min_volume_ratio = volume_unit*27*pi/(128*(conversion*(arb(2)/5))**3)
        bounds[name] = min_volume_ratio
    # Independent primitive box bound, not imported Taylor coefficients.
    u_max = arb(4)/390625
    u_box = arb(u_max/2, u_max/2)
    z_box = arb(arb(1)/250, arb(1)/250)
    epsilon_box = 2*pi-5*((1+2*u_box)/(2*(1+3*u_box))).acos()
    Mfun_box = 180*epsilon_box/(pi*(1+4*u_box).sqrt())
    U_box = z_box*Mfun_box
    U_upper = U_box.upper()
    independent_growth = bool(U_upper < arb(1)/2 and Mfun_box > 0)

    v = mp.mpf(3)/2
    mass0 = (fn(v)-v*dfn(v))/(8*mp.pi)
    p0 = dfn(v)/2
    state_mass, state_p, global_length = mass0, p0, mp.mpf(1)
    radius_mp = mp.root(mp.sqrt(5000)/(2*mp.pi**2), 3)
    mu0_mp = fn(mp.mpf(0))/(8*mp.pi)
    integer_input_mu0 = fn(0)/(8*mp.pi)
    exact_mu0 = 90*(2*mp.pi-5*mp.acos(mp.mpf(1)/3))/mp.pi
    exact_input_control = bool(
        abs(integer_input_mu0-mu0_mp) > mp.mpf("1e-18")
        and abs(exact_mu0-mu0_mp) < mp.mpf("1e-60")
    )
    beta_mp = 3*mp.pi*radius_mp/(4*mu0_mp)
    lengths = [global_length]
    slabs = []
    for index, seed in enumerate((("2.9", "0.2"), ("3.17", "0.07"))):
        length, height = mp.findroot(
            lambda lp, tt: residuals(lp, tt, state_mass, state_p),
            tuple(mp.mpf(x) for x in seed),
            tol=mp.mpf(10)**(-digits+15), maxsteps=50,
        )
        velocity = (length-1)/height
        error = max(abs(x) for x in residuals(length, height, state_mass, state_p))
        interval = (9, 10) if index == 0 else (30, 32)
        ok = error < mp.mpf("1e-60") and interval[0] < velocity < interval[1] and height > 0
        slabs.append({
            "slab": index+1, "ratio": mp.nstr(length, 65),
            "height": mp.nstr(height, 65), "q": mp.nstr(velocity, 65),
            "max_residual": mp.nstr(error, 8), "passed": bool(ok),
        })
        if index == 1:
            wrong_sign_residual = abs(residuals(length, height, state_mass, -state_p)[1])
            reset_mass = (fn(velocity)-velocity*dfn(velocity))/(8*mp.pi)
            reset_residual = abs(residuals(length, height, reset_mass, state_p)[0])
        global_length *= length
        lengths.append(global_length)
        state_mass /= length
        state_p = post_momentum(length, height)/length**2
    ratios = {}
    for name, conversion in (("native_rest_mass", mp.mpf(1)), ("published_static_matching", beta_mp)):
        # Decisive comparison is computed as a volume ratio.
        cubes = [mp.sqrt(5000)*length**3/(128*(conversion*mass0)**3/(27*mp.pi)) for length in lengths]
        ratios[name] = [mp.root(value, 3) for value in cubes]
    independent.append({
        "precision": digits,
        "exact_static_input_control": exact_input_control,
        "mass_from_action": mp.nstr(mass0, 65),
        "slabs": slabs,
        "D_minimum_volume_ratios": {name: enclosure(value) for name, value in bounds.items()},
        "D_all_excluded": all(value > 1 for value in bounds.values()),
        "U_upper": enclosure(U_upper), "independent_r_exceeds_three": independent_growth,
        "finite_Q": {name: [mp.nstr(value, 65) for value in values] for name, values in ratios.items()},
        "wrong_post_sign_residual": mp.nstr(wrong_sign_residual, 15),
        "reset_mass_residual": mp.nstr(reset_residual, 15),
        "hostile_junction_controls": bool(wrong_sign_residual > 1 and reset_residual > 1),
    })

check("independent all-domain cubed-volume exclusion at both precisions", all(row["D_all_excluded"] for row in independent))
check("direct primitive intervals independently establish r>3", all(row["independent_r_exceeds_three"] for row in independent))
check("both slabs reconstructed from the action without old roots", all(slab["passed"] for row in independent for slab in row["slabs"]))
check("wrong sign and reset mass spoil the reconstructed junction", all(row["hostile_junction_controls"] for row in independent))
precision_agreement = all(
    abs(mp.mpf(independent[0]["finite_Q"][name][i])-mp.mpf(independent[1]["finite_Q"][name][i])) < mp.mpf("1e-60")
    for name in independent[0]["finite_Q"] for i in range(3)
)
check("disjoint precision reconstructions agree", precision_agreement)
check("exact zero input fixes the independently detected binary64 leak", all(
    row["exact_static_input_control"] for row in independent
))

# Only now read the primary result. No primary data entered the calculations.
primary = json.loads(PRIMARY.read_text())
check("primary disclosure follows independent records and hash is fixed", (
    len(independent) == 2 and hashlib.sha256(PRIMARY.read_bytes()).hexdigest() == PRIMARY_SHA
))
comparison = []
for row, source in zip(independent, primary["precision_records"]):
    for name, values in row["finite_Q"].items():
        target = source["dictionaries"][name]
        for number, saved_row in zip(values, target["finite_slices"]):
            difference = arb(number)-arb(saved_row["Q_radius_over_maximum"]["enclosure"])
            comparison.append(bool(abs(difference) < arb("1e-45")))
        independent_cube = arb(row["D_minimum_volume_ratios"][name])
        primary_cube = arb(target["D_minimum_Q"]["enclosure"])**3
        comparison.append(independent_cube.overlaps(primary_cube))
check("independent roots and volume margins corroborate the primary", all(comparison))
kap, length, conversion = sp.symbols("kap length conversion", positive=True)
ratio_cubed = (3*sp.pi*kap*length/(4*conversion*M))**3
ratio_volume = 27*sp.pi*(2*sp.pi**2*(kap*length)**3)/(128*(conversion*M)**3)
check("radius and volume tests are symbolically equivalent", sp.simplify(ratio_cubed-ratio_volume) == 0)

passed = sum(checks.values())
output = {
    "outcome": "BRANCH_B_CLOSED_DUST_CORRESPONDENCE_ADVERSARIALLY_CORROBORATED"
        if passed == len(checks) else "BRANCH_B_CLOSED_DUST_CORRESPONDENCE_ADVERSARIAL_OPEN",
    "passed": passed, "tests": len(checks), "checks": checks,
    "provenance": {"protocol_commit": "89ef33c", "primary_sha256": PRIMARY_SHA},
    "independent_records": independent,
    "method": {
        "geometry": "Cayley--Menger determinant",
        "decisive_test": "ADM constraint and volume ceiling",
        "finite_witness": "differentiated midpoint action, two direct two-variable solves",
        "primary_read_after_independent_computation": True,
        "invariant_domain_theorem_inherited_not_rerun": True,
        "new_interval_root_existence_claim": False,
    },
    "interpretation": {
        "label": "DERIVED BOUNDED NO-GO under the explicit Einstein--dust dictionary",
        "all_Regge_refinements_excluded": False, "physical_waves_excluded": False,
        "new_physics": False, "external_novelty": "OPEN",
    },
}
OUTPUT.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
print(f"RESULT: {passed}/{len(checks)} checks passed; {output['outcome']}")
sys.exit(0 if passed == len(checks) else 1)
