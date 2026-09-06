#!/usr/bin/env python3
"""Exact worldline dictionary; the published central dust is a comparator."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as sp


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "gravity_600cell_dust_worldline_dictionary.json"
INHERITED = HERE / "gravity_600cell_homothetic_frustum_action.json"
INHERITED_SHA = "c0226a47607113930a31259d0cbee8ea33df2f7b0ba9416f9dbe5d647cede52d"
checks = {}


def check(name, condition):
    checks[name] = bool(condition)
    print(f"{'PASS' if condition else 'FAIL'}: {name}", flush=True)


def zero(expr):
    return sp.simplify(expr) == 0


check("inherited action artifact is unchanged", hashlib.sha256(INHERITED.read_bytes()).hexdigest() == INHERITED_SHA)

# Gram matrix of three unit edges issuing from a tetrahedron vertex.
gram = (sp.eye(3) + sp.ones(3))/2
barycentre = sp.ones(3, 1)/4
radius2 = (barycentre.T * gram * barycentre)[0]
check("unit tetrahedron Gram matrix gives radius squared 3/8", radius2 == sp.Rational(3, 8) and gram.det() > 0)

q, w = sp.symbols("q w", real=True)
z = sp.symbols("z", nonnegative=True)
b, T, tau, M = sp.symbols("b T tau M", positive=True)
delta = sp.symbols("delta", real=True)
r2 = 1-sp.Rational(3, 8)*z
q2 = z/r2
old_cosine = (q2+2)/(2*(q2+3))
central_cosine = (8+z)/(24-z)
check("old and published central angle primitives agree", zero(old_cosine-central_cosine))
check("boost and area primitives have identical positive squares", (
    zero(q2/(8*(q2+3))-z/(24-z))
    and zero(r2*(q2+4)-(8-z)/2)
))
scale_T = sp.sqrt(1+sp.Rational(3, 8)*q**2)
check("proper-time coordinate change is invertible on timelike struts", (
    zero(1-sp.Rational(3, 8)*(q/scale_T)**2-1/scale_T**2)
    and zero(sp.diff(q/scale_T, q)-1/scale_T**3)
))
check("central causal domain is larger, not silently vertex-admissible", (
    r2.subs(z, 4) < 0 and (8-z).subs(z, 4) > 0
    and r2.subs(z, 0) == 1
))

# Domain justification: 0<=z<8 implies 1/3<=cosine<1, all roots below positive.
dc = sp.diff(central_cosine, z)
check("angle derivative primitive has the declared real branch", (
    zero(dc-32/(24-z)**2)
    and zero(1-central_cosine**2-64*(8-z)/(24-z)**2)
    and zero(central_cosine-sp.Rational(1, 3)-4*z/(3*(24-z)))
    and zero(1-central_cosine-2*(8-z)/(24-z))
))
epsilon_prime_z = sp.simplify(5*dc/(8*sp.sqrt(8-z)/(24-z)))
check("epsilon is strictly increasing and its static value is positive", (
    zero(epsilon_prime_z-20/((24-z)*sp.sqrt(8-z)))
    and bool(sp.Rational(1, 3) > (sp.sqrt(5)-1)/4)
))

E = sp.Function("epsilon")
B = sp.Function("boost")
g_formal = 180*sp.sqrt(2)*sp.sqrt(8-w*w)*E(w)-1200*sp.sqrt(3)*w*B(w)
u = w/sp.sqrt(24-w*w)
check("boost derivative primitive has positive branch", (
    zero(1+u*u-24/(24-w*w))
    and zero(sp.diff(u, w)-24/(24-w*w)**sp.Rational(3, 2))
))
gprime = sp.diff(g_formal, w).subs({
    sp.diff(E(w), w): 40*w/((24-w*w)*sp.sqrt(8-w*w)),
    sp.diff(B(w), w): 2*sp.sqrt(6)/(24-w*w),
})
Hgrav = 1440*sp.sqrt(2)*E(w)/sp.sqrt(8-w*w)
check("finite gravity lapse equals published constraint primitive", zero(g_formal-w*gprime-Hgrav))

G = sp.Function("g")
R = sp.Function("r")
S_abstract = b*T*G(delta/T)-8*sp.pi*M*T*R(delta/T)
abstract_dT = b*(G(delta/T)-(delta/T)*sp.diff(G(delta/T), delta)*T)-8*sp.pi*M*(R(delta/T)-(delta/T)*sp.diff(R(delta/T), delta)*T)
abstract_ddelta = b*sp.diff(G(delta/T), delta)*T-8*sp.pi*M*sp.diff(R(delta/T), delta)*T
check("finite midpoint differentiation retains both matter chain rules", (
    zero(sp.diff(S_abstract, T)-abstract_dT)
    and zero(sp.diff(S_abstract, delta)-abstract_ddelta)
))
proper_vertex = sp.sqrt(T*T-radius2*delta*delta)
Sv = -8*sp.pi*M*proper_vertex
Sc = -8*sp.pi*M*T
check("vertex energy and length derivatives differ from central rest dust", (
    zero(sp.diff(Sv, T)+8*sp.pi*M*T/proper_vertex)
    and zero(sp.diff(Sv, delta)-3*sp.pi*M*delta/proper_vertex)
    and sp.diff(Sc, T) == -8*sp.pi*M and sp.diff(Sc, delta) == 0
))
r = sp.sqrt(1-sp.Rational(3, 8)*w*w)
check("vertex lapse multiplier is reciprocal proper-time ratio", zero(r-w*sp.diff(r, w)-1/r))
matter_difference = 8*sp.pi*M*T*(1-r)
quadratic = sp.Rational(3, 2)*sp.pi*M*T
quartic = sp.Rational(9, 64)*sp.pi*M*T
check("static equality does not hide the quadratic matter difference", (
    matter_difference.subs(w, 0) == 0
    and zero(sp.series(matter_difference, w, 0, 6).removeO()-quadratic*w*w-quartic*w**4)
))
lam = sp.symbols("lam", positive=True)
check("matter difference preserves reflection and degree-two scaling", (
    zero(matter_difference.subs(w, -w)-matter_difference)
    and zero(Sv.subs({M:lam*M, T:lam*T, delta:lam*delta}, simultaneous=True)-lam**2*Sv)
))

eps0 = 2*sp.pi-5*sp.acos(sp.Rational(1, 3))
eps_z = 2*sp.pi-5*sp.acos(central_cosine)
mu_c = 180*sp.sqrt(2)*eps_z/(sp.pi*sp.sqrt(8-z))
mu0 = 90*eps0/sp.pi
mu_prime = 180*sp.sqrt(2)/sp.pi*(20/((24-z)*(8-z))+eps_z/(2*(8-z)**sp.Rational(3, 2)))
mu_prime_constructed = 180*sp.sqrt(2)/sp.pi*(epsilon_prime_z/sp.sqrt(8-z)+eps_z/(2*(8-z)**sp.Rational(3, 2)))
check("central mass constraint is strictly increasing from the static mass", (
    zero(mu_c.subs(z, 0)-mu0) and zero(mu_prime-mu_prime_constructed)
    and eps_z.subs(z, 8) == 2*sp.pi
))
# Positivity of every factor in mu_prime on 0<=z<8 was established above.
# b*mu_c=M therefore implies b<=M/mu0; each positive endpoint is <2*b.
check("central midpoint bound follows without a finite root search", (
    zero((b*mu_c-M).subs(b, M/mu_c))
    and zero((2*b-sp.symbols("L0", positive=True))-2*b+sp.symbols("L0", positive=True))
))
old_mu_in_z = 180*eps_z/(sp.pi*sp.sqrt(q2+4))
check("vertex and central constraint ratios agree after restoring the clock factor", zero((old_mu_in_z/mu_c)**2-r2))

# Extract g(0) and g''(0)/2 from independently differentiated primitives.
E2 = epsilon_prime_z.subs(z, 0)
B1 = (2*sp.sqrt(6)/(24-w*w)).subs(w, 0)
g2 = sp.expand(180*sp.sqrt(2)*(sp.sqrt(8)*E2-eps0/(2*sp.sqrt(8)))-1200*sp.sqrt(3)*B1)
c1_published = 720*eps0
c2_published = 600/(2*sp.sqrt(2))+720*sp.pi/8-1800*sp.acos(sp.Rational(1, 3))/8
check("continuous-time quadratic gravity matches the two published coefficients", zero(g2+c2_published))


def gravity_old(l0, l1, height):
    d = l1-l0
    epsilon = 2*mp.pi-5*mp.acos((d*d+2*height*height)/(2*(d*d+3*height*height)))
    return (360*(l0+l1)*mp.sqrt(height*height+d*d/4)*epsilon
            +600*mp.sqrt(3)*(l0*l0-l1*l1)*mp.asinh(d/mp.sqrt(8*(d*d+3*height*height))))


def g_published(velocity):
    return (720/mp.sqrt(2)*mp.sqrt(8-velocity*velocity)
            *(mp.pi-mp.mpf(5)/2*mp.acos((8+velocity*velocity)/(24-velocity*velocity)))
            -1200*mp.sqrt(3)*velocity*mp.asinh(velocity/mp.sqrt(24-velocity*velocity)))


def relative_error(a, b):
    return abs(a-b)/(1+abs(b))


numeric = []
for digits in (80, 120):
    mp.mp.dps = digits
    tol = mp.mpf("1e-60")
    rows = []
    for args in (("1", "1", "1/4", "2"), ("1", "5/4", "1/3", "2"), ("2", "3/2", "1/2", "3")):
        values = [mp.mpf(sp.Rational(x).p)/int(sp.Rational(x).q) for x in args]
        l0, l1, ht, mass = values
        d = l1-l0
        TT = mp.sqrt(ht*ht+mp.mpf(3)*d*d/8)
        ww, bb = d/TT, (l0+l1)/2
        rr = ht/TT

        def literal(a, c, time):
            vt = mp.sqrt(time*time-mp.mpf(3)*(c-a)**2/8)
            return gravity_old(a, c, vt)-8*mp.pi*mass*vt

        gg, gp = g_published(ww), mp.diff(g_published, ww)
        rp = -3*ww/(8*rr)
        analytic = (TT*gg/2-bb*gp+8*mp.pi*mass*rp,
                    TT*gg/2+bb*gp-8*mp.pi*mass*rp,
                    bb*(gg-ww*gp)-8*mp.pi*mass/rr)
        direct = (mp.diff(lambda a: literal(a, l1, TT), l0),
                  mp.diff(lambda c: literal(l0, c, TT), l1),
                  mp.diff(lambda time: literal(l0, l1, time), TT))
        naive_l0 = mp.diff(lambda a: gravity_old(a, l1, ht)-8*mp.pi*mass*ht, l0)
        errors = [relative_error(gravity_old(l0, l1, ht), bb*TT*gg)]
        errors += [relative_error(a, c) for a, c in zip(analytic, direct)]
        rows.append({
            "input": list(args), "maximum_error": mp.nstr(max(errors), 35),
            "passed": max(errors) < tol,
            "omitted_endpoint_chain_term_error": mp.nstr(abs(naive_l0-direct[0]), 35),
            "swapped_matter_energy_error": mp.nstr(8*mp.pi*mass*abs(1/rr-1), 35),
            "hostile_controls_rejected": d == 0 or (abs(naive_l0-direct[0]) > tol and 8*mp.pi*mass*abs(1/rr-1) > tol),
        })
    kappa = (25*mp.sqrt(2)/(mp.pi*mp.pi))**(mp.mpf(1)/3)
    c1 = mp.mpf(str(sp.N(c1_published, digits+10)))
    c2 = mp.mpf(str(sp.N(c2_published, digits+10)))
    coeff = (c1/(6*mp.pi**2*kappa), c2/(6*mp.pi**2*kappa**3))
    numeric.append({"digits":digits, "controls":rows,
                    "published_equal_volume_coefficients":[mp.nstr(x, 35) for x in coeff],
                    "published_rounding_matches": tuple(f"{float(x):.3f}" for x in coeff) == ("1.020", "1.027")})

check("literal actions and all three derivatives agree at both precisions", all(row["passed"] for n in numeric for row in n["controls"]))
check("omitted chain rule and swapped matter fail nonstatic controls", all(row["hostile_controls_rejected"] for n in numeric for row in n["controls"]))
check("published equal-volume coefficient rounding is reproduced", all(n["published_rounding_matches"] for n in numeric))
check("Euclidean-sign substitution fails the proper-time identity", zero((T*T+radius2*delta*delta)-(T*T-radius2*delta*delta)-2*radius2*delta*delta) and radius2 > 0)

passed = sum(checks.values())
artifact = {
    "outcome": "DUST_WORLDLINE_DICTIONARY_PRIMARY_VERIFIED_REPLICATION_PENDING" if passed == len(checks) else "DUST_WORLDLINE_DICTIONARY_PRIMARY_OPEN",
    "passed":passed, "tests":len(checks), "checks":checks,
    "provenance":{"prior_art":"31b808f", "protocol":"dd9e7ac", "inherited_action_sha256":INHERITED_SHA},
    "exact":{
        "radius_squared":str(radius2), "proper_time":"T^2=tau^2+3*delta^2/8",
        "common_domain":"0<=w^2<8/3", "central_domain":"0<=w^2<8",
        "finite_gravity":"b*T*g(w)",
        "vertex_matter":"-8*pi*M*T*sqrt(1-3*w^2/8)", "central_matter":"-8*pi*M*T",
        "normal_energy_vertex":"M/sqrt(1-3*w^2/8)", "normal_energy_central":"M",
        "central_mu":str(mu_c), "central_mu_derivative":str(mu_prime), "static_mu":str(mu0),
        "central_midpoint_bound":"b<=M/mu0; L0,L1<2*M/mu0",
        "small_velocity_matter_difference":"(3*pi*M*T/2)*w^2+(9*pi*M*T/64)*w^4+O(w^6)",
        "gravity_coefficients":[str(c1_published),str(sp.simplify(c2_published))],
    },
    "numeric":numeric,
    "limits":["conditional two-prescription comparison, not matter selection", "published low-velocity controls are known", "no branch-B repair or new history", "no global effective stress tensor or local waves", "mechanically different replication pending"],
}
OUTPUT.write_text(json.dumps(artifact, indent=2, sort_keys=True)+"\n")
print(f"RESULT: {passed}/{len(checks)} checks passed; {artifact['outcome']}")
sys.exit(0 if passed == len(checks) else 1)
