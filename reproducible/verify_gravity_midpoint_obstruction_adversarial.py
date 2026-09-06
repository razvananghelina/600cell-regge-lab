#!/usr/bin/env python3
"""Unexpanded-action and tangent-remainder audit; no primary jet reuse."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as s


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "gravity_midpoint_obstruction_adversarial.json"
PRIMARY = HERE / "gravity_midpoint_obstruction.json"
PRIMARY_SHA = "c335b8930e88ceb78f87cfb01c8ba868ba4ec37edfb9ace48d119cd8a82de7d2"
ACTION_SHA = "c0226a47607113930a31259d0cbee8ea33df2f7b0ba9416f9dbe5d647cede52d"
REPORT = {"protocol_commit":"45d90e2", "checks":{}, "numeric":[],
          "primary_read_after_independent_work":False,
          "physical_tick_or_waves_derived":False, "refinement_computed":False}


def check(name, ok):
    REPORT["checks"][name] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}", flush=True)


def zero(expr):
    return s.simplify(s.expand(expr)) == 0


def eps(q):
    return 2*mp.pi-5*mp.acos((q*q+2)/(2*(q*q+3)))


def mass(q):
    return 180*eps(q)/(mp.pi*mp.sqrt(q*q+4))


def momentum(q):
    return 180*q*eps(q)/mp.sqrt(q*q+4)-600*mp.sqrt(3)*mp.asinh(
        q/mp.sqrt(8*(q*q+3)))


def action(l0, l1, h, M):
    # The frozen original endpoint action, not its F(q) reduction.
    delta = l1-l0
    square = h*h
    angle = 2*mp.pi-5*mp.acos((delta*delta+2*square)/(2*(delta*delta+3*square)))
    boost = mp.asinh(delta/mp.sqrt(8*(delta*delta+3*square)))
    return (360*(l0+l1)*mp.sqrt(square+delta*delta/4)*angle
            +600*mp.sqrt(3)*(l0*l0-l1*l1)*boost-8*mp.pi*M*h)


def main():
    raw = (HERE / "gravity_600cell_homothetic_frustum_action.json").read_bytes()
    check("the unexpanded endpoint-action provenance is unchanged",
          hashlib.sha256(raw).hexdigest() == ACTION_SHA)
    if not all(REPORT["checks"].values()):
        return

    l0, l1, h = s.symbols("l0 l1 h", positive=True)
    q, v, m = s.symbols("q v m", real=True)
    F = s.Function("F")
    S = h*(l0+l1)/2*F((l1-l0)/h)-m*h
    path = {l0:1, l1:1+h*q}
    directC = s.diff(S, h).subs(path, simultaneous=True).doit()
    directP = (-s.diff(S, l0)/2).subs(path, simultaneous=True).doit()
    E = F(q)-q*s.diff(F(q), q)
    fpv = s.diff(F(v), v)
    source = F(v)-v*fpv
    C = (1+h*q/2)*E-source
    P = (s.diff(F(q), q)-fpv)/2-h*E/4
    check("duration derivative before substitution gives the entire constraint",
          zero(directC.subs(m, source)-C))
    check("endpoint derivative before substitution gives the entire pre-momentum",
          zero(directP-fpv/2-P))

    T = F(q)-F(v)-fpv*(q-v)
    check("exact residual combination is the tangent remainder at every height",
          zero(C+2*q*P-T))
    h_from_P = 2*(s.diff(F(q), q)-fpv)/E
    check("eliminating duration independently gives the same tangent remainder",
          zero(P.subs(h, h_from_P)) and zero(C.subs(h, h_from_P)-T))
    check("the local tangent zero q=v forces zero duration for nonzero source",
          zero(P.subs(q, v).doit()+h*source/4))

    t = s.symbols("t", real=True)
    remainder = s.Integral((q-t)*s.diff(F(t), t, 2), (t,v,q))
    check("the integral remainder has the same derivative and initial value",
          zero(s.diff(remainder, q).doit()-s.diff(T, q))
          and zero(remainder.subs(q, v).doit()) and zero(T.subs(q, v)))
    A, B = s.symbols("A B", positive=True)
    Fquad = A-B*q*q
    Tquad = Fquad-Fquad.subs(q, v)-s.diff(Fquad, q).subs(q, v)*(q-v)
    check("the quadratic nongeometric control has only its double tangent zero",
          zero(Tquad+B*(q-v)**2))
    # Another mechanism: polynomial elimination from independent endpoints.
    Squadratic = h*(l0+l1)/2*(1-((l1-l0)/h)**2)-2*h
    Cquad = s.cancel(s.diff(Squadratic, h).subs(path, simultaneous=True))
    Pquad = s.cancel((-s.diff(Squadratic, l0)/2+1).subs(path, simultaneous=True))
    resultant = s.factor(s.resultant(Cquad, Pquad, h))
    ratio = s.cancel(resultant/((q-1)**2*(q*q+1)))
    check("polynomial resultant excludes every nonzero-duration quadratic root",
          not ratio.free_symbols and ratio != 0 and zero(Pquad.subs(q,1)+h/2))
    REPORT["exact_tangent_remainder"] = s.sstr(T)
    REPORT["quadratic_resultant"] = s.sstr(resultant)
    REPORT["local_proof"] = (
        "For C2 F with F''(v) nonzero, continuity fixes the sign of F'' "
        "on a neighbourhood. The integral remainder is nonzero at every "
        "q!=v there. At q=v the momentum equation is -h*E(v)/4=0. "
        "For E(v)!=0 no positive-height local continuation exists."
    )

    Sf = (l1-l0)**2/(2*h)+m*h
    freepath = {l1:l0+v*h, m:v*v/2}
    check("the exact free principal function retains variable-duration dynamics",
          zero(s.diff(Sf,h).subs(freepath))
          and zero((-s.diff(Sf,l0)-v).subs(freepath)))
    check("a wrong free energy sign is an actual failing control",
          zero(s.diff(Sf-2*m*h,h).subs(freepath)+v*v))

    # No primary JSON has been read. Roots below are of the direct lapse
    # equation, with the original mass fixed separately at each initial v.
    summaries = {}
    for dps in (80,120):
        mp.mp.dps = dps
        allowance = mp.mpf("1e-55" if dps == 80 else "1e-90")
        for num, den in ((-7,5),(2,3),(3,1)):
            vel = mp.mpf(num)/den
            M = mass(vel)
            source_m = 8*mp.pi*M
            p0 = momentum(vel)
            Fsecond = 2*mp.diff(momentum, vel)
            predicted = source_m**2/(16*vel*Fsecond)
            items = []
            derivative_ok = root_ok = wrongsign_ok = True
            for denominator in (1000,2000,4000,8000):
                time = mp.mpf(1)/denominator

                def lapse_at(qvalue):
                    upper = 1+time*qvalue
                    return mp.diff(lambda duration: action(mp.mpf(1),upper,duration,M),time)

                qroot = mp.findroot(lapse_at, vel,
                                   tol=mp.power(10,-dps+15), maxsteps=50)
                upper = 1+time*qroot
                pp = -mp.diff(lambda lower: action(lower,upper,time,M),mp.mpf(1))/2
                defect = (pp-p0)/(time*time)
                error = abs(defect/predicted-1)
                direct_residual = abs(lapse_at(qroot))/max(1,abs(source_m))
                root_ok &= (abs(qroot-vel)<mp.mpf("0.1") and upper>0
                            and direct_residual<allowance)

                fixed_upper = 1+time*vel
                direct_pre = -mp.diff(lambda lower: action(lower,fixed_upper,time,M),mp.mpf(1))/2
                c_at_v = lapse_at(vel)
                derivative_ok &= (
                    abs(c_at_v-time*vel*source_m/2)/max(1,abs(source_m))<allowance
                    and abs(direct_pre-(p0-time*source_m/4))/max(1,abs(p0))<allowance
                )
                wrongsign_ok &= abs(-direct_pre-(p0-time*source_m/4))>mp.mpf("0.1")
                items.append({"denominator":denominator,"q":qroot,
                              "coefficient":defect,"relative_error":error,
                              "lapse_residual":direct_residual})
            ratios = [items[j]["relative_error"]/items[j+1]["relative_error"] for j in range(3)]
            label = f"v={num}/{den} at {dps} digits"
            check(f"{label}: direct derivatives obey both endpoint conventions", derivative_ok)
            check(f"{label}: lapse-only roots stay local and satisfy the original equation", root_ok)
            check(f"{label}: the frozen momentum-defect coefficient converges without fitting",
                  all(mp.mpf("1.8")<=r<=mp.mpf("2.2") for r in ratios)
                  and items[-1]["relative_error"]<mp.mpf("0.01"))
            check(f"{label}: reversed pre-momentum is rejected", wrongsign_ok)
            summaries[(dps,num,den)] = items
            REPORT["numeric"].append({
                "dps":dps, "velocity":f"{num}/{den}",
                "predicted_coefficient":mp.nstr(predicted,60),
                "error_ratios":[mp.nstr(r,30) for r in ratios],
                "items":[{k:val if isinstance(val,int) else mp.nstr(val,60)
                          for k,val in item.items()} for item in items],
            })
    for num,den in ((-7,5),(2,3),(3,1)):
        lo,hi = summaries[(80,num,den)],summaries[(120,num,den)]
        check(f"v={num}/{den}: cross-precision roots and momenta agree",
              all(abs(a[key]-b[key])/max(1,abs(b[key]))<mp.mpf("1e-50")
                  for a,b in zip(lo,hi) for key in ("q","coefficient")))

    # Comparison is deliberately last; nothing above was read from primary.
    data = PRIMARY.read_bytes()
    blob = json.loads(data)
    REPORT["primary_read_after_independent_work"] = True
    REPORT["primary_sha256"] = hashlib.sha256(data).hexdigest()
    check("the delayed primary comparison has frozen provenance",
          REPORT["primary_sha256"] == PRIMARY_SHA and blob["passed"]==blob["total"]==23)
    check("the independent mechanism is consistent with the primary normalized identity",
          s.sympify(blob["exact"]["normalized_cross_resultant"]) == s.Rational(1,16))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        REPORT["exception"] = f"{type(exc).__name__}: {exc}"
        check("execution completed without an exception",False)
    REPORT["passed"] = sum(REPORT["checks"].values())
    REPORT["total"] = len(REPORT["checks"])
    ok = bool(REPORT["checks"]) and all(REPORT["checks"].values())
    REPORT["outcome"] = "MIDPOINT_OBSTRUCTION_TANGENT_CORROBORATED" if ok else "OPEN"
    OUTPUT.write_text(json.dumps(REPORT,indent=2,sort_keys=True)+"\n")
    print(f"{REPORT['passed']}/{REPORT['total']} {REPORT['outcome']}",flush=True)
    sys.exit(0 if ok else 1)
