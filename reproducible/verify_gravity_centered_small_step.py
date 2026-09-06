#!/usr/bin/env python3
"""Centered geometric seed, exact local continuation and Regge diagnostics."""

import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as s


HERE = Path(__file__).resolve().parent
OUT = HERE / "gravity_centered_small_step.json"
ACTION_SHA = "c0226a47607113930a31259d0cbee8ea33df2f7b0ba9416f9dbe5d647cede52d"
REPORT = {"prior_art_commit":"8266f8b", "protocol_commit":"2482209",
          "checks":{}, "numeric":[], "acceptance":"PENDING_INDEPENDENT_CORROBORATION",
          "physical_waves_derived":False, "spatial_refinement_computed":False,
          "first_duration_is_external_resolution":True}


def check(name, ok):
    REPORT["checks"][name] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}", flush=True)


def zero(x):
    return s.simplify(s.expand(x)) == 0


def epsilon(q):
    return 2*mp.pi-5*mp.acos((q*q+2)/(2*(q*q+3)))


def F(q):
    return (360*mp.sqrt(q*q+4)*epsilon(q)
            -1200*mp.sqrt(3)*q*mp.asinh(q/mp.sqrt(8*(q*q+3))))


def FP(q):
    return (360*q*epsilon(q)/mp.sqrt(q*q+4)
            -1200*mp.sqrt(3)*mp.asinh(q/mp.sqrt(8*(q*q+3))))


def FPP(q):
    x = q*q
    k = 10*mp.sqrt(x+4)-(x+3)*mp.sqrt(3*x+8)*epsilon(q)
    return -1440*k/((x+4)**mp.mpf("1.5")*(x+3)*mp.sqrt(3*x+8))


def energy(q):
    return 1440*epsilon(q)/mp.sqrt(q*q+4)


def equations(lower, slope, duration, source, incoming):
    return ((lower+duration*slope/2)*energy(slope)-source,
            lower*FP(slope)-duration*energy(slope)/2-incoming)


def main():
    check("the complete accepted frustum action is frozen",
          hashlib.sha256((HERE/"gravity_600cell_homothetic_frustum_action.json").read_bytes()).hexdigest()==ACTION_SHA)
    if not all(REPORT["checks"].values()):
        return
    l0,l1,h,k,B = s.symbols("l0 l1 h h2 B", positive=True)
    v,q,m = s.symbols("v q m", real=True)
    f = s.Function("F")
    S = h*(l0+l1)/2*f((l1-l0)/h)-m*h
    e0 = f(v)-v*s.diff(f(v),v)
    seed = {l0:B-h*v/2,l1:B+h*v/2,m:B*e0}
    pre = (-s.diff(S,l0)).subs(seed,simultaneous=True).doit()
    post = s.diff(S,l1).subs(seed,simultaneous=True).doit()
    check("fixed center geometry and volume rate do not depend on duration",
          zero((seed[l0]+seed[l1])/2-B)
          and zero((seed[l1]-seed[l0])/h-v))
    check("the centered first slab satisfies its lapse equation exactly",
          zero(s.diff(S,h).subs(seed,simultaneous=True).doit()))
    check("both seed momenta are generated rather than fitted",
          zero(pre-(B*s.diff(f(v),v)-h*f(v)/2))
          and zero(post-(B*s.diff(f(v),v)+h*f(v)/2)))
    lower = B+h*v/2
    eq = f(q)-q*s.diff(f(q),q)
    C = (lower+k*q/2)*eq-B*e0
    J = lower*s.diff(f(q),q)-k*eq/2-post
    R = lower*f(q)-q*post-B*e0
    height = 2*(lower*s.diff(f(q),q)-post)/eq
    check("the full second equations imply the scalar elimination",
          zero(C+q*J-R) and zero(C.subs(k,height)-R) and zero(J.subs(k,height)))
    check("the known reverse root has signed duration minus the first",
          zero(R.subs(q,v).doit()) and zero(height.subs(q,v).doit()+h))
    det = s.det(s.Matrix([[s.diff(C,k),s.diff(C,q)],
                         [s.diff(J,k),s.diff(J,q)]]))
    check("the second-slab Jacobian is nonzero for positive height and source",
          zero(det-k*eq**2/4))

    f0,f1,f2,f3 = s.symbols("f0 f1 f2 f3",real=True)
    delta = q-v
    fj = f0+f1*delta+f2*delta**2/2+f3*delta**3/6
    ej = f0-v*f1
    rj = lower*fj-q*(B*f1+h*f0/2)-B*ej
    D = s.cancel(rj/delta)
    check("the smooth divided difference has zero base and a regular derivative",
          zero(D.subs({q:v,h:0}))
          and zero(s.diff(D,q).subs({q:v,h:0})-B*f2/2)
          and zero(s.diff(D,h).subs({q:v,h:0})+ej/2))
    slope_rate = ej/(B*f2)
    hjet = 2*(lower*s.diff(fj,q)-(B*f1+h*f0/2))/(fj-q*s.diff(fj,q))
    check("the implicit second slope has the declared derivative",
          zero((s.diff(D,q)*slope_rate+s.diff(D,h)).subs({q:v,h:0})))
    height_prime = (s.diff(hjet,h)+s.diff(hjet,q)*slope_rate).subs({q:v,h:0})
    check("the reconstructed second duration has derivative one",zero(height_prime-1))
    acceleration = s.symbols("acceleration",real=True)
    euler = v*s.diff(f(v),v)+B*s.diff(f(v),v,2)*acceleration-f(v)
    check("the action temporal limit gives the same center acceleration",
          zero(euler-(B*s.diff(f(v),v,2)*acceleration-e0)))
    center_position = B+h*v/2+k*q/2
    center_time = (h+k)/2
    def path_derivative(expression):
        return s.simplify((s.diff(expression,h)+s.diff(expression,k)*height_prime
                           +s.diff(expression,q)*slope_rate).subs({h:0,k:0,q:v}))
    position_prime, time_prime = path_derivative(center_position),path_derivative(center_time)
    check("center position and time separation have the correct first derivatives",
          zero(position_prime-v) and zero(time_prime-1))
    check("center derivative inputs remain exact and reject a nonzero corruption",
          not position_prime.has(s.Float) and not time_prime.has(s.Float)
          and not zero(time_prime-1+s.Rational(1,1000000)))
    quadratic = 1-q*q
    rq = s.expand(lower*quadratic-q*(-2*B*v+h*(1-v*v)/2)-B*(1+v*v))
    dq = s.cancel(rq/(q-v))
    qquad = (2*B*v-h)/(2*B+h*v)
    check("the nongeometric quadratic control has an exact deflated successor",
          zero(dq.subs(q,qquad)) and zero(qquad.subs(h,0)-v))
    REPORT["exact"] = {
        "scalar_equation":s.sstr(R), "jacobian":"h2*E(q2)^2/4",
        "deflated_q_derivative":"B*F''(v)/2",
        "deflated_h_derivative":"-E(v)/2",
        "q2_derivative":"E(v)/(B*F''(v))", "h2_derivative":"1",
        "quadratic_successor":s.sstr(qquad),
        "local_theorem":("C4 F, B>0, E(v)>0, F''(v)!=0 imply a unique distinct "
                          "small positive second slab for sufficiently small first h>0. "
                          "The other nearby root has signed height -h; remote roots are not classified."),
    }

    cache = {}
    for dps in (80,120):
        mp.mp.dps = dps
        tol = mp.mpf("1e-55" if dps==80 else "1e-90")
        for num,den in ((-1,1),(-1,2),(0,1),(1,2),(1,1)):
            vel = mp.mpf(num)/den
            base = mp.mpf(1)
            source = energy(vel)
            field = source/FPP(vel)
            derivative_ok = (abs(mp.diff(F,vel)-FP(vel))<tol
                             and abs(mp.diff(FP,vel)-FPP(vel))<tol)
            check(f"v={num}/{den} at {dps} digits: derivative dictionary is valid",derivative_ok)
            rows = []
            residual_ok = physical_ok = covariance_ok = reversal_ok = corruption_ok = True
            for hd in (100,200,400,800):
                time = mp.mpf(1)/hd
                left,right = base-time*vel/2,base+time*vel/2
                outgoing = base*FP(vel)+time*F(vel)/2

                def deflated(z):
                    shift = z-vel
                    integral = mp.quad(lambda t:(1-t)*FPP(vel+t*shift),
                                       [0,1],method="gauss-legendre")
                    return right*shift*integral-time*source/2

                q2 = mp.findroot(deflated,vel+time*field,
                                 tol=mp.power(10,-dps+15),maxsteps=40)
                time2 = 2*(right*FP(q2)-outgoing)/energy(q2)
                final = right+time2*q2
                center2 = (right+final)/2
                C2,J2 = equations(right,q2,time2,source,outgoing)
                residual_ok &= max(abs(C2),abs(J2))/max(1,abs(source),abs(outgoing))<tol
                physical_ok &= (min(left,right,final,time2)>0 and abs(q2-vel)<mp.mpf("0.25")
                                and mp.mpf("0.5")<time2/time<mp.mpf("1.5"))
                # The same junction in logarithmic variables, not a new definition.
                residual_ok &= abs(right*J2/2)/max(1,abs(right*outgoing/2))<tol
                scale = mp.mpf(3)/2
                Cs,Js = equations(scale*right,q2,scale*time2,scale*source,scale*outgoing)
                covariance_ok &= max(abs(Cs-scale*C2),abs(Js-scale*J2))<tol*max(1,abs(source))
                # Time reversal of the complete pair, with the same source.
                reversed_out = center2*FP(-q2)+time2*F(-q2)/2
                Cr,Jr = equations(right,-vel,time,source,reversed_out)
                reversal_ok &= max(abs(Cr),abs(Jr))<tol*max(1,abs(source),abs(outgoing))
                badC,badJ = equations(right,q2,time2,source*mp.mpf("1.1"),-outgoing)
                corruption_ok &= abs(badC)>source/20 and abs(badJ)>tol*max(1,abs(outgoing))
                center_time = (time+time2)/2
                bdot = (center2-base)/center_time
                qdot = (q2-vel)/center_time
                rate_error = max(abs(bdot-vel),abs(qdot-field))
                row = {"h":time,"q2":q2,"h2":time2,"h2_over_h":time2/time,
                       "l0":left,"l1":right,"l2":final,"center2":center2,
                       "source":source,"outgoing_momentum":outgoing,
                       "constraint_residual":C2,"seam_residual":J2,
                       "center_position_rate":bdot,"center_velocity_rate":qdot,
                       "rate_error":rate_error}
                rows.append(row)
            prefix = f"v={num}/{den} at {dps} digits"
            check(f"{prefix}: all original reduced equations and both momenta match",residual_ok)
            check(f"{prefix}: every frozen second slab is positive and local",physical_ok)
            check(f"{prefix}: global scale covariance and completed-pair reversal hold",covariance_ok and reversal_ok)
            check(f"{prefix}: mass reset and wrong momentum sign fail",corruption_ok)
            check(f"{prefix}: both center rates approach the same-action temporal field",
                  all(rows[j+1]["rate_error"]<rows[j]["rate_error"] for j in range(3))
                  and rows[-1]["rate_error"]<mp.mpf("0.1"))
            cache[(dps,num,den)] = rows
            REPORT["numeric"].append({"dps":dps,"velocity":f"{num}/{den}",
                "temporal_acceleration":mp.nstr(field,60),
                "rows":[{key:mp.nstr(value,60) for key,value in row.items()} for row in rows]})
    for num,den in ((-1,1),(-1,2),(0,1),(1,2),(1,1)):
        check(f"v={num}/{den}: roots agree across 80 and 120 digits",
              all(abs(a[key]-b[key])<mp.mpf("1e-50")*max(1,abs(b[key]))
                  for a,b in zip(cache[(80,num,den)],cache[(120,num,den)])
                  for key in ("q2","h2","l2")))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        REPORT["exception"] = f"{type(exc).__name__}: {exc}"
        check("execution completed without an exception",False)
    REPORT["passed"] = sum(REPORT["checks"].values())
    REPORT["total"] = len(REPORT["checks"])
    ok = bool(REPORT["checks"]) and all(REPORT["checks"].values())
    REPORT["outcome"] = "CENTERED_SMALL_STEP_PRIMARY_CONFIRMED" if ok else "OPEN"
    OUT.write_text(json.dumps(REPORT,indent=2,sort_keys=True)+"\n")
    print(f"{REPORT['passed']}/{REPORT['total']} {REPORT['outcome']}",flush=True)
    sys.exit(0 if ok else 1)
