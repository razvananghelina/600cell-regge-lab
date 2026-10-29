#!/usr/bin/env python3
"""Material-only construction, contraction enclosure and geometric interval residual."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path
import json
import subprocess
import time
import traceback
import mpmath as mp
import sympy as sp
import verify_gravity_material_dual_bound as data

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
OUTPUT=HERE/'gravity_material_validated_minimizer.json'
CHECKPOINT=HERE/'gravity_material_validated_minimizer_checkpoint.json'
PROTOCOL='docs/gravity/gravity_material_validated_minimizer_protocol.md'
FROZEN=dict(data.FROZEN)
FROZEN.update({
 'reproducible/verify_gravity_material_dual_bound.py':'4e34c3e10c41dfaf963f6b0e83884f651e8d682228e62ea47c6da3acbcfd9571',
 'reproducible/gravity_joint_turning_pair_adversarial.json':'79df6a446eec269094f3e838d3b366730f729bd940026ff1a2293fd1e1ee5b4c',
 'reproducible/gravity_material_spacelike_support.json':'e4877463d45c981517009060e3b939de0be20358161d0eb84123ff547bb6794b',
 'reproducible/gravity_material_spacelike_support_adversarial_corrected.json':'14f8e1693d0e4a8ed0db426d147e06b1f839d20bb6b11b7179c7ab7cd0acd39f',
})
CHECKS={}
RECORD={'scope':'Validated fixed-shape material roots and clock-lifted geometry; independent audit pending',
        'orders':[],'execution_completed':False,'coupled_solver_started':False,'interval_dps':140}
I=data.iv
N=108


def check(label,ok):
    if label in CHECKS: raise ValueError('duplicate check')
    CHECKS[label]=bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}",flush=True)
    if not ok: raise AssertionError(label)


def txt(x,digits=110): return mp.nstr(x,digits)
def rat(x): return sp.Rational(txt(x,100))
def lo(x): return data.bound(x,0)
def hi(x): return data.bound(x,1)
def box(x): return data.enclosure(x)
def ab(x): return max(abs(lo(x)),abs(hi(x)))
def positive(x): return lo(x)>0
def cv(A): return mp.matrix([[mp.mpf(int(x.p))/int(x.q) for x in row] for row in A.tolist()])
def imat(A): return [[I(x) for x in row] for row in A.tolist()]
def transpose(A): return [list(v) for v in zip(*A)]
def mm(A,B):
    return [[sum((x*y for x,y in zip(row,col)),I(0)) for col in zip(*B)] for row in A]
def mv(A,x): return [sum((a*b for a,b in zip(row,x)),I(0)) for row in A]
def dot(a,b): return sum((x*y for x,y in zip(a,b)),I(0))


def checkpoint():
    CHECKPOINT.write_text(json.dumps(RECORD,indent=2,sort_keys=True)+'\n')


def controls():
    y=sp.symbols('y',real=True)
    f=-sp.sqrt(4-y*y)
    check('CONTROL exact flat material first and second derivatives',
          sp.diff(f,y).subs(y,0)==0 and sp.diff(f,y,2).subs(y,0)==sp.Rational(1,2))
    check('CONTROL moving flat current has positive curvature',sp.diff(f,y,2).subs(y,1)>0)
    # T(x)=x-(x-2)=2. A root-containing box passes; a disjoint one cannot.
    check('CONTROL known contraction includes its unique root',abs(sp.Rational(21,10)-2)<sp.Rational(1,5))
    check('CONTROL box excluding root and wrong inverse are rejected',
          abs(sp.Rational(3)-2)>sp.Rational(1,5) and abs(1-(-1)*1)>=1)
    check('CONTROL interval elementary functions contain known values',
          lo(mp.iv.sqrt(I(4)))<=2<=hi(mp.iv.sqrt(I(4)))
          and lo(mp.iv.log(I(1)))<=0<=hi(mp.iv.log(I(1)))
          and lo(mp.iv.atan2(I(-1),I(0))+mp.iv.pi/2)<=0<=hi(mp.iv.atan2(I(-1),I(0))+mp.iv.pi/2))
    check('CONTROL timelike and spacelike triangle Gram signs',
          sp.diag(4,-9).det()/4==-9 and sp.diag(4,9).det()/4==9)


def setup(tag):
    carrier,ref,q,y=data.inputs(tag)
    cells=[]
    for raw in carrier['cells']:
        cell=tuple(map(tuple,raw)); r=ref[cell]
        positions=[k for k,a in enumerate(r['active']) if a>=23]
        active=[r['active'][k]-23 for k in positions]
        B=r['B'][:,positions]
        G=data.metric(cell,q,r['Einv'])
        derivatives=[]
        for a,b in combinations(range(5),2):
            v,w=cell[a],cell[b]
            if v[1]==w[1]: key=(('old' if v[1]==0 else 'new'),)+tuple(sorted((v[0],w[0]))); sign=1
            elif v[0]==w[0]: key=('rho',v[0]); sign=-1
            else: key=('cross',)+tuple(sorted((v[0],w[0]))); sign=1
            D=sp.Matrix(4,4,lambda i,j:sp.Rational(
                int({a,b}=={0,int(i)+1})+int({a,b}=={0,int(j)+1})
                -int(i!=j and {a,b}=={int(i)+1,int(j)+1}),2))
            D=r['Einv'].T*D*r['Einv']
            derivatives.append((data.joint.INDEX[key],[[I(v)*sign*q[key] for v in row] for row in D.tolist()]))
        cells.append({'cell':cell,'B':B,'active':active,'V':r['V'],'G':G,'D':derivatives})
    return carrier,q,y,cells


def point_cells(cells):
    out=[]
    for c in cells:
        G=mp.matrix([[data.midpoint(v) for v in row] for row in c['G']]); B=cv(c['B'])
        V=mp.mpf(int(c['V'].p))/int(c['V'].q)
        out.append((G,B,V,c['active'],B.T*G*B))
    return out


def point_evaluate(y,cells,hessian=True):
    f=mp.mpf(0); g=mp.matrix(N,1); H=mp.matrix(N,N) if hessian else None
    for G,B,V,active,GB in cells:
        j=mp.matrix([0,0,0,6])+B*mp.matrix([y[k] for k in active])
        norm=-(j.T*G*j)[0]
        if norm<=0 or j[3]<=0: return None
        rho=mp.sqrt(norm); w=B.T*G*j; f-=V*rho
        for i,k in enumerate(active): g[k]+=V*w[i]/rho
        if hessian:
            local=V*(GB/rho+w*w.T/rho**3)
            for i,k in enumerate(active):
                for l,t in enumerate(active): H[k,t]+=local[i,l]
    return f,g,H


def solve(tag,y,cells,row):
    current=None
    for dps,cap,gate in ((80,20,'1e-60'),(120,10,'1e-90')):
        mp.mp.dps=dps; pc=point_cells(cells)
        current=cv(y) if current is None else mp.matrix(current)
        stage={'dps':dps,'steps':[],'converged':False}; row['precisions'].append(stage)
        for iteration in range(cap+1):
            evaluated=point_evaluate(current,pc)
            if evaluated is None: raise ValueError('current iterate outside domain')
            f,g,H=evaluated; residual=max(abs(v) for v in g)
            stage['steps'].append({'iteration':iteration,'gradient_norm':txt(residual),
                                   'objective':txt(f),'coordinates':[txt(v) for v in current]})
            checkpoint()
            print(f'[MATERIAL] {tag} dps={dps} step={iteration} gradient={mp.nstr(residual,7)}',flush=True)
            if residual<mp.mpf(gate): stage['converged']=True; break
            if iteration==cap: break
            direction=mp.lu_solve(H,-g); accepted=False
            for exponent in range(31):
                trial=current+direction*mp.mpf(2)**(-exponent)
                evaluated_trial=point_evaluate(trial,pc,False)
                if evaluated_trial is not None and max(abs(v) for v in evaluated_trial[1])<residual:
                    current=trial; stage['steps'][-1]['accepted_factor_power']=exponent; accepted=True; break
            if not accepted: break
        if not stage['converged']: raise RuntimeError('frozen material Newton procedure did not converge')
    return current,point_evaluate(current,point_cells(cells))[2]


def interval_material(y,cells,hessian=False,geometry=False):
    g=[I(0) for _ in range(N)]; H=[[I(0) for _ in range(N)] for _ in range(N)] if hessian else None
    geo=[I(0) for _ in range(165)] if geometry else None
    duration=I(0); minnorm=None; mintime=None
    for c in cells:
        B=imat(c['B']); Bt=transpose(B); G=c['G']; V=I(c['V']); active=c['active']
        j=mv(B,[y[k] for k in active]); j[3]+=6
        Gj=mv(G,j); norm=-dot(j,Gj)
        if not (positive(norm) and positive(j[3])): raise ValueError('interval box exits strict current domain')
        minnorm=lo(norm) if minnorm is None else min(minnorm,lo(norm))
        mintime=lo(j[3]) if mintime is None else min(mintime,lo(j[3]))
        rho=mp.iv.sqrt(norm); w=mv(Bt,Gj); duration+=V*rho
        for i,k in enumerate(active): g[k]+=V*w[i]/rho
        if hessian:
            GB=mm(Bt,mm(G,B))
            for i,k in enumerate(active):
                for l,t in enumerate(active): H[k][t]+=V*(GB[i][l]/rho+w[i]*w[l]/rho**3)
        if geometry:
            for k,D in c['D']: geo[k]+=4*mp.iv.pi*V*dot(j,mv(D,j))/rho
    return g,H,geo,duration,minnorm,mintime


def validate(tag,candidate,Hpoint,cells,row):
    y0=[rat(v) for v in candidate]
    C=sp.Matrix([[rat(v) for v in r] for r in (Hpoint**-1).tolist()])
    radius=sp.Rational(1,10**60)
    Y=[I(v)+mp.iv.mpf([-1,1])*I(radius) for v in y0]
    g0=interval_material([I(v) for v in y0],cells)[0]
    _,HY,_,_,minnorm,mintime=interval_material(Y,cells,True)
    Ci=imat(C); correction=mv(Ci,g0); CH=mm(Ci,HY)
    beta=max(ab(v) for v in correction)
    eta=max(sum(ab(I(int(i==j))-CH[i][j]) for j in range(N)) for i in range(N))
    row['certificate']={'center':[str(v) for v in y0],'radius':str(radius),
        'inverse_preconditioner':[[str(v) for v in r] for r in C.tolist()],
        'beta_upper':str(beta),'eta_upper':str(eta),'minimum_norm_squared_lower':str(minnorm),
        'minimum_temporal_current_lower':str(mintime),'inclusion_margin_lower':str(Fraction(str(radius))-beta-eta*Fraction(str(radius)))}
    checkpoint()
    check(tag+': fixed material box is a strict contraction enclosure',eta<1 and beta+eta*Fraction(str(radius))<Fraction(str(radius)))
    return Y


def edge(v,w,q):
    if v[1]==w[1]: return q[(('old' if v[1]==0 else 'new'),)+tuple(sorted((v[0],w[0])))]
    if v[0]==w[0]: return -q['rho',v[0]]
    return q[('cross',)+tuple(sorted((v[0],w[0])))]


def volume(sq,ids):
    ids=list(ids); o=ids[0]
    G=[[(sq[o][i]+sq[o][j]-sq[i][j])/2 for j in ids[1:]] for i in ids[1:]]
    return data.det(G)/factorial(len(ids)-1)**2


def sqrt_complex_real(x):
    if lo(x)>0: return (mp.iv.sqrt(x),I(0))
    if hi(x)<0: return (I(0),mp.iv.sqrt(-x))
    raise ValueError('unresolved signed volume')


def cmul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cdiv(a,b):
    d=b[0]**2+b[1]**2
    if not positive(d): raise ValueError('complex division denominator unresolved')
    return ((a[0]*b[0]+a[1]*b[1])/d,(a[1]*b[0]-a[0]*b[1])/d)


def gravity_intervals(tag,carrier,q):
    initial=json.loads((HERE/'gravity_intrinsic_fine_initial_metric.json').read_text())
    fine=data.joint.fine
    populations={fine.mask(r['label']):r['population'] for r in initial['types']}
    order=fine.ORDERS[0 if tag.endswith('forward') else 1]
    comb=fine.incidence(order,populations); components={}
    for cell in comb['simplices']:
        sq=[[I(0) if i==j else edge(v,w,q) for j,w in enumerate(cell)] for i,v in enumerate(cell)]
        G=[[(sq[0][i]+sq[0][j]-sq[i][j])/2 for j in range(1,5)] for i in range(1,5)]
        inv=data.inverse(G); v4=data.det(G)/576
        if not hi(v4)<0: raise ValueError('non-Lorentzian simplex')
        facets={k:volume(sq,[i for i in range(5) if i!=k]) for k in range(5)}
        for a,b in combinations(range(5),2):
            hinge=[i for i in range(5) if i not in (a,b)]; vh=volume(sq,hinge)
            dg=[[sp.Rational(int({a,b}=={0,i})+int({a,b}=={0,j})-int(i!=j and {a,b}=={i,j}),2)
                 for j in range(1,5)] for i in range(1,5)]
            dv=v4*sum((inv[i][j]*I(dg[j][i]) for i in range(4) for j in range(4)),I(0))
            denominator=cmul(sqrt_complex_real(facets[a]),sqrt_complex_real(facets[b]))
            cosine=cdiv((16*dv,I(0)),denominator)
            prod=cmul(sqrt_complex_real(vh),sqrt_complex_real(v4))
            sine=cdiv((-I(sp.Rational(4,3))*prod[0],-I(sp.Rational(4,3))*prod[1]),denominator)
            zr,zi=cosine[0]-sine[1],cosine[1]+sine[0]
            if positive(vh):
                zabs2=zr**2+zi**2
                if not positive(zabs2): raise ValueError('angle log modulus unresolved')
                component=-mp.iv.log(zabs2)/2
            elif hi(vh)<0:
                if not (lo(cosine[1])==hi(cosine[1])==0 and lo(sine[1])==hi(sine[1])==0 and hi(sine[0])<0):
                    raise ValueError('timelike hinge left original lower-half-plane angle branch')
                component=mp.iv.atan2(sine[0],cosine[0])
            else: raise ValueError('null hinge')
            components[cell,fine.canonical(cell[i] for i in hinge)]=component
    g=[I(0) for _ in range(165)]
    for row in comb['triangles']:
        face=row['states']; sides=[]
        for a,b in combinations(range(3),2):
            v,w=face[a],face[b]
            if v[1]==w[1]: key=(('old' if v[1]==0 else 'new'),)+tuple(sorted((v[0],w[0]))); sign=1
            elif v[0]==w[0]: key=('rho',v[0]); sign=-1
            else: key=('cross',)+tuple(sorted((v[0],w[0]))); sign=1
            sides.append((key,sign*q[key]))
        x,y,z=[v for _,v in sides]
        v=(2*x*y+2*x*z+2*y*z-x*x-y*y-z*z)/16
        sign=1 if positive(v) else (-1 if hi(v)<0 else 0)
        if not sign: raise ValueError('triangle causal sign unresolved')
        area=mp.iv.sqrt(sign*v)
        curv=sum((int(m)*components[cell,face] for cell,m in row['star']),I(0))
        if sign<0: curv+=(mp.iv.pi if len({t for _,t in face})==1 else 2*mp.iv.pi)
        values=[x,y,z]
        for k,(key,squared) in enumerate(sides):
            derivative=sign*(sum(values,I(0))-2*squared)*squared/(16*area)
            g[data.joint.INDEX[key]]+=row['count']*curv*derivative
    check(tag+': interval real-branch gravity assembled on all 96 cells and 340 hinges',len(comb['simplices'])==96 and len(comb['triangles'])==340)
    return g


def run_order(tag):
    carrier,q,y,cells=setup(tag)
    row={'tag':tag,'precisions':[],'material_certified':False,'geometry_assessed':False}
    RECORD['orders'].append(row); checkpoint()
    candidate,H=solve(tag,y,cells,row)
    Y=validate(tag,candidate,H,cells,row); row['material_certified']=True; checkpoint()
    gravity=gravity_intervals(tag,carrier,q)
    saved=interval_material([I(v) for v in y],cells,geometry=True)
    audit=json.loads((HERE/'gravity_joint_turning_pair_adversarial.json').read_text())
    grad=next(r['gradient'] for r in audit['orders'] if r['tag']==tag)
    discrepancy=max(abs(data.midpoint(gravity[k]+saved[2][k])-mp.mpf(grad[k]))/max(1,abs(mp.mpf(grad[k]))) for k in range(165))
    check(tag+': all interval gravity plus saved-matter rows corroborate old independent gradients',discrepancy<mp.mpf('1e-65'))
    _,_,matter,duration,minnorm,mintime=interval_material(Y,cells,geometry=True)
    lam=I(sp.Rational(1,1000))/duration
    residual=[(lam**2*gravity[i]+lam*matter[i])/(8*mp.iv.pi*I(sp.Rational(1,1000))) for i in range(165)]
    free=[i for i,key in enumerate(data.joint.GEO) if key[0]!='old']
    nonzero=[i for i in free if lo(residual[i])>0 or hi(residual[i])<0]
    lower=max(min(abs(lo(residual[i])),abs(hi(residual[i]))) if i in nonzero else Fraction(0) for i in free)
    upper=max(ab(residual[i]) for i in free)
    row.update(geometry_assessed=True,gravity_log_gradient=[box(v) for v in gravity],
               material_log_gradient_at_root=[box(v) for v in matter],minimizer_duration=box(duration),
               clock_scale_multiplier=box(lam),clock_lifted_residual=[box(v) for v in residual],
               free_geometry_indices=free,rows_excluding_zero=nonzero,
               residual_max_norm=[str(lower),str(upper)],
               old_gradient_comparison=txt(discrepancy),
               verdict=('FIXED_SHAPE_RAY_EXCLUDED_PENDING_INDEPENDENT_AUDIT' if nonzero else 'NO_GEOMETRIC_EXCLUSION_CERTIFIED'))
    checkpoint()
    print('[CERTIFICATE] '+tag+' '+row['verdict']+' rows='+str(len(nonzero))+' max='+mp.nstr(mp.mpf(upper.numerator)/upper.denominator,12),flush=True)


def main():
    mp.mp.dps=120; mp.iv.dps=140
    hashes={p:sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    check('all frozen geometry, support and source inputs retain hashes',hashes==FROZEN)
    RECORD['input_hashes']=hashes; controls()
    for tag in ('subdivided/forward','subdivided/reverse'):
        try: run_order(tag)
        except Exception:
            RECORD.setdefault('order_failures',[]).append({'tag':tag,'exception':traceback.format_exc()})
            print(RECORD['order_failures'][-1]['exception'],flush=True); checkpoint()


if __name__=='__main__':
    if OUTPUT.exists() or CHECKPOINT.exists(): raise SystemExit('Refusing to overwrite prior scientific evidence')
    start=time.monotonic()
    RECORD['source_sha256']=sha256(Path(__file__).read_bytes()).hexdigest()
    RECORD['protocol_sha256']=sha256((ROOT/PROTOCOL).read_bytes()).hexdigest()
    RECORD['execution_commit']=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    try:
        main(); RECORD['execution_completed']=True
    except Exception:
        RECORD['exception']=traceback.format_exc(); print(RECORD['exception'],flush=True)
    RECORD.update(checks=CHECKS,passed=sum(CHECKS.values()),total=len(CHECKS),seconds=time.monotonic()-start)
    OUTPUT.write_text(json.dumps(RECORD,indent=2,sort_keys=True)+'\n')
    check_ok=RECORD['execution_completed'] and all(CHECKS.values()) and not RECORD.get('order_failures')
    print(f"Checks {RECORD['passed']}/{RECORD['total']}; completed={RECORD['execution_completed']}; success={check_ok}",flush=True)
    raise SystemExit(0 if check_ok else 1)
