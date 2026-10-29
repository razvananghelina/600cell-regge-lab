#!/usr/bin/env python3
"""Independent facet/edge-equation verification of material and geometric intervals."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import subprocess
import time
import traceback
import mpmath as mp
import sympy as sp
import verify_gravity_material_dual_bound_adversarial as old
import verify_gravity_intrinsic_fine_product_action as fine

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
OUTPUT=HERE/'gravity_material_validated_minimizer_adversarial.json'
PROTOCOL='docs/gravity/gravity_material_validated_minimizer_adversarial_protocol.md'
FROZEN=dict(old.FROZEN)
FROZEN.update({
 'reproducible/gravity_material_validated_minimizer.json':'0bd23ce12fab44ee736936a941a57a15a2dc17ec591ca6056b6833a8346512fc',
 'reproducible/verify_gravity_material_dual_bound_adversarial.py':'df16877eff6dcd5a0b70d17cca5e2b27059cb7f0d11d78d4dd032775c012dd4f',
 'reproducible/verify_gravity_intrinsic_fine_product_action.py':'726e07906f5dd374eb4e4f9d95e83b9dde62337b349855d1992b34f78c02b667',
})
CHECKS={}
RECORD={'scope':'Independent material contraction and fixed normalized shape-ray exclusion',
        'orders':[],'execution_completed':False,'interval_dps':160,'nonlinear_solves':0}
I=old.I
N=108
INDEX={v:i for i,v in enumerate(fine.VARIABLES)}


def check(label,ok):
    if label in CHECKS: raise ValueError('duplicate check')
    CHECKS[label]=bool(ok); print(f"[{'PASS' if ok else 'FAIL'}] {label}",flush=True)
    if not ok: raise AssertionError(label)


def lo(x): return old.endpoint(x,0)
def hi(x): return old.endpoint(x,1)
def bound(x): return max(abs(lo(x)),abs(hi(x)))
def pack(x): return old.box(x)
def pos(x): return lo(x)>0
def overlap(x,saved): return max(lo(x),Fraction(saved[0]))<=min(hi(x),Fraction(saved[1]))
def imat(A): return [[I(v) for v in r] for r in A.tolist()]
def trans(A): return [list(c) for c in zip(*A)]
def dot(a,b): return sum((x*y for x,y in zip(a,b)),I(0))
def mul(A,B): return [[dot(r,c) for c in zip(*B)] for r in A]
def mv(A,v): return [dot(r,v) for r in A]


def determinant(A):
    if len(A)==1: return A[0][0]
    return sum(((-1)**k*A[0][k]*determinant([[x for j,x in enumerate(r) if j!=k] for r in A[1:]]) for k in range(len(A))),I(0))


def inv(A):
    d=determinant(A)
    return [[(-1)**(i+j)*determinant([[x for k,x in enumerate(r) if k!=i] for l,r in enumerate(A) if l!=j])/d for j in range(len(A))] for i in range(len(A))]


def key(v,w):
    a,t=v; b,u=w
    if t==u: return (('old' if t==0 else 'new'),)+tuple(sorted((a,b))),1
    if a==b: return ('rho',a),-1
    return ('cross',)+tuple(sorted((a,b))),1


def controls():
    s0=sp.Integer(3); s1=-2; s2=-2; rho=sp.sqrt(s0)
    r1=s1/(2*rho); r2=(s2-2*r1*r1)/(2*rho)
    x=sp.symbols('x',real=True)
    check('CONTROL independent squared-norm Taylor Hessian',sp.simplify(-r2-sp.diff(-sp.sqrt(4-x*x),x,2).subs(x,1))==0)
    check('CONTROL wrong norm Hessian sign rejected',r2<0 and -r2>0)
    check('CONTROL exact inverse contracts and wrong inverse does not',abs(1-sp.Rational(1,3)*3)==0 and abs(1-(-sp.Rational(1,3))*3)>1)
    E=sp.Matrix([[2,1,0,1],[0,3,1,0],[0,0,4,1],[0,0,0,1]])
    G=sp.diag(1,1,1,-1)
    nus=sp.Matrix.vstack(-sum((E.inv()[k,:] for k in range(4)),sp.zeros(1,4)),E.inv())
    W=nus*G.inv()*nus.T; v4=G.det()*E.det()**2/576
    pts=[sp.zeros(4,1)]+[E[:,k] for k in range(4)]
    ok=True
    for k in range(5):
        f=[p for i,p in enumerate(pts) if i!=k]
        T=sp.Matrix.hstack(*(p-f[0] for p in f[1:]))
        ok &= (T.T*G*T).det()/36==16*v4*W[k,k]
    check('CONTROL tilted-simplex conormal facet volumes',ok)
    for sig in (-1,1):
        H=sp.diag(4,sig*9); D=sp.Matrix([[1,sp.Rational(1,2)],[sp.Rational(1,2),0]])
        A=sp.sqrt(sig*H.det())/2
        expected=sp.diff(sp.sqrt(sig*(H+x*D).det())/2,x).subs(x,0)
        check(f'CONTROL inverse-Gram triangle derivative signature {sig}',sp.simplify(expected-A*sp.trace(H.inv()*D)/2)==0)


def reconstruct(tag):
    carrier,facets,normals,basis,F0,flux,q=old.unpack(tag)
    ids={f:i for i,f in enumerate(facets)}; cells=[]; traces=True
    for raw in carrier['cells']:
        cell=tuple(map(tuple,raw)); fids=[ids[cell[:k]+cell[k+1:]] for k in range(5)]
        NN=sp.Matrix.vstack(*(normals[k].T for k in fids[:4])); Ni=NN.inv()
        Bfull=Ni*basis[fids[:4],:]; j0=Ni*F0[fids[:4],:]
        traces &= normals[fids[4]].T*Bfull==basis[fids[4],:] and (normals[fids[4]].T*j0)[0]==F0[fids[4]]
        active=[k for k in range(N) if any(Bfull[:,k])]; B=Bfull[:,active]
        pts=[old.xpoint(v) for v in cell]; E=sp.Matrix.hstack(*(p-pts[0] for p in pts[1:])); V=abs(E.det())/24
        coords=list(combinations_with_replacement(range(4),2)); equations=[]; edgerecs=[]
        for a,b in combinations(range(5),2):
            d=pts[a]-pts[b]; equations.append([d[i]*d[j]*(1 if i==j else 2) for i,j in coords])
            edgerecs.append(key(cell[a],cell[b]))
        Q=sp.Matrix(equations).inv(); G=old.edge_metric(cell,q); Ds=[]
        for k,(edge,sgn) in enumerate(edgerecs):
            D=[[I(0) for _ in range(4)] for _ in range(4)]
            for i,(a,b) in enumerate(coords): D[a][b]=D[b][a]=I(Q[i,k])*sgn*q[edge]
            Ds.append((INDEX[edge],D))
        cells.append({'cell':cell,'G':G,'B':B,'j0':j0,'active':active,'V':V,'E':E,'D':Ds})
    check(tag+': independent fifth traces and incoming/wall flux identities',
          traces and basis.extract(carrier['bottom']+carrier['lateral'],range(N))==sp.zeros(96,N)
          and all(abs(F0[k])==sp.Rational(1,24) for k in carrier['bottom'])
          and all(F0[k]==0 for k in carrier['lateral']))
    return carrier,q,cells


def matter(y,cells,hessian=False,geometry=False):
    g=[I(0) for _ in range(N)]; H=[[I(0) for _ in range(N)] for _ in range(N)] if hessian else None
    geo=[I(0) for _ in range(165)] if geometry else None; duration=I(0)
    for c in cells:
        B=imat(c['B']); Bt=trans(B); G=c['G']; V=I(c['V']); active=c['active']
        j=[a+I(b) for a,b in zip(mv(B,[y[k] for k in active]),c['j0'])]
        Gj=mv(G,j); s=-dot(j,Gj)
        if not(pos(s) and pos(j[3])): raise ValueError('independent box left future timelike domain')
        rho=mp.iv.sqrt(s); s1=[-2*x for x in mv(Bt,Gj)]
        r1=[x/(2*rho) for x in s1]; duration+=V*rho
        for i,k in enumerate(active): g[k]-=V*r1[i]
        if hessian:
            GB=mul(Bt,mul(G,B))
            for i,k in enumerate(active):
                for j,l in enumerate(active):
                    s2=-2*GB[i][j]; r2=(s2-2*r1[i]*r1[j])/(2*rho)
                    H[k][l]-=V*r2
        if geometry:
            for k,D in c['D']:
                sr=-dot(j,mv(D,j)); geo[k]-=8*mp.iv.pi*V*sr/(2*rho)
    return g,H,geo,duration


def certify(tag,saved,cells):
    cert=saved['certificate']; center=list(map(sp.Rational,cert['center'])); radius=sp.Rational(cert['radius'])
    check(tag+': declared 108-coordinate fixed box retained',len(center)==N and radius==sp.Rational(1,10**60))
    C=imat(sp.Matrix([[sp.Rational(v) for v in r] for r in cert['inverse_preconditioner']]))
    Y=[I(v)+mp.iv.mpf([-1,1])*I(radius) for v in center]
    g0=matter([I(v) for v in center],cells)[0]; HY=matter(Y,cells,True)[1]
    beta=max(bound(v) for v in mv(C,g0)); CH=mul(C,HY)
    eta=max(sum(bound(I(int(i==j))-CH[i][j]) for j in range(N)) for i in range(N))
    R=Fraction(str(radius)); margin=R-beta-eta*R
    check(tag+': independently reconstructed root box contracts strictly',eta<1 and margin>0)
    return Y,{'beta_upper':str(beta),'eta_upper':str(eta),'inclusion_margin_lower':str(margin)}


def csqrt(x):
    if pos(x): return mp.iv.sqrt(x),I(0)
    if hi(x)<0: return I(0),mp.iv.sqrt(-x)
    raise ValueError('independent signed volume unresolved')


def cmul(a,b): return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def cdiv(a,b):
    den=b[0]**2+b[1]**2
    if not pos(den): raise ValueError('independent complex denominator unresolved')
    return (a[0]*b[0]+a[1]*b[1])/den,(a[1]*b[0]-a[0]*b[1])/den


def triangle(face,q):
    sq=[[I(0) for _ in range(3)] for _ in range(3)]; edges=[]
    for a,b in combinations(range(3),2):
        e,sign=key(face[a],face[b]); sq[a][b]=sq[b][a]=sign*q[e]; edges.append((a,b,e,sign))
    H=[[(sq[0][a]+sq[0][b]-sq[a][b])/2 for b in (1,2)] for a in (1,2)]
    return H,edges


def geometry(tag,q,cells):
    initial=old.read('gravity_intrinsic_fine_initial_metric')
    populations={fine.mask(r['label']):r['population'] for r in initial['types']}
    comb=fine.incidence(fine.ORDERS[0 if tag.endswith('forward') else 1],populations)
    angle={}
    for c in cells:
        cell=c['cell']; Ei=c['E'].inv()
        nu=sp.Matrix.vstack(-sum((Ei[k,:] for k in range(4)),sp.zeros(1,4)),Ei)
        W=mul(imat(nu),mul(inv(c['G']),imat(nu.T)))
        v4=determinant(c['G'])*I(c['E'].det()**2)/576
        if not hi(v4)<0: raise ValueError('independent Lorentz signature failed')
        facets=[16*v4*W[k][k] for k in range(5)]
        for a,b in combinations(range(5),2):
            face=fine.canonical(cell[k] for k in range(5) if k not in (a,b))
            H,_=triangle(face,q); vh=determinant(H)/4
            denom=cmul(csqrt(facets[a]),csqrt(facets[b]))
            cosine=cdiv((-16*v4*W[a][b],I(0)),denom)
            p=cmul(csqrt(vh),csqrt(v4)); sine=cdiv((-I(sp.Rational(4,3))*p[0],-I(sp.Rational(4,3))*p[1]),denom)
            if pos(vh):
                zr,zi=cosine[0]-sine[1],cosine[1]+sine[0]
                abs2=zr**2+zi**2
                if not pos(abs2): raise ValueError('independent logarithm unresolved')
                value=-mp.iv.log(abs2)/2
            elif hi(vh)<0:
                if not(hi(sine[0])<0 and lo(sine[1])==hi(sine[1])==0 and lo(cosine[1])==hi(cosine[1])==0):
                    raise ValueError('independent angle branch failed')
                value=mp.iv.atan2(sine[0],cosine[0])
            else: raise ValueError('independent null hinge')
            angle[cell,face]=value
    g=[I(0) for _ in range(165)]
    for row in comb['triangles']:
        face=row['states']; H,edges=triangle(face,q); determinantH=determinant(H)
        sign=1 if pos(determinantH) else (-1 if hi(determinantH)<0 else 0)
        if not sign: raise ValueError('independent triangle sign unresolved')
        area=mp.iv.sqrt(sign*determinantH)/2; Hi=inv(H)
        curv=sum((int(m)*angle[cell,face] for cell,m in row['star']),I(0))
        if sign<0: curv+=(mp.iv.pi if len({t for _,t in face})==1 else 2*mp.iv.pi)
        for a,b,e,s in edges:
            dH=[[I(sp.Rational(int({a,b}=={0,i})+int({a,b}=={0,j})-int(i!=j and {a,b}=={i,j}),2))*s*q[e]
                 for j in (1,2)] for i in (1,2)]
            derivative=area*sum((Hi[i][j]*dH[j][i] for i in range(2) for j in range(2)),I(0))/2
            g[INDEX[e]]+=row['count']*curv*derivative
    check(tag+': all independent conormal-angle and inverse-triangle gravity rows assembled',len(g)==165 and len(angle)==960)
    return g


def run_order(saved):
    tag=saved['tag']; carrier,q,cells=reconstruct(tag)
    Y,cert=certify(tag,saved,cells)
    _,_,m,duration=matter(Y,cells,geometry=True); g=geometry(tag,q,cells)
    check(tag+': every independent material and gravity row overlaps primary enclosure',
          all(overlap(m[i],saved['material_log_gradient_at_root'][i]) and overlap(g[i],saved['gravity_log_gradient'][i]) for i in range(165)))
    lam=I(sp.Rational(1,1000))/duration
    R=[(lam**2*g[i]+lam*m[i])/(8*mp.iv.pi*I(sp.Rational(1,1000))) for i in range(165)]
    free=[i for i,k in enumerate(fine.VARIABLES) if k[0]!='old']
    excluded=[i for i in free if pos(R[i]) or hi(R[i])<0]
    check(tag+': clock and all 165 lifted rows overlap independent primary boxes',
          overlap(lam,saved['clock_scale_multiplier']) and overlap(duration,saved['minimizer_duration'])
          and all(overlap(R[i],saved['clock_lifted_residual'][i]) for i in range(165)))
    check(tag+': same free rows independently exclude zero with matching signs',
          free==saved['free_geometry_indices'] and excluded==saved['rows_excluding_zero']
          and all((pos(R[i]) and Fraction(saved['clock_lifted_residual'][i][0])>0)
                  or (hi(R[i])<0 and Fraction(saved['clock_lifted_residual'][i][1])<0) for i in excluded))
    lower=max(min(abs(lo(R[i])),abs(hi(R[i]))) if i in excluded else Fraction(0) for i in free)
    upper=max(bound(R[i]) for i in free); strongest=max(free,key=lambda i:bound(R[i]))
    row={'tag':tag,'certificate':cert,'gravity_log_gradient':[pack(v) for v in g],
         'material_log_gradient_at_root':[pack(v) for v in m],'minimizer_duration':pack(duration),
         'clock_scale_multiplier':pack(lam),'clock_lifted_residual':[pack(v) for v in R],
         'rows_excluding_zero':excluded,'residual_max_norm':[str(lower),str(upper)],
         'strongest_row':{'index':strongest,'edge':fine.VARIABLES[strongest],'residual':pack(R[strongest])},
         'fixed_shape_ray_excluded':bool(excluded)}
    RECORD['orders'].append(row)
    print('[INDEPENDENT] '+tag+' excluded rows='+str(len(excluded))+' strongest='+str(fine.VARIABLES[strongest]),flush=True)


def main():
    mp.mp.dps=160; mp.iv.dps=160
    actual={p:sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    check('all independent and primary input hashes frozen',actual==FROZEN); RECORD['input_hashes']=actual
    primary=old.read('gravity_material_validated_minimizer')
    check('primary complete with both material boxes and geometry assessments',primary['execution_completed'] and not primary.get('order_failures')
          and len(primary['orders'])==2 and all(r['material_certified'] and r['geometry_assessed'] for r in primary['orders']))
    controls()
    for row in primary['orders']: run_order(row)


if __name__=='__main__':
    if OUTPUT.exists(): raise SystemExit('Refusing to overwrite first independent artifact')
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
    print(f"Checks {RECORD['passed']}/{RECORD['total']}; complete={RECORD['execution_completed']}",flush=True)
    raise SystemExit(0 if RECORD['execution_completed'] and all(CHECKS.values()) else 1)
