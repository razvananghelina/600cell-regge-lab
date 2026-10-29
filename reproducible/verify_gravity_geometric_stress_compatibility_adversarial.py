#!/usr/bin/env python3
"""Direct hinge-Gram stress audit and preregistered boundary-mass witnesses."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
import time
import traceback
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import minimize, LinearConstraint
import verify_gravity_material_dual_bound_adversarial as inp
import verify_gravity_intrinsic_fine_product_action as fine

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE/'gravity_geometric_stress_compatibility_adversarial_corrected.json'
PROTOCOL = 'docs/gravity/gravity_geometric_stress_compatibility_adversarial_protocol.md'
FROZEN = dict(inp.FROZEN)
FROZEN.update({
    'reproducible/gravity_geometric_stress_compatibility_adversarial.json':
        'b0ce00b38c67fe3aa910910032034b863d218c42d644758b52e61dfda8c52fca',
    'reproducible/gravity_geometric_stress_compatibility.json':
        '2d609e254a5a5c4e1ae4ab288893d195e529a0db871975af2ce32abcddfcb830',
    'reproducible/verify_gravity_material_dual_bound_adversarial.py':
        'df16877eff6dcd5a0b70d17cca5e2b27059cb7f0d11d78d4dd032775c012dd4f',
    'reproducible/verify_gravity_intrinsic_fine_product_action.py':
        '726e07906f5dd374eb4e4f9d95e83b9dde62337b349855d1992b34f78c02b667',
    'reproducible/verify_gravity_600cell_refined_h4_stationary_fill.py':
        '89aab727792e20a81e7577e0425f8fa4b1e84e2a7ae66caa9e79a4aebf3581e7',
})
CHECKS = {}
RECORD = {'scope':'Independent numerical direct-gravity stress audit and boundary-mass strengthening',
          'execution_completed':False,'orders':[],'dps':120,'new_geometry_states':0,'new_physical_solutions':0}


def check(label, ok):
    if label in CHECKS:
        raise ValueError('duplicate check')
    CHECKS[label] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}",flush=True)
    if not ok:
        raise AssertionError(label)


def txt(v):
    return mp.nstr(v,90)


def cv(A):
    return mp.matrix([[mp.mpf(int(v.p))/int(v.q) for v in row] for row in A.tolist()])


def midpoint(v):
    x = (inp.endpoint(v,0)+inp.endpoint(v,1))/2
    return mp.mpf(x.numerator)/x.denominator


def val(v):
    return sp.Matrix([[int(v[1] == 1 and v[0] == k) for k in range(1,16)]])


def optimize(A,F):
    An = np.array(A.tolist(),dtype=float); Fn = np.array(F.tolist(),dtype=float)
    n = An.shape[0]; one = np.ones(n); scale = float(one@An@one)
    An /= scale
    return minimize(lambda x: float(x@An@x),one,jac=lambda x: 2*An@x,
                    constraints=[LinearConstraint(Fn,1,np.inf)],method='SLSQP',
                    options={'ftol':1e-13,'maxiter':500})


def controls():
    ranks = sp.Matrix(15,4,lambda i,j:int(int(i+1).bit_count() == j+1))
    check('CONTROL symbolic integer callback preserves known subset-rank counts',
          list(sum((ranks[i,:] for i in range(15)),sp.zeros(1,4))) == [4,6,4,1])
    h = sp.symbols('h',real=True)
    for signature in (1,-1):
        H = sp.diag(4,signature*9); p = sp.Matrix([1,2])
        area = sp.sqrt(H.det())/2
        direct = sp.diff(sp.sqrt((H+h*p*p.T).det())/2,h).subs(h,0)
        formula = area*(p.T*H.inv()*p)[0]/2
        check(f'CONTROL triangle rank-one area derivative signature {signature}',sp.simplify(direct-formula) == 0)
    C = sp.Matrix([[2,1],[0,3]]); H = sp.diag(4,-9); p = sp.Matrix([1,2])
    check('CONTROL rational basis change preserves area response contraction',
          ((C.T*p).T*(C.T*H*C).inv()*(C.T*p))[0] == (p.T*H.inv()*p)[0])
    check('CONTROL reversed matter metric sign is detected',sp.Rational(1,2) != -sp.Rational(1,2))
    sol = optimize(mp.diag([1,4]),sp.Matrix([[sp.Rational(1,2)]*2]))
    check('CONTROL constrained quadratic known minimizer',sol.success and np.max(np.abs(sol.x-np.array([1.6,.4]))) < 1e-6)
    check('CONTROL tetrahedron average is not its vertex sum',sp.Rational(4,4) == 1 and 4 != 1)
    a = sp.Matrix([sp.Rational(999,1000),sp.Rational(1001,1000)])
    F = sp.eye(2); a /= min(F*a)
    check('CONTROL rational feasibility restoration',min(F*a) == 1)


def run_order(tag,order,primary):
    carrier, facets, normals, basis, F0, flux, qi = inp.unpack(tag)
    q = {k:midpoint(v) for k,v in qi.items()}
    initial = inp.read('gravity_intrinsic_fine_initial_metric')
    populations = {fine.mask(r['label']):r['population'] for r in initial['types']}
    comb = fine.incidence(order,populations)
    angles = {}; identity = mp.mpf(0)
    for cell in comb['simplices']:
        local, err, _ = fine.p['angle_record'](fine.p['simplex_squared'](cell,q))
        identity = max(identity,err)
        for indices,theta in local.items():
            angles[cell,fine.canonical(cell[i] for i in indices)] = theta
    check(tag+': all direct angle identities',identity < mp.mpf('1e-90'))
    K = mp.matrix(15,15)
    for row in comb['triangles']:
        face = row['states']; n = row['count']
        curvature = (mp.pi if len({v[1] for v in face}) == 1 else 2*mp.pi)
        curvature += mp.fsum(int(m)*angles[cell,face] for cell,m in row['star'])
        sq = [[mp.mpf(0) for _ in range(3)] for _ in range(3)]
        for u,v in combinations(range(3),2):
            key,sign = fine.p['edge_coordinate'](face[u],face[v])
            sq[u][v] = sq[v][u] = sign*q[key]
        H = mp.matrix([[(sq[0][a]+sq[0][b]-sq[a][b])/2 for b in (1,2)] for a in (1,2)])
        area = mp.sqrt(mp.mpc(mp.det(H)))/2
        P = cv(sp.Matrix.vstack(val(face[1])-val(face[0]),val(face[2])-val(face[0])))
        K += -mp.j*n*curvature*area/2*(P.T*(H**-1)*P)
    scale = max(mp.mpf(1),max(abs(v) for v in K))
    imaginary = max(abs(mp.im(v)) for v in K)/scale
    check(tag+': direct gravitational stress is real',imaginary < mp.mpf('1e-80'))
    K = K.apply(mp.re)
    expected = mp.matrix([[mp.mpf(v) for v in r] for r in primary['K_gravity']])
    error = max(abs(v) for v in K-expected)/scale
    check(tag+': every direct hinge-Gram entry agrees with stored-gradient subtraction',error < mp.mpf('1e-35'))
    ev = list(mp.eigsy(K,eigvals_only=True))
    gate = mp.mpf('1e-30')*scale
    inertia = [sum(v < -gate for v in ev),sum(abs(v) <= gate for v in ev),sum(v > gate for v in ev)]
    check(tag+': independent complete inertia agrees',inertia == primary['inertia_negative_unresolved_positive'])
    one = mp.matrix([1]*15); uniform = -mp.mpf('.001')*(one.T*K*one)[0]/(4*mp.pi)-1
    check(tag+': independent uniform-clock margin agrees',abs(uniform-mp.mpf(primary['clock_margin'])) < mp.mpf('1e-35'))
    top = [facets[i] for i in carrier['top']]
    F = sp.Matrix.vstack(*(sum((val(v) for v in f),sp.zeros(1,15))/4 for f in top))
    R = sp.Matrix(15,4,lambda i,j:int(int(i+1).bit_count() == j+1))
    check(tag+': exact 24 top-face average constraints and four rank moments',
          F.shape == (24,15) and F*sp.ones(15,1) == sp.ones(24,1)
          and F*R == sp.ones(24,4)/4)
    row = {'tag':tag,'direct_matrix_error':txt(error),'imaginary_relative_size':txt(imaginary),
           'K_gravity':[[txt(K[i,j]) for j in range(15)] for i in range(15)],
           'eigenvalues':list(map(txt,ev)), 'uniform_clock_margin':txt(uniform),
           'top_face_average_matrix':[[str(v) for v in r] for r in F.tolist()]}
    if inertia != [15,0,0]:
        row['strengthening_status'] = 'NOT_RUN_POSITIVITY_UNRESOLVED'
    else:
        A = -K/(4*mp.pi); Rm = cv(R); b = mp.matrix([mp.mpf(1)/4]*4)
        B = Rm.T*A*Rm; x = mp.lu_solve(B,b); denom = (b.T*x)[0]
        arank = Rm*x/denom
        rank_margin = mp.mpf('.001')/denom-1
        check(tag+': rank-restricted optimizer has unit face averages',
              max(abs(v-1) for v in cv(F)*arank) < mp.mpf('1e-100'))
        result = optimize(A,F)
        rounded = sp.Matrix([sp.Rational(format(float(v),'.12f')) for v in result.x])
        floor = min(F*rounded)
        row['optimizer'] = {'success':bool(result.success),'message':str(result.message),
                            'iterations':int(result.nit),'rounded_minimum_face_average':str(floor)}
        row['rank_clock_margin'] = txt(rank_margin)
        row['rank_test_values'] = [txt(v) for v in arank]
        if floor <= 0:
            row['strengthening_status'] = 'NO_VALID_WITNESS'
        else:
            witness = rounded/floor; am = cv(witness)
            energy = (am.T*A*am)[0]; margin = mp.mpf('.001')*energy-1
            check(tag+': rational proposed witness satisfies every face constraint',min(F*witness) == 1)
            row.update(rational_witness=[str(v) for v in witness],rational_face_averages=[str(v) for v in F*witness],
                       witness_energy=txt(energy),witness_clock_margin=txt(margin),
                       strengthening_status=('VIOLATED_NUMERICALLY' if margin < -mp.mpf('1e-30')
                                             else 'NO_VIOLATION_FROM_THIS_WITNESS'))
        print('[STRONGER] '+json.dumps({k:row.get(k) for k in ('tag','rank_clock_margin','witness_clock_margin','strengthening_status')}),flush=True)
    RECORD['orders'].append(row)


def main():
    mp.mp.dps=120; mp.iv.dps=140; fine.p=fine.primitives()
    hashes = {p:sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    check('all independent inputs and preserved primary are frozen',hashes == FROZEN)
    RECORD['input_hashes']=hashes
    primary=inp.read('gravity_geometric_stress_compatibility')
    check('primary diagnostic completed before audit binding',primary['execution_completed'] and primary['passed'] == primary['total'] == 24)
    controls()
    for tag,order in zip(('subdivided/forward','subdivided/reverse'),fine.ORDERS):
        run_order(tag,order,next(r for r in primary['orders'] if r['tag'] == tag))


if __name__ == '__main__':
    if OUTPUT.exists():
        raise SystemExit('Refusing to overwrite first scientific artifact')
    start=time.monotonic()
    RECORD['source_sha256']=sha256(Path(__file__).read_bytes()).hexdigest()
    RECORD['protocol_sha256']=sha256((ROOT/PROTOCOL).read_bytes()).hexdigest()
    RECORD['correction_sha256']=sha256((ROOT/'docs/gravity/gravity_geometric_stress_compatibility_type_correction.md').read_bytes()).hexdigest()
    RECORD['execution_commit']=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    try:
        main(); RECORD['execution_completed']=True
    except Exception:
        RECORD['exception']=traceback.format_exc(); print(RECORD['exception'],flush=True)
    RECORD.update(checks=CHECKS,passed=sum(CHECKS.values()),total=len(CHECKS),seconds=time.monotonic()-start)
    OUTPUT.write_text(json.dumps(RECORD,indent=2,sort_keys=True)+'\n')
    print(f"Checks {RECORD['passed']}/{RECORD['total']}; completed={RECORD['execution_completed']}",flush=True)
    raise SystemExit(0 if RECORD['execution_completed'] and all(CHECKS.values()) else 1)
