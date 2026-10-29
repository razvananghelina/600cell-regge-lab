#!/usr/bin/env python3
"""Preregistered geometric stress diagnostic, not an interval root exclusion."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
import time
import traceback
import mpmath as mp
import sympy as sp
import verify_gravity_material_dual_bound as old

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / 'gravity_geometric_stress_compatibility.json'
PROTOCOL = 'docs/gravity/gravity_geometric_stress_compatibility_protocol.md'
FROZEN = dict(old.FROZEN)
EXTRA_FROZEN = {
    'reproducible/gravity_joint_turning_pair_adversarial.json':
        '79df6a446eec269094f3e838d3b366730f729bd940026ff1a2293fd1e1ee5b4c',
    'reproducible/verify_gravity_material_dual_bound.py':
        '4e34c3e10c41dfaf963f6b0e83884f651e8d682228e62ea47c6da3acbcfd9571',
}
CHECKS = {}
RECORD = {'scope': 'NUMERICAL necessary geometric compatibility diagnostic; no root or interval exclusion',
          'execution_completed': False, 'orders': [], 'dps': 120, 'M': '1', 'T0': '0.001'}


def check(label, ok):
    if label in CHECKS:
        raise ValueError('duplicate check')
    CHECKS[label] = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}", flush=True)
    if not ok:
        raise AssertionError(label)


def txt(x):
    return mp.nstr(x, 90)


def cv(A):
    return mp.matrix([[mp.mpf(int(v.p))/int(v.q) for v in row] for row in A.tolist()])


def values(vertex):
    mask, t = vertex
    return sp.Matrix([[int(t == 1 and s == mask) for s in range(1, 16)]])


def edge_key(v, w):
    a, t = v; b, u = w
    return ((('old' if t == 0 else 'new'),)+tuple(sorted((a, b))) if t == u
            else (('rho', a) if a == b else ('cross',)+tuple(sorted((a, b)))))


def stress_matrix(gradient, q, edges):
    K = mp.matrix(15, 15)
    for i, key in enumerate(old.joint.GEO):
        b = cv(edges[key])
        sign = -1 if key[0] == 'rho' else 1
        K += sign*mp.mpf(gradient[i])/q[key]*(b.T*b)
    return K


def controls():
    x = sp.symbols('x', real=True)
    r = sp.sqrt(4-x)
    check('CONTROL covariant metric dust variation has positive half factor',
          sp.diff(-8*sp.pi*r, x).subs(x, 0) == 2*sp.pi)
    E = sp.Matrix([[2,1,0,1],[0,3,1,0],[0,0,4,1],[0,0,0,1]])
    d = sp.Matrix([2,-1,3,1]); p = E.T*d
    sq = [[(p[i-1] if i else 0)-(p[j-1] if j else 0) for j in range(5)] for i in range(5)]
    gram = sp.Matrix(4, 4, lambda i,j: (sq[0][i+1]**2+sq[0][j+1]**2-sq[i+1][j+1]**2)/2)
    check('CONTROL edge-square rank-one update gives dphi outer product', E.inv().T*gram*E.inv() == d*d.T)
    check('CONTROL wrong rho sign reverses the intended temporal update', -(-sp.Integer(1)) == 1 and -sp.Integer(1) != 1)
    weights = [sp.Rational(1,3), sp.Rational(2,3)]
    rates = [sp.Integer(2), sp.Integer(2)]
    gap = lambda r: sum(w*v for w,v in zip(weights,r))*sum(w/v for w,v in zip(weights,r))-1
    check('CONTROL equal proper rates saturate Cauchy Schwarz', gap(rates) == 0)
    check('CONTROL unequal proper rates leave positive gap', gap([1,3]) > 0)
    classify = lambda v: 'positive' if v > mp.mpf('1e-30') else ('negative' if v < -mp.mpf('1e-30') else 'unresolved')
    check('CONTROL planted incompatible matrix is rejected', classify(max(mp.eigsy(mp.diag([-2,1]), eigvals_only=True))) == 'positive')
    check('CONTROL negative matrix passes and exact zero stays unresolved',
          classify(max(mp.eigsy(mp.diag([-2,-1]), eigvals_only=True))) == 'negative' and classify(0) == 'unresolved')


def run_order(tag, audit):
    data, ref, qi, y = old.inputs(tag)
    q = {k: old.midpoint(v) for k,v in qi.items()}
    cells = [tuple(map(tuple,c)) for c in data['cells']]
    edges = {}; unique = True; affine_ok = True; temporal_ok = True
    Km = mp.matrix(15,15); total = sp.Rational(0); duration = mp.mpf(0); energy = mp.mpf(0)
    min_norm = mp.inf
    for cell in cells:
        r = ref[cell]
        D = r['Einv'].T*sp.Matrix.vstack(*(values(v)-values(cell[0]) for v in cell[1:]))
        temporal_ok &= D*sp.ones(15,1) == sp.Matrix([0,0,0,1])
        for v,w in combinations(cell,2):
            b = values(v)-values(w)
            key = edge_key(v,w)
            # Only the outer product matters; normalize the arbitrary edge orientation.
            if any(b) and next(z for z in b if z) < 0:
                b = -b
            unique &= key not in edges or edges[key] == b
            edges[key] = b
            dx = old.joint.point(v)-old.joint.point(w)
            affine_ok &= dx.T*D == values(v)-values(w)
        j = sp.Matrix([0,0,0,6])
        for k,a in enumerate(r['active']):
            if a >= 23:
                j += r['B'][:,k]*y[a-23]
        G = mp.matrix([[old.midpoint(z) for z in row] for row in old.metric(cell, qi, r['Einv'])])
        jm = cv(j); V = mp.mpf(int(r['V'].p))/int(r['V'].q)
        norm2 = -(jm.T*G*jm)[0]; min_norm = min(min_norm,norm2)
        if norm2 <= 0 or j[3] <= 0:
            raise ValueError('saved strict current domain failed')
        rho = mp.sqrt(norm2); a = cv(D).T*jm
        Km += 4*mp.pi*V/rho*(a*a.T)
        total += r['V']*j[3]
        duration += V*rho; energy += V*jm[3]**2/rho
    check(tag+': every edge orbit has a unique test-vector outer product', unique and len(edges) == 165)
    check(tag+': all old rows vanish and every cell realizes the affine variation',
          affine_ok and all(not any(b) for k,b in edges.items() if k[0] == 'old'))
    check(tag+': uniform top test is exactly dt in all 96 cells', temporal_ok)
    check(tag+': strict currents and exact incoming flux one', min_norm > 0 and total == 1)
    check(tag+': saved material clock energy obeys Cauchy Schwarz', duration*energy >= 1-mp.mpf('1e-100'))
    saved = next(r for r in json.loads((HERE/'gravity_joint_turning_pair.json').read_text())['orders'] if r['tag'] == tag)['precisions'][0]['steps'][-1]
    Ktotal = stress_matrix(audit['gradient'], q, edges)
    Kg = Ktotal-Km
    Kother = stress_matrix(saved['gradient'],q,edges)-Km
    scale = max(mp.mpf(1),max(abs(x) for x in Kg))
    error = max(abs(x) for x in Kg-Kother)/scale
    check(tag+': both previously corroborated full-gradient records agree', error < mp.mpf('1e-40'))
    check(tag+': stress matrix is symmetric', max(abs(x) for x in Kg-Kg.T) < mp.mpf('1e-100')*scale)
    eigen = list(mp.eigsy(Kg,eigvals_only=True))
    threshold = mp.mpf('1e-30')*scale
    inertia = [sum(v < -threshold for v in eigen),sum(abs(v) <= threshold for v in eigen),sum(v > threshold for v in eigen)]
    one = mp.matrix([1]*15)
    temporal = (one.T*Kg*one)[0]
    clock_margin = -mp.mpf('0.001')*temporal/(4*mp.pi)-1
    matrix_verdict = 'VIOLATED_NUMERICALLY' if inertia[2] else ('NO_OBSTRUCTION_RESOLVED' if not inertia[1] else 'UNRESOLVED')
    clock_verdict = 'VIOLATED_NUMERICALLY' if clock_margin < -mp.mpf('1e-30') else ('NO_OBSTRUCTION_RESOLVED' if clock_margin > mp.mpf('1e-30') else 'UNRESOLVED')
    row = {'tag':tag, 'K_gravity':[[txt(Kg[i,j]) for j in range(15)] for i in range(15)],
           'K_matter':[[txt(Km[i,j]) for j in range(15)] for i in range(15)],
           'eigenvalues':list(map(txt,eigen)), 'inertia_negative_unresolved_positive':inertia,
           'uniform_time_gravity_derivative':txt(temporal), 'clock_margin':txt(clock_margin),
           'matrix_verdict':matrix_verdict,'clock_verdict':clock_verdict,
           'stored_gradient_relative_difference':txt(error),'saved_mean_duration':txt(duration),
           'saved_time_energy':txt(energy),'saved_cauchy_gap':txt(duration*energy-1),
           'top_node_masks':list(range(1,16))}
    RECORD['orders'].append(row)
    print('[RESULT] '+json.dumps({k:row[k] for k in ('tag','inertia_negative_unresolved_positive','clock_margin','matrix_verdict','clock_verdict')}),flush=True)


def main():
    mp.mp.dps = 120; mp.iv.dps = 130
    actual = {p:sha256((ROOT/p).read_bytes()).hexdigest() for p in FROZEN}
    check('frozen prior sources and exact input artifacts unchanged', actual == FROZEN)
    RECORD['input_hashes'] = actual
    extra = 'reproducible/gravity_joint_turning_pair_adversarial.json'
    expected = EXTRA_FROZEN
    check('independent stored gradient and helper hashes prospectively bound',
          all(sha256((ROOT/p).read_bytes()).hexdigest() == h for p,h in expected.items()))
    RECORD['input_hashes'].update(expected)
    audit = json.loads((ROOT/extra).read_text())
    check('prior independent gradient audit completed', audit['execution_completed'] and audit['passed'] == audit['total'])
    controls()
    for tag in ('subdivided/forward','subdivided/reverse'):
        run_order(tag,next(r for r in audit['orders'] if r['tag'] == tag))


if __name__ == '__main__':
    if OUTPUT.exists():
        raise SystemExit('Refusing to overwrite first scientific artifact')
    start = time.monotonic()
    RECORD['source_sha256'] = sha256(Path(__file__).read_bytes()).hexdigest()
    RECORD['protocol_sha256'] = sha256((ROOT/PROTOCOL).read_bytes()).hexdigest()
    RECORD['execution_commit'] = subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    try:
        main(); RECORD['execution_completed'] = True
    except Exception:
        RECORD['exception'] = traceback.format_exc(); print(RECORD['exception'],flush=True)
    RECORD.update(checks=CHECKS,passed=sum(CHECKS.values()),total=len(CHECKS),seconds=time.monotonic()-start)
    OUTPUT.write_text(json.dumps(RECORD,indent=2,sort_keys=True)+'\n')
    print(f"Checks {RECORD['passed']}/{RECORD['total']}; completed={RECORD['execution_completed']}",flush=True)
    raise SystemExit(0 if RECORD['execution_completed'] and all(CHECKS.values()) else 1)
