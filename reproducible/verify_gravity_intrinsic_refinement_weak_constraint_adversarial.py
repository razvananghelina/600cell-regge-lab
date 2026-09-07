#!/usr/bin/env python3
"""Independent integrals and dihedral-star audit; no primary matrix import.

Prospective extra adversarial control: an affine-invisible redistribution
must show that weak consistency alone does not select the P1 mass measure.
That redistribution is NOT an admissible replacement for exact fine P1
quadrature under the primary protocol's fixed-density hypotheses.
"""

from hashlib import sha256
from itertools import combinations
from math import factorial
import json
from pathlib import Path

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PRIMARY = HERE / "gravity_intrinsic_refinement_weak_constraint.json"
OUTPUT = HERE / "gravity_intrinsic_refinement_weak_constraint_adversarial.json"
CHECKS = {}
Q = sp.Rational


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate check label")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def descend(face):
    if len(face) == 1:
        return [(face,)]
    return [chain+(face,) for sub in combinations(face, len(face)-1)
            for chain in descend(sub)]


def wedge(points, endpoints, opposite):
    a, b = (points[i] for i in endpoints)
    direction = b-a
    directions = []
    for i in opposite:
        v = points[i]-a
        directions.append(v-direction*(mp.fdot(v, direction)/mp.fdot(direction, direction)))
    u, v = directions
    cosine = mp.fdot(u, v)/mp.sqrt(mp.fdot(u, u)*mp.fdot(v, v))
    if not -1 < cosine < 1:
        raise ValueError("degenerate transverse wedge; no clamping permitted")
    return mp.acos(cosine)


def fmt(value):
    return mp.nstr(value, mp.mp.dps-5)


def main():
    x, y, z, s = sp.symbols("x y z s", real=True)
    hats = (1-x-y-z, x, y, z)

    def integrate_tet(expr):
        return sp.integrate(expr, (z, 0, 1-x-y), (y, 0, 1-x), (x, 0, 1))

    volume = integrate_tet(1)
    integrals = [integrate_tet(hat) for hat in hats]
    check("known reference volume and all four hat integrals",
          volume == Q(1, 6) and integrals == [Q(1, 24)]*4)
    nodes = [face for k in range(1, 5) for face in combinations(range(4), k)]
    weights = {face: Q(factorial(len(face))*factorial(4-len(face)), 24)
               *integrals[0]/volume for face in nodes}
    rank_mass = [sum(weights[f] for f in nodes if len(f) == k) for k in range(1, 5)]
    check("factorial chain counts and integrals give four mass quarters",
          rank_mass == [Q(1, 4)]*4 and min(weights.values()) > 0)
    coarse_tests = [sum(weights[f]*Q(int(i in f), len(f)) for f in nodes)
                    for i in range(4)]
    check("all coarse affine moments agree by independent integration",
          coarse_tests == [value/volume for value in integrals])

    left = sp.integrate(1-2*s, (s, 0, Q(1, 2)))
    middle = sp.integrate(2*s, (s, 0, Q(1, 2))) + sp.integrate(2-2*s, (s, Q(1, 2), 1))
    right = sp.integrate(2*s-1, (s, Q(1, 2), 1))
    check("hinge-measure integrals give weights (1/4,1/2,1/4)",
          [left, middle, right] == [Q(1, 4), Q(1, 2), Q(1, 4)])
    a, b = sp.symbols("a b")
    old_integral = sp.integrate((1-s)*a+s*b, (s, 0, 1))
    fine_integral = left*a + middle*(a+b)/2 + right*b
    check("curvature equality holds for an arbitrary coarse affine hinge test",
          sp.expand(fine_integral-old_integral) == 0)
    rank_curvature = [left+right, middle, sp.S.Zero, sp.S.Zero]
    rank_residual = [c-m for c, m in zip(rank_curvature, rank_mass)]
    check("independent integrals imply weak-pass versus fine-fail rank residual",
          rank_residual == [Q(1, 4), Q(1, 4), -Q(1, 4), -Q(1, 4)])
    redistributed = dict(weights)
    redistributed[tuple(range(4))] -= Q(1, 1000)
    for i in range(4):
        redistributed[(i,)] += Q(1, 4000)
    changed_tests = [sum(redistributed[f]*Q(int(i in f), len(f)) for f in nodes)
                     for i in range(4)]
    check("positive changed fine masses can preserve every coarse affine test",
          min(redistributed.values()) > 0 and redistributed != weights
          and changed_tests == coarse_tests and sum(redistributed.values()) == 1)
    check("the affine-invisible redistribution fails the exact fine-center hat integral",
          redistributed[tuple(range(4))] != weights[tuple(range(4))])

    chains = descend(tuple(range(4)))
    all_edges = sorted({tuple(sorted(pair, key=lambda f: (len(f), f)))
                        for chain in chains for pair in combinations(chain, 2)})
    check("recursive geometry has 24 children and all 50 fine edges",
          len(set(chains)) == 24 and len(all_edges) == 50)
    geometry = []
    for dps in (80, 120):
        with mp.workdps(dps):
            tolerance = mp.mpf("1e-65" if dps == 80 else "1e-105")
            for mirror in (1, -1):
                parent = [mp.matrix(p) for p in (
                    (0, 0, 0), (2*mirror, 0, 0),
                    (mp.mpf(mirror)/3, 3, 0), (mp.mpf(mirror)/5, mp.mpf(2)/7, 4))]
                points = {face: sum((parent[i] for i in face), mp.zeros(3, 1))/len(face)
                          for face in nodes}
                child_volumes = []
                sums = {edge: mp.mpf(0) for edge in all_edges}
                for chain in chains:
                    tetra = [points[face] for face in chain]
                    basis = mp.matrix([[tetra[j][i]-tetra[0][i] for j in (1, 2, 3)]
                                       for i in range(3)])
                    child_volumes.append(abs(mp.det(basis))/6)
                    for p, q in combinations(range(4), 2):
                        edge = tuple(sorted((chain[p], chain[q]), key=lambda f: (len(f), f)))
                        others = [i for i in range(4) if i not in (p, q)]
                        sums[edge] += wedge(tetra, (p, q), others)
                errors = {2: [], 3: [], 4: []}
                for edge, angle in sums.items():
                    size = len(edge[1])
                    if size == 2:
                        endpoints = edge[1]
                        expected = wedge(parent, endpoints, [i for i in range(4) if i not in endpoints])
                    else:
                        expected = mp.pi if size == 3 else 2*mp.pi
                    errors[size].append(abs(angle-expected))
                prefix = f"{dps} digits mirror {mirror}"
                check(prefix+": child volumes partition the known volume four",
                      min(child_volumes) > 0
                      and abs(sum(child_volumes)-4) < tolerance
                      and max(abs(v-mp.mpf(1)/6) for v in child_volumes) < tolerance)
                for size, count, title in ((2, 12, "old hinge half-edges"),
                                            (3, 24, "parent-face interior edges"),
                                            (4, 14, "parent-interior edges")):
                    check(prefix+": correct angle sums on all "+title,
                          len(errors[size]) == count and max(errors[size]) < tolerance)
                corrupted_error = errors[4][0]+mp.mpf("0.001")
                check(prefix+": a corrupted child angle fails the unchanged star gate",
                      corrupted_error > tolerance)
                geometry.append({"digits": dps, "mirror": mirror,
                                 "edge_error_maxima": {str(k): fmt(max(v)) for k, v in errors.items()},
                                 "volume_error": fmt(abs(sum(child_volumes)-4))})

    # The primary artifact is consulted only after independent construction.
    check("primary artifact is the committed 17-of-17 certificate",
          sha256(PRIMARY.read_bytes()).hexdigest()
          == "71c64583afa3eadc09094575d0131963cad37e6030821f97e45da9f8aaf94441")
    primary = json.loads(PRIMARY.read_text())
    check("independent rank vectors corroborate the committed primary",
          primary["normalized_rank_mass"] == list(map(str, rank_mass))
          and primary["normalized_rank_curvature"] == list(map(str, rank_curvature))
          and primary["normalized_rank_residual"] == list(map(str, rank_residual))
          and primary["exact_matrix_residuals_zero"] is True)
    payload = {
        "protocol_commit": "9be4736", "primary_artifact_commit": "90b2853",
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "outcome": ("WEAK_RESTRICTION_AND_FINE_OBSTRUCTION_CORROBORATED"
                    if all(CHECKS.values()) else "OPEN_ADVERSARIAL_DISAGREEMENT"),
        "checks": CHECKS, "passed": sum(CHECKS.values()), "total": len(CHECKS),
        "geometry": geometry,
        "normalized_rank_mass": list(map(str, rank_mass)),
        "normalized_rank_curvature": list(map(str, rank_curvature)),
        "normalized_rank_residual": list(map(str, rank_residual)),
        "affine_invisible_mass_control": {"center_change": "-1/1000", "each_old_vertex_change": "1/4000",
                                          "admissible_for_fixed_fine_P1_measure": False},
        "interpretation": "Standard hinge measure and P1 identities; no evolved solution or new physical law",
    }
    OUTPUT.write_text(json.dumps(payload, indent=2)+"\n")
    print(f"{payload['outcome']}: {payload['passed']}/{payload['total']}", flush=True)
    return 0 if all(CHECKS.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
