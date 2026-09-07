#!/usr/bin/env python3
"""Exact mass and curvature-functional restriction, not refined dynamics."""

from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PROTOCOL = ROOT / "docs/gravity/gravity_intrinsic_refinement_weak_constraint_protocol.md"
OUTPUT = HERE / "gravity_intrinsic_refinement_weak_constraint.json"
CHECKS = {}
Q = sp.Rational


def check(label, condition):
    if label in CHECKS:
        raise ValueError("duplicate check label")
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def faces(tet):
    return [tuple(s) for k in range(1, 5) for s in combinations(tet, k)]


def flags(tet):
    return [tuple(tuple(sorted(p[:k])) for k in range(1, 5))
            for p in permutations(tet)]


def enc(matrix):
    return [[str(x) for x in row] for row in matrix.tolist()]


def main():
    # Reference geometry: determinant ratios, not assumed child volumes.
    ref = sp.eye(4)
    reference_flags = flags(tuple(range(4)))
    determinants = []
    for flag in reference_flags:
        bary = sp.Matrix.hstack(*[
            sum((ref[:, i] for i in face), sp.zeros(4, 1))/len(face)
            for face in flag
        ])
        determinants.append(abs(bary.det()))
    check("24 distinct full reference face chains",
          len(set(reference_flags)) == 24)
    check("all child determinant volume ratios equal 1/24",
          set(determinants) == {Q(1, 24)})
    check("positive child volumes partition the reference tetrahedron",
          min(determinants) > 0 and sum(determinants) == 1)

    tets = list(combinations(range(5), 4))
    edges = list(combinations(range(5), 2))
    nodes = sorted({s for t in tets for s in faces(t)}, key=lambda s: (len(s), s))
    index = {s: i for i, s in enumerate(nodes)}
    P = sp.Matrix([[Q(int(v in s), len(s)) for v in range(5)] for s in nodes])
    Mc = sp.Matrix([[Q(int(v in t), 4) for t in tets] for v in range(5)])
    Mf = sp.zeros(len(nodes), len(tets))
    for j, tet in enumerate(tets):
        for flag in flags(tet):
            for face in flag:
                Mf[index[face], j] += Q(1, 96)
    Cc, Cf = sp.zeros(5, len(edges)), sp.zeros(len(nodes), len(edges))
    for j, (a, b) in enumerate(edges):
        Cc[a, j] = Cc[b, j] = Q(1, 2)
        Cf[index[(a,)], j] = Cf[index[(b,)], j] = Q(1, 4)
        Cf[index[(a, b)], j] = Q(1, 2)

    check("closed 4-simplex boundary has 5 parents and 30 subdivision nodes",
          len(tets) == 5 and len(nodes) == 30
          and all(sum(set(f) <= set(t) for t in tets) == 2
                  for f in combinations(range(5), 3)))
    check("test inclusion preserves constants and every retained vertex",
          P*sp.ones(5, 1) == sp.ones(30, 1)
          and P[:5, :] == sp.eye(5))
    check("full mass matrix restriction is exact for arbitrary parent masses",
          P.T*Mf == Mc)
    check("full curvature matrix restriction is exact for arbitrary hinge weights",
          P.T*Cf == Cc)
    check("each parent gives exactly one quarter of its mass to each new rank",
          all(sum(Mf[i, j] for i, s in enumerate(nodes) if len(s) == k) == Q(1, 4)
              for k in range(1, 5) for j in range(5)))
    check("each hinge gives curvature rank fractions (1/2,1/2,0,0)",
          all(sum(Cf[i, j] for i, s in enumerate(nodes) if len(s) == k) == value
              for k, value in enumerate((Q(1, 2), Q(1, 2), 0, 0), 1)
              for j in range(10)))

    # Normalized K/(8*pi) coefficients; actual regular boundary rescaling
    # realizes the common positive hinge weight. No 600-cell root is solved.
    c, b = sp.ones(10, 1)/10, sp.ones(5, 1)/5
    mc, mf = Mc*b, Mf*b
    kc, kf = Cc*c, Cf*c
    residual = kf-mf
    check("known regular closed control satisfies all coarse constraints",
          kc == mc and sum(mc) == 1 and set(mc) == {Q(1, 5)})
    check("fine P1 mass is strictly positive and exactly conserved",
          min(mf) > 0 and sum(mf) == sum(mc) == 1)
    check("fine control has a nonzero residual but every coarse P1 test vanishes",
          residual != sp.zeros(30, 1) and P.T*residual == sp.zeros(5, 1))
    rank_mass = [sum(mf[i] for i, s in enumerate(nodes) if len(s) == k)
                 for k in range(1, 5)]
    rank_curvature = [sum(kf[i] for i, s in enumerate(nodes) if len(s) == k)
                      for k in range(1, 5)]
    rank_residual = [k-m for k, m in zip(rank_curvature, rank_mass)]
    check("normalized residual rank sums are (1/4,1/4,-1/4,-1/4)",
          rank_residual == [Q(1, 4), Q(1, 4), -Q(1, 4), -Q(1, 4)]
          and sum(rank_residual) == 0)
    center = index[tets[0]]
    new_hat = sp.eye(30)[:, center]
    check("a new center test detects the failure and is outside the coarse test image",
          residual[center] == -Q(1, 20)
          and P.row_join(new_hat).rank() == P.rank()+1)
    arbitrary_c = sp.Matrix([(-1)**j*Q(j+1, 17) for j in range(10)])
    arbitrary_b = sp.Matrix([Q(j+1, 19) for j in range(5)])
    check("unequal off-shell matter and signed curvature obey residual restriction",
          P.T*(Cf*arbitrary_c-Mf*arbitrary_b)
          == Cc*arbitrary_c-Mc*arbitrary_b)
    bad_mass = mf.copy()
    bad_mass[index[tets[0]]] += Q(1, 1000)
    bad_mass[index[tets[1]]] -= Q(1, 1000)
    check("total-preserving positive mass corruption fails the affine dictionary",
          min(bad_mass) > 0 and sum(bad_mass) == 1 and P.T*bad_mass != mc)
    bad_curvature = Cf.copy()
    bad_curvature[0, 0] *= 2
    check("omitting the half-edge factor fails curvature restriction",
          P.T*bad_curvature != Cc)

    payload = {
        "protocol_commit": "9be4736",
        "protocol_sha256": sha256(PROTOCOL.read_bytes()).hexdigest(),
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "outcome": ("EXACT_WEAK_RESTRICTION_NOT_FINE_STATIONARITY"
                    if all(CHECKS.values()) else "OPEN_CHECK_FAILURE"),
        "checks": CHECKS, "passed": sum(CHECKS.values()), "total": len(CHECKS),
        "scope": "Spatial intrinsic subdivision with fixed metric and parent-constant density; no dynamics",
        "fine_nodes": [list(s) for s in nodes], "parent_tetrahedra": tets,
        "parent_edges": edges,
        "test_prolongation_P": enc(P), "mass_coarse": enc(Mc),
        "mass_fine": enc(Mf), "curvature_coarse": enc(Cc), "curvature_fine": enc(Cf),
        "normalized_rank_mass": list(map(str, rank_mass)),
        "normalized_rank_curvature": list(map(str, rank_curvature)),
        "normalized_rank_residual": list(map(str, rank_residual)),
        "control_fine_residual": list(map(str, residual)),
        "exact_matrix_residuals_zero": P.T*Mf == Mc and P.T*Cf == Cc,
        "strong_fine_solution": False,
        "generalization": "Local affine volume and hinge identities assemble on every declared closed tetrahedral carrier",
    }
    OUTPUT.write_text(json.dumps(payload, indent=2)+"\n")
    print(f"{payload['outcome']}: {payload['passed']}/{payload['total']}", flush=True)
    return 0 if all(CHECKS.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
