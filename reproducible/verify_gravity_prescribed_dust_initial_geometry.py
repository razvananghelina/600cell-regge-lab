#!/usr/bin/env python3
"""Prospective prescribed-mass initial metric solve; not a dynamics theorem."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = HERE / "gravity_prescribed_dust_initial_geometry.json"
PROTOCOL_COMMIT = "887169c"
FROZEN = {
    "docs/gravity/gravity_prescribed_dust_initial_geometry_protocol.md":
        "19b64a2f6cd8c25d1745decd587b48d1ed77b3a7379cf91bab05ec42d6c6107a",
    "reproducible/gravity_600cell_refined_canonical_map_feasibility.json":
        "ab6209bc745b4c988b59b8c0416522dd2e4a434f17f4cfd596df817bb48ff02e",
    "reproducible/gravity_600cell_refined_local_curvature_mass.json":
        "180010a79177ba16620ebea9847443c57a7a6d2d8a3df71ad6ecb83f454ef091",
}
PAIRS = tuple(combinations(range(4), 2))
RANK_SIZES = (120, 720, 1200, 600)
CHAMBERS = 14400
CHECKS = {}


def check(label, condition):
    CHECKS[label] = bool(condition)
    print(f"[{'PASS' if condition else 'FAIL'}] {label}", flush=True)


def fmt(value, digits=None):
    return mp.nstr(value, digits or mp.mp.dps - 5, strip_zeros=False)


def norm(values):
    return max(abs(value) for value in values)


def projected_lengths():
    c = (1 + mp.sqrt(5)) / 4
    return {
        (r, s): mp.sqrt(2 - 2 * (r+1) * (1+s*c)
                       / mp.sqrt((r+1)*(1+r*c)*(s+1)*(1+s*c)))
        for r, s in PAIRS
    }


def spatial(lengths, populations):
    squared = mp.matrix(4)
    for (r, s), length in lengths.items():
        if not mp.isfinite(length) or mp.im(length) or length <= 0:
            raise ValueError("nonpositive or nonreal edge")
        squared[r, s] = squared[s, r] = length**2
    gram = mp.matrix([
        [(squared[3, r]+squared[3, s]-squared[r, s])/2
         for s in range(3)] for r in range(3)
    ])
    minors = [mp.det(gram[:k, :k]) for k in (1, 2, 3)]
    if min(minors) <= 0:
        raise ValueError("tetrahedron outside positive Gram domain")
    inverse = gram**-1
    normals = [mp.matrix(v) for v in
               ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1))]

    def inner(r, s):
        return (normals[r].T * inverse * normals[s])[0]

    angles, deficits, pair_curvature = {}, {}, {}
    for pair in PAIRS:
        r, s = [i for i in range(4) if i not in pair]
        cosine = -inner(r, s) / mp.sqrt(inner(r, r)*inner(s, s))
        if not -1 < cosine < 1:
            raise ValueError("noninterior dihedral cosine; no clamping")
        angles[pair] = mp.acos(cosine)
        deficits[pair] = 2*mp.pi - (CHAMBERS // populations[pair])*angles[pair]
        pair_curvature[pair] = populations[pair]*lengths[pair]*deficits[pair]
    ranks = [mp.fsum(pair_curvature[p]/2 for p in PAIRS if r in p)
             for r in range(4)]
    triangle_margin = min(
        squared[a, b]**mp.mpf("0.5") + squared[b, c]**mp.mpf("0.5")
        - squared[a, c]**mp.mpf("0.5")
        for a in range(4) for b in range(4) for c in range(4)
        if len({a, b, c}) == 3
    )
    return {
        "gram": gram, "minors": minors, "angles": angles,
        "deficits": deficits, "rank_curvatures": ranks,
        "total_curvature": mp.fsum(ranks),
        "volume": CHAMBERS*mp.sqrt(minors[2])/6,
        "triangle_margin": triangle_margin,
    }


def conformal_lengths(x, reference):
    psi = [mp.exp(value) for value in x]
    return {p: reference[p]*((psi[p[0]]+psi[p[1]])/2)**2 for p in PAIRS}


def constraints(x, reference, populations):
    geometry = spatial(conformal_lengths(x, reference), populations)
    return mp.matrix([value/(2*mp.pi)-1 for value in geometry["rank_curvatures"]])


def derivative(x, reference, populations):
    return mp.matrix([
        [mp.diff(lambda t: constraints(
            [t if k == j else x[k] for k in range(4)], reference, populations
        )[i], x[j]) for j in range(4)] for i in range(4)
    ])


def solve(seed, reference, populations, gate):
    x = mp.matrix(seed)
    history = []
    for iteration in range(41):
        f = constraints(x, reference, populations)
        residual = norm(f)
        history.append(fmt(residual))
        if residual < gate:
            return x, history, None
        if iteration == 40:
            return x, history, "maximum Newton updates reached"
        step = mp.lu_solve(derivative(x, reference, populations), -f)
        accepted = False
        for halvings in range(31):
            candidate = x + step/mp.mpf(2)**halvings
            try:
                if norm(constraints(candidate, reference, populations)) < residual:
                    x = candidate
                    accepted = True
                    break
            except (ValueError, ZeroDivisionError):
                pass
        if not accepted:
            return x, history, "no admissible descending Newton step"
    raise AssertionError("unreachable")


def main():
    hashes = {path: sha256((ROOT/path).read_bytes()).hexdigest() for path in FROZEN}
    check("all frozen input and protocol hashes match", hashes == FROZEN)
    metadata = json.loads((HERE/"gravity_600cell_refined_canonical_map_feasibility.json").read_text())
    layer = metadata["levels"]["projected_barycentric"]
    populations = {p: layer["colour_pair_edge_populations"][f"{p[0]}-{p[1]}"] for p in PAIRS}
    check("fixed rank and edge incidence counts cover the carrier",
          tuple(layer["colour_class_sizes"]) == RANK_SIZES
          and sum(populations.values()) == 17040
          and all(CHAMBERS % n == 0 for n in populations.values()))
    masses = [Fraction(1, 4*n) for n in RANK_SIZES]
    volumes_in_tet_units = [Fraction(CHAMBERS, 4*n) for n in RANK_SIZES]
    check("prescribed vertex masses sum exactly to one",
          sum(n*m for n, m in zip(RANK_SIZES, masses)) == 1)
    check("P1 density is exactly uniform for any congruent chamber volume",
          {m/v for m, v in zip(masses, volumes_in_tet_units)} == {Fraction(1, CHAMBERS)})
    old = json.loads((HERE/"gravity_600cell_refined_local_curvature_mass.json").read_text())
    records, selected = [], {}
    for dps in (80, 120):
        with mp.workdps(dps):
            gate = mp.mpf("1e-60" if dps == 80 else "1e-100")
            regular = spatial({p: mp.mpf(1) for p in PAIRS}, populations)
            check(f"{dps}: known regular tetrahedron angles and volume",
                  max(abs(a-mp.acos(mp.mpf(1)/3)) for a in regular["angles"].values()) < gate
                  and abs(regular["volume"]/CHAMBERS-mp.sqrt(2)/12) < gate)
            regular_epsilon = 2*mp.pi-5*mp.acos(mp.mpf(1)/3)
            regular_vertex_K = 12*regular_epsilon/2
            check(f"{dps}: regular 600-cell known uniform vertex balance",
                  regular_vertex_K > 0 and abs(120*regular_vertex_K-720*regular_epsilon) < gate)
            unit = projected_lengths()
            base = spatial(unit, populations)
            fractions = [k/base["total_curvature"] for k in base["rank_curvatures"]]
            check(f"{dps}: independent geometry recovers old committed curvature fractions",
                  max(abs(x-mp.mpf(y)) for x, y in zip(
                      fractions, old["selected_rank_matter"]["fractions"])) < mp.mpf("1e-68"))
            reference = {p: 8*mp.pi/base["total_curvature"]*unit[p] for p in PAIRS}
            base_f = constraints([mp.mpf(0)]*4, reference, populations)
            check(f"{dps}: unchanged projected metric fails prescribed local masses",
                  norm(base_f) > mp.mpf("0.1") and abs(mp.fsum(base_f)) < gate)
            seeds = [
                ("unit", [mp.mpf(0)]*4),
                ("three_quarters", [mp.log(mp.mpf(3)/4)]*4),
                ("five_quarters", [mp.log(mp.mpf(5)/4)]*4),
                ("alternating", [mp.mpf(s)/100 for s in (1, -1, 1, -1)]),
            ]
            candidates = []
            if all(CHECKS.values()):
                for name, seed in seeds:
                    print(f"[INFO] prescribed metric: {dps} digits, seed {name}", flush=True)
                    try:
                        x, history, error = solve(seed, reference, populations, gate)
                        record = {"dps": dps, "seed": name, "status": "ROOT" if error is None else "OPEN",
                                  "error": error, "updates": len(history)-1, "residual_history": history,
                                  "log_psi": [fmt(z) for z in x]}
                        if error is None:
                            candidates.append((name, x))
                    except Exception as exc:
                        record = {"dps": dps, "seed": name, "status": "OPEN", "error": repr(exc)}
                    records.append(record)
            check(f"{dps}: at least one preregistered seed finds an admissible numerical root", bool(candidates))
            if not candidates:
                continue
            # First successful frozen seed, not selected by a physical target.
            name, x = candidates[0]
            lengths = conformal_lengths(x, reference)
            geometry = spatial(lengths, populations)
            jacobian = derivative(x, reference, populations)
            singular_values = list(mp.svd_r(jacobian, compute_uv=False))
            f = constraints(x, reference, populations)
            check(f"{dps}: all four local constraints satisfy the fixed gate", norm(f) < gate)
            check(f"{dps}: chamber metric is nondegenerate with positive triangle margins",
                  min(geometry["minors"]) > 0 and geometry["triangle_margin"] > 0)
            common_scale_error = norm(jacobian*mp.matrix([1]*4)-2*(f+mp.matrix([1]*4)))
            check(f"{dps}: exact common conformal scale derivative is reproduced", common_scale_error < gate)
            direction = mp.matrix([mp.mpf(1)/7, -mp.mpf(2)/7, mp.mpf(3)/7, -mp.mpf(1)/7])
            step = mp.mpf("1e-12")
            fd = (constraints(x+step*direction, reference, populations)
                  - constraints(x-step*direction, reference, populations))/(2*step)
            fd_error = norm(fd-jacobian*direction)/max(mp.mpf(1), norm(jacobian*direction))
            check(f"{dps}: fixed-step directional derivative agrees", fd_error < mp.mpf("1e-20"))
            scale = mp.mpf(3)/2
            scaled = spatial({p: scale*l for p, l in lengths.items()}, populations)
            check(f"{dps}: mass and length covariance holds without a fixed radius",
                  norm([k/(2*mp.pi*scale)-1 for k in scaled["rank_curvatures"]]) < 10*gate)
            wrong_masses = [mp.mpf(1)/4+mp.mpf(1)/100, mp.mpf(1)/4-mp.mpf(1)/100,
                            mp.mpf(1)/4, mp.mpf(1)/4]
            wrong = [geometry["rank_curvatures"][r]/(8*mp.pi)-wrong_masses[r] for r in range(4)]
            check(f"{dps}: conserved but corrupted rank masses fail local constraints", norm(wrong) > mp.mpf("0.009"))
            selected[str(dps)] = {
                "seed": name, "psi": [fmt(mp.exp(z)) for z in x],
                "log_psi": [fmt(z) for z in x],
                "edge_lengths": {f"{p[0]}-{p[1]}": fmt(l) for p, l in lengths.items()},
                "reference_edge_lengths": {f"{p[0]}-{p[1]}": fmt(l) for p, l in reference.items()},
                "deficits": {f"{p[0]}-{p[1]}": fmt(v) for p, v in geometry["deficits"].items()},
                "rank_curvatures": [fmt(k) for k in geometry["rank_curvatures"]],
                "per_vertex_curvature_residual": [fmt((geometry["rank_curvatures"][r]-2*mp.pi)/n)
                                                  for r, n in enumerate(RANK_SIZES)],
                "total_mass": "1", "rank_masses": ["1/4"]*4,
                "per_vertex_masses": [str(m) for m in masses],
                "volume": fmt(geometry["volume"]),
                "radius": fmt((geometry["volume"]/(2*mp.pi**2))**(mp.mpf(1)/3)),
                "density": fmt(1/geometry["volume"]),
                "gram_minors": [fmt(z) for z in geometry["minors"]],
                "triangle_margin": fmt(geometry["triangle_margin"]),
                "maximum_relative_constraint_residual": fmt(norm(f)),
                "jacobian_singular_values": [fmt(s) for s in singular_values],
                "jacobian_condition": fmt(max(singular_values)/min(singular_values)),
                "fixed_step_derivative_error": fmt(fd_error),
                "successful_seed_log_spread": fmt(max(norm(other-x) for _, other in candidates)),
            }
    with mp.workdps(120):
        compatible = "80" in selected and "120" in selected
        discrepancy = mp.inf
        if compatible:
            discrepancy = norm([mp.mpf(a)-mp.mpf(b) for a, b in
                                zip(selected["80"]["log_psi"], selected["120"]["log_psi"])])
        check("both precisions independently reach the same numerical initial metric",
              compatible and discrepancy < mp.mpf("1e-50"))
        precision_error = fmt(discrepancy)
    passed = sum(CHECKS.values())
    result = {
        "protocol_commit": PROTOCOL_COMMIT, "input_sha256": hashes,
        "checks": CHECKS, "passed": passed, "total": len(CHECKS),
        "outcome": "PRESCRIBED_DUST_INITIAL_METRIC_PRIMARY_CANDIDATE" if passed == len(CHECKS) else "PRESCRIBED_DUST_INITIAL_METRIC_OPEN",
        "acceptance": "PENDING_INDEPENDENT_4D_ACTION_CHECK",
        "ansatz_status": "STRUCTURAL: known conformal interpolation, not uniquely selected",
        "formal_interval_existence_claimed": False, "global_uniqueness_claimed": False,
        "evolution_or_free_fall_claimed": False, "full_suite_run": False,
        "mass_adjusted_after_solve": False, "records": records,
        "selected": selected, "precision_log_discrepancy": precision_error,
    }
    OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    print(f"RESULT: {passed}/{len(CHECKS)}; {result['outcome']}", flush=True)
    raise SystemExit(0 if passed == len(CHECKS) else 1)


if __name__ == "__main__":
    main()
