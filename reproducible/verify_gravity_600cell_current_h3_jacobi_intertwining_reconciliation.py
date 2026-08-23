#!/usr/bin/env python3
"""Reconcile the two frozen intrinsic-H3/Jacobi intertwining censuses.

This verifier performs no matrix calculation.  It tests whether the primary
operator-norm route and the mechanically distinct adversarial entrywise route
contain a common, independently resolved nonzero-commutator cell.

Reconciliation protocol commit: f11b542.
"""

from __future__ import annotations

import ast
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

PROTOCOL = ROOT / "docs/gravity/gravity_600cell_current_h3_jacobi_intertwining_reconciliation_protocol.md"
PRIMARY_JSON = HERE / "gravity_600cell_current_h3_jacobi_intertwining_corrected.json"
PRIMARY_SOURCE = HERE / "verify_gravity_600cell_current_h3_jacobi_intertwining.py"
ADVERSARIAL_JSON = HERE / "gravity_600cell_current_h3_jacobi_intertwining_adversarial_corrected.json"
ADVERSARIAL_SOURCE = HERE / "verify_gravity_600cell_current_h3_jacobi_intertwining_adversarial.py"
RUN_ALL = HERE / "run_all.py"
OUTPUT = HERE / "gravity_600cell_current_h3_jacobi_intertwining_reconciliation.json"

PROTOCOL_COMMIT = "f11b542"
PRIMARY_ARTIFACT_COMMIT = "616050a"
ADVERSARIAL_ARTIFACT_COMMIT = "18af998"
EXPECTED_HASHES = {
    "protocol": "864edc7f11d40007bdbc409f19cf1ac550dc52fdee53d4cdc1b48610d4623da0",
    "primary_json": "1e5a01b8bb2892a5518f717b7a7667a1a4ce834a5361183da55392504d7dd388",
    "primary_source": "5494c4b86a6be73b93b168b1fff0a928a0b01189d5806f432b6fa48aac9063b3",
    "adversarial_json": "7187d5bae031a524c6cef09977947f9a48a2b743f48085cf76c5f4293a85987d",
    "adversarial_source": "707d010206ecedb38341b8e82d39a60c8533530ed952d6857c9ad6cb23374bee",
}
EXPECTED_PRIMARY_COUNTS = {
    "COMMUTES_CONSISTENT": 8,
    "INTERTWINING_OPEN": 24,
    "MIXING_RESOLVED": 24,
}
EXPECTED_ADVERSARIAL_COUNTS = {
    "ENTRYWISE_MIXING_RESOLVED": 52,
    "ENTRYWISE_OPEN": 4,
}
EXPECTED_PRIMARY_OUTCOME = "CURRENT_H3_JACOBI_INTERTWINING_OPEN"
EXPECTED_ADVERSARIAL_OUTCOME = "ADVERSARIAL_H3_JACOBI_INTERTWINING_OPEN"
EXPECTED_CELLS = 56
tests = 0
passed = 0


def check(label: str, condition: object, detail: str = "") -> bool:
    global tests, passed
    tests += 1
    ok = bool(condition)
    passed += int(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}", flush=True)
    if detail:
        print(f"       {detail}", flush=True)
    return ok


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def registry_inventory(path: Path) -> tuple[list[str], list[str]]:
    tree = ast.parse(path.read_text(), filename=str(path))
    scripts = None
    for node in tree.body:
        if not isinstance(node, ast.Assign):
            continue
        if any(
            isinstance(target, ast.Name) and target.id == "scripts"
            for target in node.targets
        ):
            scripts = ast.literal_eval(node.value)
            break
    if scripts is None:
        raise RuntimeError("run_all.py has no literal scripts registry")
    counts = Counter(scripts)
    duplicates = sorted(name for name, count in counts.items() if count != 1)
    return scripts, duplicates


def cell_key(record: dict[str, object]) -> tuple[str, int, str]:
    return (
        str(record["pair"]),
        int(record["sector_index"]),
        str(record["operator"]),
    )


def label_schedule(records: list[dict[str, object]]) -> dict[tuple[int, str], set[str]]:
    labels: dict[tuple[int, str], set[str]] = defaultdict(set)
    for record in records:
        labels[(int(record["sector_index"]), str(record["operator"]))].add(
            str(record["label"])
        )
    return labels


def resolved_keys(
    records: list[dict[str, object]], label: str
) -> set[tuple[str, int, str]]:
    return {
        cell_key(record)
        for record in records
        if record.get("label") == label
    }


print("=" * 78)
print("CURRENT H3/JACOBI UNIVERSAL-INTERTWINING RECONCILIATION")
print("=" * 78)

hashes = {
    "protocol": sha256(PROTOCOL),
    "primary_json": sha256(PRIMARY_JSON),
    "primary_source": sha256(PRIMARY_SOURCE),
    "adversarial_json": sha256(ADVERSARIAL_JSON),
    "adversarial_source": sha256(ADVERSARIAL_SOURCE),
}
primary = json.loads(PRIMARY_JSON.read_text())
adversarial = json.loads(ADVERSARIAL_JSON.read_text())
primary_records = list(primary.get("records", []))
adversarial_records = list(adversarial.get("records", []))
scripts, registry_duplicates = registry_inventory(RUN_ALL)
verifier_name = Path(__file__).name

provenance_ok = hashes == EXPECTED_HASHES
check("all preregistered inputs have their frozen hashes", provenance_ok, str(hashes))

registration_ok = scripts.count(verifier_name) == 1 and not registry_duplicates
check(
    "the reconciliation verifier is registered exactly once and the registry has no duplicates",
    registration_ok,
    f"count={scripts.count(verifier_name)}, duplicates={registry_duplicates}",
)

inherited_ok = bool(
    primary.get("outcome") == EXPECTED_PRIMARY_OUTCOME
    and primary.get("passed") == primary.get("tests") == 15
    and primary.get("label_counts") == EXPECTED_PRIMARY_COUNTS
    and adversarial.get("outcome") == EXPECTED_ADVERSARIAL_OUTCOME
    and adversarial.get("passed") == adversarial.get("tests") == 12
    and adversarial.get("label_counts") == EXPECTED_ADVERSARIAL_COUNTS
)
check("both frozen censuses passed and retain their disclosed OPEN outcomes", inherited_ok)

primary_keys = [cell_key(record) for record in primary_records]
adversarial_keys = [cell_key(record) for record in adversarial_records]
cell_universe_ok = bool(
    len(primary_keys) == len(set(primary_keys)) == EXPECTED_CELLS
    and len(adversarial_keys) == len(set(adversarial_keys)) == EXPECTED_CELLS
    and set(primary_keys) == set(adversarial_keys)
)
check(
    "both artifacts contain the same 56 unique mandatory cells",
    cell_universe_ok,
    f"primary={len(primary_keys)}/{len(set(primary_keys))}, "
    f"adversarial={len(adversarial_keys)}/{len(set(adversarial_keys))}",
)

primary_schedule = label_schedule(primary_records)
adversarial_schedule = label_schedule(adversarial_records)
schedule_ok = bool(
    len(primary_schedule) == len(adversarial_schedule) == 14
    and all(len(labels) == 1 for labels in primary_schedule.values())
    and all(len(labels) == 1 for labels in adversarial_schedule.values())
    and primary.get("schedule_disagreements") == {}
    and adversarial.get("schedule_disagreements") == {}
)
check("each fixed sector/operator label is stable across all four schedules", schedule_ok)

primary_firewall = primary.get("target_firewall", {})
adversarial_firewall = adversarial.get("mechanical_firewall", {})
firewall_ok = bool(
    primary_firewall.get("mandatory_cells") == EXPECTED_CELLS
    and all(
        primary_firewall.get(field) is False
        for field in (
            "continuum_harmonic_loaded",
            "desired_degeneracy_loaded",
            "fitted_graph_weight_loaded",
            "particle_input_loaded",
            "polarization_target_loaded",
            "recurrence_eigenvalue_loaded",
            "speed_or_planck_loaded",
        )
    )
    and adversarial_firewall.get("mandatory_cells") == EXPECTED_CELLS
    and adversarial_firewall.get("working_precisions") == [100, 160]
    and all(
        adversarial_firewall.get(field) is False
        for field in (
            "continuum_or_speed_target_loaded",
            "eigenvalue_target_loaded",
            "helmert_basis_used",
            "operator_norm_used",
            "scalar_complete_matrix_error_used",
            "svd_used",
        )
    )
)
check("physics-target and mechanical-independence firewalls remain intact", firewall_ok)

primary_resolved = resolved_keys(primary_records, "MIXING_RESOLVED")
adversarial_resolved = resolved_keys(
    adversarial_records, "ENTRYWISE_MIXING_RESOLVED"
)
witness_keys = primary_resolved & adversarial_resolved

primary_by_key = {cell_key(record): record for record in primary_records}
adversarial_by_key = {cell_key(record): record for record in adversarial_records}
witnesses = []
for key in sorted(witness_keys):
    primary_record = primary_by_key[key]
    adversarial_record = adversarial_by_key[key]
    witnesses.append({
        "pair": key[0],
        "sector_index": key[1],
        "operator": key[2],
        "primary_margin": primary_record["margin"],
        "adversarial_maximum_ratio": adversarial_record["maximum_ratio"],
    })

margins_ok = bool(
    all(float(record["primary_margin"]) > 100.0 for record in witnesses)
    and all(float(record["adversarial_maximum_ratio"]) > 100.0 for record in witnesses)
)
check(
    "every common resolved witness exceeds both preregistered 100x bands",
    margins_ok,
    f"common_witnesses={len(witnesses)}",
)

primary_reversed = resolved_keys(
    list(reversed(primary_records)), "MIXING_RESOLVED"
)
adversarial_reversed = resolved_keys(
    list(reversed(adversarial_records)), "ENTRYWISE_MIXING_RESOLVED"
)
primary_sorted = resolved_keys(
    sorted(primary_records, key=cell_key), "MIXING_RESOLVED"
)
adversarial_sorted = resolved_keys(
    sorted(adversarial_records, key=cell_key), "ENTRYWISE_MIXING_RESOLVED"
)
permutation_ok = bool(
    witness_keys == primary_reversed & adversarial_reversed
    and witness_keys == primary_sorted & adversarial_sorted
)
check("record reversal and key sorting preserve the full witness intersection", permutation_ok)

counts_ok = bool(
    len(primary_resolved) == EXPECTED_PRIMARY_COUNTS["MIXING_RESOLVED"]
    and len(adversarial_resolved)
    == EXPECTED_ADVERSARIAL_COUNTS["ENTRYWISE_MIXING_RESOLVED"]
)
check("resolved-set sizes reproduce the disclosed label counts", counts_ok)

controls_ok = bool(
    provenance_ok
    and registration_ok
    and inherited_ok
    and cell_universe_ok
    and schedule_ok
    and firewall_ok
    and margins_ok
    and permutation_ok
    and counts_ok
)

if not controls_ok:
    outcome = "H3_JACOBI_INTERTWINING_RECONCILIATION_CONTROL_FAILED"
elif witness_keys:
    outcome = "H3_JACOBI_UNIVERSAL_INTERTWINING_BOUNDED_NO_GO"
else:
    outcome = "H3_JACOBI_UNIVERSAL_INTERTWINING_NOT_CORROBORATED"

hierarchy_ok = bool(
    outcome
    in {
        "H3_JACOBI_INTERTWINING_RECONCILIATION_CONTROL_FAILED",
        "H3_JACOBI_UNIVERSAL_INTERTWINING_BOUNDED_NO_GO",
        "H3_JACOBI_UNIVERSAL_INTERTWINING_NOT_CORROBORATED",
    }
    and (
        outcome != "H3_JACOBI_UNIVERSAL_INTERTWINING_BOUNDED_NO_GO"
        or bool(witness_keys)
    )
)
check("the preregistered reconciliation hierarchy assigns exactly one outcome", hierarchy_ok, outcome)

report = {
    "protocol_commit": PROTOCOL_COMMIT,
    "primary_artifact_commit": PRIMARY_ARTIFACT_COMMIT,
    "adversarial_artifact_commit": ADVERSARIAL_ARTIFACT_COMMIT,
    "input_sha256": hashes,
    "inherited_outcomes": {
        "primary": primary.get("outcome"),
        "adversarial": adversarial.get("outcome"),
    },
    "inherited_label_counts": {
        "primary": primary.get("label_counts"),
        "adversarial": adversarial.get("label_counts"),
    },
    "universe_size": len(set(primary_keys) & set(adversarial_keys)),
    "primary_resolved_size": len(primary_resolved),
    "adversarial_resolved_size": len(adversarial_resolved),
    "common_resolved_size": len(witnesses),
    "common_resolved_witnesses": witnesses,
    "classification": {
        "universal_intrinsic_H3_simultaneous_diagonalization": (
            "BOUNDED_NO_GO"
            if outcome == "H3_JACOBI_UNIVERSAL_INTERTWINING_BOUNDED_NO_GO"
            else "OPEN"
        ),
        "complete_56_cell_classification": "OPEN",
        "physical_tensor_or_constraint_carrier": "OPEN / NOT COMPUTED",
        "noncommuting_matrix_pencil": "OPEN / NOT COMPUTED",
        "physical_graviton": "OPEN / NOT COMPUTED",
        "dispersion_or_speed": "OPEN / NOT COMPUTED",
        "continuum_refinement": "OPEN / NOT COMPUTED",
    },
    "outcome": outcome,
    "tests": tests,
    "passed": passed,
}
OUTPUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")

print("-" * 78)
print(
    f"primary_resolved={len(primary_resolved)}, "
    f"adversarial_resolved={len(adversarial_resolved)}, "
    f"common_resolved={len(witnesses)}"
)
print(outcome)
print(f"RESULT: {passed}/{tests} tests passed")
if passed != tests:
    sys.exit(1)
