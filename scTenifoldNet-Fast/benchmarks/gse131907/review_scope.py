"""Review recorded Net threshold scope without loading matrices or algorithms.

The input JSONL and its embedded comparisons stay unchanged. New reviewed_*
fields describe only the documented removal of the prior/RSpectra pcNet
threshold from the no-prior Rcpp comparison. No replacement bound is added.
"""
from __future__ import annotations

import argparse
import copy
import json
import math
from pathlib import Path


NETWORK_KEYS = {f"net_{condition}_{index:02d}"
                for condition in ("X", "Y") for index in range(10)}
TRANSFERRED_CRITERION = {
    "kind": "max_abs_strict",
    "bound": 5e-12,
    "source": "tests/test_r_alignment.py:test_pcnet_prior_matches_r (R RSpectra with prior; retained conservatively, not replaced by a wider direct/secular tolerance)",
}
DIAGNOSTIC_CRITERION = {
    "kind": "diagnostic",
    "source": "Scope review: the prior-enabled RSpectra test does not define an established no-prior Rcpp full-network tolerance; retain complete errors without a replacement bound.",
}
COMPARISON_FIELDS = ("error", "error_vs_baseline", "error_vs_fast_all")


def finite_full_error(value, n_genes):
    """Recognize an already recorded complete finite matrix comparison."""
    return (
        value.get("n_values") == n_genes * n_genes
        and value.get("n_nonfinite_differences") == 0
        and all(isinstance(value.get(key), (int, float))
                and math.isfinite(value[key]) and value[key] >= 0
                for key in ("max_abs", "rmse"))
    )


def review_comparison(arrays, coverage, n_genes):
    """Add scope decisions while retaining every original comparison field."""
    reviewed_arrays = copy.deepcopy(arrays)
    removable = set()
    for key, value in reviewed_arrays.items():
        value["reviewed_status"] = value.get("status")
        value["reviewed_criterion_status"] = value.get("criterion_status")
        if key not in NETWORK_KEYS or value.get("criterion") != TRANSFERRED_CRITERION:
            continue
        value["reviewed_criterion"] = copy.deepcopy(DIAGNOSTIC_CRITERION)
        if value.get("status") in {"OK", "tolerance_exceeded"} and finite_full_error(value, n_genes):
            value["reviewed_status"] = "OK"
            value["reviewed_criterion_status"] = "DIAGNOSTIC_ONLY"
            if value.get("status") == "tolerance_exceeded" and value.get("criterion_status") == "FAIL":
                removable.add(f"{key}:tolerance_exceeded")
        # Shape, invalid-value and artifact errors retain their failure.
    reviewed_coverage = copy.deepcopy(coverage)
    failures = coverage.get("validation_failures", [])
    reviewed_failures = [reason for reason in failures if reason not in removable]
    removed = [reason for reason in failures if reason in removable]
    reviewed_coverage["reviewed_validation_failures"] = reviewed_failures
    reviewed_coverage["scope_removed_failures"] = removed
    reviewed_coverage["reviewed_validation_status"] = coverage.get("validation_status")
    if (removed and not reviewed_failures
            and coverage.get("actual_complete") is True
            and coverage.get("reference_complete") is True
            and coverage.get("gene_order_matches") is True
            and not coverage.get("missing_actual_arrays")
            and not coverage.get("missing_reference_arrays")):
        reviewed_coverage["reviewed_validation_status"] = "PASS"
    return dict(arrays=reviewed_arrays, coverage=reviewed_coverage), removable


def review_record(record):
    """Remove only supported error:net_*:tolerance_exceeded main reasons."""
    reviewed = copy.deepcopy(record)
    reviewed["original_status"] = record.get("status")
    reviewed["original_validation_status"] = record.get("validation_status")
    reviewed["original_validation_failures"] = copy.deepcopy(record.get("validation_failures", []))
    comparisons = {}
    removable_main = set()
    for field in COMPARISON_FIELDS:
        arrays = record.get(field)
        if not isinstance(arrays, dict):
            continue
        comparison, removable = review_comparison(
            arrays, record.get(field + "_coverage") or {}, record["n_genes"])
        comparisons[field] = comparison
        if field == "error":
            # Baseline/Fast comparisons are diagnostic and never promote or
            # fail the main official-reference result independently.
            removable_main = {f"error:{reason}" for reason in removable}
    original_failures = record.get("validation_failures", [])
    reviewed_failures = [reason for reason in original_failures if reason not in removable_main]
    removed = [reason for reason in original_failures if reason in removable_main]
    reviewed["reviewed_comparisons"] = comparisons
    reviewed["reviewed_validation_failures"] = reviewed_failures
    reviewed["scope_removed_failures"] = removed
    reviewed["reviewed_validation_status"] = record.get("validation_status")
    reviewed["reviewed_status"] = record.get("status")
    primary = comparisons.get("error", {}).get("coverage", {})
    if (removed and not reviewed_failures
            and record.get("execution_status") == "OK"
            and record.get("returncode") == 0
            and not record.get("stop_reason")
            and primary.get("reviewed_validation_status") == "PASS"):
        reviewed["reviewed_validation_status"] = (
            "REFERENCE_READY" if record.get("arm") == "official" else "PASS")
        if record.get("status") == "FAIL":
            reviewed["reviewed_status"] = "OK"
    reviewed["scope_review_note"] = (
        "Only the documented prior/RSpectra network threshold is diagnostic. "
        "Reviewed OK means the existing final-output criteria and recorded "
        "completeness/execution checks pass; it does not establish a general "
        "pcNet or CP accuracy tolerance or equivalence claim.")
    return reviewed


def write_summary(records, destination, input_path, decision_path):
    lines = ["# scTenifoldNet validation scope review", "",
        "This is a separate metadata review of existing measurements. The original "
        "runs, criteria, errors and statuses remain unchanged and are retained in "
        "reviewed_runs.jsonl beside reviewed_* fields. No matrices were loaded or "
        "algorithms rerun, and no replacement pcNet threshold was introduced.", "",
        f"Input: `{input_path.name}`. Pre-result decision: `{decision_path.name}`.", "",
        "Only the exact prior-enabled RSpectra max-abs < 5e-12 rule for net_X_00 "
        "through net_Y_09 is made diagnostic. Shape/nonfinite/artifact failures, "
        "gene order, stage/output coverage, incomplete official references, "
        "manifold/final-score failures and execution stops retain their effect.", "",
        "Reviewed OK applies only to the established final-output criteria plus "
        "recorded output completeness and execution. It does not establish a "
        "general acceptance standard for pcNet or CP. This table describes only "
        "records present in the input and does not assert that all requested "
        "experiments have completed.", "",
        "| algo | commit | n_genes | n_cells | seed | arm | wall_s | error (final max-abs) | rss_gb | original status | execution | original validation | reviewed_status | reviewed validation | removed reasons | retained reasons |",
        "|---|---|---:|---:|---:|---|---:|---|---:|---|---|---|---|---|---:|---|"]
    for row in records:
        retained = json.dumps(row["reviewed_validation_failures"], ensure_ascii=False).replace("|", "\\|")
        errors = row.get("error") or {}
        final_errors = {key: errors[key].get("max_abs")
                        for key in ("manifold", "distance", "z", "p_value") if key in errors}
        values = [row.get(key) for key in ("algo", "commit", "n_genes", "n_cells", "seed", "arm", "wall_s")]
        values += [json.dumps(final_errors, ensure_ascii=False), row.get("rss_gb")]
        values += [row["original_status"], row.get("execution_status"), row["original_validation_status"],
            row["reviewed_status"], row["reviewed_validation_status"], len(row["scope_removed_failures"]), retained]
        lines.append("| " + " | ".join(str(value) for value in values) + " |")
    lines += ["", "## Complete official-reference errors", "",
        "Original and reviewed decisions are shown separately. Baseline and fast_all "
        "comparison errors also remain complete in reviewed_runs.jsonl.", "",
        "| n_genes | arm | output | max-abs | RMSE | original status / criterion | reviewed status / criterion |",
        "|---:|---|---|---:|---:|---|---|"]
    for row in records:
        for key, value in sorted(row.get("reviewed_comparisons", {}).get("error", {}).get("arrays", {}).items()):
            lines.append(f"| {row['n_genes']} | {row['arm']} | {key} | {value.get('max_abs')} | {value.get('rmse')} "
                f"| {value.get('status')} / {value.get('criterion_status')} "
                f"| {value.get('reviewed_status')} / {value.get('reviewed_criterion_status')} |")
    destination.write_text("\n".join(lines) + "\n")


def self_test():
    """Small metadata-only cases; imports no numerical runtime or algorithm."""
    item = dict(status="tolerance_exceeded", criterion_status="FAIL",
        criterion=copy.deepcopy(TRANSFERRED_CRITERION), max_abs=7.9e-11,
        rmse=1e-12, n_values=4, n_nonfinite_differences=0)
    reason = "net_X_00:tolerance_exceeded"
    coverage = dict(validation_status="FAIL", validation_failures=[reason],
        actual_complete=True, reference_complete=True, gene_order_matches=True,
        missing_actual_arrays=[], missing_reference_arrays=[])
    original = dict(n_genes=2, arm="fast_all", status="FAIL", execution_status="OK",
        returncode=0, stop_reason=None, validation_status="FAIL",
        validation_failures=["error:" + reason], error={"net_X_00": item}, error_coverage=coverage)
    before = copy.deepcopy(original)
    result = review_record(original)
    assert original == before
    assert result["reviewed_status"] == "OK" and result["status"] == "FAIL"
    assert result["error"] == original["error"] and result["validation_failures"] == original["validation_failures"]
    for failure in ("missing_official_reference", "missing_complete_official_reference",
            "pipeline_execution_incomplete", "error:gene_order_mismatch",
            "error:actual:missing_array:net_Y_09", "error:actual:missing_stage:makeNetworks_Y",
            "error:manifold:tolerance_exceeded", "error:p_value:tolerance_exceeded",
            "error:net_X_01:shape_mismatch", "error:net_X_01:invalid_values", "error:net_X_01:artifact_error"):
        record = copy.deepcopy(original)
        record["validation_failures"].append(failure)
        reviewed = review_record(record)
        assert reviewed["reviewed_status"] == "FAIL" and failure in reviewed["reviewed_validation_failures"]
    for execution, stop in (("FAIL", None), ("OOM", None), ("FAIL", "memory_budget_stop"),
            ("severe_timeout", "official_same_hotspot_over_two_hours"), ("jetsam_or_killed", None)):
        record = copy.deepcopy(original)
        record.update(status=execution, execution_status=execution, returncode=-9, stop_reason=stop)
        assert review_record(record)["reviewed_status"] == execution
    for changed in (dict(criterion={**TRANSFERRED_CRITERION, "source": "different test"}),
            dict(criterion={**TRANSFERRED_CRITERION, "bound": 1e-8}),
            dict(status="invalid_values"), dict(status="artifact_error"),
            dict(n_nonfinite_differences=1), dict(n_values=3), dict(max_abs=None)):
        record = copy.deepcopy(original)
        record["error"]["net_X_00"].update(changed)
        assert review_record(record)["reviewed_status"] == "FAIL"
    for key, value in (("reference_complete", False), ("actual_complete", False),
            ("gene_order_matches", False), ("missing_actual_arrays", ["distance"]),
            ("missing_reference_arrays", ["net_X_00"])):
        record = copy.deepcopy(original)
        record["error_coverage"][key] = value
        assert review_record(record)["reviewed_status"] == "FAIL"
    record = copy.deepcopy(original)
    record["error"]["net_X_10"] = record["error"].pop("net_X_00")
    assert review_record(record)["reviewed_status"] == "FAIL"
    print("Metadata-only scope checks passed; no experiment records or arrays read")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="Existing runs.jsonl; read only")
    parser.add_argument("--output-dir", type=Path, help="Separate scope-review directory")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if args.input is None or args.output_dir is None:
        parser.error("--input and --output-dir are required except with --self-test")
    input_path = args.input.resolve()
    output_dir = args.output_dir.resolve()
    reviewed_path = output_dir / "reviewed_runs.jsonl"
    summary_path = output_dir / "REVIEWED_SUMMARY.md"
    if input_path in (reviewed_path, summary_path):
        raise ValueError("Review outputs must not overwrite the input")
    decision_path = output_dir / "decision-before-results.json"
    decision = json.loads(decision_path.read_text())
    records = [json.loads(line) for line in input_path.read_text().splitlines() if line.strip()]
    reviewed = []
    for record in records:
        row = review_record(record)
        row["scope_review_decision"] = decision
        row["scope_review_input"] = str(input_path)
        reviewed.append(row)
    output_dir.mkdir(parents=True, exist_ok=True)
    reviewed_path.write_text("".join(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n" for row in reviewed))
    write_summary(reviewed, summary_path, input_path, decision_path)
    print(f"Reviewed {len(reviewed)} existing records; input unchanged")


if __name__ == "__main__":
    main()
