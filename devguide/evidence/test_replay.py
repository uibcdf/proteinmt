"""Offline ownership controls for the ProteinMT study. No inference takes place."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import praxis as prx
import pytest

OBSERVATIONS = Path(__file__).with_name("observations.json")
SOURCE_SHA256 = "d6714db12f64df62dd6cb4b7b8558f4ce7ca37d83b5d900143e97a9c204161ac"


def sample():
    raw = OBSERVATIONS.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SOURCE_SHA256
    return json.loads(raw)


def case_rows(data):
    return [
        prx.BenchmarkCase(row["occurrence"], row, "published function score")
        for row in data["predictions"]
    ] + [
        prx.BenchmarkCase(row["assay"], row, "assay metadata") for row in data["assays"]
    ]


def read_cases(raw):
    rows = [prx.BenchmarkCase.from_dict(item) for item in json.loads(raw)]
    result = {row.identifier: row.inputs for row in rows}
    if len(result) != len(rows):
        raise ValueError("duplicate occurrence")
    return result


def map_matches(item, observed_map):
    return (
        item["ordered_map_sha256"] is not None
        and item["ordered_map_sha256"] == observed_map
    )


def comparison_limit(left, right):
    # Study-specific reasons to stop. Agreement alone never licenses pooling.
    for key in ("sequence_sha256", "endpoint", "assay"):
        if not left.get(key) or not right.get(key):
            return "unknown " + key
        if left[key] != right[key]:
            return "different " + key
    if left["score"] is None or right["score"] is None:
        return "missing measurement"
    return "requires method review"


def test_independent_reader(tmp_path):
    """Write through Praxis, then read in a fresh process without model imports."""
    rows = case_rows(sample())
    path = tmp_path / "cases.json"
    path.write_text(json.dumps([c.to_dict() for c in reversed(rows)], allow_nan=False))
    output = subprocess.check_output(
        [sys.executable, str(Path(__file__).resolve()), str(path)], text=True
    )
    report = prx.Document.from_dict(json.loads(output))
    assert report.source == {case.identifier: case.inputs for case in rows}
    assert report.rows == (
        ("example-1", "contacts", "GO:0005509", "0.99824"),
        ("example-2", "sequence", "GO:0005509", "0.99769"),
    )
    rendered = prx.render(report)
    assert "different endpoint" in rendered
    assert "unknown checkpoint and model coverage" in rendered
    assert "0.99824" in rendered and "0.99769" in rendered


def test_same_label_and_term():
    first, second = sample()["predictions"]
    assert first["sequence_sha256"] == second["sequence_sha256"]
    assert first["subject"] == second["subject"] and first["term"] == second["term"]
    assert all(
        r["model_coverage"] is None and r["checkpoint"] is None for r in (first, second)
    )
    assert second["structure_sha256"] is None
    rows = [row.to_dict() for row in case_rows(sample())]
    with pytest.raises(ValueError, match="duplicate occurrence"):
        read_cases(json.dumps(rows + rows[:1]))


def test_structure_axis():
    data = sample()
    order = list(range(109))

    def axis_hash():
        encoded = json.dumps(list(enumerate(order)), separators=(",", ":"))
        return hashlib.sha256(encoded.encode("ascii")).hexdigest()

    item = data["predictions"][0]
    assert map_matches(item, axis_hash())
    assert item["contact_archive_sha256"] == data["source_files"]["1S3P-A.npz"]
    assert item["structure_sha256"] == data["source_files"]["1S3P-A.pdb"]
    order[0], order[6] = order[6], order[0]
    assert data["swapped_map_sha256"] == axis_hash()
    assert not map_matches(item, axis_hash())


def test_comparison_limits():
    a, b = sample()["assays"]
    assert a["sequence_sha256"] == b["sequence_sha256"]
    assert comparison_limit(a, b) == "different endpoint"
    assert comparison_limit(a, dict(b, endpoint=a["endpoint"])) == "different assay"
    assert comparison_limit(a, dict(a, endpoint=None)) == "unknown endpoint"
    assert comparison_limit(a, a) == "missing measurement"
    zero = dict(a, score=0.0)
    assert comparison_limit(zero, zero) == "requires method review"


def review(records):
    scores = []
    assays = []
    for key, row in sorted(records.items()):
        if "assay" in row:
            assays.append(row)
        else:
            scores.append((key, row["route"], row["term"], row["reported_score"]))
    unavailable = [
        label
        for field, label in (
            ("checkpoint", "checkpoint"),
            ("model_coverage", "model coverage"),
        )
        if any(row[field] is None for row in records.values() if "term" in row)
    ]
    caution = (
        "unknown " + " and ".join(unavailable) if unavailable else "metadata supplied"
    )
    return prx.Document(
        title="Published examples only",
        generated="2026-12-15",
        source=records,
        paragraphs=(caution, comparison_limit(*assays)),
        columns=("Occurrence", "Evidence", "Term", "Reported score"),
        rows=tuple(scores),
    )


def test_limit_follows_evidence():
    original = sample()
    for row in original["predictions"]:
        row["model_coverage"] = "documented for this synthetic control"
    cases = {case.identifier: case.inputs for case in case_rows(original)}
    assert review(cases).paragraphs[0] == "unknown checkpoint"


if __name__ == "__main__":
    report = review(read_cases(Path(sys.argv[1]).read_text()))
    forbidden = {"torch", "tensorflow", "deepfrier", "deepfri"}
    if forbidden.intersection(sys.modules):
        raise RuntimeError("unexpected model import")
    print(json.dumps(report.to_dict(), allow_nan=False))
