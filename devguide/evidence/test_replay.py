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
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("changed reference fixture")
    return json.loads(raw)


def case_rows(data):
    return [
        prx.BenchmarkCase(row["occurrence"], row, "published function score")
        for row in data["predictions"]
    ] + [
        prx.BenchmarkCase(row["assay"], row, "assay metadata") for row in data["assays"]
    ]


def unique_fields(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate JSON field")
    return obj


def read_cases(raw):
    """Verify this frozen four-case exchange against an independent reference."""
    data = json.loads(raw, object_pairs_hook=unique_fields)
    rows = [prx.BenchmarkCase.from_dict(item) for item in data]
    result = {row.identifier: row.inputs for row in rows}
    if len(result) != len(rows):
        raise ValueError("duplicate occurrence")
    original = sample()
    expected = {c.identifier: c for c in case_rows(original)}
    if result.keys() != expected.keys():
        raise ValueError("changed occurrence set")
    for case in rows:
        key = case.identifier
        reference = expected[key]
        inner_id = "occurrence" if "occurrence" in reference.inputs else "assay"
        if case.inputs.get(inner_id) != key:
            raise ValueError(f"{key}: inconsistent {inner_id}")
        if case.scenario != reference.scenario:
            raise ValueError(f"{key}: changed scenario")
        if case.inputs.keys() != reference.inputs.keys():
            raise ValueError(f"{key}: changed fields")
        for field, value in reference.inputs.items():
            observed = case.inputs[field]
            if type(observed) is not type(value) or observed != value:
                raise ValueError(f"{key}: changed {field}")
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
        [sys.executable, str(Path(__file__).with_name("offline_guard.py")), str(path)],
        text=True,
        timeout=30,
    )
    report = prx.Document.from_dict(json.loads(output))
    assert report.source["cases"] == {case.identifier: case.inputs for case in rows}
    assert report.source["source_files"] == sample()["source_files"]
    assert report.source["study_sha256"] == SOURCE_SHA256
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


def render_study(records):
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
        source={
            "cases": records,
            "source_files": sample()["source_files"],
            "study_sha256": SOURCE_SHA256,
        },
        paragraphs=(caution, comparison_limit(*assays)),
        columns=("Occurrence", "Evidence", "Term", "Reported score"),
        rows=tuple(scores),
    )


def test_limit_follows_evidence():
    original = sample()
    for row in original["predictions"]:
        row["model_coverage"] = "documented for this synthetic control"
    cases = {case.identifier: case.inputs for case in case_rows(original)}
    assert render_study(cases).paragraphs[0] == "unknown checkpoint"


@pytest.mark.parametrize(
    "field",
    [
        "sequence_sha256",
        "structure_sha256",
        "contact_archive_sha256",
        "ordered_map_sha256",
        "reported_score",
        "route",
    ],
)
def test_changed_prediction(field):
    rows = [case.to_dict() for case in case_rows(sample())]
    rows[0]["inputs"][field] = (
        sample()["swapped_map_sha256"] if field == "ordered_map_sha256" else "0" * 64
    )
    with pytest.raises(ValueError, match=f"example-1: changed {field}"):
        read_cases(json.dumps(rows))


@pytest.mark.parametrize("indices,field", [((0, 1), "occurrence"), ((2, 3), "assay")])
def test_swapped_contents(indices, field):
    rows = [case.to_dict() for case in case_rows(sample())]
    a, b = [rows[i] for i in indices]
    a["inputs"], b["inputs"] = b["inputs"], a["inputs"]
    with pytest.raises(ValueError, match=f"inconsistent {field}"):
        read_cases(json.dumps(rows))


def test_missing_occurrence_and_ambiguous_json():
    rows = [case.to_dict() for case in case_rows(sample())]
    with pytest.raises(ValueError, match="changed occurrence set"):
        read_cases(json.dumps(rows[1:]))
    with pytest.raises(ValueError, match="duplicate JSON field"):
        read_cases('[{"identifier":"a","identifier":"b"}]')


def test_changed_evidence_never_renders(tmp_path):
    rows = [case.to_dict() for case in case_rows(sample())]
    rows[0]["inputs"]["ordered_map_sha256"] = sample()["swapped_map_sha256"]
    path = tmp_path / "changed.json"
    path.write_text(json.dumps(rows))
    result = subprocess.run(
        [sys.executable, str(Path(__file__).with_name("offline_guard.py")), str(path)],
        text=True,
        capture_output=True,
        check=False,
        timeout=30,
    )
    assert result.returncode != 0
    assert "example-1: changed ordered_map_sha256" in result.stderr
    assert not result.stdout


if __name__ == "__main__":
    report = render_study(read_cases(Path(sys.argv[1]).read_text()))
    print(json.dumps(report.to_dict(), allow_nan=False))
