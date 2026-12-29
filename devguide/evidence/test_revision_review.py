"""What survives a declared change to the position map in the fixed study?"""

import json
import shutil
import subprocess
import sys
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

import pytest

from devguide.evidence.revision_review import MapRevision, review_map_revision
from devguide.evidence.study import SOURCE_SHA256, sample


def _map_bytes(*, swapped=False):
    pairs = [[i, i] for i in range(109)]
    if swapped:
        pairs[0][1], pairs[6][1] = 6, 0
    return json.dumps(pairs, separators=(",", ":")).encode("ascii")


@pytest.fixture
def records():
    return {p["occurrence"]: p for p in reversed(sample()["predictions"])}


@pytest.fixture
def revision(records):
    return MapRevision(
        "swap-0-6",
        records["example-1"]["ordered_map_sha256"],
        sample()["swapped_map_sha256"],
    )


def test_revision_preserves_original_scores_and_scope(records, revision):
    saved = deepcopy(records)
    before = review_map_revision(records, map_bytes=_map_bytes())
    after = review_map_revision(
        records, map_bytes=_map_bytes(swapped=True), revision=revision
    )
    assert before.study_sha256 == after.study_sha256 == SOURCE_SHA256
    assert before.target == after.target == "C1"
    assert before.revision is None and after.revision == revision
    assert before.needs_review == before.unresolved == after.unresolved == ()
    assert after.needs_review == ("example-1", "C1")
    structural, sequence = before.findings
    assert structural.status == "unchanged" and structural.reason == "same_map"
    assert sequence.status == "unchanged" and sequence.reason == "no_map_dependency"
    assert after.findings == (
        replace(structural, status="needs_review", reason="changed_map"),
        sequence,
    )
    assert [
        (f.occurrence, f.route, f.term, f.reported_score) for f in after.findings
    ] == [
        ("example-1", "contacts", "GO:0005509", "0.99824"),
        ("example-2", "sequence", "GO:0005509", "0.99769"),
    ]
    assert records == saved
    records["example-1"]["reported_score"] = "0"
    assert after.findings[0].reported_score == "0.99824"


def test_single_occurrence_never_claims_a_downstream_comparison(records, revision):
    report = review_map_revision(
        records,
        target="example-1",
        map_bytes=_map_bytes(swapped=True),
        revision=revision,
    )
    assert report.needs_review == ("example-1",)
    assert len(report.findings) == 1
    assert report.question == "map_dependency"
    del records["example-1"]
    sequence = review_map_revision(records, target="example-2")
    assert sequence.needs_review == sequence.unresolved == ()
    assert [f.occurrence for f in sequence.findings] == ["example-2"]
    incomplete = review_map_revision(
        records, revision=revision, map_bytes=_map_bytes(swapped=True)
    )
    assert incomplete.unresolved == ("example-1", "C1")
    assert incomplete.findings[0].reported_score is None
    assert incomplete.findings[1] == sequence.findings[0]


def test_missing_map_does_not_clear_the_comparison(records, revision):
    for declared in (None, revision):
        report = review_map_revision(records, revision=declared)
        assert report.unresolved == ("example-1", "C1")
        assert not report.needs_review
        assert report.findings[0].reason == "missing_map"
        assert report.findings[0].reported_score == "0.99824"
        assert report.findings[1].status == "unchanged"


def test_missing_occurrence_and_changed_map_are_independent(records, revision):
    del records["example-2"]
    report = review_map_revision(
        records, map_bytes=_map_bytes(swapped=True), revision=revision
    )
    assert report.needs_review == ("example-1", "C1")
    assert report.unresolved == ("example-2", "C1")
    assert report.findings[1].reason == "missing_occurrence"
    assert report.findings[1].reported_score is None
    empty = review_map_revision({})
    assert empty.unresolved == ("example-1", "example-2", "C1")
    assert not empty.needs_review


def test_a_new_name_alone_does_not_change_the_evidence(records, revision):
    same = replace(revision, sha256=revision.parent_sha256)
    report = review_map_revision(records, map_bytes=_map_bytes(), revision=same)
    assert report.revision == same
    assert report.needs_review == report.unresolved == ()
    assert report.findings[0].reason == "same_map"


def test_corruption_is_never_interpreted_as_a_declared_revision(records, revision):
    with pytest.raises(ValueError, match="map bytes"):
        review_map_revision(records, map_bytes=_map_bytes(swapped=True))
    with pytest.raises(ValueError, match="map bytes"):
        review_map_revision(records, revision=revision, map_bytes=_map_bytes())
    records["example-1"]["ordered_map_sha256"] = revision.sha256
    with pytest.raises(ValueError, match="example-1: changed ordered_map_sha256"):
        review_map_revision(
            records, revision=revision, map_bytes=_map_bytes(swapped=True)
        )


def test_swapped_rows_cannot_pass_as_another_occurrence(records):
    records["example-1"] = records["example-2"]
    with pytest.raises(ValueError, match="example-1: inconsistent occurrence"):
        review_map_revision(records)


def test_invalid_target_or_revision_link_is_rejected(records, revision):
    with pytest.raises(ValueError, match="unknown review target"):
        review_map_revision(records, target="query_prot")
    with pytest.raises(ValueError, match="different parent"):
        review_map_revision(records, revision=replace(revision, parent_sha256="0" * 64))
    with pytest.raises(ValueError, match="revision_id"):
        replace(revision, revision_id="original")
    with pytest.raises(ValueError, match="sha256"):
        replace(revision, sha256="partial")


def test_invalid_input_is_distinct_from_missing_evidence(records):
    with pytest.raises(TypeError, match="records"):
        review_map_revision(list(records.values()))
    with pytest.raises(TypeError, match="revision"):
        review_map_revision(records, revision="swap-0-6")
    with pytest.raises(TypeError, match="map_bytes"):
        review_map_revision(records, map_bytes="file.json")
    with pytest.raises(TypeError, match="example-1"):
        review_map_revision({"example-1": None})
    with pytest.raises(ValueError, match="example-2: changed fields"):
        review_map_revision({"example-2": {"occurrence": "example-2"}})


def test_relocated_example_is_offline_and_checks_its_fixture(tmp_path):
    bundle = tmp_path / "bundle" / "devguide" / "evidence"
    bundle.mkdir(parents=True)
    for name in (
        "study.py",
        "revision_review.py",
        "observations.json",
        "offline_guard.py",
    ):
        shutil.copyfile(Path(__file__).with_name(name), bundle / name)
    moved = (tmp_path / "bundle").rename(tmp_path / "relocated")
    script = """
import runpy
import sys
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
runpy.run_module("devguide.evidence.revision_review", run_name="__main__")
"""

    def run():
        return subprocess.run(
            [sys.executable, "-B", "-E", "-S", "-c", script],
            cwd=moved,
            text=True,
            capture_output=True,
            check=False,
            timeout=10,
        )

    result = run()
    assert result.returncode == 0, result.stderr
    assert "Review required for example-1, C1" in result.stdout
    assert "0.99769 unchanged no_map_dependency" in result.stdout
    fixture = moved / "devguide" / "evidence" / "observations.json"
    fixture.write_bytes(fixture.read_bytes() + b" ")
    changed = run()
    assert changed.returncode != 0 and not changed.stdout
    assert "changed reference fixture" in changed.stderr
