"""The same evidence can have multiple uses without becoming multiple observations."""

import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest

from devguide.evidence.evidence_index import (
    ResultId,
    SourceId,
    StudyResult,
    index_evidence,
)
from devguide.evidence.form_example import (
    ALTERNATE,
    ARCHIVE,
    BASELINE,
    LATER,
    REFERENCE,
    SIGNAL,
)
from devguide.evidence.index_example import example_index
from devguide.evidence.revision_review import example_revision, review_map_revision
from devguide.evidence.study import SOURCE_SHA256, sample
from proteinmt.family import AlignedRow, get_conservation_profile
from proteinmt.variant import compare_forms, review_observation


def test_later_measurement_does_not_appear_in_an_earlier_review():
    index = example_index()
    before, after = ResultId("before", "P-X"), ResultId("after", "P-X")
    assert tuple(index.results) == (before, after)
    assert index.results[after].revises == before
    assert index.results[before].result.difference is None
    assert index.results[after].result.difference == 2
    assert index.results[after].result.agreement is False
    parent = SourceId("study-1", "reading", BASELINE.source)
    later = SourceId("study-1", "reading", LATER.source)
    forecast = SourceId("study-1", "forecast", ARCHIVE.source)
    assert index.sources[parent] == BASELINE
    assert index.sources[later] == LATER
    assert index.sources[forecast] == ARCHIVE
    assert [u.result_id for u in index.uses_of(parent)] == [before, after]
    assert [u.result_id for u in index.uses_of(later)] == [after]
    assert [u.role for u in index.uses_of(forecast)] == ["direction", "direction"]
    assert set(index.sources_for(after)) - set(index.sources_for(before)) == {later}
    reverse = index_evidence(reversed(index.results.values()))
    assert reverse.results == index.results and reverse.sources == index.sources
    assert tuple(reverse.results) == (after, before)


def test_rejected_measurement_keeps_its_actual_form_and_context():
    key = ResultId("run", "question")
    observation = review_observation(ALTERNATE, SIGNAL, BASELINE)
    index = index_evidence([StudyResult(key, observation)])
    assert index.results[key].result.issues == ("different_form",)
    assert index.results[key].result.value is None
    form, reading = index.sources_for(key)
    assert index.sources[form] == ALTERNATE
    assert index.sources[reading].form_id == REFERENCE.form_id


def test_run_and_kind_scope_prevent_accidental_merges():
    altered = replace(BASELINE, source=REFERENCE.form_id, value=0)
    a = StudyResult(
        ResultId("a", "question"), review_observation(REFERENCE, SIGNAL, altered)
    )
    b = StudyResult(
        ResultId("b", "question"),
        review_observation(REFERENCE, SIGNAL, replace(altered, value=None)),
    )
    index = index_evidence([a, b])
    assert len(index.sources) == 4
    assert index.results[a.identity].result.value == 0
    assert index.results[b.identity].result.issues == ("missing_value",)
    for order in ((a, b), (b, a)):
        with pytest.raises(ValueError, match="conflicting evidence.*reading"):
            index_evidence(replace(entry, source_scope="shared") for entry in order)


def test_same_form_id_cannot_hide_different_processing():
    original = StudyResult(
        ResultId("run", "original"), compare_forms(REFERENCE, ALTERNATE)
    )
    changed = replace(REFERENCE, processing="changed")
    other = StudyResult(
        ResultId("run", "later"), review_observation(changed, SIGNAL, None)
    )
    with pytest.raises(ValueError, match="conflicting evidence.*form"):
        index_evidence([original, other])


def test_family_membership_counts_and_reference_roles_remain_distinct():
    rows = (AlignedRow("a", "AC-", "s"), AlignedRow("b", "AC-", "s"))
    by_row = get_conservation_profile(rows, reference="a")
    by_sample = get_conservation_profile(
        reversed(rows), reference="b", count_by="sample"
    )
    left, right = ResultId("family", "rows"), ResultId("family", "samples")
    index = index_evidence([StudyResult(left, by_row), StudyResult(right, by_sample)])
    assert len(index.sources) == 2
    assert index.sources_for(left) == tuple(reversed(index.sources_for(right)))
    assert [
        use.role for use in index.uses_of(SourceId("family", "aligned_row", "a"))
    ] == [
        "reference",
        "member",
    ]
    assert index.results[left].result.columns[0].requested == 2
    assert index.results[right].result.columns[0].requested == 1
    shifted = get_conservation_profile([replace(rows[0], aligned="A-C")], reference="a")
    with pytest.raises(ValueError, match="conflicting evidence.*aligned_row"):
        index_evidence([StudyResult(left, by_row), StudyResult(right, shifted)])


def test_map_revision_keeps_both_original_scores_without_backfilling_absences():
    records = {r["occurrence"]: r for r in sample()["predictions"]}
    revision, payload = example_revision()
    original = review_map_revision(records)
    revised = review_map_revision(records, revision=revision, map_bytes=payload)
    partial = review_map_revision(
        {"example-2": records["example-2"]}, revision=revision
    )
    a, b, c = (ResultId(run, "C1") for run in ("first", "second", "partial"))
    index = index_evidence(
        [
            StudyResult(b, revised, revises=a),
            StudyResult(a, original),
            StudyResult(c, partial),
        ]
    )
    structural = SourceId(SOURCE_SHA256, "prediction", "example-1")
    sequence = SourceId(SOURCE_SHA256, "prediction", "example-2")
    changed_map = SourceId(SOURCE_SHA256, "map_revision", revision.revision_id)
    assert index.sources_for(a) == (structural, sequence)
    assert index.sources_for(c) == (sequence,)
    assert index.sources[structural].ordered_map_sha256 == revision.parent_sha256
    assert index.sources[sequence].ordered_map_sha256 is None
    assert index.sources[structural].reported_score == "0.99824"
    assert index.sources[sequence].reported_score == "0.99769"
    assert [(u.result_id, u.occurrence) for u in index.uses_of(changed_map)] == [
        (b, "example-1")
    ]
    assert index.results[c].result.unresolved == ("example-1", "C1")
    assert index.results[b].result.needs_review == ("example-1", "C1")
    left, right = revised.findings
    with pytest.raises(ValueError, match="does not match"):
        replace(left, prediction=right.prediction)


def test_result_ids_and_revision_edges_are_checked_before_use():
    a, b = example_index().results.values()
    with pytest.raises(ValueError, match="duplicate result"):
        index_evidence([a, a])
    with pytest.raises(ValueError, match="missing result"):
        index_evidence([b])
    with pytest.raises(ValueError, match="cyclic"):
        index_evidence([replace(a, revises=b.identity), b])
    with pytest.raises(ValueError, match="cyclic"):
        index_evidence([replace(a, revises=a.identity)])
    with pytest.raises(ValueError, match="different kind"):
        index_evidence([a, replace(b, result=b.result.alternate)])
    with pytest.raises(TypeError, match="unsupported"):
        index_evidence([replace(a, result={"value": 1})])


def test_index_is_read_only_and_unknown_ids_are_explicit():
    entries = list(example_index().results.values())
    index = index_evidence(entries)
    entries.clear()
    assert len(index.results) == 2
    with pytest.raises(TypeError):
        index.results[ResultId("a", "b")] = None
    with pytest.raises(TypeError):
        index.sources[SourceId("a", "form", "b")] = None
    with pytest.raises(KeyError):
        index.sources_for(ResultId("missing", "result"))
    with pytest.raises(KeyError):
        index.uses_of(SourceId("missing", "reading", "x"))
    with pytest.raises(ValueError, match="run_id"):
        ResultId(" ", "x")
    with pytest.raises(ValueError, match="source kind"):
        SourceId("run", "other", "x")
    assert not index_evidence(()).uses


def test_example_requires_no_providers_or_network():
    script = """
import runpy
import sys
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
runpy.run_module("devguide.evidence.index_example", run_name="__main__")
assert not {"molsysmt", "peptidemt", "recorda", "praxis"}.intersection(sys.modules)
"""
    output = subprocess.check_output(
        [sys.executable, "-B", "-E", "-S", "-c", script],
        cwd=Path(__file__).resolve().parents[2],
        text=True,
        timeout=10,
    )
    assert (
        "observed difference unknown" in output and "observed difference +2" in output
    )
