"""A change concerns specific questions, not every revision of a study."""

from dataclasses import FrozenInstanceError, replace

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
    REFERENCE,
    SIGNAL,
)
from devguide.evidence.impact_example import (
    CORRECTED_KEY,
    ORIGINAL_KEY,
    corrected_index,
)
from devguide.evidence.impact_review import review_source_change
from devguide.evidence.reagent_review import review_form_positions
from devguide.evidence.revision_review import example_revision, review_map_revision
from devguide.evidence.snapshot import load_evidence, save_evidence
from devguide.evidence.study import SOURCE_SHA256, sample
from proteinmt.family import AlignedRow, get_conservation_profile
from proteinmt.variant import compare_forms, review_contrast, review_observation

BEFORE, AFTER, CORRECTED = (
    ResultId(run, "P-X") for run in ("before", "after", "corrected")
)


def test_corrected_reading_reopens_only_the_old_comparison(tmp_path):
    path = tmp_path / "reviews.json"
    digest = save_evidence(corrected_index(), path)
    index = load_evidence(path, expected_sha256=digest)
    report = review_source_change(
        index, ORIGINAL_KEY, replacement=CORRECTED_KEY, reason="Transcription error"
    )
    assert report.source == ORIGINAL_KEY and report.replacement == CORRECTED_KEY
    assert report.reason == "Transcription error"
    assert [(f.result_id, f.conclusion, f.occurrence) for f in report.needs_review] == [
        (AFTER, "reading", "alternate"),
        (AFTER, "difference", None),
        (AFTER, "agreement", None),
    ]
    assert all(f.triggers == index.uses_of(ORIGINAL_KEY) for f in report.needs_review)
    assert [f.conclusion for f in report.unaffected if f.result_id == AFTER] == [
        "form_comparison",
        "reading",
    ]
    assert all(f in report.unaffected for f in report.for_result(CORRECTED))
    assert all(f in report.unaffected for f in report.for_result(BEFORE))
    first_difference = next(
        f for f in report.for_result(BEFORE) if f.conclusion == "difference"
    )
    assert first_difference.prior_limits == ("alternate.missing_reading",)
    assert index.results[CORRECTED].revises == AFTER
    assert [
        (r.result.difference, r.result.agreement) for r in index.results.values()
    ] == [(None, None), (2, False), (-1, True)]
    assert index == load_evidence(path, expected_sha256=digest)
    with pytest.raises(FrozenInstanceError):
        report.needs_review[0].triggers = ()


def test_shared_forecast_only_changes_the_question_of_agreement():
    original = corrected_index()
    key = SourceId("study-1", "forecast", ARCHIVE.source)
    for entries in (original.results.values(), reversed(original.results.values())):
        index = index_evidence(entries)
        report = review_source_change(index, key, reason="Check issue date")
        assert tuple(f.result_id for f in report.needs_review) == tuple(index.results)
        assert all(f.conclusion == "agreement" for f in report.needs_review)
        assert all(f.triggers[0].role == "direction" for f in report.needs_review)
        assert all(f.conclusion != "agreement" for f in report.unaffected)
        first = next(f for f in report.needs_review if f.result_id == BEFORE)
        assert first.prior_limits == ("alternate.missing_reading",)


def test_rejected_use_preserves_the_exclusion_and_both_roles():
    contrast = review_contrast(
        REFERENCE,
        ALTERNATE,
        readout=SIGNAL,
        reference_reading=BASELINE,
        alternate_reading=BASELINE,
    )
    index = index_evidence([StudyResult(AFTER, contrast)])
    key = SourceId("after", "reading", BASELINE.source)
    report = review_source_change(index, key, reason="Check form assignment")
    left, right, difference, agreement = report.needs_review
    assert not left.prior_limits and right.prior_limits == ("different_form",)
    assert [u.role for u in difference.triggers] == ["reference", "alternate"]
    assert difference.prior_limits == ("alternate.different_form",)
    assert agreement.prior_limits == (
        "alternate.different_form",
        "forecast.missing_forecast",
    )
    assert contrast.difference is None


def test_a_form_in_one_scope_cannot_affect_a_matching_id_in_another():
    missing = replace(ALTERNATE, sequence=None)
    zero = replace(BASELINE, value=0)
    entries = [
        StudyResult(ResultId("run", "forms"), compare_forms(REFERENCE, missing)),
        StudyResult(
            ResultId("run", "pairs"), review_form_positions(REFERENCE, missing)
        ),
        StudyResult(
            ResultId("run", "read"), review_observation(REFERENCE, SIGNAL, zero)
        ),
        StudyResult(
            ResultId("other", "read"), review_observation(REFERENCE, SIGNAL, zero)
        ),
    ]
    index = index_evidence(entries)
    form = SourceId("run", "form", REFERENCE.form_id)
    review = review_source_change(index, form, reason="Check provenance")
    assert [(f.conclusion, f.prior_limits) for f in review.needs_review] == [
        ("form_comparison", ("sequence",)),
        ("form_comparison", ("sequence",)),
        ("exact_positions", ("missing_sequence",)),
        ("reading", ()),
    ]
    assert [f.result_id for f in review.unaffected] == [entries[-1].identity]
    assert entries[-1].result.value == 0


def test_family_projection_depends_only_on_the_reference_row():
    rows = (AlignedRow("a", "AC-", "s"), AlignedRow("b", "A--", "s"))
    a = get_conservation_profile(rows, reference="a", count_by="sample")
    b = get_conservation_profile(reversed(rows), reference="b")
    index = index_evidence(
        [
            StudyResult(ResultId("family", "grouped"), a),
            StudyResult(ResultId("family", "individual"), b),
        ]
    )
    key = SourceId("family", "aligned_row", "b")
    review = review_source_change(index, key, reason="Sample reassignment")
    assert [(f.result_id.occurrence_id, f.conclusion) for f in review.needs_review] == [
        ("grouped", "occurrence_counts"),
        ("grouped", "sample_counts"),
        ("individual", "reference_projection"),
        ("individual", "occurrence_counts"),
    ]
    assert review.needs_review[1].prior_limits == ("conflicting_rows",)
    assert [f.conclusion for f in review.unaffected] == ["reference_projection"]
    assert a.columns is None


def test_map_change_stays_with_its_occurrence_and_local_comparison():
    records = {row["occurrence"]: row for row in sample()["predictions"]}
    revision, payload = example_revision()
    original = review_map_revision(records)
    single = review_map_revision(
        records, target="example-1", revision=revision, map_bytes=payload
    )
    complete = review_map_revision(records, revision=revision, map_bytes=payload)
    partial = review_map_revision(
        {"example-1": records["example-1"]}, revision=revision
    )
    entries = [
        StudyResult(ResultId("archive", "C1"), original),
        StudyResult(ResultId("one", "example-1"), single),
        StudyResult(ResultId("two", "C1"), complete, revises=ResultId("archive", "C1")),
        StudyResult(ResultId("partial", "C1"), partial),
    ]
    index = index_evidence(entries)
    changed = SourceId(SOURCE_SHA256, "map_revision", revision.revision_id)
    report = review_source_change(index, changed, reason="Recheck the replacement map")
    assert [(f.result_id.run_id, f.occurrence) for f in report.needs_review] == [
        ("one", "example-1"),
        ("two", "example-1"),
        ("two", "C1"),
        ("partial", "example-1"),
        ("partial", "C1"),
    ]
    assert all(f.triggers[0].role == "position_map" for f in report.needs_review)
    assert all(not f.needs_review for f in report.for_result(entries[0].identity))
    assert report.for_result(entries[0].identity)[0].prior_limits == ("missing_map",)
    structural, sequence, comparison = report.for_result(entries[-1].identity)
    assert structural.prior_limits == ("missing_map",)
    assert not sequence.needs_review and sequence.prior_limits == (
        "missing_occurrence",
    )
    assert comparison.prior_limits == (
        "example-1.missing_map",
        "example-2.missing_occurrence",
    )
    assert complete.needs_review == ("example-1", "C1")

    prediction = SourceId(SOURCE_SHA256, "prediction", "example-2")
    second = review_source_change(
        index, prediction, reason="Review original observation"
    )
    assert [(f.result_id.run_id, f.occurrence) for f in second.needs_review] == [
        ("archive", "example-2"),
        ("archive", "C1"),
        ("two", "example-2"),
        ("two", "C1"),
    ]
    assert second.for_result(entries[2].identity)[0].prior_limits == ("changed_map",)


def test_review_requires_known_exact_keys_and_a_reason():
    index = corrected_index()
    absent = replace(ORIGINAL_KEY, scope="absent")
    forecast = SourceId("study-1", "forecast", ARCHIVE.source)
    with pytest.raises(TypeError, match="source ID"):
        review_source_change(index, ORIGINAL_KEY.identifier, reason="Check")
    with pytest.raises(KeyError):
        review_source_change(index, absent, reason="Check")
    with pytest.raises(KeyError):
        review_source_change(index, ORIGINAL_KEY, replacement=absent, reason="Check")
    with pytest.raises(ValueError, match="different source key"):
        review_source_change(
            index, ORIGINAL_KEY, replacement=ORIGINAL_KEY, reason="Check"
        )
    with pytest.raises(ValueError, match="same source kind"):
        review_source_change(index, ORIGINAL_KEY, replacement=forecast, reason="Check")
    with pytest.raises(ValueError, match="reason"):
        review_source_change(index, ORIGINAL_KEY, reason=" ")
    with pytest.raises(ValueError, match="inconsistent evidence index"):
        review_source_change(replace(index, uses=()), ORIGINAL_KEY, reason="Check")
    with pytest.raises(KeyError):
        review_source_change(index, ORIGINAL_KEY, reason="Check").for_result(
            ResultId("missing", "P-X")
        )
