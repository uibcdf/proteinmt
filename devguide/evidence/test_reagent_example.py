"""Exercise the real owner readers with a synthetic, saved assessment."""

import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import peptidemt as pm
import pytest

from devguide.evidence.evidence_index import (
    ResultId,
    SourceId,
    StudyResult,
    index_evidence,
)
from devguide.evidence.form_example import ALTERNATE, REFERENCE, SIGNAL
from devguide.evidence.impact_review import review_source_change
from devguide.evidence.reagent_example import (
    COPIES,
    PEPTIDE,
    REAGENT,
    SNAPSHOT,
    WHOLE,
    Placement,
    reopen_peptide,
    review_form_positions,
    review_reagent,
)


def _review(placements=COPIES, *, reading=WHOLE, peptide=PEPTIDE, form=REAGENT):
    return review_reagent(
        form,
        placements,
        saved=SNAPSHOT.read_bytes(),
        peptide=peptide,
        readout=SIGNAL,
        reading=reading,
    )


def test_reference_axis_and_missing_sequence_are_distinct():
    comparison, evidence = review_form_positions(REFERENCE, ALTERNATE)
    assert comparison.differences == ("sequence",)
    assert evidence.schema == "molsysmt.invariant_sequence_pairs@1"
    assert evidence.query_indices == (0, 1, 2, 3)
    assert evidence.reference_indices == (0, None, 1, 2)
    assert evidence.pair_status == ("identical", "gap", "identical", "identical")
    assert evidence.exact_positions is None
    missing, mapping = review_form_positions(
        REFERENCE, replace(ALTERNATE, sequence=None)
    )
    assert missing.unresolved == ("sequence",) and mapping is None
    assert not missing.differences


def test_different_processing_survives_identical_molsysmt_pairs():
    other = replace(REFERENCE, form_id="mature", processing="processed")
    forms, mapping = review_form_positions(REFERENCE, other)
    assert mapping.exact_positions == (0, 1, 2, 3)
    assert forms.differences == ("processing",)


def test_two_placements_link_back_to_one_isolated_zero():
    result = _review()
    assert result.peptide == PEPTIDE
    assert not result.placement_issue
    assert [e.exact_positions for _, e in result.placements] == [(0, 1, 2), (3, 4, 5)]
    assert result.whole.value == 7
    saved = SNAPSHOT.read_bytes()
    isolated = reopen_peptide(saved, result.peptide)
    assert isolated["run"]["profile_id"] == "illustrative-profile"
    assert isolated["run"]["profile_version"] == 2
    assert isolated["run"]["outputs"][0]["meaning"] == "Dimensionless study index"
    assert isolated["view"] == {"sequence": "AAA"}
    assert isolated["output"]["native_value"] == "0"
    assert isolated["output"]["available"] and isolated["output"]["value"] == 0
    assert not isolated["output"]["issues"]
    later = _review(reading=None)
    assert later.placements == result.placements
    assert later.whole.value is None and later.whole.issues == ("missing_reading",)
    assert reopen_peptide(saved, later.peptide) == isolated
    assert _review(reading=replace(WHOLE, value=0)).whole.value == 0
    assert _review(reading=replace(WHOLE, form_id="other")).whole.issues == (
        "different_form",
    )


def test_index_keeps_one_peptide_reference_for_multiple_placements():
    before, after = ResultId("study", "withheld"), ResultId("study", "disclosed")
    mapped = ResultId("study", "correspondence")
    positions = review_form_positions(REFERENCE, ALTERNATE)
    index = index_evidence(
        [
            StudyResult(before, _review(reading=None)),
            StudyResult(after, _review(), revises=before),
            StudyResult(mapped, positions),
        ]
    )
    assert index.sources_for(before) == (
        SourceId("study", "form", REAGENT.form_id),
        PEPTIDE,
    )
    assert index.sources_for(after).count(PEPTIDE) == 1
    assert [(use.result_id, use.occurrence) for use in index.uses_of(PEPTIDE)] == [
        (before, "copy-1"),
        (before, "copy-2"),
        (after, "copy-1"),
        (after, "copy-2"),
    ]
    whole = SourceId("study", "reading", WHOLE.source)
    assert [u.result_id for u in index.uses_of(whole)] == [after]
    assert index.results[before].result.whole.value is None
    assert index.results[after].result.whole.value == 7
    reference = index.sources[PEPTIDE]
    assert reopen_peptide(SNAPSHOT.read_bytes(), reference)["output"]["value"] == 0
    assert index.results[mapped].result.positions.reference_indices == (0, None, 1, 2)
    assert [index.sources[key] for key in index.sources_for(mapped)] == [
        REFERENCE,
        ALTERNATE,
    ]


def test_labels_and_order_do_not_identify_a_copy():
    a, b = COPIES
    swapped = (replace(b, label=a.label), replace(a, label=b.label))
    before, after = _review(), _review(swapped)
    assert [p for p, _ in after.placements] == list(swapped)
    assert {p.occurrence: e for p, e in before.placements} == {
        p.occurrence: e for p, e in after.placements
    }
    assert before.whole == after.whole and before.peptide == after.peptide
    with pytest.raises(ValueError, match="distinct"):
        _review((a, a))


def test_peptide_and_whole_reading_reopen_different_findings():
    old = ResultId("reagent", "first")
    later = ResultId("reagent", "second")
    placements = (Placement("uncertain", "second", None), COPIES[1])
    rowless = replace(PEPTIDE, token="input-1", row_index=None)
    index = index_evidence(
        [
            StudyResult(old, _review(placements)),
            StudyResult(later, _review(placements, peptide=rowless), revises=old),
        ]
    )
    peptide = review_source_change(
        index, PEPTIDE, reason="Review the isolated assessment"
    )
    assert [
        (f.result_id, f.occurrence, f.prior_limits) for f in peptide.needs_review
    ] == [(old, "uncertain", ("ambiguous",)), (old, "copy-2", ())]
    assert all(f.conclusion == "placement" for f in peptide.needs_review)
    assert [f.triggers[0] for f in peptide.needs_review] == list(index.uses_of(PEPTIDE))
    whole = SourceId("reagent", "reading", WHOLE.source)
    reading = review_source_change(
        index, whole, reason="Check the whole-reagent reading"
    )
    assert [(f.result_id, f.conclusion) for f in reading.needs_review] == [
        (old, "whole_reading"),
        (later, "whole_reading"),
    ]
    form = SourceId("reagent", "form", REAGENT.form_id)
    assert not review_source_change(index, form, reason="Recheck the form").unaffected


def test_one_ambiguous_occurrence_cannot_create_two_copies():
    unresolved = Placement("unplaced", "first", None)
    single = _review((unresolved,))
    assert len(single.placements) == 1
    _, ambiguous = single.placements[0]
    assert ambiguous.pair_status == ("ambiguous",) * 3
    assert ambiguous.exact_positions is None
    mixed = _review((unresolved, COPIES[1]))
    assert mixed.placements[0][1] == ambiguous
    assert mixed.placements[1][1].exact_positions == (3, 4, 5)
    assert mixed.whole == single.whole
    missing = _review(form=replace(REAGENT, sequence=None))
    assert missing.placement_issue == "missing_reagent_sequence"
    assert missing.placements == tuple((item, None) for item in COPIES)
    assert missing.whole.value == WHOLE.value


def test_rowless_abstention_is_distinct_from_zero_for_identical_letters():
    missing = replace(PEPTIDE, token="input-1", row_index=None)
    result = _review(peptide=missing)
    isolated = reopen_peptide(SNAPSHOT.read_bytes(), result.peptide)
    assert isolated["output"] is None
    assert isolated["status"] == {"status": "abstained", "reason": "no reading"}
    assert result.whole.value == 7
    assert result.placements == _review().placements


@pytest.mark.parametrize(
    "change,reason",
    [
        ({"snapshot_id": "other"}, "snapshot_id"),
        ({"run_id": "other"}, "run_id"),
        ({"token": "other"}, "token"),
        ({"output_key": "other"}, "output_key"),
        ({"row_index": False}, "provider row"),
        ({"row_index": 1}, "provider row"),
        ({"row_index": None}, "declared status"),
        ({"token": "input-1"}, "provider row"),
    ],
)
def test_misdirected_peptide_reference_fails(change, reason):
    with pytest.raises(ValueError, match=reason):
        reopen_peptide(SNAPSHOT.read_bytes(), replace(PEPTIDE, **change))


def test_snapshot_identity_comes_from_peptidemt():
    saved = SNAPSHOT.read_bytes()
    restored = pm.AssessmentSet.from_json(saved)
    assert (
        pm.review_assessments(restored)["assessment_sha256"]
        == PEPTIDE.assessment_sha256
    )
    assert reopen_peptide(saved, PEPTIDE) == reopen_peptide(restored.to_json(), PEPTIDE)
    changed = replace(restored, details={"revision": "later"})
    with pytest.raises(ValueError, match="digest"):
        reopen_peptide(changed.to_json(), PEPTIDE)


def test_provider_example_runs_under_the_offline_guards():
    script = """
import runpy
import sys
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
runpy.run_module("devguide.evidence.reagent_example", run_name="__main__")
"""
    output = subprocess.check_output(
        [sys.executable, "-B", "-c", script],
        text=True,
        cwd=Path(__file__).resolve().parents[2],
        timeout=45,
    )
    assert "Isolated peptide input-0 0.0" in output
    assert "Whole reagent 7" in output
    assert "Without the whole-reagent reading ('missing_reading',)" in output
