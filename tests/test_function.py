"""A claim about a declared form can be reviewed without molecular providers."""

import sys
from dataclasses import replace

import pytest

import proteinmt as pmt

FORM = pmt.variant.ProteinForm("source.1", "ACDX", None, None, None)
fn = pmt.function
CLAIM = fn.FunctionalHypothesis(FORM, "role.1", "exercise.1", "condition.1")
SUPPORT = fn.FunctionalEvidence("study.1", CLAIM, "control", "input.1", "supports")
NEGATIVE = replace(SUPPORT, evidence_id="study.2", outcome="contradicts")


def test_exact_form_uses_the_declared_axis_and_explicit_directions(monkeypatch):
    monkeypatch.setitem(sys.modules, "molsysmt", None)
    review = fn.assess_functional_annotation
    assert review(FORM, CLAIM).source_status == "untested"
    assert review(FORM, CLAIM, [SUPPORT]).subject_status == "supported"
    assert review(FORM, CLAIM, [NEGATIVE]).subject_status == "contradicted"
    result = review(FORM, CLAIM, iter((NEGATIVE, SUPPORT)))
    assert result.source_status == result.subject_status == "conflicting"
    assert [row.evidence for row in result.rows] == [NEGATIVE, SUPPORT]
    assert all(row.issues == () for row in result.rows)
    assert result.form_comparison is result.mapping is None
    assert result.hypothesis.bounds == (0, 4)
    assert result.covered_positions == (0, 1, 2)
    assert result.interval_coverage == 3 / 4


def test_annotation_record_keeps_missing_and_conflicting_evidence_under_policy(
    tmp_path,
):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    path = tmp_path / "annotation.jsonl"
    with rec.session("claim", path=path):
        result, view = fn.assess_functional_annotation(
            FORM, CLAIM, [SUPPORT, NEGATIVE], return_recorda=True
        )
        _, omitted = fn.assess_functional_annotation(
            FORM, CLAIM, iter([SUPPORT]), return_recorda=True
        )
    assert rec.inspect_operation(path, view.operation_id) == view
    op = view.operations[0]
    assert op["inputs"]["evidence_0"] == SUPPORT.evidence_id
    assert op["outputs"]["annotation"]["covered"] == 3
    assert (
        op["outputs"]["annotation"]["subject_status"]
        == result.subject_status
        == "conflicting"
    )
    assert omitted.operations[0]["inputs"]["evidence_ids_omitted"] is True
    with rec.session(
        "private",
        path=tmp_path / "private.jsonl",
        capture_policy=rec.CapturePolicy(inputs=False),
    ):
        _, hidden = fn.assess_functional_annotation(
            FORM, CLAIM, [SUPPORT], return_recorda=True
        )
    assert (
        SUPPORT.evidence_id not in hidden.to_json()
        and FORM.sequence not in view.to_json()
    )


@pytest.mark.parametrize(
    "changes, issue",
    [
        ({"term_id": "role.2"}, "different_term_id"),
        ({"context": "condition.2"}, "different_context"),
        ({"vocabulary_release": "exercise.2"}, "different_vocabulary_release"),
        ({"source": replace(FORM, form_id="other")}, "different_source"),
        ({"interval": (0, 4)}, "different_interval"),
        ({"interval": (1, 2)}, "different_interval"),
    ],
)
def test_near_matches_cannot_create_a_conflict(changes, issue):
    other = replace(NEGATIVE, hypothesis=replace(CLAIM, **changes))
    result = fn.assess_functional_annotation(FORM, CLAIM, [other, SUPPORT])
    assert result.rows[0] == fn.EvidenceReview(other, (issue,))
    assert result.source_status == "supported"
    assert (
        fn.assess_functional_annotation(FORM, CLAIM, [other]).subject_status
        == "untested"
    )


def test_missing_metadata_cannot_establish_an_exact_match():
    missing = replace(CLAIM, vocabulary_release=None, context=None)
    record = replace(SUPPORT, hypothesis=missing, input_id=None)
    for question in (missing, CLAIM):
        result = fn.assess_functional_annotation(FORM, question, [record])
        assert result.subject_status == "unresolved"
        assert result.rows[0].issues == (
            "unknown_vocabulary_release",
            "unknown_context",
            "unknown_input",
        )


@pytest.mark.parametrize(
    "outcome",
    ["score_only", "below_cutoff", "outside_vocabulary", "unavailable", "unreported"],
)
def test_reporting_limits_and_scores_never_imply_explicit_negation(outcome):
    record = replace(
        SUPPORT,
        outcome=outcome,
        reported_score="0.000" if outcome in ("score_only", "below_cutoff") else None,
        threshold="0.20" if outcome == "below_cutoff" else None,
    )
    result = fn.assess_functional_annotation(FORM, CLAIM, [record])
    assert result.rows[0].evidence is record
    assert result.subject_status == (
        "untested" if outcome == "outside_vocabulary" else "unresolved"
    )
    assert (
        fn.assess_functional_annotation(FORM, CLAIM, [record, NEGATIVE]).source_status
        == "contradicted"
    )


def test_reject_mixed_identities_and_duplicates_before_alignment():
    subject = replace(FORM, form_id="fragment", sequence="AC")
    review = fn.assess_functional_annotation
    with pytest.raises(TypeError, match="ProteinForm"):
        review(FORM.sequence, CLAIM)
    with pytest.raises(TypeError, match="FunctionalHypothesis"):
        review(subject, SUPPORT)
    with pytest.raises(TypeError, match="FunctionalEvidence"):
        review(subject, CLAIM, [None])
    with pytest.raises(ValueError, match="evidence_id"):
        review(subject, CLAIM, [SUPPORT, replace(NEGATIVE, evidence_id="study.1")])
    with pytest.raises(ValueError, match="inconsistent"):
        review(replace(FORM, processing="processed"), CLAIM)
    wrong = replace(CLAIM, source=replace(FORM, sequence="ACD"))
    with pytest.raises(ValueError, match="inconsistent"):
        review(subject, CLAIM, [replace(SUPPORT, hypothesis=wrong)])


def test_claim_and_original_record_constraints():
    for invalid in ([], (1,), (0, 1, 2), (True, 3), (1, 3.0)):
        with pytest.raises(TypeError, match="interval"):
            replace(CLAIM, interval=invalid)
    for invalid in ((0, 0), (-1, 2), (3, 2), (3, 5)):
        with pytest.raises(ValueError, match="interval"):
            replace(CLAIM, interval=invalid)
    for field in ("term_id", "vocabulary_release", "context"):
        with pytest.raises(ValueError, match=field):
            replace(CLAIM, **{field: " "})
    with pytest.raises(ValueError, match="sequence"):
        replace(CLAIM, source=replace(FORM, sequence="A-C"))
    with pytest.raises(TypeError, match="FunctionalHypothesis"):
        replace(SUPPORT, hypothesis=None)
    for field in ("method", "evidence_id", "input_id", "threshold", "reported_score"):
        with pytest.raises(ValueError, match=field):
            replace(SUPPORT, **{field: ""})
    with pytest.raises(ValueError, match="outcome"):
        replace(SUPPORT, outcome="missing")
    with pytest.raises(ValueError, match="reported_score"):
        replace(SUPPORT, outcome="score_only")
