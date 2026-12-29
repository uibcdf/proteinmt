"""Follow the same brief across two supplied proposals and a later reading."""

from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence.form_example import (
    ALTERNATE,
    ARCHIVE,
    BASELINE,
    LATER,
    REFERENCE,
    SIGNAL,
)

v, d = pmt.variant, pmt.design
SCOPE = d.DesignRequirement("region", "within_region", region=(1, 2))
GOAL = d.DesignRequirement("signal", "increase", SIGNAL)
KEEP = v.Readout("check-2", "retained", "later", "binary")
RETENTION = d.DesignRequirement("retention", "at_least", KEEP, threshold=1)
BRIEF = d.DesignBrief(
    "brief.1", "Review three supplied observations", REFERENCE, (SCOPE, GOAL, RETENTION)
)


@pytest.fixture(scope="module", autouse=True)
def provider():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")


def _statuses(review):
    return tuple(row.status for row in review.requirements)


def _retained(form):
    return v.review_observation(
        form, KEEP, v.Reading("test-" + form.form_id, form.form_id, KEEP, 1, None)
    )


def test_case_x_keeps_each_disclosure_and_the_observation_against_forecast():
    candidate = d.DesignCandidate("x", ALTERNATE, REFERENCE)
    scope = v.compare_proteoforms(REFERENCE, ALTERNATE)

    def review(reading, **records):
        result = v.review_contrast(
            REFERENCE,
            ALTERNATE,
            readout=SIGNAL,
            reference_reading=BASELINE,
            alternate_reading=reading,
            forecast=ARCHIVE,
        )
        return d.assess_design(
            candidate,
            brief=BRIEF,
            evidence={"region": scope, "signal": result, **records},
        )

    first = review(None)
    second = review(LATER)
    other = review(replace(LATER, readout=replace(SIGNAL, assay="other")))
    final = review(LATER, retention=_retained(ALTERNATE))
    assert (
        _statuses(first)
        == _statuses(other)
        == ("satisfied", "unevaluated", "unevaluated")
    )
    assert _statuses(second) == ("satisfied", "satisfied", "unevaluated")
    assert _statuses(final) == ("satisfied",) * 3
    result = final.for_requirement("signal").checks[0].evidence
    assert (
        result.forecast is ARCHIVE
        and result.agreement is False
        and result.difference == 2
    )
    assert other.for_requirement("signal").checks[0].issues == (
        "alternate_different_assay",
    )


def test_case_y_measurements_survive_an_outside_change_and_a_revised_scope():
    form = replace(REFERENCE, form_id="Y.1", sequence="ATDF")
    candidate = d.DesignCandidate("y", form, REFERENCE)
    scope = v.compare_proteoforms(REFERENCE, form)
    outcome = v.review_contrast(
        REFERENCE,
        form,
        readout=SIGNAL,
        reference_reading=BASELINE,
        alternate_reading=v.Reading("record-Y", form.form_id, SIGNAL, 13, None),
    )
    records = {"region": scope, "signal": outcome, "retention": _retained(form)}
    first = d.assess_design(candidate, brief=BRIEF, evidence=records)
    wider = replace(
        BRIEF,
        brief_id="brief.2",
        requirements=(replace(SCOPE, region=(1, 4)), GOAL, RETENTION),
    )
    later = d.assess_design(candidate, brief=wider, evidence=records)
    assert _statuses(first) == ("violated", "satisfied", "satisfied")
    assert first.for_requirement("region").checks[0].outside_changes == (
        scope.changes[1],
    )
    assert _statuses(later) == ("satisfied",) * 3
    assert later.requirements[1:] == first.requirements[1:]
    assert first.brief is BRIEF and later.brief is wider
    assert later.for_requirement("signal").checks[0].evidence is outcome
    assert outcome.difference == 3


@pytest.mark.parametrize(
    "parent,other,span,status,reason",
    [
        ("ACDE", "ACTDE", (1, 3), "satisfied", None),
        ("ACDE", "ACTDE", (1, 2), "unevaluated", "insertion_at_boundary"),
        ("ACDE", "ACTDE", (2, 4), "unevaluated", "insertion_at_boundary"),
        ("ACDE", "ACTDE", (0, 1), "violated", None),
        ("ACDE", "AC", (2, 3), "violated", None),
        ("ACCDE", "ACDF", (1, 5), "unevaluated", "ambiguous_correspondence"),
        ("ACCDE", "ACDF", (1, 3), "violated", "ambiguous_correspondence"),
    ],
)
def test_the_parent_axis_decides_scope_without_resolving_a_repeat(
    parent, other, span, status, reason
):
    ref, alt = replace(REFERENCE, sequence=parent), replace(ALTERNATE, sequence=other)
    brief = replace(BRIEF, parent=ref, requirements=(replace(SCOPE, region=span),))
    row = d.assess_design(
        d.DesignCandidate("candidate", alt, ref),
        brief=brief,
        evidence={"region": v.compare_proteoforms(ref, alt)},
    ).for_requirement("region")
    assert row.status == status
    if reason is not None:
        assert reason in row.checks[0].issues


def test_wrong_subject_chemistry_and_search_budget_never_confirm_scope():
    for form, report, issue in (
        (
            ALTERNATE,
            v.compare_proteoforms(REFERENCE, ALTERNATE, max_alignment_cells=2),
            "alignment_cell_budget",
        ),
        (
            replace(ALTERNATE, form_id="another"),
            v.compare_proteoforms(REFERENCE, ALTERNATE),
            "different_forms",
        ),
        (
            replace(ALTERNATE, chemical_state="other"),
            v.compare_proteoforms(
                REFERENCE, replace(ALTERNATE, chemical_state="other")
            ),
            "different_chemical_state",
        ),
    ):
        review = d.assess_design(
            d.DesignCandidate("candidate", form, REFERENCE),
            brief=BRIEF,
            evidence={"region": report},
        )
        scope = review.for_requirement("region")
        assert scope.status == "unevaluated" and issue in scope.checks[0].issues
