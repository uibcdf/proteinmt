"""A supplied brief can be reviewed without a molecular provider or a generator."""

from dataclasses import replace
from datetime import date

import pytest

import proteinmt as pmt

d, v = pmt.design, pmt.variant
PARENT = v.ProteinForm("P", "ACDG", "panel", "intact", "one")
FORM = replace(PARENT, form_id="X", sequence="ADG")
X = d.DesignCandidate("X.1", FORM, PARENT)
SIGNAL = v.Readout("method", "signal", "initial", "index")
RETAINED = v.Readout("other", "retained", "later", "pass index")
GOAL = d.DesignRequirement("signal", "increase", SIGNAL)
KEEP = d.DesignRequirement("keep", "at_least", RETAINED, threshold=1)
SCOPE = d.DesignRequirement("scope", "within_region", region=(1, 2))
BRIEF = d.DesignBrief(
    "review.1", "Review supplied records", PARENT, (SCOPE, GOAL, KEEP)
)


def contrast(value, *, readout=SIGNAL, form=FORM):
    earlier = v.Forecast(
        "archive",
        "saved-run",
        PARENT.form_id,
        form.form_id,
        SIGNAL,
        "decrease",
        date(2026, 1, 2),
    )
    reading = (
        None
        if value is None
        else v.Reading(
            f"result-{value}", form.form_id, readout, value, date(2026, 1, 3)
        )
    )
    return v.review_contrast(
        PARENT,
        form,
        readout=SIGNAL,
        reference_reading=v.Reading("P", PARENT.form_id, SIGNAL, 10, date(2026, 1, 1)),
        alternate_reading=reading,
        forecast=earlier,
    )


def retention(value, form=FORM):
    return v.review_observation(
        form, RETAINED, v.Reading("observed", form.form_id, RETAINED, value, None)
    )


def test_withdrawal_disagreement_and_revision_keep_the_original_reviews():
    initial = d.assess_design(X, brief=BRIEF, evidence={"signal": contrast(None)})
    assert initial.candidate.origin is None and initial.brief is BRIEF
    assert initial.for_requirement("scope").issues == ("missing_evidence",)
    withheld = initial.for_requirement("signal")
    assert withheld.status == "unevaluated"
    assert withheld.checks[0].issues == ("alternate_missing_reading",)
    assert withheld.checks[0].evidence.forecast.direction == "decrease"
    supplied = contrast(12)
    later = d.assess_design(
        X, brief=BRIEF, evidence={"keep": retention(1), "signal": supplied}
    )
    assert [r.status for r in later.requirements] == [
        "unevaluated",
        "satisfied",
        "satisfied",
    ]
    observed = later.for_requirement("signal").checks[0].evidence
    assert (
        observed is supplied
        and observed.difference == 2
        and observed.agreement is False
    )
    assert initial.for_requirement("signal").checks[0].evidence.difference is None
    assert initial.for_requirement("keep").status == "unevaluated"
    with pytest.raises(KeyError):
        later.for_requirement("unknown")


def test_opposite_observations_do_not_vote_or_erase_unavailable_readings():
    a, b = contrast(12), contrast(9)
    incompatible = contrast(14, readout=replace(SIGNAL, conditions="different"))
    records = (a, b, a, incompatible)
    review = d.assess_design(X, brief=BRIEF, evidence={"signal": iter(records)})
    item = review.for_requirement("signal")
    assert item.status == "conflicting"
    assert tuple(row.evidence for row in item.checks) == records
    assert item.checks[-1].issues == ("alternate_different_conditions",)
    assert item.checks[-1].status == "unevaluated"
    assert (
        d.assess_design(X, brief=BRIEF, evidence={"signal": [b, incompatible]})
        .for_requirement("signal")
        .status
        == "violated"
    )


@pytest.mark.parametrize(
    "criterion,value,status",
    [
        ("increase", 10, "violated"),
        ("increase", 11, "satisfied"),
        ("decrease", 9, "satisfied"),
        ("unchanged", 10, "satisfied"),
        ("unchanged", 11, "violated"),
    ],
)
def test_directions_are_descriptive(criterion, value, status):
    brief = replace(BRIEF, requirements=(replace(GOAL, criterion=criterion),))
    item = d.assess_design(
        X, brief=brief, evidence={"signal": contrast(value)}
    ).for_requirement("signal")
    assert item.status == status


def test_parentless_threshold_and_a_requirement_excluded_by_the_brief():
    absolute = replace(KEEP, requirement_id="maximum", criterion="at_most")
    excluded = replace(KEEP, exclusion_reason="outside the revised question")
    brief = d.DesignBrief(
        "absolute.1", "Review a supplied form", None, (absolute, excluded)
    )
    candidate = d.DesignCandidate("proposal", FORM, None)
    missing = d.assess_design(candidate, brief=brief)
    assert [r.status for r in missing.requirements] == ["unevaluated", "inapplicable"]
    review = d.assess_design(
        candidate, brief=brief, evidence={"maximum": retention(1), "keep": retention(0)}
    )
    assert review.for_requirement("maximum").status == "satisfied"
    assert review.for_requirement("keep").checks[0].status == "inapplicable"
    assert review.for_requirement("keep").issues == ("outside the revised question",)
    with pytest.raises(ValueError, match="parent"):
        replace(brief, requirements=(GOAL,))
    with pytest.raises(ValueError, match="parent"):
        replace(brief, requirements=(SCOPE,))


def test_wrong_form_and_wrong_requested_assay_never_establish_satisfaction():
    other = replace(FORM, form_id="Y")
    changed = replace(
        BRIEF, requirements=(replace(GOAL, readout=replace(SIGNAL, assay="B")), KEEP)
    )
    review = d.assess_design(
        X,
        brief=changed,
        evidence={
            "signal": [contrast(12), contrast(13, form=other)],
            "keep": retention(1, form=other),
        },
    )
    assert all(r.status == "unevaluated" for r in review.requirements)
    assert [c.issues for c in review.for_requirement("signal").checks] == [
        ("different_assay",),
        ("different_forms",),
    ]
    assert review.for_requirement("keep").checks[0].issues == ("different_form",)
    unknown = replace(KEEP, readout=replace(RETAINED, conditions=None))
    item = d.assess_design(
        X,
        brief=replace(BRIEF, requirements=(unknown,)),
        evidence={"keep": retention(1)},
    ).for_requirement("keep")
    assert item.status == "unevaluated"
    assert item.checks[0].issues == ("unknown_conditions",)


@pytest.mark.parametrize("threshold", [None, True, "1", float("nan"), float("inf")])
def test_absolute_threshold_is_finite_and_dimensionless(threshold):
    with pytest.raises(ValueError, match="threshold"):
        replace(KEEP, threshold=threshold)


def test_invalid_briefs_and_records_do_not_disappear():
    with pytest.raises(ValueError, match="distinct"):
        replace(BRIEF, requirements=(GOAL, GOAL))
    with pytest.raises(ValueError, match="distinct"):
        replace(BRIEF, requirements=())
    with pytest.raises(ValueError, match="interval"):
        replace(BRIEF, requirements=(replace(SCOPE, region=(0, 5)),))
    with pytest.raises(ValueError, match="same parent"):
        d.assess_design(replace(X, parent=None), brief=BRIEF)
    with pytest.raises(TypeError, match="DesignCandidate"):
        d.assess_design(FORM, brief=BRIEF)
    with pytest.raises(ValueError, match="unknown requirement"):
        d.assess_design(X, brief=BRIEF, evidence={"extra": []})
    with pytest.raises(TypeError, match="Observation"):
        d.assess_design(X, brief=BRIEF, evidence={"keep": contrast(12)})
    with pytest.raises(ValueError, match="inconsistent protein form"):
        d.assess_design(
            X,
            brief=BRIEF,
            evidence={"keep": retention(1, form=replace(FORM, processing="other"))},
        )
    with pytest.raises(ValueError, match="inconsistent contrast"):
        d.assess_design(
            X, brief=BRIEF, evidence={"signal": replace(contrast(9), difference=2)}
        )
    with pytest.raises(ValueError, match="inconsistent observation"):
        d.assess_design(
            X,
            brief=BRIEF,
            evidence={"keep": replace(retention(1), issues=("unknown",))},
        )
