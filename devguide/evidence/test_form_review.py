"""Controls for descriptive contrasts and the scope of an archived forecast."""

from dataclasses import replace
from datetime import date

import pytest

from devguide.evidence.form_example import (
    ALTERNATE,
    ARCHIVE,
    BASELINE,
    LATER,
    REFERENCE,
    SIGNAL,
)
from proteinmt.variant import compare_forms, review_contrast


def _review(
    reading=LATER,
    *,
    forecast=ARCHIVE,
    baseline=BASELINE,
    readout=SIGNAL,
    form=ALTERNATE,
):
    return review_contrast(
        REFERENCE,
        form,
        readout=readout,
        reference_reading=baseline,
        alternate_reading=reading,
        forecast=forecast,
    )


def test_disclosure_preserves_the_direction_and_the_original_readings():
    first = _review(None)
    assert first.difference is first.agreement is None
    assert first.alternate.issues == ("missing_reading",)
    later = _review()
    assert later.reference.reading == BASELINE and later.alternate.reading == LATER
    assert later.difference == 2 and later.agreement is False
    assert later.forecast == first.forecast == ARCHIVE
    assert later.forms.differences == ("sequence",)
    assert not later.forms.unresolved
    assert first.forms.sequence_only_issues == later.forms.sequence_only_issues == ()
    assert first.alternate.reading is None
    observed_only = _review(forecast=None)
    assert observed_only.difference == later.difference
    assert observed_only.agreement is None
    assert observed_only.forecast_issues == ("missing_forecast",)


@pytest.mark.parametrize("field", ["assay", "endpoint", "conditions", "scale"])
def test_assay_scope_is_explicit_and_missing_context_never_matches(field):
    different = replace(SIGNAL, **{field: "other"})
    reading = replace(LATER, readout=different)
    result = _review(reading)
    assert result.alternate.reading == reading
    assert result.difference is result.agreement is None
    assert result.alternate.issues == ("different_" + field,)
    unknown = replace(SIGNAL, **{field: None})
    incomplete = _review(
        replace(LATER, readout=unknown),
        baseline=replace(BASELINE, readout=unknown),
        readout=unknown,
    )
    assert incomplete.difference is None
    assert (
        incomplete.reference.issues
        == incomplete.alternate.issues
        == ("unknown_" + field,)
    )
    wrong_forecast = _review(forecast=replace(ARCHIVE, readout=different))
    assert wrong_forecast.difference == 2 and wrong_forecast.agreement is None
    assert wrong_forecast.forecast_issues == ("different_" + field,)


@pytest.mark.parametrize(
    "change, issue",
    [
        ({"reference_id": "X.1", "alternate_id": "P.1"}, "different_form_pair"),
        ({"issued_on": None}, "unknown_chronology"),
        ({"issued_on": LATER.available_on}, "forecast_not_earlier"),
        ({"issued_on": date(2026, 1, 4)}, "forecast_not_earlier"),
    ],
)
def test_forecast_scope_and_time_never_change_the_measurement(change, issue):
    result = _review(forecast=replace(ARCHIVE, **change))
    assert result.difference == 2
    assert result.agreement is None and result.forecast_issues == (issue,)


def test_zero_and_no_change_are_real_observations():
    zero = _review(replace(LATER, value=0))
    assert zero.difference == -10 and zero.agreement is True
    tie = _review(
        replace(LATER, value=10), forecast=replace(ARCHIVE, direction="unchanged")
    )
    assert tie.difference == 0 and tie.agreement is True
    missing = _review(replace(LATER, value=None))
    assert missing.difference is None and missing.alternate.issues == ("missing_value",)
    assert _review(baseline=None).difference is None
    assert _review(replace(LATER, available_on=None)).forecast_issues == (
        "unknown_chronology",
    )


def test_identical_letters_cannot_replace_the_assayed_form():
    other = replace(
        REFERENCE, form_id="processed", processing="mature", chemical_state=None
    )
    forms = compare_forms(REFERENCE, other)
    assert forms.differences == ("processing",)
    assert forms.unresolved == ("chemical_state",)
    wrong = _review(BASELINE, form=other)
    assert wrong.alternate.issues == ("different_form",)
    assert wrong.difference is None
    assert compare_forms(REFERENCE, replace(other, sequence=None)).unresolved == (
        "sequence",
        "chemical_state",
    )


def test_additional_differences_stay_visible_alongside_the_whole_form_contrast():
    other = replace(ALTERNATE, form_id="Y.1", background="background-B")
    result = _review(replace(LATER, form_id="Y.1", value=13), form=other, forecast=None)
    assert result.difference == 3
    assert result.forms.differences == ("sequence", "background")
    assert result.forms.sequence_only_issues == ("different_background",)


def test_only_declared_difference_and_measured_difference_are_independent():
    other = replace(
        ALTERNATE, form_id="processed-X.1", processing="mature", chemical_state=None
    )
    forms = compare_forms(REFERENCE, other)
    assert forms.sequence_only_issues == (
        "different_processing",
        "unknown_chemical_state",
    )
    reading = replace(LATER, source="processed-X", form_id=other.form_id)
    matched = _review(reading, form=other, forecast=None)
    assert matched.forms == forms and matched.difference == 2
    changed = replace(reading, readout=replace(SIGNAL, conditions="later"))
    unmatched = _review(changed, form=other, forecast=None)
    assert unmatched.forms == forms and unmatched.difference is None
    assert unmatched.alternate.issues == ("different_conditions",)


@pytest.mark.parametrize(
    "sequence, issue",
    [(REFERENCE.sequence, "same_sequence"), (None, "unknown_sequence")],
)
def test_missing_and_identical_sequences_have_distinct_limits(sequence, issue):
    other = replace(ALTERNATE, sequence=sequence)
    assert compare_forms(REFERENCE, other).sequence_only_issues == (issue,)


@pytest.mark.parametrize("value", [float("nan"), float("inf"), True, "12"])
def test_reject_invalid_numbers(value):
    with pytest.raises(ValueError, match="finite"):
        replace(LATER, value=value)


def test_invalid_request_is_distinct_from_incomplete_evidence():
    with pytest.raises(ValueError, match="distinct"):
        compare_forms(REFERENCE, REFERENCE)
    with pytest.raises(ValueError, match="nonblank"):
        replace(SIGNAL, assay=" ")
    with pytest.raises(TypeError, match="Reading"):
        _review(ARCHIVE)
    with pytest.raises(ValueError, match="direction"):
        replace(ARCHIVE, direction="unknown")
    with pytest.raises(ValueError, match="nonfinite difference"):
        _review(replace(LATER, value=1e308), baseline=replace(BASELINE, value=-1e308))
