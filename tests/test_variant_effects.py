"""Review paired observations from an installed package without an aligner."""

from dataclasses import replace
from datetime import date

import pytest

import proteinmt as pmt

v = pmt.variant
REF = v.ProteinForm("r", "ACDE", "panel", "intact", "one")
ALT = replace(REF, form_id="a", sequence="ACDF")
READOUT = v.Readout("assay", "ratio", "buffer A", "relative")
DAY = date(2024, 2, 1)
LEFT = v.Reading("table-r", "r", READOUT, 10, DAY)
RIGHT = v.Reading("table-a", "a", READOUT, 12, DAY)
FORECAST = v.Forecast("archive", "v1", "r", "a", READOUT, "decrease", date(2024, 1, 1))
PAIR = v.VariantObservation(LEFT, RIGHT, FORECAST, 0.3, "paired standard error")


def review(variants, observations):
    return v.assess_variant_effects(
        REF, variants, readout=READOUT, observations=observations
    )


def test_forecast_review_retains_exclusions_and_revision_on_the_original_axis():
    report = review(
        [ALT] * 5,
        [
            PAIR,
            replace(PAIR, forecast=replace(FORECAST, method_revision="v2")),
            replace(PAIR, forecast=replace(FORECAST, issued_on=DAY)),
            replace(PAIR, reference_reading=None),
            replace(PAIR, forecast=None),
        ],
    )
    first = report.review_forecasts("v1")
    assert first.rows is report.rows
    assert first.comparable_indices == (0,)
    assert first.agreement == (False, None, None, None, None)
    assert first.issues == (
        (),
        ("different_method_revision",),
        ("forecast_not_earlier",),
        ("reference_missing_reading",),
        ("missing_forecast",),
    )
    assert report.review_forecasts("v2").comparable_indices == (1,)
    assert report.review_forecasts("unknown").comparable_indices == ()
    with pytest.raises(ValueError):
        report.review_forecasts(" ")


def test_occurrences_stay_paired_without_alignment_or_pooling(monkeypatch):
    from proteinmt import _providers

    def unexpected():
        pytest.fail("unexpected molecular work")

    monkeypatch.setattr(_providers, "molecular_tools", unexpected)
    altered = replace(ALT, form_id="b", processing="trimmed")
    second = v.VariantObservation(
        LEFT, replace(RIGHT, form_id="b", value=9), replace(FORECAST, alternate_id="b")
    )
    third = v.VariantObservation(LEFT, replace(RIGHT, value=10))
    report = review(iter([ALT, altered, ALT]), iter([PAIR, second, third]))
    first, other, last = report.rows
    assert report.observed == report.rows
    assert report.for_form("a") == (first, last)
    assert report.for_form("absent") == ()
    assert [row.difference for row in report.rows] == [2, -1, 0]
    assert [row.contrast.agreement for row in report.rows] == [False, True, None]
    assert first.uncertainty == 0.3 and first.observation is PAIR
    assert first.uncertainty_issues == ()
    assert last.uncertainty_issues == ("missing_uncertainty",)
    (undefined,) = review([ALT], [replace(PAIR, uncertainty_definition=None)]).rows
    assert undefined.uncertainty_issues == ("unknown_uncertainty_definition",)
    assert undefined.uncertainty == 0.3
    assert first.substitution is None
    assert first.substitution_issues == ("missing_sequence_comparison",)
    assert "different_processing" in other.substitution_issues
    assert last.contrast.forecast_issues == ("missing_forecast",)


@pytest.mark.parametrize(
    "bad,issue",
    [
        (replace(RIGHT, form_id="other"), "different_form"),
        (replace(RIGHT, value=None), "missing_value"),
        (replace(RIGHT, readout=replace(READOUT, assay=None)), "unknown_assay"),
        (
            replace(RIGHT, readout=replace(READOUT, conditions="B")),
            "different_conditions",
        ),
        (replace(RIGHT, readout=replace(READOUT, scale="log")), "different_scale"),
        (None, "missing_reading"),
    ],
)
def test_unusable_readings_and_paired_errors_remain_visible(bad, issue):
    pair = replace(PAIR, alternate_reading=bad)
    report = review(
        [ALT, ALT, ALT], [PAIR, pair, replace(PAIR, reference_reading=None)]
    )
    first, other, missing = report.rows
    assert report.observed == (first,)
    assert other.contrast.alternate.issues == (issue,)
    assert missing.contrast.reference.issues == ("missing_reading",)
    assert other.observation is pair and other.observation.uncertainty == 0.3
    for row in (other, missing):
        assert row.difference is row.uncertainty is row.contrast.agreement is None
        assert "unavailable_contrast" in row.substitution_issues


@pytest.mark.parametrize(
    "forecast,issue",
    [
        (replace(FORECAST, issued_on=DAY), "forecast_not_earlier"),
        (replace(FORECAST, issued_on=None), "unknown_chronology"),
        (replace(FORECAST, reference_id="other"), "different_form_pair"),
        (
            replace(FORECAST, readout=replace(READOUT, endpoint="other")),
            "different_endpoint",
        ),
    ],
)
def test_forecasts_do_not_change_the_observed_difference(forecast, issue):
    (row,) = review([ALT], [replace(PAIR, forecast=forecast)]).rows
    assert row.difference == 2
    assert row.contrast.forecast_issues == (issue,)
    assert row.contrast.agreement is None


def test_reject_bad_batches_and_conflicting_identifiers():
    for variants, observations in (([], []), ([ALT], []), ([ALT], [PAIR, PAIR])):
        with pytest.raises(ValueError, match="one observation"):
            review(variants, observations)
    for bad in ("a", {ALT}, {"a": ALT}, [object()]):
        with pytest.raises(TypeError):
            review(bad, [PAIR])
    with pytest.raises(TypeError, match="VariantObservation"):
        review([ALT], [RIGHT])
    with pytest.raises(TypeError, match="Readout"):
        v.assess_variant_effects(REF, [ALT], observations=[PAIR], readout=None)
    with pytest.raises(ValueError, match="inconsistent"):
        review([ALT, replace(ALT, chemical_state=None)], [PAIR] * 2)
    with pytest.raises(ValueError, match="distinct"):
        review([REF], [PAIR])
    foreign = replace(REF, sequence=None)
    comparison = v.compare_proteoforms(foreign, ALT)
    with pytest.raises(ValueError, match="exact requested reference"):
        review([comparison], [PAIR])
    for bad in (-1, True, "error", float("nan"), float("inf"), None):
        with pytest.raises(ValueError, match="uncertainty"):
            replace(PAIR, uncertainty=bad)
    for field in ("alternate_reading", "reference_reading", "forecast"):
        with pytest.raises(TypeError):
            replace(PAIR, **{field: "invalid"})


def test_feature_sites_are_bound_to_an_exact_source_form_before_molecular_work():
    event = v.ProteoformFeature(
        REF, "source", "modification", "reported", [(1, 2)], 0.3
    )
    assert event.intervals == ((1, 2),)
    for bad in (-1, True, 1.1, float("nan"), "all"):
        with pytest.raises(ValueError, match="occupancy"):
            replace(event, occupancy=bad)
    with pytest.raises(ValueError, match="occupancy"):
        replace(event, kind="isoform")
    with pytest.raises(ValueError, match="kind"):
        replace(event, kind="unknown")
    for bad in (((0, 0),), ((0, 5),), ((0, 1), (0, 1))):
        with pytest.raises(ValueError):
            replace(event, intervals=bad)
    with pytest.raises(TypeError, match="integer"):
        replace(event, intervals=((True, 2),))
    with pytest.raises(ValueError, match="ungapped"):
        replace(event, form=replace(REF, sequence=None))
    with pytest.raises(ValueError, match="exact compared forms"):
        v.compare_proteoforms(
            REF, ALT, features=[replace(event, form=replace(REF, processing=None))]
        )
    with pytest.raises(TypeError, match="ProteoformFeature"):
        v.compare_proteoforms(REF, ALT, features=[RIGHT])
    unknown = replace(ALT, sequence=None)
    no_site = v.ProteoformFeature(unknown, "table", "isoform", "form B")
    report = v.compare_proteoforms(REF, unknown, features=iter([event, no_site]))
    unresolved, unlocalized = report.feature_placements
    assert unresolved.other_positions == (None,)
    assert unresolved.issues == ("unknown_sequence",)
    assert unlocalized.interval is None and unlocalized.issues == ("unlocalized",)
    assert report.forms == v.compare_forms(REF, unknown)
    assert review([report], [PAIR]).rows[0].difference == 2
