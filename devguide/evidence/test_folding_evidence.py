"""Synthetic folded fractions and molar free energies on declared forms."""

from dataclasses import replace

import pytest

from proteinmt.biophysics import review_folded_fraction, review_folding_ddg
from proteinmt.variant import ProteinForm, Reading, Readout

REF = ProteinForm("ref.1", "ACG", "background", "intact", "state")
ALT = replace(REF, form_id="alt.1", sequence="ASG")
FRACTION = Readout("example", "folded_fraction", "condition A", "fraction")
FIRST = Reading("source.1", REF.form_id, FRACTION, 0.9, None)
SECOND = Reading("source.2", ALT.form_id, FRACTION, 0.3, None)


def _review(form=ALT, first=FIRST, second=SECOND, endpoint=FRACTION):
    return review_folded_fraction(
        REF, form, readout=endpoint, reference_reading=first, alternate_reading=second
    )


def test_fraction_change_and_study_floor_are_distinct():
    measured = _review()
    assert measured.reference_position == 1
    assert measured.delta == pytest.approx(-0.6)
    assert measured.crosses_below(0.5)
    assert not measured.crosses_below(0.3)
    assert not measured.crosses_below(0.95)
    assert measured.contrast.alternate.reading.source == "source.2"
    assert _review(second=replace(SECOND, value=0.9)).delta == 0.0
    assert _review(second=replace(SECOND, value=0.0)).crosses_below(0.01)
    with pytest.raises(ValueError):
        measured.crosses_below(float("nan"))


@pytest.mark.parametrize(
    "change,issue",
    [
        ({"sequence": "ACG"}, "same_sequence"),
        ({"sequence": None}, "unknown_sequence"),
        ({"sequence": "AS"}, "different_length"),
        ({"sequence": "AST"}, "multiple_substitutions"),
        ({"sequence": "AXG"}, "unresolved_sequence"),
    ],
)
def test_no_single_position_for_incompatible_sequences(change, issue):
    result = _review(replace(ALT, **change))
    assert result.reference_position is result.delta is None
    assert issue in result.issues


@pytest.mark.parametrize(
    "options,issue",
    [
        ({"form": replace(ALT, background="other")}, "different_background"),
        ({"form": replace(ALT, processing=None)}, "unknown_processing"),
        ({"first": None}, "reference_missing_reading"),
        ({"second": replace(SECOND, value=None)}, "alternate_missing_value"),
        ({"second": replace(SECOND, value=1.1)}, "alternate_fraction_out_of_range"),
        ({"second": replace(SECOND, form_id="other")}, "alternate_different_form"),
        (
            {"second": replace(SECOND, readout=replace(FRACTION, conditions="B"))},
            "alternate_different_conditions",
        ),
        ({"endpoint": replace(FRACTION, endpoint="activity")}, "not_folded_fraction"),
    ],
)
def test_unmatched_conditions_or_endpoint_cannot_supply_a_site_change(options, issue):
    result = _review(**options)
    assert result.reference_position == 1
    assert issue in result.issues
    assert result.delta is result.crosses_below(0.5) is None


@pytest.fixture
def puw():
    return pytest.importorskip("pyunitwizard")


def _energy(form=ALT, **changes):
    settings = {
        "source": "synthetic.1",
        "kind": "measurement",
        "states": "F,U",
        "conditions": "setting A",
        "process": "folding",
        "order": "alternate_minus_reference",
        "value": "1 kcal/mol",
    }
    return review_folding_ddg(REF, form, **(settings | changes))


@pytest.mark.parametrize(
    "process,order,sign",
    [
        ("folding", "alternate_minus_reference", 1),
        ("folding", "reference_minus_alternate", -1),
        ("unfolding", "alternate_minus_reference", -1),
        ("unfolding", "reference_minus_alternate", 1),
    ],
)
def test_energy_sign_and_limit_direction_under_an_alternate_unit_policy(
    puw, process, order, sign
):
    with puw.context(default_form="pint", standard_units=["kcal/mol", "nm", "ps"]):
        policy = puw.configure.get_standard_units()
        result = _energy(process=process, order=order, relation="<=")
        assert puw.configure.get_standard_units() == policy
        assert result.reference_position == 1 and not result.issues
        assert (
            result.reported_value == "1 kcal/mol" and result.reported_relation == "<="
        )
        assert result.relation == ("<=" if sign > 0 else ">=")
        assert puw.check(result.value, unit="kJ/mol")
        assert puw.get_value(result.value, to_unit="kJ/mol") == pytest.approx(
            4.184 * sign
        )


def test_energy_zero_and_reversed_reports_preserve_evidence_type(puw):
    observed = _energy(value="3 kJ/mol")
    estimate = _energy(
        value=puw.quantity(-3, "kJ/mol"), process="unfolding", kind="prediction"
    )
    assert observed.kind == "measurement" and estimate.kind == "prediction"
    assert estimate.value == observed.value and estimate.relation == "="
    zero = _energy(value="0 kcal/mol")
    assert not zero.issues and puw.get_value(zero.value, to_unit="kJ/mol") == 0
    assert _energy(process="unfolding", relation=">").relation == "<"
    assert _energy(order="reference_minus_alternate", relation="<").relation == ">"


def test_energy_uncertainty_is_an_unsigned_magnitude_in_the_same_units(puw):
    from smonitor.integrations import CatalogException

    with puw.context(default_form="pint", standard_units=["kcal/mol", "nm", "ps"]):
        result = _energy(
            process="unfolding",
            uncertainty="0.5 kcal/mol",
            uncertainty_definition="standard error",
        )
        assert puw.get_value(result.value, to_unit="kJ/mol") == pytest.approx(-4.184)
        assert result.reported_uncertainty == "0.5 kcal/mol"
        assert result.uncertainty_definition == "standard error"
        assert puw.check(result.uncertainty, unit="kJ/mol")
        assert puw.get_value(result.uncertainty, to_unit="kJ/mol") == pytest.approx(
            2.092
        )
        with pytest.raises(CatalogException):
            _energy(uncertainty="0.5 K")
        with pytest.raises(ValueError, match="nonnegative"):
            _energy(uncertainty="-0.5 kJ/mol")


def test_direct_energy_comparison_requires_compatible_point_reports(puw):
    first = _energy()
    second = _energy(source="other", process="unfolding", value="-4.184 kJ/mol")
    assert first.comparison_issues(second) == ()
    for options, issue in (
        ({"form": replace(ALT, form_id="other", sequence="ATG")}, "different_forms"),
        ({"kind": "prediction"}, "different_kind"),
        ({"states": "other"}, "different_states"),
        ({"conditions": None}, "second_unknown_conditions"),
        ({"relation": "<="}, "bounded_value"),
        ({"value": None}, "second_missing_value"),
    ):
        assert first.comparison_issues(_energy(**options)) == (issue,)


@pytest.mark.parametrize(
    "options,reason",
    [
        ({"process": None}, "unknown_process"),
        ({"order": None}, "unknown_order"),
        ({"states": None}, "unknown_states"),
        ({"conditions": None}, "unknown_conditions"),
        ({"value": None}, "missing_value"),
        ({"form": replace(ALT, sequence="AST")}, "multiple_substitutions"),
        ({"form": replace(ALT, chemical_state="other")}, "different_chemical_state"),
    ],
)
def test_energy_withholds_unsupported_comparisons(puw, options, reason):
    result = _energy(**options)
    assert result.value is result.relation is None
    assert reason in result.issues
    assert result.reported_value == options.get("value", "1 kcal/mol")


def test_require_an_energy_per_mole_and_explicit_conventions(puw):
    from smonitor.integrations import CatalogException

    for value in (3.0, "1 kJ", "1 K", "2 nm"):
        with pytest.raises(CatalogException):
            _energy(value=value)
    for value in (puw.quantity([1], "kJ/mol"), puw.quantity(float("nan"), "kcal/mol")):
        with pytest.raises(ValueError, match="finite scalar"):
            _energy(value=value)
    for options in (
        {"process": "binding"},
        {"order": "unknown"},
        {"relation": "~"},
        {"kind": "score"},
    ):
        with pytest.raises(ValueError):
            _energy(**options)
