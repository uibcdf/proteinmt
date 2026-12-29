"""Whole-form and single-substitution interpretations of one energy report."""

from dataclasses import replace

import pytest

import proteinmt as pmt

REF = pmt.variant.ProteinForm("ref", "ACD", "panel", "intact", "one")
ALT = replace(REF, form_id="alt", chemical_state="two")


def _review(alternate=ALT, **options):
    report = dict(
        source="example.1",
        kind="measurement",
        process="folding",
        order="alternate_minus_reference",
        states="F and U",
        conditions="assay A",
        value="1 kcal/mol",
        uncertainty="100 J/mol",
        uncertainty_definition="standard error",
    )
    return pmt.biophysics.review_folding_ddg(REF, alternate, **(report | options))


@pytest.mark.parametrize(
    "process,order,sign,relation",
    [
        ("folding", "alternate_minus_reference", 1, "<="),
        ("unfolding", "alternate_minus_reference", -1, ">="),
        ("folding", "reference_minus_alternate", -1, ">="),
        ("unfolding", "reference_minus_alternate", 1, "<="),
    ],
)
def test_chemical_contrast_preserves_the_bound_without_a_substitution(
    process, order, sign, relation
):
    import pyunitwizard as puw

    with puw.context(default_form="pint", standard_units=["kcal/mol", "nm", "ps"]):
        policy = puw.configure.get_standard_units()
        row = _review(process=process, order=order, relation="<=")
        assert row.form_issues == ()
        assert row.form_relation == relation and row.reported_relation == "<="
        assert puw.check(row.form_value, unit="kJ/mol", shape=())
        assert puw.get_value(row.form_value, to_unit="kJ/mol") == pytest.approx(
            sign * 4.184
        )
        assert puw.get_value(row.uncertainty, to_unit="kJ/mol") == pytest.approx(0.1)
        assert row.issues == ("same_sequence", "different_chemical_state")
        assert row.reference_position is row.value is row.relation is None
        assert puw.configure.get_standard_units() == policy


def test_one_substitution_shares_the_result_and_another_change_limits_attribution():
    substitution = replace(REF, form_id="sub", sequence="AGD")
    row = _review(substitution, value="0 kJ/mol")
    assert row.reference_position == 1
    assert row.form_issues == row.issues == ()
    assert row.form_value is row.value and row.value is not None
    assert row.form_relation == row.relation == "="
    combined = _review(replace(substitution, processing="different"))
    assert combined.reference_position == 1
    assert combined.form_value is not None and combined.form_issues == ()
    assert combined.issues == ("different_processing",)
    assert combined.value is combined.relation is None


@pytest.mark.parametrize("sequence", ["ATG", "ACDE"])
def test_no_single_position_for_several_changes_or_different_lengths(sequence):
    row = _review(replace(REF, form_id="other", sequence=sequence))
    assert row.form_value is not None and row.form_issues == ()
    assert row.reference_position is row.value is None


@pytest.mark.parametrize(
    "alternate,reason",
    [
        (replace(REF, form_id="alias"), "indistinguishable_forms"),
        (replace(ALT, sequence=None), "unknown_sequence"),
        (replace(ALT, sequence="AXD"), "unresolved_sequence"),
        (replace(ALT, background=None), "unknown_background"),
        (replace(ALT, processing=None), "unknown_processing"),
        (replace(ALT, chemical_state=None), "unknown_chemical_state"),
    ],
)
def test_incomplete_or_indistinguishable_forms_block_both_views(alternate, reason):
    row = _review(alternate)
    assert row.reported_value == "1 kcal/mol"
    assert row.form_issues == (reason,)
    assert row.form_value is row.form_relation is row.value is row.relation is None


@pytest.mark.parametrize("field", ["states", "conditions", "order", "process", "value"])
def test_missing_report_information_blocks_both_views(field):
    options = {field: None}
    if field == "value":
        options["uncertainty"] = None
    row = _review(**options)
    reason = "missing_value" if field == "value" else "unknown_" + field
    assert row.form_issues == (reason,) and reason in row.issues
    assert row.form_value is row.form_relation is row.value is row.relation is None


def test_point_comparison_checks_both_forms_the_assay_and_the_evidence_kind():
    first = _review()
    second = _review(source="example.2", value="-4.184 kJ/mol", process="unfolding")
    assert first.form_comparison_issues(second) == ()
    assert first.comparison_issues(second) == (
        "first_same_sequence",
        "first_different_chemical_state",
        "second_same_sequence",
        "second_different_chemical_state",
    )
    for options, issue in [
        ({"conditions": "assay B"}, "different_conditions"),
        ({"states": "F and I"}, "different_states"),
        ({"kind": "prediction"}, "different_kind"),
        ({"alternate": replace(ALT, form_id="other")}, "different_forms"),
        ({"relation": ">"}, "bounded_value"),
        ({"order": None}, "second_unknown_order"),
    ]:
        assert first.form_comparison_issues(_review(**options)) == (issue,)
    with pytest.raises(TypeError, match="FoldingDDG"):
        first.form_comparison_issues(None)


def test_position_keeps_source_order_limits_and_incomplete_records_separate():
    substitution = replace(REF, form_id="sub", sequence="AGD")
    zero = _review(substitution, source="zero", value="0 kJ/mol")
    limit = _review(substitution, source="limit", process="unfolding", relation=">")
    prediction = _review(substitution, source="saved", kind="prediction")
    missing = _review(substitution, source="missing", conditions=None)
    incomplete = _review(
        substitution, source="incomplete", kind="prediction", order=None
    )
    mixed = _review(
        replace(substitution, form_id="mixed", processing="changed"),
        source="mixed",
    )
    rows = (limit, prediction, missing, mixed, zero, incomplete)
    point = pmt.biophysics.FoldingPosition(1, "C", (), (), (), (), rows)
    assert point.folding_ddg == rows
    assert mixed.form_value is not None and mixed.value is None
    assert point.measured_ddg == (limit, zero)
    assert point.measured_ddg[0].relation == "<"
    assert point.predicted_ddg == (prediction,)
    empty = replace(point, folding_ddg=())
    assert empty.measured_ddg == empty.predicted_ddg == ()
    misassigned = replace(point, reference_position=0, reference_symbol="A")
    assert misassigned.measured_ddg == misassigned.predicted_ddg == ()
