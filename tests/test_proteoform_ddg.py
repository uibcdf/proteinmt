"""Check the two measurement scopes using an already supplied position map."""

from dataclasses import replace

import pytest

import proteinmt as pmt

b, v = pmt.biophysics, pmt.variant
REF = v.ProteinForm("ref", "ACD", "panel", "intact", "one")
ALT = replace(REF, form_id="alt", sequence="AGD")
AXIS = (0, 1, 2)
MAP = pmt.characterization.PositionEvidence(
    "molsysmt.invariant_sequence_pairs@1",
    "control",
    "evaluated",
    "done",
    AXIS,
    AXIS,
    AXIS,
    ("identical", "substitution", "identical"),
)
PAIR = v.ProteoformComparison(v.compare_forms(REF, ALT), MAP, MAP, 16)


def measured(reference=REF, alternate=ALT, **fields):
    context = dict(
        source="row-1",
        kind="measurement",
        states="F and U",
        conditions="assay A",
        process="folding",
        order="alternate_minus_reference",
        value="1 kcal/mol",
        uncertainty="100 J/mol",
        uncertainty_definition="fit standard error",
    )
    return b.review_folding_ddg(reference, alternate, **(context | fields))


def test_preserve_source_quantities_limits_and_policy_without_new_provider_calls(
    monkeypatch,
):
    import pyunitwizard as puw

    from proteinmt import _providers

    with puw.context(default_form="pint", standard_units=["kcal/mol", "nm", "ps"]):
        policy = puw.configure.get_standard_units()
        limit = measured(process="unfolding", relation=">=")
        zero = measured(source="zero", value="0 J/mol", uncertainty="0 J/mol")

        def unexpected():
            pytest.fail("review should consume the supplied results")

        monkeypatch.setattr(_providers, "molecular_tools", unexpected)
        monkeypatch.setattr(_providers, "quantities", unexpected)
        result = b.review_proteoform_ddg(PAIR, iter((limit, zero)))
        assert result.comparison is PAIR
        assert (
            result.form_measurements
            == result.substitution_measurements
            == (limit, zero)
        )
        first, second = result.entries
        assert first.record is limit and second.record is zero
        assert first.substitution is second.substitution is PAIR.changes[0]
        assert first.uncertainty_issues == second.uncertainty_issues == ()
        assert (
            limit.reported_relation == ">="
            and limit.form_relation == limit.relation == "<="
        )
        assert puw.get_value(limit.form_value, to_unit="kJ/mol") == pytest.approx(
            -4.184
        )
        assert puw.get_value(limit.uncertainty, to_unit="kJ/mol") == pytest.approx(0.1)
        assert limit.reported_uncertainty == "100 J/mol"
        assert puw.get_value(zero.value, to_unit="kJ/mol") == 0
        assert puw.get_value(zero.uncertainty, to_unit="kJ/mol") == 0
        assert puw.configure.get_standard_units() == policy


def test_uncertainty_metadata_never_decides_measurement_eligibility():
    absent = measured(uncertainty=None, uncertainty_definition=None)
    unlabeled = measured(source="row-2", uncertainty_definition=None)
    result = b.review_proteoform_ddg(PAIR, (absent, unlabeled))
    first, second = result.entries
    assert result.substitution_measurements == (absent, unlabeled)
    assert first.uncertainty_issues == ("missing_uncertainty",)
    assert second.uncertainty_issues == ("unknown_uncertainty_definition",)
    assert second.record.uncertainty is unlabeled.uncertainty


def test_select_by_full_ordered_pair_and_context_without_pooling_or_reordering():
    good = measured()
    other = measured(source="other", conditions="assay B")
    intermediate = measured(source="states", states="I and U")
    rows = (
        measured(source="saved", kind="prediction"),
        good,
        measured(ALT, REF, source="backwards"),
        measured(alternate=replace(ALT, processing="mature"), source="other form"),
        intermediate,
        other,
        measured(source="unknown", conditions=None),
        measured(source="absent", value=None),
        good,
    )
    unfiltered = b.review_proteoform_ddg(PAIR, rows)
    assert unfiltered.form_measurements == (good, intermediate, other, good)
    assert b.review_proteoform_ddg(PAIR, rows, states="F and U").form_measurements == (
        good,
        other,
        good,
    )
    assert b.review_proteoform_ddg(
        PAIR, rows, conditions="assay A"
    ).form_measurements == (good, intermediate, good)
    result = b.review_proteoform_ddg(PAIR, rows, states="F and U", conditions="assay A")
    assert result.form_measurements == result.substitution_measurements == (good, good)
    assert tuple(entry.record for entry in result.entries) == rows
    assert [entry.form_issues for entry in result.entries] == [
        ("expected_measurement",),
        (),
        ("reversed_forms",),
        ("different_forms",),
        ("different_states",),
        ("different_conditions",),
        ("unknown_conditions",),
        ("missing_value",),
        (),
    ]
    for entry in result.entries:
        if entry.form_issues:
            assert entry.substitution is None and entry.substitution_issues
    assert b.review_proteoform_ddg(PAIR, ()).entries == ()


def test_bad_position_or_incomplete_record_does_not_gain_a_site():
    original = measured()
    wrong = replace(original, reference_position=0)
    incomplete = replace(original, form_relation=None)
    result = b.review_proteoform_ddg(PAIR, [wrong, incomplete])
    assert result.form_measurements == (wrong,)
    assert result.substitution_measurements == ()
    assert result.entries[0].substitution_issues == ("different_position",)
    assert result.entries[1].form_issues == ("incomplete_record",)


def test_no_map_for_unknown_sequence_and_no_silent_coercion_of_inputs():
    unknown = replace(ALT, sequence=None)
    pair = v.compare_proteoforms(REF, unknown)
    row = measured(alternate=unknown, value=None, uncertainty=None)
    result = b.review_proteoform_ddg(pair, row)
    assert result.entries[0].form_issues == ("unknown_sequence", "missing_value")
    assert result.entries[0].record is row
    assert result.form_measurements == result.substitution_measurements == ()
    with pytest.raises(TypeError, match="ProteoformComparison"):
        b.review_proteoform_ddg(pair.forms, ())
    for invalid in (None, "", {}, [row, None]):
        with pytest.raises(TypeError, match="FoldingDDG"):
            b.review_proteoform_ddg(pair, invalid)
    for invalid in ({"states": " "}, {"conditions": 1}):
        with pytest.raises(ValueError, match="study label"):
            b.review_proteoform_ddg(pair, row, **invalid)
