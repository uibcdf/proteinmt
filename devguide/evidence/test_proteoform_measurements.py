"""Independent measurement and mapping controls for a supplied pair."""

from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence import pin_ww, tc10b_ddg
from devguide.evidence import ww_substitution as ww


@pytest.fixture(scope="module", autouse=True)
def providers():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")
    pytest.importorskip("pyunitwizard")


def test_each_ww_measurement_and_its_standard_error_belong_to_one_ordered_pair():
    import pyunitwizard as puw

    chemical = pmt.variant.compare_proteoforms(pin_ww.REFERENCE, pin_ww.ALTERNATE)
    letters = pmt.variant.compare_proteoforms(ww.REFERENCE, ww.ALTERNATE)
    first, second = pin_ww.reported_ddg(), ww.reported_ddg()
    panel = (second, first)
    a = pmt.biophysics.review_proteoform_ddg(chemical, panel)
    b = pmt.biophysics.review_proteoform_ddg(letters, panel)
    assert a.entries[0].form_issues == b.entries[1].form_issues == ("different_forms",)
    assert a.entries[1].substitution_issues == (
        "same_sequence",
        "different_chemical_state",
    )
    assert a.form_measurements == (first,) and a.substitution_measurements == ()
    assert b.form_measurements == b.substitution_measurements == (second,)
    assert b.entries[0].substitution is letters.changes[0]
    assert b.entries[0].substitution.reference_span == (10, 11)
    for review, record, energy, error in (
        (a, first, -0.50208, 0.29288),
        (b, second, 1.50624, 0.25104),
    ):
        (observation,) = review.form_measurements
        assert observation is record
        assert puw.get_value(observation.form_value, to_unit="kJ/mol") == pytest.approx(
            energy
        )
        assert puw.get_value(
            observation.uncertainty, to_unit="kJ/mol"
        ) == pytest.approx(error)
    assert first.uncertainty_definition == "standard error"
    assert second.uncertainty_definition == "standard error of the fitted coefficient"


def test_an_unevaluated_map_only_blocks_the_substitution_scope():
    result = pmt.variant.compare_proteoforms(
        ww.REFERENCE, ww.ALTERNATE, max_alignment_cells=1
    )
    record = ww.reported_ddg()
    review = pmt.biophysics.review_proteoform_ddg(result, record)
    assert review.form_measurements == (record,)
    assert review.substitution_measurements == ()
    assert review.entries[0].substitution_issues == ("alignment_cell_budget",)
    assert review.entries[0].substitution is None
    assert review.entries[0].record.reference_position == 10


def test_a_located_change_cannot_complete_the_experimental_form_descriptions():
    pair = pmt.variant.compare_proteoforms(tc10b_ddg.REFERENCE, tc10b_ddg.ALTERNATE)
    record = tc10b_ddg.reported_ddg()
    result = pmt.biophysics.review_proteoform_ddg(pair, record)
    (change,) = pair.changes
    assert change.reference_span == (13, 14) and not pair.issues
    assert result.form_measurements == result.substitution_measurements == ()
    (entry,) = result.entries
    assert entry.form_issues == ("unknown_processing", "unknown_chemical_state")
    assert entry.substitution_issues == entry.form_issues and entry.substitution is None
    assert entry.record.reported_uncertainty == "0.4 kJ/mol"
    assert entry.uncertainty_issues == ("unknown_uncertainty_definition",)


@pytest.mark.parametrize(
    "left,right,processing,reason",
    [
        ("ACCDE", "ACDF", "intact", "ambiguous_correspondence"),
        ("ACDE", "ACDF", "processed", "different_processing"),
        ("ACDE", "ADE", "intact", "different_length"),
        ("ACDE", "ATDF", "intact", "multiple_substitutions"),
    ],
)
def test_cannot_assign_a_whole_form_limit_to_one_change(
    left, right, processing, reason
):
    ref = pmt.variant.ProteinForm("a", left, "control", "intact", "same")
    alt = replace(ref, form_id="b", sequence=right, processing=processing)
    pair = pmt.variant.compare_proteoforms(ref, alt)
    record = pmt.biophysics.review_folding_ddg(
        ref,
        alt,
        states="F and U",
        conditions="test",
        source="illustration",
        kind="measurement",
        order="reference_minus_alternate",
        process="folding",
        value="1 kJ/mol",
        relation=">",
    )
    result = pmt.biophysics.review_proteoform_ddg(pair, record)
    if reason == "ambiguous_correspondence":
        assert len(pair.changes) == 1 and pair.changes[0].kind == "substitution"
    assert record.form_relation == "<"
    assert result.form_measurements == (record,)
    assert result.substitution_measurements == ()
    assert reason in result.entries[0].substitution_issues
    assert result.entries[0].substitution is None
