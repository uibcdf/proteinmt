"""Check Price et al. Table 2 and S1 against the original Pin WW numbering."""

from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence import pin_ww


def test_same_letters_and_reported_difference_on_two_documented_forms():
    puw = pytest.importorskip("pyunitwizard")
    record = pin_ww.reported_ddg()
    assert record.forms.differences == ("chemical_state",)
    assert record.forms.unresolved == ()
    assert record.forms.alternate.chemical_state == "one N-linked GlcNAc on Asn30"
    assert record.reference_position is record.value is record.relation is None
    assert record.issues == ("same_sequence", "different_chemical_state")
    assert "10.1021/ja106896t Table 2" in record.source
    assert record.kind == "measurement" and "55 °C" in record.conditions
    assert "20 mM sodium phosphate, pH 7" in record.conditions
    assert (record.order, record.process) == ("alternate_minus_reference", "folding")
    assert record.reported_value == "-0.12 kcal/mol"
    assert record.reported_uncertainty == "0.07 kcal/mol"
    assert record.uncertainty_definition == "standard error"
    assert record.form_relation == "=" and record.form_issues == ()
    assert puw.get_value(record.form_value, to_unit="kJ/mol") == pytest.approx(-0.50208)
    assert puw.get_value(record.uncertainty, to_unit="kJ/mol") == pytest.approx(0.29288)


def test_rounding_check_is_independent_of_the_reported_standard_error():
    puw = pytest.importorskip("pyunitwizard")
    record = pin_ww.reported_ddg()
    # Two printed free energies and one printed difference, all to 0.01 kcal/mol.
    alternate = puw.quantity(-0.36, "kcal/mol")
    reference = puw.quantity(-0.25, "kcal/mol")
    delta = puw.get_value(alternate - reference, to_unit="kcal/mol")
    reported = puw.get_value(record.form_value, to_unit="kcal/mol")
    assert delta == pytest.approx(-0.11)
    assert abs(reported - delta) == pytest.approx(0.01)
    assert abs(reported - delta) <= 3 * 0.005 < abs(reported + delta)


def test_structure_is_a_different_form_and_does_not_duplicate_the_report():
    pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    system = pin_ww.load_2kcf()
    record = pin_ww.reported_ddg()
    settings = dict(
        structure_form=pin_ww.STRUCTURE,
        molecule_type="peptide",
        structure_indices=[1, 0, 1],
        selection=[26, 0, 30, 26],
        folding_ddg=[record],
    )
    review = pmt.biophysics.assess_folding_evidence(
        system, pin_ww.REFERENCE, **settings
    )
    assert "sequence" in review.structure_comparison.differences
    assert review.folding_ddg == (record,)
    pair = pmt.variant.compare_proteoforms(pin_ww.REFERENCE, pin_ww.ALTERNATE)
    joined = pmt.biophysics.review_proteoform_ddg(pair, review)
    assert joined.form_measurements == (record,)
    assert joined.substitution_context is None
    assert review.environment.for_group(0).status == "unpaired_group"
    site = review.environment.for_group(26)
    assert (site.group_name, site.group_id, site.status) == ("ASN", "27", "identical")
    assert site.reference_position == 30 - 6
    assert site.reference_symbol == "N"
    assert site.environment.requested == 2
    assert site.folding_ddg == ()
    assert review.for_group(26).folding_ddg == ()
    assert review.for_position(24).folding_ddg == ()
    assert review.region_for_group(26, structure_index=0).folding_ddg == ()
    mismatch = review.environment.for_group(30)
    assert mismatch.status == "substitution" and mismatch.reference_position == 34 - 6
    assert mismatch.group_name == "TRP" and mismatch.reference_symbol == "F"
    assert review.for_group(30) is None
    with pytest.raises(ValueError, match="duplicate FoldingDDG source"):
        replace(
            review,
            environment=replace(review.environment, folding_ddg=(record, record)),
        )
