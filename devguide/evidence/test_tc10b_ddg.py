"""An archived equilibrium estimate with a stated sign and incomplete form data."""

import pytest

import proteinmt as pmt
from devguide.evidence import tc10b_ddg, tc10b_phi


def test_barua_equilibrium_record_preserves_the_printed_uncertainty():
    puw = pytest.importorskip("pyunitwizard")
    record = tc10b_ddg.reported_ddg()
    assert "10.1093/protein/gzm082" in record.source
    assert record.kind == "measurement" and record.conditions == "280 K, aqueous, pH 7"
    assert (record.process, record.order) == ("folding", "alternate_minus_reference")
    assert (record.reported_relation, record.reported_value) == ("=", "8.4 kJ/mol")
    assert record.reported_uncertainty == "0.4 kJ/mol"
    assert puw.get_value(record.uncertainty, to_unit="J/mol") == pytest.approx(400)
    assert record.uncertainty_definition is None
    assert record.reference_position == 13
    assert record.forms.reference.sequence[13] == "S"
    assert record.forms.alternate.sequence[13] == "A"
    assert record.issues == ("unknown_processing", "unknown_chemical_state")
    assert record.value is record.relation is None
    assert record.form_issues == record.issues
    assert record.form_value is record.form_relation is None


def test_equilibrium_record_is_unique_across_models_and_specific_to_its_study():
    pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    record = tc10b_ddg.reported_ddg()
    review = pmt.biophysics.assess_folding_evidence(
        tc10b_phi.load_2jof(),
        tc10b_ddg.REFERENCE,
        structure_form=tc10b_phi.STRUCTURE,
        molecule_type="peptide",
        selection=[14, 13, 13],
        structure_indices=[0, 1, 0],
        folding_ddg=[record],
    )
    site = review.environment.for_group(13)
    assert (site.group_id, site.group_name, site.reference_position) == (
        "14",
        "SER",
        13,
    )
    assert site.environment.requested == 2
    assert review.for_group(13).folding_ddg == site.folding_ddg == (record,)
    assert review.for_group(13).measured_ddg == ()
    assert review.for_group(13).predicted_ddg == ()
    assert review.for_group(14).folding_ddg == ()
    assert review.for_group(13).phi == ()
    assert tc10b_phi.REFERENCE.sequence == review.reference.sequence
    with pytest.raises(ValueError, match="different reference form"):
        pmt.biophysics.FoldingReview(tc10b_phi.REFERENCE, review.environment, (), ())
