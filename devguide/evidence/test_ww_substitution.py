"""Check the equilibrium contrast against the tables and the original 2KCF groups."""

from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence import pin_ww
from devguide.evidence import ww_substitution as ww


def test_constructs_against_sequence_labels_and_expected_ion_masses():
    puw = pytest.importorskip("pyunitwizard")
    sequtils = pytest.importorskip("Bio.SeqUtils")
    # Table F uses the original labels 6–39, with a dash at label 17.
    for form, loop, expected_da in (
        (ww.REFERENCE, "MS-ANGR", 3837.9),
        (ww.ALTERNATE, "MF-ANGR", 3897.9),
    ):
        labels = "KLPPGWEKR" + loop + "VYYFNHITNASQFERPSG"
        assert len(labels) == 34 and labels[17 - 6] == "-"
        assert labels.replace("-", "") == form.sequence
        assert form.chemical_state == "unglycosylated"
        # Table G reports the singly protonated ion. Its precision distinguishes
        # the printed final glycine from the shorter range in the prose.
        proton = puw.quantity(1, "proton_mass", form="pint")
        rounded = []
        for sequence in (form.sequence, form.sequence[:-1]):
            neutral = sequtils.molecular_weight(
                sequence, seq_type="protein", monoisotopic=True
            )
            ion = puw.quantity(neutral, "Da", form="pint") + proton
            rounded.append(round(puw.get_value(ion, to_unit="Da"), 1))
        full, shortened = rounded
        assert full == expected_da
        assert shortened != expected_da


def test_single_substitution_sign_standard_error_and_temperature():
    puw = pytest.importorskip("pyunitwizard")
    with puw.context(default_form="pint", standard_units=["kcal/mol", "nm", "ps"]):
        policy = puw.configure.get_standard_units()
        row = ww.reported_ddg()
        assert row.kind == "measurement"
        assert "10.1073/pnas.1105880108" in row.source and "C_F" in row.source
        assert row.forms.differences == ("sequence",) and row.forms.unresolved == ()
        assert row.reference_position == 10
        assert row.forms.reference.sequence[10] == "S"
        assert row.forms.alternate.sequence[10] == "F"
        assert row.form_issues == row.issues == ()
        assert row.form_value is row.value and row.form_relation == row.relation == "="
        assert (row.process, row.order) == ("folding", "alternate_minus_reference")
        assert row.conditions == "65 °C, 10 µM WW, 20 mM sodium phosphate, pH 7"
        assert row.reported_value == "0.36 kcal/mol"
        assert row.reported_uncertainty == "0.06 kcal/mol"
        assert row.uncertainty_definition == "standard error of the fitted coefficient"
        assert puw.check(row.value, unit="kJ/mol")
        assert puw.get_value(row.value, to_unit="kJ/mol") == pytest.approx(1.50624)
        assert puw.get_value(row.uncertainty, to_unit="kJ/mol") == pytest.approx(
            0.25104
        )
        # Table 1 is an arithmetic cross-check on the Table 2 coefficient.
        reference = puw.quantity(-0.38, "kcal/mol")
        alternate = puw.quantity(-0.02, "kcal/mol")
        assert puw.are_close(row.value, alternate - reference)
        assert puw.configure.get_standard_units() == policy


def test_other_study_on_same_structure_is_a_different_comparison():
    pytest.importorskip("pyunitwizard")
    previous = pin_ww.reported_ddg()
    current = ww.reported_ddg()
    barriers = current.form_comparison_issues(previous)
    assert "different_forms" in barriers and "different_conditions" in barriers
    assert previous.reference_position is None


@pytest.fixture(scope="module")
def review():
    pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    return pmt.biophysics.assess_folding_evidence(
        ww.load_2kcf(),
        ww.REFERENCE,
        structure_form=pin_ww.STRUCTURE,
        molecule_type="peptide",
        selection=[16, 12, 13, 30, 12],
        structure_indices=[0, 1, 0],
        folding_ddg=[ww.reported_ddg()],
    )


def test_one_contrast_survives_both_local_assignments(review):
    (row,) = review.folding_ddg
    assert "sequence" in review.structure_comparison.differences
    point = review.for_position(10)
    (copy,) = point.placements
    assert (copy.status, copy.group_index) == ("identical", 12)
    assert (copy.site.group_id, copy.site.group_name) == ("13", "SER")
    assert point.measured_ddg == review.for_group(12).measured_ddg == (row,)
    assert point.predicted_ddg == ()
    assert copy.site.environment.requested == 2
    assert copy.site.environment.regions.counts == {"C": 1, "E": 1}
    with pytest.raises(ValueError, match="structure_index"):
        review.inspect_group(12)
    for frame, assignment in [(0, "C"), (1, "E")]:
        inspected = review.inspect_group(12, structure_index=frame)
        assert inspected.site is copy.site
        assert inspected.position.measured_ddg == (row,)
        region = inspected.region
        assert region.region.assignment == assignment
        assert region.folding_ddg == (row,)
        assert region.groups_for(row) == (12,)
        assert region.folding_ddg[0] is row


def test_join_the_experimental_pair_once_across_both_models(review):
    pair = pmt.variant.compare_proteoforms(ww.REFERENCE, ww.ALTERNATE)
    result = pmt.biophysics.review_proteoform_ddg(pair, review.folding_ddg)
    (entry,) = result.entries
    assert entry.record is review.for_group(12).measured_ddg[0]
    assert entry.substitution is pair.changes[0]
    assert entry.substitution.reference_span == (10, 11)
    assert entry.uncertainty_issues == ()
    loaded = pmt.biophysics.review_proteoform_ddg(pair, review)
    assert loaded.entries == result.entries and result.substitution_context is None
    context = loaded.substitution_context
    assert context.conservation is None and context.substitution is entry.substitution
    assert context.structure_comparison is review.structure_comparison
    (site,) = context.selected_sites
    assert site is review.environment.for_group(12)
    assert site.environment.requested == 2
    assert site.environment.regions.counts == {"C": 1, "E": 1}
    assert loaded.substitution_measurements == (entry.record,)
    structure = pmt.variant.compare_proteoforms(ww.REFERENCE, pin_ww.STRUCTURE)
    other = pmt.biophysics.review_proteoform_ddg(structure, review.folding_ddg)
    assert other.entries[0].form_issues == ("different_forms",)
    assert other.form_measurements == ()


def test_adjacent_ambiguity_and_structure_mismatch_are_not_measurements(review):
    for position in (11, 12):
        (copy,) = review.for_position(position).placements
        assert copy.status == "ambiguous" and copy.group_index is None
    assert review.for_group(13) is None
    assert review.for_group(16).reference_position == 13
    assert review.for_group(16).folding_ddg == ()
    assert review.environment.for_group(30).status == "substitution"
    assert review.for_group(30) is None
    with pytest.raises(ValueError, match="reference"):
        replace(review, reference=pin_ww.REFERENCE)
