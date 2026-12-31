"""Check the two thermal rows independently of the lesson's numbering choices."""

from dataclasses import replace
from types import SimpleNamespace

import pytest

import proteinmt as pmt
from devguide.evidence.apomyoglobin import OXY_FORM, load_1mbo, pulse_observations
from devguide.evidence.myoglobin_contrasts import thermal_records
from devguide.evidence.myoglobin_family import myoglobin_profile


def test_table_and_conditional_readings_have_the_same_sources():
    puw = pytest.importorskip("pyunitwizard")
    reported = thermal_records()
    assumed = thermal_records(assume_construct=True)
    # Printed Table 1 values, their normalized equivalents and the independent
    # direction of the midpoint shift relative to WT (82.2 degrees Celsius).
    expected = (
        ("V66A", 66, "-0.75 kcal/mol", -3.138, 83.6),
        ("L149A", 149, "1.60 kcal/mol", 6.6944, 79.0),
    )
    for raw, row, (label, position, text, kj, tm) in zip(
        reported, assumed, expected, strict=True
    ):
        assert raw.source == row.source and f"Table 1, {label}," in row.source
        assert raw.reported_value == row.reported_value == text
        assert raw.form_issues == ("unknown_sequence", "unknown_processing")
        assert raw.form_value is raw.value is raw.reference_position is None
        assert raw.forms.reference.form_id != row.forms.reference.form_id
        assert raw.forms.alternate.form_id != row.forms.alternate.form_id
        assert (row.process, row.order) == ("unfolding", "reference_minus_alternate")
        assert row.reference_position == position and row.kind == "measurement"
        assert row.form_relation == row.relation == "="
        assert row.uncertainty is row.uncertainty_definition is None
        value = puw.get_value(row.value, to_unit="kJ/mol")
        assert value == pytest.approx(kj) and value * (tm - 82.2) < 0


@pytest.fixture(scope="module")
def loaded():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")
    pytest.importorskip("mdtraj")
    records = thermal_records(assume_construct=True)
    reference = records[0].forms.reference
    panel = myoglobin_profile()
    # Independently count the first 96 letters in the original Stockholm row.
    assert panel.reference_row.aligned[594] == "D"
    assert (
        panel.reference_row.aligned[:594].replace("-", "") == reference.sequence[26:122]
    )
    prefix = pmt.family.get_conservation_profile(
        [replace(row, aligned=row.aligned[:594]) for row in panel.rows],
        reference=panel.reference,
        count_by="sample",
    )
    system = load_1mbo()
    review = pmt.biophysics.assess_folding_evidence(
        system,
        reference,
        structure_form=OXY_FORM,
        family=prefix,
        family_start=26,
        folding_ddg=records,
        selection=[148, 121, 65],
    )
    return system, panel, review


def test_native_alignment_and_apo_observations_cannot_be_relabelled(loaded):
    system, panel, review = loaded
    sequence = review.reference.sequence
    assert sequence[0] == "M" and len(sequence) == 154
    assert sequence[1:122] == OXY_FORM.sequence[:121]
    assert (sequence[122], OXY_FORM.sequence[121]) == ("N", "D")
    assert sequence[123:] == OXY_FORM.sequence[122:]
    with pytest.raises(ValueError, match="match the interval"):
        pmt.biophysics.assess_folding_evidence(
            system,
            review.reference,
            family=panel,
            family_start=26,
        )
    with pytest.raises(ValueError, match="different reference form"):
        replace(review, protection=pulse_observations())
    assert review.for_position(0).placements[0].status == "gap"
    site = review.environment.for_group(121)
    assert (site.group_name, site.group_id, site.status) == (
        "ASP",
        "122",
        "substitution",
    )
    assert review.for_group(121) is None
    substitution = review.inspect_group(121)
    assert substitution.site is site
    assert substitution.position is substitution.exchange is None
    observed = review.inspect_group(65)
    assert observed.position.reference_position == 66
    assert observed.position.measured_ddg == (review.folding_ddg[0],)
    assert observed.position.conservation.column_index == 276
    assert (
        observed.position.early_protection == observed.position.native_protection == ()
    )
    coverage = review.region_for_group(121).coverage
    assert coverage.selected_groups == (121,)
    assert coverage.identical_groups == coverage.family_groups == ()
    assert "chemical_state" in review.structure_comparison.differences


def test_notebook_details_retain_numbering_and_exclusions(loaded):
    def display(item):
        parts = []
        item._repr_pretty_(SimpleNamespace(text=parts.append), False)
        return "".join(parts)

    _, _, review = loaded
    reference = review.reference
    assert "length=154" in display(reference) and reference.sequence not in display(
        reference
    )
    assert "length=None" in display(thermal_records()[0].forms.reference)
    site = display(review.environment.for_group(65))
    assert "group_index=65, group_id='66'" in site
    assert "reference_position=66, family_position=40, column_index=276" in site
    assert "EnvironmentProfile" not in site
    mapped = display(review.for_position(122).placements[0])
    assert "status='substitution', group_index=121, selected=True" in mapped
    assert "selected=False" in display(review.for_position(0).placements[0])
    pulse = display(pulse_observations()[2])
    assert "phase='early'" in pulse and "result='W'" in pulse
    pair = pmt.variant.compare_proteoforms(
        reference, review.folding_ddg[0].forms.alternate
    )
    matched, other = pmt.biophysics.review_proteoform_ddg(pair, review).entries
    assert "missing_uncertainty" in display(matched)
    assert "different_forms" in display(other)


@pytest.mark.parametrize(
    "i,group,letter,serial", [(0, 65, "V", "534"), (1, 148, "L", "1191")]
)
def test_identical_structure_site_does_not_guarantee_family_coverage(
    loaded, i, group, letter, serial
):
    import molsysmt as msm

    system, panel, review = loaded
    record = review.folding_ddg[i]
    pair = pmt.variant.compare_proteoforms(review.reference, record.forms.alternate)
    (change,) = pair.changes
    assert (change.reference_letters, change.alternate_letters) == (letter, "A")
    result = pmt.biophysics.review_proteoform_ddg(pair, review)
    assert result.substitution_measurements == result.form_measurements == (record,)
    assert result.entries[i].uncertainty_issues == ("missing_uncertainty",)
    assert result.entries[1 - i].form_issues == ("different_forms",)
    context = result.substitution_context
    (site,) = context.selected_sites
    assert site is review.environment.for_group(group)
    assert site.reference_position == record.reference_position
    assert site.environment.regions.counts == {"H": 1}
    assert msm.get(
        system,
        element="atom",
        selection=f"group_index=={group} and atom_name=='CA'",
        chain_id=True,
        atom_id=True,
    ) == [["A"], [serial]]
    point = review.for_group(group)
    assert not point.protection and point.measured_ddg == (record,)
    coverage = review.region_for_group(group).coverage
    assert coverage.individual_groups == (group,)
    assert coverage.family_groups == ((group,) if group == 65 else ())
    support = context.conservation
    if group == 65:
        assert support.column == panel.columns[276]
        assert support.column.unresolved_count == 1
        assert support.reference_frequency == 22 / 124
    else:
        assert support.issues == ("outside_family_interval",)
        assert support.column is None and support.reference_frequency is None
