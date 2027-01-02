"""The synthetic two-copy acceptance case for the joint folding review."""

from dataclasses import replace
from fractions import Fraction

import pytest

import proteinmt as pmt
from devguide.evidence.folding_example import (
    illustrative_inputs,
    illustrative_sampling,
    load_copies,
)
from devguide.evidence.region_example import load_1tcd, load_partial_181l
from proteinmt.biophysics import (
    assess_folding_evidence,
    review_folded_fraction,
    review_folding_ddg,
    review_proteoform_ddg,
)
from proteinmt.family import review_coordinate_evidence
from proteinmt.variant import ProteinForm, Reading, Readout, compare_proteoforms


@pytest.fixture(scope="module")
def inputs():
    pytest.importorskip("pyunitwizard")
    return illustrative_inputs()


@pytest.fixture(scope="module")
def system():
    pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    return load_copies()


@pytest.fixture(scope="module")
def report(system, inputs):
    reference, interval, phi, energy = inputs
    return assess_folding_evidence(
        system,
        reference,
        molecule_type="peptide",
        selection=[5, 15, 5],
        contact_threshold="4 angstroms",
        protection=[interval],
        phi=[phi],
        folding_ddg=[energy],
    )


def test_single_interval_two_copies_two_distinct_substitutions(report, inputs):
    _, interval, phi, energy = inputs
    assert report.environment.family is None
    assert report.environment.ranked_residues(min_observed=1, min_coverage=1) is None
    assert report.protection == (interval,)
    position = report.for_position(5)
    assert [(p.chain_index, p.group_index, p.status) for p in position.placements] == [
        (0, 5, "identical"),
        (1, 15, "identical"),
    ]
    for placement in position.placements:
        site = placement.site
        assert site.column is site.reference_frequency is site.column_index is None
        assert site.environment.sasa is not None
        assert site.environment.contacts is not None
        assert report.for_group(site.group_index).protection[0] is interval
        assert site.folding_ddg == (energy,)
    assert position.measured_phi == (phi,) and position.predicted_phi == ()
    assert position.folding_ddg == (energy,)
    assert (
        phi.alternate.form_id == "form-B" and energy.forms.alternate.form_id == "form-C"
    )
    assert (interval.first, interval.last, interval.resolution) == (4, 6, "interval")
    assert report.for_position(4).protection[0] is interval
    assert report.for_position(3).protection == report.for_position(7).protection == ()
    assert report.for_position(6).phi == report.for_position(6).folding_ddg == ()


def test_coordinate_coverage_keeps_original_inclusive_interval_and_each_copy(
    report, inputs
):
    interval = inputs[1]
    history = review_coordinate_evidence(report.environment, system_id="two copies")
    left, right = report.coordinates_for_protection(interval, history)
    assert left.chain_index != right.chain_index
    for view in (left, right):
        assert [row.reference_position for row in view.rows] == [4, 5, 6]
        assert view.counts == {"unknown": 3} and view.selected_counts == {"unknown": 1}
    with pytest.raises(ValueError, match="original protection"):
        report.coordinates_for_protection(replace(interval), history)
    other = review_coordinate_evidence(
        replace(report.environment), system_id="two copies"
    )
    with pytest.raises(ValueError, match="molecular projection"):
        report.coordinates_for_protection(interval, other)


def test_region_preserves_intervals_and_keeps_copies_separate(system, inputs):
    reference, interval, phi, energy = inputs
    sampling = illustrative_sampling()
    report = assess_folding_evidence(
        system,
        reference,
        molecule_type="peptide",
        family=sampling.before,
        selection=[5, 15, 5, 16, 6, 4, 14],
        protection=[interval],
        phi=[phi],
        folding_ddg=[energy],
    )
    first = report.region_for_group(5)
    second = report.region_for_group(15)
    assert first.reference is second.reference is reference
    assert first.region.chain_index == 0 and second.region.chain_index == 1
    assert first.region.overlap == (4, 5, 6) and second.region.overlap == (14, 15, 16)
    assert first.reference_positions == (4, 5, 6)
    assert second.reference_positions == (4, 5)
    assert second.sites[2].status == "unpaired_group"
    assert first.sites[1].column is second.sites[1].column is sampling.before.columns[6]
    assert first.protection == second.protection == (interval,)
    assert first.protection[0] is second.protection[0] is interval
    assert first.groups_for(interval) == (4, 5, 6)
    assert second.groups_for(interval) == (14, 15)
    assert first.coverage.individual_groups == (5,)
    assert first.coverage.interval_groups == (4, 5, 6)
    assert second.coverage.selected_groups == (14, 15, 16)
    assert second.coverage.identical_groups == (14, 15)
    assert second.coverage.counted_groups == second.coverage.family_groups == (14, 15)
    assert second.coverage.individual_groups == (15,)
    assert second.coverage.interval_groups == (14, 15)
    regions = report.regions_for_structure(0)
    assert [r.anchor_site.group_index for r in regions] == [4, 14]
    assert [r.region for r in regions] == [first.region, second.region]
    for record in (interval, phi, energy):
        assert report.regions_for_record(record, structure_index=0) == regions
    with pytest.raises(ValueError, match="original record"):
        report.regions_for_record(replace(interval), structure_index=0)
    ambiguous = report.region_for_group(16)
    assert ambiguous.anchor_site.status == "unpaired_group"
    assert ambiguous.groups_for(interval) == (14, 15)
    assert report.for_group(16) is None
    assert first.groups_for(phi) == first.groups_for(energy) == (5,)
    assert second.groups_for(phi) == second.groups_for(energy) == (15,)
    assert second.phi[0].alternate != second.folding_ddg[0].forms.alternate
    assert replace(report, phi=()).region_for_group(5).phi == ()
    with pytest.raises(ValueError, match="record"):
        second.groups_for(replace(interval, source="other"))


def test_ambiguous_position_has_no_group_even_when_neighbor_is_selected(
    report, system, inputs
):
    import molsysmt as msm

    a, b = report.for_position(6).placements
    assert (a.group_index, a.status, a.site) == (6, "identical", None)
    assert (b.group_index, b.status, b.site) == (None, "ambiguous", None)
    before = msm.copy(system)
    reference, interval, *_ = inputs
    view = assess_folding_evidence(
        system,
        reference,
        protection=[interval],
        selection=[6, 16],
        molecule_type="peptide",
    )
    point = view.for_group(6)
    assert point.placements[0].site.group_index == 6
    assert point.placements[1].status == "ambiguous"
    assert point.protection[0] is interval
    assert view.for_group(16) is None
    assert view.environment.for_group(16).status == "unpaired_group"
    unmatched = view.region_for_group(16)
    assert unmatched.region is not None and unmatched.issue == "no_identical_positions"
    assert unmatched.coverage.issue == "no_identical_positions"
    assert unmatched.coverage.selected_groups == (16,)
    assert unmatched.coverage.identical_groups == ()
    assert unmatched.reference_positions == unmatched.protection == ()
    assert unmatched.sites[0].status == "unpaired_group"
    assert view.regions_for_structure(0)[1].issue == "no_identical_positions"
    assert view.regions_for_record(interval, structure_index=0) == (
        view.region_for_group(6),
    )
    assert unmatched.anchor_site is unmatched.sites[0]
    assert msm.compare(system, before)
    assert msm.compare(system, before, coordinates=True, box=True)
    with pytest.raises(ValueError, match="outside"):
        view.for_group(5)


def test_family_sampling_changes_only_the_family_view(system, inputs):
    reference, interval, phi, energy = inputs
    sampling = illustrative_sampling()
    review = assess_folding_evidence(
        system,
        reference,
        selection=[5, 15],
        molecule_type="peptide",
        family=sampling.before,
        protection=[interval],
        phi=[phi],
        folding_ddg=[energy],
    )
    point = review.for_position(5)
    a, b = point.placements
    domain = pmt.family.DomainMatch("illustrative domain", "example", reference, 4, 7)
    domains = pmt.family.assess_domain_architecture(reference, [domain])
    integrated = pmt.biophysics.characterize_protein(
        review.environment,
        form=reference,
        domains=[domains],
        comparison=sampling,
        folding=review,
    )
    copies = integrated.residues_for_position(5, structure_index=0)
    assert [r.group_index for r in copies] == [5, 15]
    assert copies[0].position is copies[1].position
    assert copies[0].position.folding == point
    assert copies[0].position.comparison is sampling.for_position(5)
    assert copies[0].position.domains == domains.assessments
    assert integrated.for_domain(domain.match_id).for_structure(0).family_positions == (
        5,
    )
    assert all(p.folding.protection[0] is interval for p in integrated.interval(4, 7))
    assert integrated.for_position(4).folding.phi == ()
    assert integrated.for_position(6).folding.folding_ddg == ()
    pair = compare_proteoforms(reference, energy.forms.alternate)
    paired = review_proteoform_ddg(pair, review)
    context = paired.substitution_context
    assert paired.substitution_measurements == (energy,)
    assert context.substitution is pair.changes[0]
    assert context.selected_sites == (a.site, b.site)
    assert context.conservation == point.conservation
    assert context.conservation.reference_frequency == 2 / 5
    assert context.conservation.column is a.site.column
    assert context.placements == point.placements
    edge = review.for_position(6)
    assert edge.placements[0].site is None and edge.placements[0].group_index == 6
    assert edge.placements[1].status == "ambiguous"
    assert edge.conservation.column is sampling.before.columns[7]
    assert a.site.column is b.site.column is sampling.before.columns[6]
    assert a.site.column.observed == a.site.column.requested == 5
    result = sampling.for_group(review.environment, 5)
    assert result is sampling.for_group(review.environment, 15)
    assert result.before.most_frequent == ("S",)
    assert result.after.most_frequent == ("L",)
    assert result.before.reference_frequency == Fraction(2, 5)
    assert result.after.reference_frequency == Fraction(2, 3)
    assert review.protection == (interval,) and point.phi == (phi,)
    assert point.folding_ddg == (energy,)


def test_molecular_map_limit_preserves_the_pair_and_family_at_the_reference(
    system, inputs
):
    reference, _, _, energy = inputs
    profile = illustrative_sampling().before
    pair = compare_proteoforms(reference, energy.forms.alternate)
    review = assess_folding_evidence(
        system,
        reference,
        molecule_type="peptide",
        family=profile,
        selection=[5, 15],
        folding_ddg=[energy],
        max_alignment_cells=1,
    )
    result = review_proteoform_ddg(pair, review)
    assert result.substitution_measurements == (energy,)
    context = result.substitution_context
    assert context.selected_sites == ()
    assert [copy.status for copy in context.placements] == ["alignment_cell_budget"] * 2
    assert context.conservation.column is profile.columns[6]
    assert review.for_group(5) is None
    assert review.environment.for_group(5).column is None


def test_withdrawal_and_prediction_leave_measurement_absent(report, inputs):
    _, interval, phi, energy = inputs
    withdrawn = replace(report, phi=())
    predicted = replace(
        phi,
        source="estimate",
        kind="prediction",
        method_revision="demo.1",
        applicability="illustrative comparison only",
        value=0.0,
    )
    saved = replace(withdrawn, phi=(predicted,))
    for review in (withdrawn, saved):
        assert review.environment is report.environment
        point = review.for_group(5)
        assert point.measured_phi == ()
        assert point.protection == (interval,) and point.folding_ddg == (energy,)
    assert saved.for_group(15).predicted_phi == (predicted,)
    only_prediction = replace(
        saved, protection=(), environment=replace(saved.environment, folding_ddg=())
    )
    assert only_prediction.region_for_group(15).coverage.individual_groups == ()
    zero = replace(only_prediction, phi=(replace(phi, value=0.0),))
    assert zero.region_for_group(15).coverage.individual_groups == (15,)
    missing = replace(zero, phi=(replace(phi, value=None),))
    assert missing.region_for_group(15).coverage.individual_groups == ()
    assert report.for_group(15).measured_phi == (phi,)
    with pytest.raises(ValueError, match="method_revision"):
        replace(phi, kind="prediction")
    with pytest.raises(ValueError, match="applicability"):
        replace(predicted, applicability=None)


def test_native_protection_is_independent_of_early_protection(report, inputs):
    _, interval, *_ = inputs
    native = replace(
        interval,
        source="native",
        phase="native",
        first=5,
        last=5,
        time_window=None,
        result=None,
        uncertainty=None,
    )
    combined = replace(report, protection=(interval, native))
    assert combined.for_position(5).protection == (interval, native)
    assert native.resolution == "residue" and native.result is None
    assert combined.for_position(6).protection == (interval,)
    view = combined.region_for_group(5)
    assert view.coverage.interval_groups == (5,)
    assert replace(view, phi=(), folding_ddg=()).coverage.individual_groups == ()


def test_group_inspection_keeps_resolution_copy_and_frame(report, inputs, monkeypatch):
    from proteinmt import _providers

    def unexpected():
        pytest.fail("group inspection must reuse molecular placements")

    monkeypatch.setattr(_providers, "molecular_tools", unexpected)
    _, interval, phi, energy = inputs
    native = replace(
        interval,
        source="native site",
        phase="native",
        first=5,
        last=5,
        time_window=None,
        result="reported",
    )
    early = replace(native, source="early site", phase="early", result=None)
    review = replace(report, protection=(interval, native, early))
    for index in (5, 15):
        group = review.inspect_group(index, structure_index=0)
        assert group.site is review.environment.for_group(index)
        assert group.region.anchor_site is group.site and group.exchange == ()
        assert group.region.coverage.selected_groups == (index,)
        point = group.position
        assert point.conservation is None
        assert point.reference_position == 5 and len(point.placements) == 2
        assert point.early_protection == (early,) and point.native_protection == (
            native,
        )
        assert point.interval_protection == (interval,)
        assert point.measured_phi == (phi,) and point.measured_ddg == (energy,)
        assert point.measured_phi[0].alternate != energy.forms.alternate
    with pytest.raises(ValueError, match="selection"):
        review.inspect_group(6)
    with pytest.raises(TypeError, match="integer"):
        review.inspect_group(True)


def test_energy_coverage_keeps_reported_limits_and_excludes_predictions(report, inputs):
    _, _, _, energy = inputs
    view = replace(report.region_for_group(5), phi=(), protection=())
    assert view.coverage.individual_groups == (5,)
    prediction = replace(energy, kind="prediction")
    assert replace(view, folding_ddg=(prediction,)).coverage.individual_groups == ()
    missing = replace(energy, reported_value=None, value=None, form_value=None)
    assert replace(view, folding_ddg=(missing,)).coverage.individual_groups == ()


def test_different_conditions_block_energy_comparison_and_keep_fraction_separate(
    system, inputs
):
    reference, _, phi, energy = inputs
    alternate = energy.forms.alternate
    second = review_folding_ddg(
        reference,
        alternate,
        source="other",
        kind="measurement",
        states="F,U",
        conditions="B",
        process="folding",
        order="alternate_minus_reference",
        value="2 kJ/mol",
    )
    endpoint = Readout("synthetic", "folded_fraction", "A", "fraction")
    fraction = review_folded_fraction(
        reference,
        alternate,
        readout=endpoint,
        reference_reading=Reading("first", reference.form_id, endpoint, 0.6, None),
        alternate_reading=Reading("second", alternate.form_id, endpoint, 0.6, None),
    )
    review = assess_folding_evidence(
        system,
        reference,
        selection=[5],
        molecule_type="peptide",
        phi=[phi],
        folding=[fraction],
        folding_ddg=[energy, second],
    )
    point = review.for_group(5)
    assert point.folding == (fraction,) and fraction.delta == 0
    assert point.folding_ddg == (energy, second) and energy.value == second.value
    region = review.region_for_group(5)
    assert region.folding == (fraction,) and region.groups_for(fraction) == (5,)
    assert replace(region, phi=(), folding_ddg=()).coverage.individual_groups == (5,)
    assert review.regions_for_record(fraction, structure_index=0) == (region,)
    assert region.folding_ddg == (energy, second)
    assert energy.comparison_issues(second) == ("different_conditions",)
    with pytest.raises(ValueError, match="duplicate"):
        replace(
            review,
            environment=replace(review.environment, folding=(fraction, fraction)),
        )


@pytest.mark.parametrize("value", [-0.25, 0.0, 1.25])
def test_reported_phi_is_kept_with_its_source_details(inputs, value):
    _, _, phi, _ = inputs
    row = replace(phi, value=value, source_details="reported fit, table 2, row 12")
    assert row.value == value and not row.issues
    assert row.uncertainty == phi.uncertainty
    assert row.source_details.endswith("row 12")


def test_unresolved_contrast_does_not_supply_measured_phi(report, inputs):
    _, _, phi, _ = inputs
    incomplete = replace(phi, value=None, kinetic_model=None, conditions=None)
    confounded = replace(
        phi,
        source="other",
        alternate=replace(phi.alternate, form_id="unresolved", processing=None),
    )
    multiple = replace(
        phi,
        source="multiple",
        alternate=replace(phi.alternate, form_id="two", sequence="VGSGVSAAGS"),
    )
    view = replace(report, phi=(incomplete, confounded, multiple))
    assert view.for_group(15).phi == (incomplete, confounded)
    assert view.for_group(15).measured_phi == ()
    assert incomplete.issues == (
        "unknown_conditions",
        "unknown_kinetic_model",
        "missing_value",
    )
    assert "unknown_processing" in confounded.issues
    assert (
        multiple.reference_position is None
        and "multiple_substitutions" in multiple.issues
    )
    assert view.phi[-1] is multiple


def test_reject_duplicate_sources_and_incompatible_forms(report, inputs):
    reference, interval, phi, energy = inputs
    for change in (
        {"protection": (interval, interval)},
        {"phi": (phi, replace(phi, value=0.9))},
        {"environment": replace(report.environment, folding_ddg=(energy, energy))},
    ):
        with pytest.raises(ValueError, match="duplicate"):
            replace(report, **change)
    other = replace(reference, background="other")
    with pytest.raises(ValueError, match="reference form"):
        replace(report, protection=(replace(interval, reference=other),))
    with pytest.raises(ValueError, match="reference form"):
        replace(report, phi=(replace(phi, reference=other),))
    with pytest.raises(ValueError, match="alternate form ID"):
        alternate = replace(phi.alternate, form_id=energy.forms.alternate.form_id)
        replace(report, phi=(replace(phi, alternate=alternate),))
    with pytest.raises(ValueError, match="reference sequence"):
        replace(report, reference=replace(reference, sequence="AQ"))
    with pytest.raises(ValueError, match="ungapped family"):
        assess_folding_evidence(
            None,
            replace(reference, sequence="AQ"),
            family=illustrative_sampling().before,
        )


def test_strict_position_interval_time_and_phi_inputs(report, inputs):
    import pyunitwizard as puw
    from smonitor.integrations import CatalogException

    _, interval, phi, _ = inputs
    for index in (-1, 10, True, 4.2):
        with pytest.raises((TypeError, ValueError)):
            report.for_position(index)
        with pytest.raises((TypeError, ValueError)):
            replace(interval, first=index)
    with pytest.raises(ValueError, match="reversed"):
        replace(interval, last=3)
    with pytest.raises(ValueError, match="phase"):
        replace(interval, phase="unknown")
    with puw.context(default_form="pint", standard_units=["kcal/mol", "nm", "ps"]):
        window = ("1 ms", "0.002 s")
        assert replace(interval, time_window=window).time_window == window
        for invalid in (("1 ms", "50 us"), ("-1 s", "0 s")):
            with pytest.raises(ValueError):
                replace(interval, time_window=invalid)
        for invalid in ((1, 2), ("1 nm", "2 nm")):
            with pytest.raises(CatalogException):
                replace(interval, time_window=invalid)
    for value in (float("inf"), float("nan"), True, "0.5"):
        with pytest.raises(ValueError, match="finite"):
            replace(phi, value=value)


def test_unassessed_chain_retains_the_original_exposure_without_a_region():
    msm = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    mol = load_partial_181l()
    groups = msm.select(
        mol,
        element="group",
        selection="group_type=='amino acid' and molecule_type=='protein'",
    )
    sequence = msm.convert(mol, to_form="string:amino_acids_1", group_indices=groups)
    reference = ProteinForm("181L", sequence, None, None, None)
    report = assess_folding_evidence(mol, reference, selection=[4])
    assert report.regions_for_structure(0) == ()
    view = report.region_for_group(4)
    assert view.issue == "unassessed_chain" and view.region is None
    assert view.coverage.extent is None and view.coverage.issue == "unassessed_chain"
    assert view.coverage.selected_groups == ()
    assert view.anchor_site.status == "unassessed_molecular_chain"
    unassessed = report.inspect_group(4)
    assert unassessed.position is unassessed.exchange is None
    assert unassessed.region.issue == "unassessed_chain"
    assert view.environment.anchor.sasa is not None
    assert view.environment.rows == view.sites == view.reference_positions == ()
    history = review_coordinate_evidence(report.environment, system_id="181L")
    region = history.region_for_group(4)
    assert region.issue == "unassessed_chain" and region.region is None
    assert region.counts == {} and region.environment.anchor.sasa is not None


def test_coordinates_alone_do_not_supply_a_folding_observation():
    msm = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    mol, copies = load_1tcd()
    sequence = msm.convert(mol, to_form="string:amino_acids_1", group_indices=copies[1])
    reference = ProteinForm("1TCD.copy2", sequence, None, None, None)
    report = assess_folding_evidence(mol, reference, selection=[5, 248, 254])
    assert [(p.group_index, p.status) for p in report.for_position(0).placements] == [
        (None, "gap"),
        (248, "identical"),
    ]
    position = report.for_group(254)
    assert position.reference_position == 6
    assert [p.group_index for p in position.placements] == [5, 254]
    assert (
        position.protection
        == position.phi
        == position.folding
        == position.folding_ddg
        == ()
    )
