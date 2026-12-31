"""Check individual native exchange observations against the TC5b deposits."""

from dataclasses import replace

import pytest

from devguide.evidence.series_example import load_pdb_models
from devguide.evidence.tc5b_exchange import tc5b_observations
from proteinmt.biophysics import Protection, assess_folding_evidence

# Transcribed independently of the projection. Neidigh et al., p. 426,
# BMRB 5292 assignment IDs 44, 49, 54, and 1L2Y model 1 ATOM serials.
# The backbone H at Trp6 is a deliberate negative for these four records.
EXPECTED = (
    ("Trp25 Hε1", "3.63", False, 1.10, None, 5, "TRP", "6", "HE1", "112"),
    ("Trp25 Hε1", "6.03", False, 1.83, None, 5, "TRP", "6", "HE1", "112"),
    ("Trp25 Hε1", "6.03", True, 2.84, 8, 5, "TRP", "6", "HE1", "112"),
    ("Leu26 HN", "6.03", True, 3.15, 30, 6, "LEU", "7", "H", "125"),
)


@pytest.fixture(scope="module")
def msm():
    owner = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    return owner


@pytest.fixture(scope="module")
def models(msm):
    return load_pdb_models(get_missing_bonds=True)


def _review(models, rows, **options):
    return assess_folding_evidence(
        models, rows[0].reference, protection=rows, molecule_type="peptide", **options
    )


def test_assignments_and_individual_measurements(msm, models):
    before = msm.copy(models)
    rows = tc5b_observations()
    assert rows[0].reference.sequence == "NLYIQWLKDGGPSSGRPPPS"
    assert (
        msm.convert(models, to_form="string:amino_acids_1")
        == rows[0].reference.sequence
    )
    report = _review(models, rows, selection=[6, 5, 5, 10], structure_indices=[2, 0, 2])
    assert report.environment.series.structure_ids == ("3", "1", "3")
    assert len(report.protection) == len({p.source for p in rows}) == 4
    for row, expected in zip(rows, EXPECTED, strict=True):
        label, ph, tfe, log_pf, hours, group, residue, number, name, serial = expected
        assert row.phase == "native" and row.resolution == "atom"
        assert row.first == row.last == group
        assert row.time_window is row.uncertainty is None
        assert f"pH* {ph}" in row.conditions
        assert ("30% TFE" in row.conditions) == tfe
        assert (row.exchange.source_label, row.exchange.log10_pf) == (label, log_pf)
        if hours is None:
            assert row.exchange.half_life is None
        else:
            seconds = msm.pyunitwizard.get_value(row.exchange.half_life, to_unit="s")
            assert seconds == pytest.approx(hours * 3600)
        site = report.environment.for_group(group)
        assert (site.group_name, site.group_id) == (residue, number)
        point = report.for_group(group)
        assert row in point.protection
        assert point.phi == point.folding == point.folding_ddg == ()
        (placement,) = (
            p for p in report.exchange_for_group(group) if p.observation is row
        )
        assert placement.status == "matched"
        assert msm.get(
            models,
            element="atom",
            selection=[placement.atom_index],
            chain_id=True,
            group_id=True,
            atom_name=True,
            atom_id=True,
        ) == [["A"], [number], [name], [serial]]
    assert report.for_group(10).protection == ()
    assert report.exchange_for_group(10) == ()
    assert msm.get(models, element="atom", selection=[106], atom_id=True) == ["107"]
    assert {p.atom_index for p in report.exchange_for_group(5)} == {111}
    assert msm.compare(before, models, coordinates=True, box=True)


def test_missing_indole_proton_keeps_the_record_without_using_the_backbone(msm, models):
    reduced = msm.extract(models, selection="atom_name!='HE1'")
    rows = tc5b_observations()
    review = _review(reduced, rows, selection=[5, 6])
    assert review.for_group(5).protection == rows[:3]
    placements = review.exchange_for_group(5)
    assert len(placements) == 3
    assert all(p.status == "missing_atom" and p.atom_index is None for p in placements)
    assert review.exchange_for_group(6)[0].status == "matched"


def test_frame_specific_region_reuses_environments_and_original_records(models):
    rows = tc5b_observations()
    report = _review(
        models,
        rows,
        selection=[6, 5, 5, 10],
        structure_indices=[2, 0, 2],
        contact_threshold="4 angstroms",
    )
    with pytest.raises(ValueError, match="structure_index"):
        report.region_for_group(5)
    with pytest.raises(TypeError, match="integer structure index"):
        report.regions_for_structure(True)
    with pytest.raises(ValueError, match="outside the requested series"):
        report.regions_for_record(rows[0], structure_index=1)
    for index, label, start in ((2, "3", 2), (0, "1", 1)):
        view = report.region_for_group(5, structure_index=index)
        frame = report.environment.series.for_structure(index)
        assert view.environment.structure_id == label
        assert view.environment.anchor is frame.for_group(5)
        assert view.environment.contact_threshold is frame.contact_threshold
        assert view.environment.anchor.sasa is not None
        assert view.environment.anchor.neighbors
        assert view.region.groups == tuple(range(start, 8))
        assert view.region.overlap == (5, 6)
        assert [s.group_index for s in view.sites] == [5, 6]
        assert view.sites[0] is report.environment.for_group(5)
        assert view.reference_positions == (5, 6)
        assert view.protection == rows and view.protection[0] is rows[0]
        assert [view.groups_for(record) for record in rows] == [(5,), (5,), (5,), (6,)]
        assert view.phi == view.folding == view.folding_ddg == ()
        assert view.issue is None
        assert view.coverage.extent == 8 - start
        assert (
            view.coverage.selected_groups == view.coverage.individual_groups == (5, 6)
        )
        assert view.coverage.family_groups is view.coverage.counted_groups is None
        regions = report.regions_for_structure(index)
        assert [item.region for item in regions] == list(frame.frame.regions)
        assert len(regions) == 2
        assert regions[0].anchor_site is view.anchor_site
        assert regions[1].protection == ()
        for record in rows:
            assert report.regions_for_record(record, structure_index=index) == (view,)
    other = report.region_for_group(10, structure_index=2)
    assert other.region.assignment == view.region.assignment
    assert other.protection == () and other.issue is None
    with pytest.raises(ValueError, match="outside the requested selection"):
        report.region_for_group(3, structure_index=2)


def test_one_interval_can_span_regions_without_repeating_an_experiment(
    models, monkeypatch
):
    record = Protection(
        source="synthetic.interval",
        reference=tc5b_observations()[0].reference,
        first=6,
        last=10,
        phase="early",
        assay="illustrative peptide exchange",
        conditions=None,
        time_window=None,
        result="protected",
    )
    review = _review(models, (record,), selection=[10, 6, 6], structure_indices=[2])

    def unexpected(*args, **kwargs):
        pytest.fail("a lookup should use the existing molecular report")

    import molsysmt as msm

    monkeypatch.setattr(msm, "get", unexpected)
    monkeypatch.setattr(msm, "select", unexpected)
    monkeypatch.setattr(msm, "convert", unexpected)
    first, second = review.regions_for_record(record, structure_index=2)
    assert first.region is not second.region
    assert first.groups_for(record) == (6,) and second.groups_for(record) == (10,)
    assert first.protection[0] is second.protection[0] is review.protection[0]
    assert first.protection[0].resolution == "interval"
    for view, group in ((first, 6), (second, 10)):
        assert view.coverage.interval_groups == (group,)
        assert view.coverage.individual_groups == ()
    assert [r.region for r in review.regions_for_structure(2)] == [
        first.region,
        second.region,
    ]


def test_context_only_groups_never_add_exchange_records(models):
    rows = tc5b_observations()
    report = _review(models, rows, selection=[5], structure_indices=[2, 2])
    view = report.region_for_group(5)
    assert 6 in view.region.groups and view.region.overlap == (5,)
    assert view.protection == rows[:3]
    assert report.protection == rows
    assert report.regions_for_record(rows[3], structure_index=2) == ()
    with pytest.raises(ValueError, match="record"):
        view.groups_for(rows[3])


def test_unclassified_group_preserves_observations_outside_the_region(msm):
    rows = tc5b_observations()
    report = _review(load_pdb_models(get_missing_bonds=False), rows, selection=[5])
    view = report.region_for_group(5)
    assert view.issue == "outside_paths" and view.region is None
    assert view.anchor_site.status == "outside_paths"
    assert view.environment.anchor.molecule_type is None
    assert view.environment.anchor.sasa_issue == "outside_molecule_type"
    assert view.sites == view.protection == ()
    assert report.for_position(5).protection == rows[:3]


def test_region_uses_this_frames_selection_even_when_the_path_contains_other_sites(
    models,
):
    reference = tc5b_observations()[0].reference
    control = Protection(
        source="synthetic.missing",
        reference=reference,
        first=4,
        last=4,
        phase="native",
        assay="selection control",
        conditions=None,
        time_window=None,
        result=None,
    )
    report = _review(
        models,
        (control,),
        structure_indices=[1, 0, 1],
        selection="group_index != 0 within 0.4 nm of group_index == 0",
    )
    selected = report.region_for_group(3, structure_index=0)
    hidden = report.region_for_group(3, structure_index=1)
    assert 4 in selected.region.groups and 4 in hidden.region.groups
    assert selected.protection == (control,) and selected.groups_for(control) == (4,)
    assert hidden.protection == () and hidden.issue is None
    assert 4 not in hidden.reference_positions
    assert (
        selected.coverage.individual_groups == hidden.coverage.individual_groups == ()
    )
    assert report.regions_for_record(control, structure_index=1) == ()
    (located,) = report.regions_for_record(control, structure_index=0)
    assert located.region is selected.region
    assert report.for_position(4).protection == (control,)
    with pytest.raises(ValueError, match="outside the requested selection"):
        report.region_for_group(4, structure_index=1)


def test_repeated_hydrogen_name_is_ambiguous_only_within_one_group(msm, models):
    duplicate = msm.copy(models)
    msm.set(duplicate, element="atom", selection=[106], atom_name="HE1")
    review = _review(duplicate, tc5b_observations(), selection=[5])
    placements = review.exchange_for_group(5)
    assert len(placements) == 3
    assert all(
        p.status == "ambiguous_atom" and p.atom_index is None for p in placements
    )


def test_two_copies_link_each_individual_observation_once(msm, models):
    first = msm.extract(models, structure_indices=[0])
    second = msm.structure.translate(first, translation="[0, 8, 0] nm")
    system = msm.merge([first, second])
    rows = tc5b_observations()
    report = _review(system, rows, selection=[25, 5])
    assert len(report.protection) == 4
    for group in (5, 25):
        matches = report.exchange_for_group(group)
        assert len(matches) == 3
        for placement, original in zip(matches, rows[:3], strict=True):
            assert placement.observation is original
            assert placement.status == "matched"
            assert msm.get(
                system,
                element="atom",
                selection=[placement.atom_index],
                group_index=True,
                atom_name=True,
            ) == [[group], ["HE1"]]
    assert (
        report.exchange_for_group(5)[0].atom_index
        != report.exchange_for_group(25)[0].atom_index
    )


def test_reference_identity_and_scope_before_atom_assignment(models):
    rows = tc5b_observations()
    probe = rows[0].exchange
    with pytest.raises(ValueError, match="symbol"):
        replace(rows[0], first=6, last=6)
    with pytest.raises(ValueError, match="one position"):
        replace(rows[0], last=6)
    with pytest.raises(ValueError, match="log10"):
        replace(probe, log10_pf=float("nan"))
    limited = _review(models, rows, selection=[5], max_alignment_cells=1)
    assert limited.exchange_for_group(5) is None
    assert limited.for_position(5).protection == rows[:3]
    with pytest.raises(ValueError, match="outside"):
        limited.exchange_for_group(6)


def test_exchange_half_life_is_a_duration_independent_of_the_session_unit():
    puw = pytest.importorskip("pyunitwizard")
    from smonitor.integrations import CatalogException

    with puw.context(default_form="pint", standard_units=["nm", "kcal/mol", "ps"]):
        policy = puw.configure.get_standard_units()
        probe = tc5b_observations()[2].exchange
        assert puw.get_value(probe.half_life, to_unit="s") == pytest.approx(28800)
        assert puw.configure.get_standard_units() == policy
        assert replace(probe, log10_pf=0).log10_pf == 0
        for invalid in ("0 h", "-1 s", puw.quantity([1], "h")):
            with pytest.raises(ValueError):
                replace(probe, half_life=invalid)
        for invalid in (8, "8 nm"):
            with pytest.raises(CatalogException):
                replace(probe, half_life=invalid)
