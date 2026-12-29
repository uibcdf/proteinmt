"""Check recurring protein environments against the original molecular axes."""

import pytest

from devguide.evidence.region_example import load_181l, load_partial_181l
from devguide.evidence.series_example import load_example, load_pdb_models
from proteinmt.characterization import get_residue_environment


@pytest.fixture(scope="module")
def msm():
    owner = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    return owner


@pytest.fixture(scope="module")
def models(msm):
    return load_pdb_models(get_missing_bonds=True)


def _series(system, indices, selection=(4,), threshold="4 angstroms", **kwargs):
    return get_residue_environment(
        system,
        selection=selection,
        structure_indices=indices,
        molecule_type="peptide",
        contact_threshold=threshold,
        **kwargs,
    )


def _check_molsysmt(msm, system, profile, group):
    """Check each row with one owner call per measurement over all structures."""
    areas = msm.physchem.get_sasa(
        system,
        element="group",
        selection=[group],
        structure_indices="all",
        engine="MDTraj",
        probe_radius="1.4 angstroms",
        n_sphere_points=240,
        pbc=False,
    )
    pairs = msm.structure.get_contacts(
        system,
        selection=f"group_index=={group}",
        selection_2="all",
        structure_indices="all",
        threshold="0.4 nm",
        pbc=False,
        output_type="sorted pairs",
        output_indices="group",
        use_gpu=False,
    )
    puw = msm.pyunitwizard
    values = puw.get_value(areas, to_unit="nm**2")[:, 0]
    assert len(pairs) == len(values) == profile.requested
    for observation in profile.observations:
        i, row = observation.structure_index, observation.row
        assert puw.get_value(row.sasa, to_unit="nm**2") == pytest.approx(values[i])
        assert tuple(n.group_index for n in row.neighbors) == tuple(
            j for source, j in pairs[i] if source == group and j != group
        )
    for quantity, expected in (
        (profile.sasa.mean, values.mean(dtype=float)),
        (profile.sasa.std, values.std(ddof=0, dtype=float)),
        (profile.sasa.minimum, values.min()),
        (profile.sasa.maximum, values.max()),
    ):
        assert puw.get_value(quantity, to_unit="nm**2") == pytest.approx(expected)


def test_model_contacts_and_region_membership_are_independent(msm):
    system = load_example("Trp-Cage")
    before = msm.copy(system)
    series = _series(system, "all")
    p = series.for_group(4)
    assert p.regions.counts == {"H": 38} and len(p.regions.extents) == 5
    assert p.sasa.structure_indices == p.contact_structure_indices == tuple(range(38))
    assert p.conserved_neighbors == (1, 2, 3, 5, 6, 7, 8)
    first = p.for_neighbor(1)
    assert first.fraction == 1 and len(first.same_region_indices) == 10
    assert len(first.outside_region_indices) == 28 and first.unresolved_indices == ()
    assert p.for_neighbor(15).structure_indices == (1, 19)
    assert p.for_neighbor(15).structure_ids == (None, None)
    assert p.for_neighbor(15).fraction == 2 / 38
    assert p.for_neighbor(19).fraction == 0
    assert {v.groups: len(v.structure_indices) for v in p.neighborhoods} == {
        (0, 1, 2, 3, 5, 6, 7, 8): 13,
        (1, 2, 3, 5, 6, 7, 8, 15): 2,
        (1, 2, 3, 5, 6, 7, 8): 23,
    }
    assert sum(v.fraction for v in p.neighborhoods) == pytest.approx(1)
    _check_molsysmt(msm, system, p, 4)
    assert msm.compare(system, before)
    assert msm.compare(system, before, coordinates=True, box=True)


def test_solvated_trajectory_keeps_waters_outside_intrachain_counts(msm):
    system = load_example("chicken villin HP35")
    series = _series(system, "all", selection=[7])
    p = series.for_group(7)
    assert p.requested == 20 and p.regions.counts == {"H": 20}
    assert len(p.conserved_neighbors) == 13 and len(p.neighborhoods) == 4
    assert p.for_neighbor(30).structure_indices == (0,)
    assert p.for_neighbor(36).fraction == 19 / 20
    assert p.for_neighbor(4).fraction == 1
    assert len(p.for_neighbor(4).same_region_indices) == 10
    assert series.frames[0].context.n_waters == 1254
    assert any(n.group_type == "water" for x in p.observations for n in x.row.neighbors)
    assert all(
        n.group_type == "amino acid" for x in p.observations for n in x.neighbors
    )
    _check_molsysmt(msm, system, p, 7)


def test_repeated_positions_keep_ids_without_extra_measurements(
    msm, models, monkeypatch
):
    contacts = msm.structure.get_contacts
    calls = []

    def observe(*args, **kwargs):
        calls.append(kwargs["structure_indices"])
        return contacts(*args, **kwargs)

    monkeypatch.setattr(msm.structure, "get_contacts", observe)
    series = _series(models, [2, 1, 2], selection=[4, 4])
    assert calls == [[2], [1]]
    assert series.structure_indices == (2, 1, 2)
    assert series.structure_ids == ("3", "2", "3")
    assert series.frames[0] is series.frames[2]
    assert series.frames[0].rows[0] is series.frames[0].rows[1]
    p = series.for_group(4)
    assert p.requested == 2

    def unexpected(*args, **kwargs):
        pytest.fail("reading an existing regional profile must not measure it again")

    monkeypatch.setattr(msm.physchem, "get_sasa", unexpected)
    monkeypatch.setattr(msm.structure, "get_contacts", unexpected)
    monkeypatch.setattr(msm, "select", unexpected)
    local = series.region_for_group(4, structure_index=2)
    assert local.rows is series.frames[0].profiles[0]
    assert local.anchor is series.frames[2].rows[1]
    assert local.structure_id == "3"
    assert local.anchor.neighbors is p.observations[0].row.neighbors
    assert p.sasa.structure_ids == ("3", "2")
    assert [item.structure_ids for item in p.neighborhoods] == [("3",), ("2",)]
    assert p.for_neighbor(15).fraction == 0.5
    assert p.for_neighbor(15).structure_ids == ("2",)
    assert p.for_neighbor(15).outside_region_indices == (1,)
    assert msm.pyunitwizard.get_value(p.sasa.mean, to_unit="nm**2") == pytest.approx(
        (0.90564072 + 1.45358479) / 2, abs=1e-6
    )
    assert msm.pyunitwizard.get_value(p.sasa.std, to_unit="nm**2") == pytest.approx(
        (1.45358479 - 0.90564072) / 2, abs=1e-6
    )


def test_area_summary_retains_the_measurement_units_after_the_session(msm, models):
    puw = msm.pyunitwizard
    with puw.context(standard_units=["angstroms", "ns", "radians"]):
        policy = puw.configure.get_standard_units()
        series = _series(models, [2, 1], threshold=puw.quantity(0.4, "nm"))
        assert puw.configure.get_standard_units() == policy
    p = series.for_group(4)
    assert p.for_neighbor(15).fraction == 0.5
    for area in (p.sasa.mean, p.sasa.std, p.sasa.minimum, p.sasa.maximum):
        assert puw.get_unit(area) == puw.get_unit(puw.quantity(1, "angstroms**2"))
    assert puw.get_value(p.sasa.std, to_unit="nm**2") == pytest.approx(
        0.273972, abs=1e-6
    )


def test_moving_selection_excludes_absent_queries_from_both_denominators(msm, models):
    selection = "group_index != 0 within 0.4 nm of group_index == 0"
    series = _series(models, [1, 0, 2, 0], selection)
    p = series.for_group(4)
    with pytest.raises(ValueError, match="outside the requested selection"):
        series.frames[0].for_group(4)
    assert series.frames[1].for_group(4) is p.observations[1].row
    assert series.for_structure(0) is series.frames[1]
    assert series.regions.for_structure(0) is series.frames[1].frame
    assert series.region_for_group(4, structure_index=0).anchor is p.observations[1].row
    with pytest.raises(ValueError, match="outside the requested selection"):
        series.region_for_group(4, structure_index=1)
    with pytest.raises(ValueError, match="structure_index"):
        series.region_for_group(4)
    for source in (series, series.regions):
        for invalid in (False, 0.0, "0"):
            with pytest.raises(TypeError, match="integer structure index"):
                source.for_structure(invalid)
        for missing in (-1, 3):
            with pytest.raises(ValueError, match="outside the requested series"):
                source.for_structure(missing)
    assert p.requested == 3
    assert [item.contact_issue for item in p.observations] == [
        "not_selected",
        None,
        "not_selected",
    ]
    assert p.observations[0].row is None
    assert p.sasa.structure_indices == p.contact_structure_indices == (0,)
    assert p.for_neighbor(0).fraction == 1
    assert msm.pyunitwizard.get_value(p.sasa.std, to_unit="nm**2") == 0


def test_empty_neighborhood_is_measured_and_no_threshold_skips_contacts(msm, models):
    zero = _series(models, [1, 2], threshold="0 nm").for_group(4)
    assert zero.contacts == zero.conserved_neighbors == ()
    assert zero.for_neighbor(15).fraction == 0
    (empty,) = zero.neighborhoods
    assert empty.groups == () and empty.fraction == 1
    assert empty.structure_indices == (1, 2)
    off = _series(models, [1, 2], threshold=None).for_group(4)
    assert off.contacts is off.conserved_neighbors is off.neighborhoods is None
    assert off.contact_structure_indices == ()
    assert off.for_neighbor(15) is None
    assert off.observations[0].contact_issue == "not_requested"
    assert off.sasa.mean == zero.sasa.mean
    assert zero.sasa.std == off.sasa.std


def test_partial_chain_preserves_geometry_without_deciding_the_region(msm):
    series = get_residue_environment(
        load_partial_181l(),
        selection=[4, 301],
        structure_indices=[0],
        contact_threshold="0.4 nm",
    )
    p = series.for_group(4)
    assert p.regions.observed == 0 and p.sasa.structure_indices == (0,)
    assert p.for_neighbor(3).unresolved_indices == (0,)
    assert p.for_neighbor(3).fraction == 1
    water = series.for_group(301)
    assert water.sasa is water.contacts is None
    assert water.observations[0].contact_issue == "not_amino_acid"
    with pytest.raises(ValueError, match="outside this chain"):
        p.for_neighbor(301)


def test_incomplete_residue_is_excluded_at_either_end(msm):
    partial = msm.remove(load_181l(), selection="group_index==4 and atom_name=='CB'")
    series = get_residue_environment(
        partial,
        selection=[4, 5],
        structure_indices=[0],
        contact_threshold="4 angstroms",
    )
    p = series.for_group(4)
    assert p.observations[0].sasa_issue == "incomplete_heavy_atoms"
    assert p.observations[0].row.sasa is not None
    assert p.contacts is p.sasa is None
    adjacent = series.for_group(5)
    assert adjacent.chain_residues.excluded == {4}
    assert adjacent.for_neighbor(4) is None
    assert 4 in {n.group_index for n in adjacent.observations[0].row.neighbors}
    assert 4 not in adjacent.conserved_neighbors
    assert msm.pyunitwizard.get_value(adjacent.sasa.mean, to_unit="nm**2") == 0


def test_chemical_states_and_repeated_labels_do_not_merge_samples(msm, models):
    system = msm.extract(models, structure_indices=[0, 1, 2])
    system.chemical_states.append_state()
    msm.set(
        system, structure_chemical_state_index=[0, 1, 0], structure_id=["A", None, "A"]
    )
    series = _series(system, [2, 1, 2, 0])
    assert series.chemical_state_indices == (0, 1)
    with pytest.raises(ValueError, match="select one"):
        series.for_group(4)
    reference = series.for_group(4, chemical_state_index=0)
    assert (
        reference.sasa.structure_indices
        == reference.contact_structure_indices
        == (2, 0)
    )
    assert reference.sasa.structure_ids == ("A", "A")
    assert reference.for_neighbor(0).fraction == 0.5
    other = series.for_group(4, chemical_state_index=1)
    assert other.sasa is other.contacts is None
    assert other.observations[0].contact_issue == "non_reference_state"
    assert other.observations[0].structure_id is None
    msm.set(system, structure_chemical_state_index=[0, None, 0])
    with pytest.raises(ValueError, match="structure 1 has no resolved chemical state"):
        _series(system, [1, 2])


def test_invalid_scope_and_explicit_paths(msm, models):
    empty = _series(models, [])
    assert empty.frames == ()
    with pytest.raises(ValueError, match="no structures"):
        empty.for_group(4)
    with pytest.raises(ValueError, match="either"):
        _series(models, [1], structure_index=0)
    series = _series(models, [0, 1], paths=iter([tuple(range(20))]))
    assert series.for_group(4).regions.observed == 2
    with pytest.raises(ValueError, match="never selected"):
        series.for_group(3)
    with pytest.raises(ValueError, match="its own neighbor"):
        series.for_group(4).for_neighbor(4)
    with pytest.raises(TypeError, match="integer neighbor"):
        series.for_group(4).for_neighbor(True)
