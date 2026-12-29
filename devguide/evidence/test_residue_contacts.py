"""Check a protein region against MolSysMT group contacts on loaded systems."""

import pytest

from devguide.evidence.region_example import (
    load_1tcd,
    load_181l,
    load_capped_model,
    load_partial_181l,
)
from devguide.evidence.series_example import load_example, load_pdb_models
from proteinmt.characterization import get_residue_environment


@pytest.fixture(scope="module")
def msm():
    owner = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    return owner


@pytest.fixture(scope="module")
def protein(msm):
    return load_181l()


def _indices(row, relation=None):
    return tuple(
        n.group_index
        for n in row.neighbors
        if relation is None or n.relation == relation
    )


def test_complete_region_against_molsysmt_and_unchanged_source(msm, protein):
    before = msm.copy(protein)
    result = get_residue_environment(
        protein, selection=[9, 4, 9, 301], contact_threshold="4 angstroms"
    )
    asp, glu, repeated, water = result.rows
    assert asp is repeated and asp.region is glu.region
    assert _indices(asp, "same_region") == (5, 6, 7, 8, 10)
    assert _indices(asp, "outside_region") == (11, 100, 144, 147, 160)
    assert _indices(asp, "non_amino_acid") == (198, 221, 248)
    hundred = next(n for n in asp.neighbors if n.group_index == 100)
    assert hundred.assignment == asp.assignment == "H"
    assert hundred.relation == "outside_region"
    assert _indices(glu, "same_region") == (2, 3, 5, 6, 7, 8)
    assert water.neighbors is None and water.contact_issue == "not_amino_acid"

    # Compare every row, including groups outside the requested overlap, with
    # an independent owner query against the full group axis.
    (profile,) = result.profiles
    assert tuple(r.group_index for r in profile) == asp.region.groups
    (pairs,) = msm.structure.get_contacts(
        protein,
        selection="all",
        selection_2="all",
        structure_indices=[0],
        threshold="0.4 nm",
        pbc=False,
        output_type="sorted pairs",
        output_indices="group",
        use_gpu=False,
    )
    for row in profile:
        assert row.contact_issue is None
        assert _indices(row) == tuple(
            y for x, y in pairs if x == row.group_index and x != y
        )
    assert msm.compare(protein, before)
    assert msm.compare(protein, before, coordinates=True, box=True)


def test_same_helix_different_neighborhood_in_two_models(msm):
    models = load_pdb_models(get_missing_bonds=True)
    results = [
        get_residue_environment(
            models,
            structure_index=i,
            molecule_type="peptide",
            selection=[4],
            contact_threshold="4 angstroms",
        )
        for i in (1, 2)
    ]
    assert [result.frame.structure_id for result in results] == ["2", "3"]
    first, second = [result.rows[0] for result in results]
    assert first.region == second.region
    assert (
        _indices(first, "same_region")
        == _indices(second, "same_region")
        == (2, 3, 5, 6, 7)
    )
    assert _indices(first, "outside_region") == (1, 8, 15)
    assert _indices(second, "outside_region") == (1, 8)

    # Independently query the minimum on just this pair with the owner's
    # distance operation, preserving both endpoint populations and model order.
    a, b = msm.get(models, element="group", selection=[4, 15], atom_index=True)
    _, minima = msm.structure.get_minimum_distances(
        models, selection=a, selection_2=b, structure_indices=[1, 2], pbc=False
    )
    assert msm.pyunitwizard.get_value(minima, to_unit="nm") == pytest.approx(
        [0.37454534, 0.54195349], abs=1e-6
    )


def test_inter_copy_neighbors_preserve_both_endpoint_roles(msm):
    system, _ = load_1tcd()
    view = get_residue_environment(
        system, selection=[321, 8], contact_threshold="0.4 nm"
    )
    second, first = view.rows
    assert _indices(first, "other_molecule") == (321,)
    assert 8 in _indices(second, "other_molecule")
    neighbor = next(n for n in first.neighbors if n.group_index == 321)
    assert neighbor.molecule_index == second.molecule_index != first.molecule_index
    assert neighbor.chain_index == second.chain_index != first.chain_index
    assert (neighbor.group_id, neighbor.group_name) == (
        second.group_id,
        second.group_name,
    )


def test_partial_chain_keeps_contacts_but_withholds_region_membership(msm, protein):
    options = {"selection": [9], "contact_threshold": "0.4 nm"}
    (original,) = get_residue_environment(protein, **options).rows
    (partial,) = get_residue_environment(load_partial_181l(), **options).rows
    assert _indices(partial) == _indices(original)
    assert partial.region_issue == "unassessed_chain" and partial.contact_issue is None
    assert _indices(partial, "unresolved") == (5, 6, 7, 8, 10, 11, 100, 144, 147, 160)
    assert not _indices(partial, "same_region")
    (fragment,) = get_residue_environment(protein, paths=[(8, 9, 10)], **options).rows
    assert _indices(fragment) == _indices(original)
    assert _indices(fragment, "same_region") == (8, 10)
    assert not _indices(fragment, "outside_region")


def test_caps_are_visible_without_becoming_residue_queries(msm):
    view = get_residue_environment(
        load_capped_model(), selection=[0, 1, 162, 163], contact_threshold="0.4 nm"
    )
    n_cap, first, last, c_cap = view.rows
    for row, cap in ((first, n_cap), (last, c_cap)):
        assert cap.neighbors is None and cap.contact_issue == "not_amino_acid"
        assert _indices(row, "non_amino_acid") == (cap.group_index,)
        neighbor = next(n for n in row.neighbors if n.group_index == cap.group_index)
        assert neighbor.group_type == "terminal capping"
        assert neighbor.molecule_index == row.molecule_index


def test_equivalent_physical_cutoffs_and_atom_selection_use_whole_groups(msm, protein):
    puw = msm.pyunitwizard
    reference = get_residue_environment(
        protein, selection=[4], contact_threshold="0.4 nm"
    )
    with puw.context(standard_units=["angstroms", "ns", "radians"]):
        policy = puw.configure.get_standard_units()
        actual = get_residue_environment(
            protein,
            selection="group_index==4 and atom_name=='CA'",
            contact_threshold=puw.quantity(4, "angstroms"),
        )
        assert puw.configure.get_standard_units() == policy
    assert puw.get_value(actual.contact_threshold, to_unit="nm") == pytest.approx(0.4)
    assert puw.get_unit(actual.contact_threshold) == puw.get_unit(puw.quantity(1, "nm"))
    assert actual.rows[0].neighbors == reference.rows[0].neighbors


def test_no_neighbors_is_distinct_from_no_assessment(msm, monkeypatch, protein):
    (empty,) = get_residue_environment(
        protein, selection=[4], contact_threshold="0 nm"
    ).rows
    assert empty.neighbors == () and empty.contact_issue is None

    def unexpected(*args, **kwargs):
        pytest.fail("no contact calculation expected")

    monkeypatch.setattr(msm.structure, "get_contacts", unexpected)
    (off,) = get_residue_environment(protein, selection=[4]).rows
    assert off.neighbors is None and off.contact_issue == "not_requested"
    assert (
        get_residue_environment(
            protein, selection=[], contact_threshold="4 angstroms"
        ).rows
        == ()
    )
    (excluded,) = get_residue_environment(
        protein, selection=[301], contact_threshold="4 angstroms"
    ).rows
    assert excluded.neighbors is None and excluded.contact_issue == "not_amino_acid"

    cage = msm.extract(load_example("Trp-Cage"), structure_indices=[0, 1])
    cage.chemical_states.append_state()
    msm.set(cage, structure_chemical_state_index=[0, 1])
    (other,) = get_residue_environment(
        cage,
        selection=[4],
        structure_index=1,
        molecule_type="peptide",
        contact_threshold="0.4 nm",
    ).rows
    assert other.neighbors is None and other.contact_issue == "non_reference_state"


def test_invalid_cutoffs_are_rejected_even_for_empty_selections(msm, protein):
    from smonitor.integrations import CatalogException

    puw = msm.pyunitwizard
    for threshold in (0.4, "1 ps"):
        with pytest.raises(CatalogException):
            get_residue_environment(protein, selection=[], contact_threshold=threshold)
    for threshold in (
        "-1 nm",
        puw.quantity([1], "nm"),
        puw.quantity(float("inf"), "nm"),
    ):
        with pytest.raises(ValueError, match="contact_threshold"):
            get_residue_environment(protein, selection=[], contact_threshold=threshold)
