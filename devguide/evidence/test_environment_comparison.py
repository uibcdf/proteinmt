"""Control mapped neighborhoods, independent distance queries and missing data."""

import pytest

from devguide.evidence.region_example import (
    load_1tcd,
    load_181l,
    load_capped_model,
    load_partial_181l,
)
from devguide.evidence.series_example import load_pdb_models
from proteinmt.characterization import compare_residue_environments


@pytest.fixture(scope="module")
def msm():
    owner = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    return owner


@pytest.fixture(scope="module")
def models(msm):
    return load_pdb_models(get_missing_bonds=True)


@pytest.fixture(scope="module")
def protein(msm):
    return load_181l()


def _compare(molsys, reference, selection, **kwargs):
    return compare_residue_environments(
        molsys,
        reference,
        selection=selection,
        contact_threshold="4 angstroms",
        **kwargs,
    )


def _contact(row, index):
    (contact,) = (c for c in row.contacts if c.query_group_index == index)
    return contact


def test_models_keep_helix_but_lose_one_contact(msm, models, monkeypatch):
    original = msm.copy(models)
    minimum = msm.structure.get_minimum_distances
    calls = []

    def observe(*args, **kwargs):
        calls.append(kwargs["structure_indices"])
        return minimum(*args, **kwargs)

    monkeypatch.setattr(msm.structure, "get_minimum_distances", observe)
    result = _compare(
        models,
        models,
        [4, 15, 4],
        structure_index=2,
        reference_structure_index=1,
        molecule_type="peptide",
        with_distances=True,
    )
    assert result.regions.query.structure_id == "3"
    assert result.regions.reference.structure_id == "2"
    assert result.regions.for_group(4).status == "same"
    row, partner, duplicate = result.rows
    assert row is duplicate and row.issue is None
    assert result.for_group(4) is duplicate and result.for_group(15) is partner
    with pytest.raises(TypeError, match="integer group"):
        result.for_group(4.0)
    assert row.query.group_id == row.reference.group_id == "5"
    assert row.counts == {"retained": 7, "lost": 1}
    assert partner.counts == {"retained": 6, "lost": 1}
    if hasattr(msm.structure, "get_group_contacts"):
        assert calls == [[2]]
        hit = next(n for n in row.reference.neighbors if n.group_index == 15)
        assert hit.minimum_atom_pair == (78, 248)
        assert hit.atom_contact_count == 1
        assert _contact(row, 15).reference_distance == hit.minimum_distance
    else:
        assert calls == [[2, 1]] * 14
    puw = msm.pyunitwizard
    assert puw.get_value(row.delta_sasa, to_unit="nm**2") == pytest.approx(
        -0.547944, abs=1e-5
    )
    lost = _contact(row, 15)
    assert lost.status == "lost" and lost.reference_group_index == 15
    assert _contact(partner, 4).query_distance == lost.query_distance
    # Independent selections by group index, including the non-contacting side.
    _, values = minimum(
        models,
        selection="group_index==4",
        selection_2="group_index==15",
        structure_indices=[1, 2],
        pbc=False,
    )
    assert puw.get_value(lost.reference_distance, to_unit="nm") == pytest.approx(
        puw.get_value(values[0], to_unit="nm"), abs=1e-7
    )
    assert lost.query_distance == values[1]
    assert values[0] < result.contact_threshold < values[1]
    assert msm.compare(models, original)
    assert msm.compare(models, original, coordinates=True, box=True)


@pytest.mark.parametrize(
    "field,reason",
    [
        ("threshold_nm", "contact context"),
        ("minimum_distances", "one minimum distance"),
        ("minimum_atom_pairs", "minimum atom pair"),
    ],
)
def test_grouped_distances_require_the_original_context(
    msm, models, monkeypatch, field, reason
):
    provider = getattr(msm.structure, "get_group_contacts", None)
    if provider is None:
        pytest.skip("MolSysMT revision without grouped contact details")

    def altered(*args, **kwargs):
        report = provider(*args, **kwargs)
        (row,) = report["structures"]
        if field == "threshold_nm":
            report[field] += 1
        elif field == "minimum_distances":
            row[field] = msm.pyunitwizard.get_value(row[field])
        else:
            row[field] = row[field][:, ::-1]
        return report

    monkeypatch.setattr(msm.structure, "get_group_contacts", altered)
    with pytest.raises(ValueError, match=reason):
        _compare(models, models, [4], molecule_type="peptide", with_distances=True)


def test_reverse_comparison_keeps_physical_units_and_whole_residues(msm, models):
    puw = msm.pyunitwizard
    with puw.context(standard_units=["angstroms", "ns", "radians"]):
        policy = puw.configure.get_standard_units()
        result = compare_residue_environments(
            models,
            models,
            selection="group_index==4 and atom_name=='CA'",
            structure_index=1,
            reference_structure_index=2,
            molecule_type="peptide",
            contact_threshold=puw.quantity(0.4, "nm"),
            with_distances=True,
        )
        assert puw.configure.get_standard_units() == policy
    (row,) = result.rows
    assert row.counts == {"retained": 7, "gained": 1}
    assert puw.get_value(row.delta_sasa, to_unit="angstroms**2") == pytest.approx(
        54.7944, abs=0.001
    )
    gained = _contact(row, 15)
    assert gained.status == "gained"
    assert puw.get_value(gained.query_distance, to_unit="angstroms") == pytest.approx(
        3.74545, abs=1e-5
    )
    assert puw.get_value(
        gained.reference_distance, to_unit="angstroms"
    ) == pytest.approx(5.41953, abs=1e-5)


def test_two_copies_use_distinct_original_axes_and_exclude_unpaired_neighbors(msm):
    system, _ = load_1tcd()
    result = _compare(
        system,
        system,
        [0, 8, 248],
        chain_index=0,
        reference_chain_index=1,
        with_distances=True,
    )
    first, row, other_chain = result.rows
    assert first.reference.group_index == 249
    unpaired = _contact(first, None)
    assert unpaired.reference_group_index == 248
    assert unpaired.status == "unresolved" and unpaired.issue == "unpaired_reference"
    assert unpaired.query_distance is unpaired.reference_distance is None
    assert other_chain.issue == "outside_query_chain" and other_chain.contacts is None
    assert (row.query.group_index, row.reference.group_index) == (8, 257)
    assert row.counts == {"retained": 9, "gained": 1}
    gained = _contact(row, 229)
    assert gained.reference_group_index == 478 and gained.status == "gained"
    assert gained.query_distance < result.contact_threshold < gained.reference_distance
    assert 321 in {n.group_index for n in row.query.neighbors}
    assert 321 not in {n.query_group_index for n in row.contacts}
    reverse = _compare(
        system, system, [248, 249, 257], chain_index=1, reference_chain_index=0
    )
    gap, neighbor, opposite = reverse.rows
    assert gap.issue == "gap" and gap.reference is gap.contacts is None
    assert _contact(neighbor, 248).issue == "gap"
    assert _contact(opposite, 478).status == "lost"
    assert opposite.delta_sasa == -row.delta_sasa


def test_cutoff_changes_the_contact_classification(msm, models):
    options = {
        "selection": [4],
        "structure_index": 2,
        "reference_structure_index": 1,
        "molecule_type": "peptide",
        "with_distances": True,
    }
    narrow, wide = [
        compare_residue_environments(
            models, models, contact_threshold=cutoff, **options
        ).rows[0]
        for cutoff in ("0.3 nm", "0.6 nm")
    ]
    assert 15 not in {c.query_group_index for c in narrow.contacts}
    contact = _contact(wide, 15)
    assert contact.status == "retained"
    assert msm.pyunitwizard.get_value(
        contact.query_distance, to_unit="nm"
    ) == pytest.approx(0.54195349)
    assert msm.pyunitwizard.get_value(
        contact.reference_distance, to_unit="nm"
    ) == pytest.approx(0.37454534)
    assert narrow.delta_sasa == wide.delta_sasa


def test_water_neighbors_stay_outside_the_residue_contrast(msm, protein, monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("distance measurement was not requested")

    monkeypatch.setattr(msm.structure, "get_minimum_distances", unexpected)
    isolated = msm.extract(protein, selection="molecule_type=='protein'")
    result = _compare(isolated, protein, [4])
    (row,) = result.rows
    assert result.query_context.n_waters == 0
    assert result.reference_context.n_waters == 136
    assert (len(row.query.neighbors), len(row.reference.neighbors)) == (8, 14)
    assert row.counts == {"retained": 8}
    assert all(c.query_distance is c.reference_distance is None for c in row.contacts)
    assert msm.pyunitwizard.get_value(row.delta_sasa, to_unit="nm**2") == pytest.approx(
        0.593246, abs=1e-5
    )


def test_same_regions_with_different_atom_inventories_keep_raw_observations(
    msm, protein
):
    result = _compare(protein, load_capped_model(), [4, 301])
    assert result.regions.for_group(4).status == "same"
    assert result.query_context.n_explicit_hydrogens == 0
    assert result.reference_context.n_explicit_hydrogens > 0
    row, water = result.rows
    assert row.reference.group_index == 5
    assert result.for_group(4) is row and result.for_group(301) is water
    with pytest.raises(ValueError, match="outside the requested query selection"):
        result.for_group(5)  # Reference index, absent from the query selection.
    assert row.query.neighbors and row.reference.neighbors
    assert row.query.sasa is not None and row.reference.sasa is not None
    assert row.issue == "atom_inventory_mismatch"
    assert row.contacts is row.delta_sasa is row.counts is None
    assert water.query.contact_issue == "not_amino_acid" and water.contacts is None


def test_partial_residue_withholds_its_comparison_and_only_its_contact_elsewhere(
    msm, protein
):
    partial = msm.remove(protein, selection="group_index==4 and atom_name=='CB'")
    result = _compare(partial, protein, [4, 5])
    row, adjacent = result.rows
    assert result.query_context.groups_with_missing_heavy_atoms == (4,)
    assert row.issue == "incomplete_query_heavy_atoms"
    assert row.delta_sasa is row.contacts is None
    assert adjacent.counts == {"retained": 11, "unresolved": 1}
    assert _contact(adjacent, 4).issue == row.issue
    assert msm.pyunitwizard.get_value(adjacent.delta_sasa, to_unit="nm**2") == 0


def test_equal_size_cannot_hide_an_atom_correspondence_failure(
    msm, models, monkeypatch
):
    correspondence = msm.topology.get_atom_name_correspondence
    (atoms,) = msm.get(models, element="group", selection=[15], atom_index=True)

    def conflicting_inventory(*args, **options):
        if tuple(options["selection"]) == tuple(atoms):
            raise msm.StructuralInconsistencyError("conflicting element")
        return correspondence(*args, **options)

    monkeypatch.setattr(
        msm.topology, "get_atom_name_correspondence", conflicting_inventory
    )
    result = _compare(
        models,
        models,
        [4],
        molecule_type="peptide",
        structure_index=2,
        reference_structure_index=1,
    )
    (row,) = result.rows
    assert row.counts == {"retained": 7, "unresolved": 1}
    assert _contact(row, 15).issue == "atom_inventory_mismatch"


def test_no_alignment_preserves_query_evidence_and_no_contact_verdict(msm, protein):
    for result, expected in (
        (_compare(protein, load_partial_181l(), [4]), "unassessed_reference_chain"),
        (
            _compare(protein, protein, [4], max_alignment_cells=10),
            "alignment_cell_budget",
        ),
    ):
        (row,) = result.rows
        assert row.issue == expected
        assert row.query.neighbors and row.query.sasa is not None
        assert row.reference is row.contacts is row.delta_sasa is None


def test_no_contacts_differs_from_no_assessment_and_empty_output(msm, models):
    result = compare_residue_environments(
        models,
        models,
        selection=[4],
        molecule_type="peptide",
        contact_threshold="0 nm",
        reference_structure_index=None,
    )
    assert result.regions.reference.structure_index == 0
    (row,) = result.rows
    assert row.issue is None and row.contacts == () and row.counts == {}
    assert msm.pyunitwizard.get_value(row.delta_sasa, to_unit="nm**2") == 0
    assert _compare(models, models, [], molecule_type="peptide").rows == ()
    with pytest.raises(ValueError, match="contact threshold"):
        compare_residue_environments(
            models, models, selection=[], contact_threshold=None
        )
    with pytest.raises(TypeError, match="with_distances"):
        _compare(models, models, [], with_distances=1)
    with pytest.raises(TypeError, match="integer structure index"):
        _compare(models, models, [], reference_structure_index=False)


def test_reference_coordinates_checked_before_geometry_on_either_side(
    msm, protein, monkeypatch
):
    partial = msm.copy(protein)
    puw = msm.pyunitwizard
    xyz = puw.get_value(
        msm.get(partial, element="atom", coordinates=True), to_unit="nm"
    ).copy()
    xyz[0, 1440] = float("nan")
    msm.set(partial, element="atom", coordinates=puw.quantity(xyz, "nm"))

    def unexpected(*args, **options):
        pytest.fail("a water in the reference has unusable coordinates")

    monkeypatch.setattr(msm.structure, "get_contacts", unexpected)
    monkeypatch.setattr(msm.physchem, "get_sasa", unexpected)
    monkeypatch.setattr(msm.structure, "get_secondary_structure", unexpected)
    monkeypatch.setattr(
        msm.structure, "get_secondary_structure_segments", unexpected, raising=False
    )
    with pytest.raises(ValueError, match="finite coordinates"):
        _compare(protein, partial, [4])
