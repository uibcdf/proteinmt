"""Controls for the residue view of MolSysMT's stored evidence and SASA."""

import subprocess
import sys
from dataclasses import replace
from pathlib import Path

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


def _nm2(area):
    from molsysmt import pyunitwizard as puw

    return puw.get_value(area, to_unit="nm**2")


def test_selected_rows_retain_original_context_and_a_true_zero(msm, protein):
    before = msm.copy(protein)
    view = get_residue_environment(protein, selection=[9, 4, 9, 301])
    assert view.context.n_atoms == 1441 and view.context.n_waters == 136
    assert view.context.n_explicit_hydrogens == 0
    assert view.context.has_box and not view.context.pbc
    assert view.context.engine == "MDTraj"
    assert [r.group_index for r in view.rows] == [9, 4, 9, 301]
    asp, glu, again, water = view.rows
    assert asp is again and asp.region is glu.region
    assert view.for_group(9) is asp
    assert view.for_group(301) is water
    assert view.frame.for_group(9).region is asp.region
    with pytest.raises(TypeError, match="integer group"):
        view.for_group(4.0)
    with pytest.raises(ValueError, match="outside the requested selection"):
        view.for_group(2)  # Present only in the full helix.
    assert (glu.group_name, glu.group_id, glu.assignment) == ("GLU", "5", "H")
    assert glu.chain_index == glu.molecule_index == 0
    assert glu.heavy_atom_status == "assessed" and glu.missing_heavy_atoms == ()
    assert glu.region.overlap == (4, 9)
    (helix,) = view.profiles
    assert tuple(r.group_index for r in helix) == tuple(range(2, 11))
    region = view.region_for_group(9)
    assert region.anchor is asp and region.region is glu.region
    assert region.rows is helix and region.context is view.context
    assert region.issue is None and region.contact_threshold is None
    assert region.structure_index == view.frame.structure_index
    assert region.chemical_state_index == view.frame.chemical_state_index
    assert view.region_for_group(4).rows is helix
    with pytest.raises(ValueError, match="region group axis"):
        replace(view, profiles=(helix[::-1],)).region_for_group(4)
    with pytest.raises(ValueError, match="outside the requested selection"):
        view.region_for_group(2)
    with pytest.raises(TypeError, match="integer group index"):
        view.region_for_group(4.0)
    outside = view.region_for_group(301)
    assert outside.anchor is water and outside.issue == "outside_paths"
    assert outside.region is None and outside.rows == ()
    assert helix[2] is glu and helix[7] is asp
    assert all(r.region is glu.region and r.region_issue is None for r in helix)
    assert _nm2(asp.sasa) == 0 and asp.sasa_issue is None
    assert water.sasa is None and water.sasa_issue == "not_amino_acid"
    assert water.region_issue == "outside_paths" and water.group_type == "water"
    assert water.missing_heavy_atoms is None

    # Direct owner baseline includes every group as both output and occluder.
    full = msm.physchem.get_sasa(
        protein,
        element="group",
        structure_indices=[0],
        engine="MDTraj",
        probe_radius="1.4 angstroms",
        n_sphere_points=240,
        pbc=False,
    )
    assert [_nm2(r.sasa) for r in helix] == pytest.approx(_nm2(full)[0, 2:11])
    assert _nm2(glu.sasa) == pytest.approx(0.34993, abs=1e-5)
    assert msm.compare(protein, before)
    assert msm.compare(protein, before, coordinates=True, box=True)


def test_selection_preserves_occluders_while_extraction_changes_them(msm, protein):
    single = get_residue_environment(protein, selection="group_index==4")
    whole = get_residue_environment(protein)
    assert len(whole.rows) == 162 and len(whole.profiles) == 29
    assert single.context == whole.context
    assert _nm2(single.rows[0].sasa) == pytest.approx(_nm2(whole.rows[4].sasa))

    isolated = msm.extract(protein, selection="molecule_type=='protein'")
    other = get_residue_environment(isolated, selection=[4])
    assert other.context.n_waters == 0
    assert other.rows[0].region.groups == single.rows[0].region.groups
    assert _nm2(other.rows[0].sasa) == pytest.approx(0.94317, abs=1e-5)


def test_incomplete_connectivity_leaves_the_area_and_assignment(msm):
    view = get_residue_environment(load_partial_181l(), selection=[4])
    (row,) = view.rows
    assert row.region_issue == "unassessed_chain" and row.region is None
    region = view.region_for_group(4)
    assert region.issue == "unassessed_chain" and region.rows == ()
    assert region.anchor is row and region.anchor.sasa is not None
    assert view.profiles == () and row.assignment == "H"
    assert "incomplete_stored_connectivity" in row.coverage_reasons
    assert row.heavy_atom_status == "assessed" and row.missing_heavy_atoms == ()
    assert _nm2(row.sasa) == pytest.approx(0.34993, abs=1e-5)


@pytest.mark.parametrize("atom, label", [("CB", "H"), ("O", "NA")])
def test_missing_atom_keeps_only_the_support_in_the_supplied_system(
    msm, protein, atom, label
):
    partial = msm.remove(protein, selection=f"group_index==4 and atom_name=='{atom}'")
    view = get_residue_environment(
        partial, selection=[4, 9, 5], contact_threshold="4 angstroms"
    )
    row, other, adjacent = view.rows
    assert row.heavy_atom_status == "incomplete" and row.missing_heavy_atoms == (atom,)
    assert "missing_heavy_atoms" in row.coverage_reasons
    assert row.sasa is not None and row.assignment == label
    assert view.context.n_atoms == 1440
    assert view.context.groups_with_missing_heavy_atoms == (4,)
    neighbor = next(n for n in adjacent.neighbors if n.group_index == 4)
    assert neighbor.missing_heavy_atoms == row.missing_heavy_atoms
    assert neighbor.heavy_atom_status == row.heavy_atom_status
    if label == "NA":
        assert neighbor.relation == "unresolved"
        assert row.region is None and row.region_issue == "unassigned"
        assert other.region.left.reason == "unassigned"
        assert other.region.groups == tuple(range(5, 11))
    else:
        assert neighbor.relation == "same_region"
        assert row.region is other.region and row.region.bounded


def test_missing_heavy_atom_is_visible_even_beyond_the_region(msm, protein):
    partial = msm.remove(protein, selection="group_index==4 and atom_name=='CB'")
    view = get_residue_environment(partial, selection=[161])
    (row,) = view.rows
    assert 4 not in row.region.groups and row.heavy_atom_status == "assessed"
    assert view.context.groups_with_missing_heavy_atoms == (4,)


def test_same_segment_on_two_loaded_models_has_different_areas(msm):
    models = load_pdb_models(get_missing_bonds=True)
    views = [
        get_residue_environment(
            models, structure_index=i, selection=[4], molecule_type="peptide"
        )
        for i in (1, 2)
    ]
    assert [(v.frame.structure_index, v.frame.structure_id) for v in views] == [
        (1, "2"),
        (2, "3"),
    ]
    assert all(v.context.n_explicit_hydrogens == 150 for v in views)
    a, b = (v.rows[0] for v in views)
    assert a.region == b.region and a.region.groups == tuple(range(2, 8))
    assert a.group_name == b.group_name == "GLN" and a.assignment == b.assignment == "H"
    assert [_nm2(a.sasa), _nm2(b.sasa)] == pytest.approx([1.45358, 0.90564], abs=1e-5)


def test_two_copies_have_separate_profiles_in_path_order(msm):
    system, _ = load_1tcd()
    view = get_residue_environment(system, selection=[254, 5, 254])
    second, first, repeated = view.rows
    assert (
        second is repeated and second.molecule_index == 1 and first.molecule_index == 0
    )
    assert first.chain_index != second.chain_index
    assert [tuple(r.group_index for r in profile) for profile in view.profiles] == [
        tuple(range(4, 9)),
        tuple(range(253, 258)),
    ]
    assert (
        first.region is view.frame.regions[0] and second.region is view.frame.regions[1]
    )


def test_caps_and_empty_selections_request_no_surface(msm, monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail("no eligible group for SASA")

    monkeypatch.setattr(msm.physchem, "get_sasa", unexpected)
    capped = load_capped_model()
    view = get_residue_environment(capped, selection=[0, 163])
    assert [row.group_name for row in view.rows] == ["ACE", "NME"]
    assert all(
        r.molecule_type == "protein" and r.sasa_issue == "not_amino_acid"
        for r in view.rows
    )
    empty = get_residue_environment(capped, selection="group_index==9999")
    assert empty.rows == empty.profiles == ()


def test_no_reference_surface_on_a_different_or_unresolved_state(msm):
    cage = msm.extract(load_example("Trp-Cage"), structure_indices=[0, 1, 2])
    cage.chemical_states.append_state()
    msm.set(cage, structure_chemical_state_index=[0, 1, None])
    wrong_type = get_residue_environment(cage, selection=[4])
    assert wrong_type.rows[0].sasa_issue == "outside_molecule_type"
    kwargs = {"selection": [4], "molecule_type": "peptide"}
    view = get_residue_environment(cage, structure_index=1, **kwargs)
    (row,) = view.rows
    assert view.frame.chemical_state_index == 1
    assert view.context.reference_chemical_state_index == 0
    assert row.sasa is None and row.sasa_issue == "non_reference_state"
    assert row.region_issue == "unassessed_chain"
    with pytest.raises(ValueError, match="structure 2 has no resolved chemical state"):
        get_residue_environment(cage, structure_index=2, **kwargs)


def test_non_default_units_preserve_physical_area_and_policy(msm, protein):
    puw = msm.pyunitwizard
    with puw.context(standard_units=["angstroms", "ns", "radians"]):
        policy = puw.configure.get_standard_units()
        (row,) = get_residue_environment(protein, selection=[4]).rows
        assert puw.get_unit(row.sasa) == puw.get_unit(puw.quantity(1, "angstroms**2"))
        assert puw.get_value(row.sasa, to_unit="angstroms**2") == pytest.approx(
            34.99263
        )
        assert puw.configure.get_standard_units() == policy
    assert _nm2(row.sasa) == pytest.approx(0.3499263)


def test_bad_coordinates_only_block_the_requested_structure(msm):
    cage = msm.extract(load_example("Trp-Cage"), structure_indices=[0, 1])
    puw = msm.pyunitwizard
    xyz = puw.get_value(
        msm.get(cage, element="atom", coordinates=True), to_unit="nm"
    ).copy()
    xyz[0, 0, 1] = float("inf")
    msm.set(cage, element="atom", coordinates=puw.quantity(xyz, "nm"))
    kwargs = {"selection": [4], "molecule_type": "peptide"}
    (row,) = get_residue_environment(cage, structure_index=1, **kwargs).rows
    assert _nm2(row.sasa) == pytest.approx(1.45358, abs=1e-5)
    with pytest.raises(ValueError, match="finite coordinates"):
        get_residue_environment(cage, structure_index=0, **kwargs)


@pytest.mark.parametrize("atom", [42, 1440])
def test_nonfinite_occluder_inside_or_outside_selection_stops_before_geometry(
    msm, monkeypatch, protein, atom
):
    def unexpected(*args, **kwargs):
        pytest.fail("unusable coordinate context")

    partial = msm.copy(protein)
    puw = msm.pyunitwizard
    xyz = puw.get_value(
        msm.get(partial, element="atom", coordinates=True), to_unit="nm"
    ).copy()
    xyz[0, atom, :] = float("nan")
    msm.set(partial, element="atom", coordinates=puw.quantity(xyz, "nm"))
    monkeypatch.setattr(msm.structure, "get_secondary_structure", unexpected)
    monkeypatch.setattr(msm.structure, "get_contacts", unexpected)
    monkeypatch.setattr(msm.physchem, "get_sasa", unexpected)
    with pytest.raises(ValueError, match="finite coordinates"):
        get_residue_environment(
            partial, selection=[4, 9], contact_threshold="4 angstroms"
        )


def test_invalid_areas_cannot_be_read_as_evidence(msm, monkeypatch, protein):
    import numpy as np

    quantity = msm.pyunitwizard.quantity
    for result in (
        np.zeros((1, 9)),
        quantity(np.ones((1, 9)), "nm"),
        quantity(np.ones((9, 1)), "nm**2"),
        quantity(np.full((1, 9), np.nan), "nm**2"),
        quantity(-np.ones((1, 9)), "nm**2"),
    ):
        monkeypatch.setattr(
            msm.physchem, "get_sasa", lambda *a, value=result, **kw: value
        )
        with pytest.raises(ValueError, match="area quantity|nonnegative SASA"):
            get_residue_environment(protein, selection=[4])


def test_environment_example_runs_locally(msm):
    pytest.importorskip("Bio")
    script = """
import runpy
import sys
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
runpy.run_module("devguide.evidence.environment_example", run_name="__main__")
"""
    output = subprocess.check_output(
        [sys.executable, "-B", "-c", script],
        cwd=Path(__file__).resolve().parents[2],
        text=True,
        timeout=60,
    )
    assert "Requested groups [9, 4, 9, 301]" in output
    assert "outside_region [11, 100, 144, 147, 160]" in output
    assert "unresolved [0, 1, 2, 3, 5, 6, 7, 8]" in output
    assert "Water 301 not_amino_acid" in output
    assert "181L PDB group 4 H 0.3499 nm² unassessed_chain" in output
    assert "1L2Y model 2 group 4 H (2, 3, 4, 5, 6, 7) 1.4536 nm²" in output
    assert "1L2Y model 3 group 4 H (2, 3, 4, 5, 6, 7) 0.9056 nm²" in output
    assert (
        "outside_region [1, 8, 15]"
        in output.split("1L2Y model 2")[1].split("1L2Y model 3")[0]
    )
    assert "outside_region [1, 8]" in output.split("1L2Y model 3")[1]
    assert "Change in accessible area -0.5479 nm²" in output
    assert "lost contact with group 15 (0.3745 to 0.5420 nm)" in output
