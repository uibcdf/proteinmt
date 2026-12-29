"""Check frame identity, conditional denominators and exact region extents."""

import subprocess
import sys
from pathlib import Path

import pytest

from devguide.evidence.region_example import verified_source
from devguide.evidence.series_example import load_example, load_pdb_models
from proteinmt.characterization import RegionSeries, get_structural_regions
from proteinmt.characterization._structural_regions import _interpret


def _report(frame, labels, groups=(2,), paths=((0, 1, 2, 3, 4),)):
    return _interpret(
        structure_index=frame,
        chemical_state_index=0,
        assignments=labels,
        context={
            "molecule_type": ("protein",) * 5,
            "molecule_index": (0,) * 5,
            "chain_index": (0,) * 5,
        },
        requested=groups,
        paths=paths,
    )


def test_class_and_exact_extent_have_separate_denominators():
    first = _report(0, "CEEEC", groups=(2, 2))
    series = RegionSeries(
        (
            first,
            _report(1, "CEEEC", groups=(1, 2)),
            _report(2, "CEEEC", paths=((0, 1, 2), (3, 4))),
            _report(3, ("C", "NA", "E", "E", "C")),
            _report(4, ("C", "E", "NA", "E", "C")),
            _report(5, "CEEEC", groups=(1,)),
            _report(6, "CEHEC"),
            first,
        )
    )
    profile = series.for_group(2)
    assert series.structure_indices == (0, 1, 2, 3, 4, 5, 6, 0)
    assert profile.counts == {"E": 4, "H": 1}
    assert profile.coverage == 5 / 7
    assert profile.fraction("E") == 4 / 5 and profile.fraction("C") == 0
    assert profile.bounded == 3
    strand, helix = profile.extents
    assert strand.groups == (1, 2, 3) and strand.structure_indices == (0, 1)
    assert helix.groups == (2,) and helix.structure_indices == (6,)
    assert profile.observations[2].region.right.reason == "unknown_continuity"
    assert profile.observations[3].region.left.reason == "unassigned"
    assert profile.observations[4].issue == "unassigned"
    assert profile.observations[5].issue == "not_selected"
    assert {item.group_index for item in profile.observations} == {2}
    assert first.for_group(2) == profile.observations[0]
    with pytest.raises(ValueError, match="outside the requested selection"):
        series.frames[5].for_group(2)


def test_no_supported_region_is_distinct_from_an_absent_class():
    profile = RegionSeries((_report(0, "CEHEC", paths=()),)).for_group(2)
    assert profile.counts == {} and profile.coverage == 0
    assert profile.fraction("H") is None
    assert profile.bounded == 0 and not profile.extents
    assert profile.observations[0].issue == "outside_paths"
    with pytest.raises(ValueError, match="H, E or C"):
        profile.fraction("NA")


@pytest.fixture(scope="module")
def msm():
    owner = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    return owner


@pytest.fixture(scope="module")
def cage(msm):
    return load_example("Trp-Cage")


def _series(molsys, frames="all", selection=(4, 1), **options):
    return get_structural_regions(
        molsys,
        selection=selection,
        structure_indices=frames,
        molecule_type="peptide",
        **options,
    )


def test_nmr_models_recover_the_reference_extents(cage, msm):
    before = msm.copy(cage)
    series = _series(cage)
    assert series.structure_indices == tuple(range(38))
    assert series.structure_ids == (None,) * 38
    assert series.chemical_state_indices == (0,)
    profile = series.for_group(4)
    assert profile.observed == profile.bounded == 38
    assert profile.fraction("H") == 1 and profile.fraction("E") == 0
    # Counts from MolSysMT's independently stored GROMACS DSSP control for 1L2Y.
    assert {e.groups: len(e.structure_indices) for e in profile.extents} == {
        tuple(range(1, 8)): 8,
        tuple(range(2, 8)): 17,
        tuple(range(2, 7)): 2,
        tuple(range(2, 9)): 9,
        tuple(range(1, 9)): 2,
    }
    assert series.for_group(1).counts == {"H": 10, "C": 28}
    assert msm.compare(cage, before)
    assert msm.compare(cage, before, coordinates=True, box=True)


def test_loaded_trajectory_agrees_with_individual_frame_calls(msm):
    molsys = load_example("chicken villin HP35")
    series = _series(molsys, selection=[7, 4])
    assert series.structure_indices == tuple(range(20))
    assert series.for_group(4).counts == {"H": 10, "C": 10}
    profile = series.for_group(7)
    assert profile.counts == {"H": 20}
    assert len(profile.extents) == 5
    assert (
        sum(len(e.structure_indices) for e in profile.extents) == profile.bounded == 20
    )
    for frame in (0, 1, 19):
        direct = get_structural_regions(
            molsys, selection=[7, 4], structure_index=frame, molecule_type="peptide"
        )
        assert direct == series.frames[frame]


def test_repeated_groups_and_frames_do_not_reweight_a_profile(cage):
    series = _series(cage, [0, 1, 0], [1, 4, 1])
    assert series.structure_indices == (0, 1, 0)
    assert series.frames[0] is series.frames[2]
    assert [p.group_index for p in series.frames[0].requested_positions] == [1, 4, 1]
    assert series.for_group(1).fraction("H") == 1 / 2
    reversed_series = _series(cage, [1, 0])
    assert series.for_group(1).counts == reversed_series.for_group(1).counts
    assert reversed_series.frames[0].assignments == series.frames[1].assignments
    assert reversed_series.frames[1].assignments == series.frames[0].assignments
    assert len(series.for_group(4).observations) == 2
    assert series.frames[0].backbone is series.frames[1].backbone


def test_distinct_loaded_indices_count_even_when_the_coordinates_are_equal(msm):
    source = msm.systems["T4 lysozyme L99A"]["181l.h5msm"]
    molsys = msm.convert(source, structure_indices=[0, 0])
    series = get_structural_regions(
        molsys, selection=[4, 9], structure_indices=[1, 0, 1]
    )
    profile = series.for_group(4)
    assert profile.requested == profile.observed == profile.bounded == 2
    assert profile.extents[0].structure_indices == (1, 0)
    assert series.frames[1] == get_structural_regions(molsys, selection=[4, 9])


@pytest.mark.parametrize("get_missing_bonds", [False, True])
def test_pdb_ids_survive_repetition_and_missing_path_evidence(msm, get_missing_bonds):
    models = load_pdb_models(get_missing_bonds=get_missing_bonds)
    series = _series(models, [2, 0, 2])
    assert series.structure_indices == (2, 0, 2)
    assert series.structure_ids == ("3", "1", "3")
    assert series.frames[0] is series.frames[2]
    profile = series.for_group(4)
    assert [(o.structure_index, o.structure_id) for o in profile.observations] == [
        (2, "3"),
        (0, "1"),
    ]
    if get_missing_bonds:
        assert [(e.structure_indices, e.structure_ids) for e in profile.extents] == [
            ((2,), ("3",)),
            ((0,), ("1",)),
        ]
    else:
        # Without completing bonds this PDB has no assigned molecule type.
        assert set(msm.get(models, element="group", molecule_type=True)) == {None}
        assert all(o.issue == "outside_paths" for o in profile.observations)
        assert not profile.extents


@pytest.mark.parametrize(
    "filename, digest",
    [
        (
            "187l.trr",
            "d27128c4e5155e81677d8e939cfb6645ab77982c2867a0824deeec0f91a72948",
        ),
        (
            "187l.xtc",
            "f435fc8debc8f579989bf49802d90a8635ad1da3097dfd14dbabc52253c907b0",
        ),
    ],
)
def test_187l_trajectory_ids_without_backbone_evidence(msm, filename, digest):
    topology = verified_source(
        "187L GROMACS",
        "187l.tpr",
        "82383a9080433a7f98d22597401e36a4466135ae9326fa8416d507f5affa6004",
    )
    trajectory = verified_source("187L GROMACS", filename, digest)
    molsys = msm.convert([topology, trajectory])
    # This input supplies no chain order. Test only the structure axis.
    series = get_structural_regions(
        molsys, selection=[0], structure_indices=[2, 0, 2], paths=()
    )
    assert series.structure_indices == (2, 0, 2)
    assert series.structure_ids == ("20", "0", "20")
    assert [frame.chemical_state_index for frame in series.frames] == [0, 0, 0]
    profile = series.for_group(0)
    assert profile.requested == 2 and profile.observed == 0
    assert [item.structure_id for item in profile.observations] == ["20", "0"]
    assert all(item.issue == "outside_paths" for item in profile.observations)
    assert msm.get(molsys, structure_id=True) == ["0", "10", "20"]


def test_nonunique_and_missing_labels_do_not_change_counts(cage, msm):
    molsys = msm.extract(cage, structure_indices=[0, 0, 0])
    msm.set(molsys, structure_id=["007", None, "007"])
    series = _series(molsys, [2, 0, 2, 1])
    assert series.structure_ids == ("007", "007", "007", None)
    profile = series.for_group(4)
    assert profile.counts == {"H": 3}
    (extent,) = profile.extents
    assert extent.structure_indices == (2, 0, 1)
    assert extent.structure_ids == ("007", "007", None)
    assert msm.get(molsys, structure_id=True) == ["007", None, "007"]


def test_moving_selection_is_resolved_on_each_frame(cage):
    selection = "group_index != 0 within 0.4 nm of group_index == 0"
    series = _series(cage, [1, 0, 2], selection)
    profile = series.for_group(4)
    assert [item.issue for item in profile.observations] == [
        "not_selected",
        None,
        "not_selected",
    ]
    assert profile.coverage == 1 / 3 and profile.fraction("H") == 1
    assert profile.extents[0].structure_indices == (0,)


def test_mixed_states_require_a_choice_and_keep_missing_connectivity_separate(
    cage, msm
):
    molsys = msm.extract(cage, structure_indices=[0, 1, 2])
    # A synthetic second state without stored backbone bonds.
    molsys.chemical_states.append_state()
    msm.set(
        molsys, structure_chemical_state_index=[0, 1, 0], structure_id=["A", "B", "C"]
    )
    series = _series(molsys, [2, 1, 2, 0])
    assert series.structure_indices == (2, 1, 2, 0)
    assert series.structure_ids == ("C", "B", "C", "A")
    assert series.chemical_state_indices == (0, 1)
    assert [frame.backbone.chemical_state_index for frame in series.frames] == [
        0,
        1,
        0,
        0,
    ]
    with pytest.raises(ValueError, match="select one"):
        series.for_group(4)
    assert series.for_group(4, chemical_state_index=0).counts == {"H": 2}
    missing = series.for_group(4, chemical_state_index=1)
    assert missing.observations[0].structure_id == "B"
    assert missing.observations[0].issue == "unassessed_chain"
    assert missing.fraction("H") is None
    assert msm.get(molsys, structure_chemical_state_index=True) == [0, 1, 0]


def test_an_unresolved_state_is_never_assigned_to_the_other_frames(cage, msm):
    molsys = msm.extract(cage, structure_indices=[0, 1])
    molsys.chemical_states.append_state()
    msm.set(molsys, structure_chemical_state_index=[0, None])
    with pytest.raises(ValueError, match="structure 1 has no resolved chemical state"):
        _series(molsys, [1, 0])
    assert _series(molsys, [0]).for_group(4).counts == {"H": 1}


def test_empty_scope_explicit_paths_and_input_checks(cage):
    empty = _series(cage, [])
    assert empty.frames == ()
    assert empty.structure_ids == ()
    with pytest.raises(ValueError, match="no structures"):
        empty.for_group(4)
    single = _series(cage, [0])
    assert len(single.frames) == 1
    assert (
        get_structural_regions(cage, selection=[4]).requested_positions[0].issue
        == "outside_paths"
    )
    paths = iter([tuple(range(20))])
    manual = _series(cage, [0, 1], paths=paths)
    assert manual.for_group(4).observed == 2
    with pytest.raises(ValueError, match="either"):
        _series(cage, [0], structure_index=0)
    with pytest.raises(ValueError, match="molecule_type"):
        get_structural_regions(cage, molecule_type="water")
    with pytest.raises(ValueError, match="never selected"):
        single.for_group(10)
    with pytest.raises(ValueError, match="outside the series"):
        single.for_group(4, chemical_state_index=9)
    with pytest.raises(TypeError, match="group index"):
        single.for_group(True)


def test_series_example_under_offline_guards(msm):
    script = """
import runpy
import sys
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
runpy.run_module("devguide.evidence.series_example", run_name="__main__")
"""
    output = subprocess.check_output(
        [sys.executable, "-B", "-c", script],
        cwd=Path(__file__).resolve().parents[2],
        text=True,
        timeout=80,
    )
    assert "Group 4  supported 38/38" in output
    assert "H  groups (2, 3, 4, 5, 6, 7)  17/38" in output
    assert "Group 7  supported 20/20" in output
    assert "Neighbor 15  2/38  structure indices (1, 19)" in output
    assert "Neighbor 30  1/20  structure indices (0,)" in output
    assert "SASA mean 1.21084 nm²  standard deviation 0.13711 nm²" in output
    assert "1L2Y PDB indices (2, 0, 2) IDs ('3', '1', '3')" in output
