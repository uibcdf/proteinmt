"""Controls for supported extent, selection and copy agreement."""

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
from proteinmt.characterization import (
    BackboneEvidence,
    Boundary,
    PositionEvidence,
    ProteinPath,
    RequestedPosition,
    compare_assignments,
    get_structural_regions,
)
from proteinmt.characterization._structural_regions import (
    _backbone,
    _interpret,
    _regions,
)


def _review(labels, *, paths=None, requested=None, **axes):
    groups = tuple(range(len(labels)))
    context = {
        "molecule_index": (0,) * len(groups),
        "chain_index": (0,) * len(groups),
        "molecule_type": ("protein",) * len(groups),
        **axes,
    }
    return _interpret(
        structure_index=0,
        chemical_state_index=0,
        assignments=labels,
        context=context,
        paths=(groups,) if paths is None else paths,
        requested=groups if requested is None else requested,
    )


def test_hiding_a_group_and_losing_an_assignment_are_distinct():
    labels = ["C", "E", "E", "E", "C"]
    shown = _review(labels, requested=[3, 1, 3])
    (region,) = shown.regions
    assert region.groups == (1, 2, 3) and region.overlap == (1, 3)
    assert region.left == Boundary("class_change", 0, "C")
    assert region.right == Boundary("class_change", 4, "C")
    assert [p.group_index for p in shown.requested_positions] == [3, 1, 3]
    assert [p.region_index for p in shown.requested_positions] == [0, 0, 0]
    site = shown.for_group(3)
    assert site.region is region and site.group_index == 3 and site.bounded
    for invalid in (True, 1.0):
        with pytest.raises(TypeError, match="integer group"):
            shown.for_group(invalid)
    for absent in (2, -1, 22):
        with pytest.raises(ValueError, match="outside the requested selection"):
            shown.for_group(absent)

    labels[2] = "NA"
    missing = _review(labels, requested=[3, 2, 1])
    first, last = missing.regions
    assert first.groups == (1,) and last.groups == (3,)
    assert first.right == last.left == Boundary("unassigned", 2, "NA")
    assert missing.for_group(2).region is None
    assert missing.for_group(2).issue == "unassigned"
    assert missing.requested_positions == (
        RequestedPosition(3, 1, None),
        RequestedPosition(2, None, "unassigned"),
        RequestedPosition(1, 0, None),
    )
    assert shown.assignments[2] == "E"


def test_path_order_controls_extent_and_unknown_links_stay_open():
    result = _review("HHHHH", paths=((3, 0), (1, 4)), requested=[0, 1, 2])
    first, last = result.regions
    assert first.groups == (3, 0) and last.groups == (1, 4)
    assert first.right == last.left == Boundary("unknown_continuity")
    assert result.requested_positions[-1] == RequestedPosition(2, None, "outside_paths")
    assert not _review("CC", requested=[]).regions
    assert not _review(["NA", "NA"]).regions


@pytest.mark.parametrize(
    "labels, expected, reason",
    [
        (("E", "C", "C", "E"), (3, 0), "class_change"),
        (("E", "NA", "NA", "E"), (3, 0), "unassigned"),
        (("E", "E", "E", "E"), (0, 1, 2, 3), "closed_cycle"),
    ],
)
def test_a_supplied_cycle_has_no_terminal_seam(labels, expected, reason):
    axis = ProteinPath((0, 1, 2, 3), cyclic=True)
    context = {"molecule_index": (0,) * 4, "chain_index": (0,) * 4}
    (region,) = _regions(axis, labels, context, {0, 3})
    assert region.groups == expected
    assert region.left.reason == region.right.reason == reason
    if reason != "closed_cycle":
        assert (region.left.group_index, region.right.group_index) == (2, 1)


@pytest.mark.parametrize(
    "cyclic, molecules, issue",
    [(True, (0,), "cyclic_path"), (False, (0, 1), "multiple_molecules")],
)
def test_unsupported_paths_do_not_acquire_local_segments(cyclic, molecules, issue):
    axis = ProteinPath((0, 1), cyclic=cyclic, chain_index=0, molecule_indices=molecules)
    evidence = BackboneEvidence((axis,), (), "fixture", 0, "complete", 0, "fixture")
    view = _interpret(
        structure_index=0,
        chemical_state_index=0,
        assignments=("H", "H"),
        context={
            "chain_index": (0, 0),
            "molecule_index": (0, molecules[-1]),
            "molecule_type": ("protein", "protein"),
        },
        paths=None,
        requested=[1, 0, 1],
        backbone=evidence,
        segments=[],
    )
    assert view.segment_source == "MolSysMT" and view.regions == ()
    assert [item.issue for item in view.requested_positions] == [issue] * 3


def test_backbone_order_comes_from_the_assessment_and_must_match_the_ends():
    context = {
        "molecule_index": [0] * 4,
        "chain_index": [0] * 4,
        "molecule_type": ["protein"] * 4,
    }
    chain = {
        "chain_index": 0,
        "status": "assessed",
        "group_indices": [3, 1, 2, 0],
        "cyclic": False,
        "n_capped": False,
        "c_capped": True,
        "n_terminal_group_index": 3,
        "c_terminal_group_index": 0,
    }
    source = {
        "chains": [chain],
        "method": "fixture",
        "chemical_state_index": 2,
        "evidence": {
            "connectivity_completeness": "complete",
            "untyped_stored_bonds": 0,
        },
        "software": {"molsysmt": "fixture"},
    }
    result = _interpret(
        structure_index=0,
        chemical_state_index=2,
        assignments="CECE",
        context=context,
        paths=None,
        requested=[0, 3],
        backbone=_backbone(source, context),
    )
    first, last = result.regions
    assert first.groups == (3, 1) and last.groups == (2, 0)
    assert first.left == Boundary("free_n_terminus", 3)
    assert last.right == Boundary("capped_c_terminus", 0)
    split_context = {**context, "molecule_index": [1, 0, 1, 0]}
    (split_path,) = _backbone(source, split_context).paths
    assert split_path.molecule_indices == (0, 1)
    chain["group_indices"].sort()
    with pytest.raises(ValueError, match="endpoint"):
        _backbone(source, context)
    assert result.backbone.paths[0].groups == (3, 1, 2, 0)


@pytest.mark.parametrize(
    "axis, reason", [("chain_index", "chain_change"), ("molecule_index", "copy_change")]
)
def test_equal_labels_cannot_join_different_chains_or_copies(axis, reason):
    left, right = _review("EE", **{axis: (0, 1)}).regions
    assert left.right == Boundary(reason, 1, "E")
    assert right.left == Boundary(reason, 0, "E")


@pytest.mark.parametrize(
    "paths, error",
    [
        (((),), "empty path"),
        (((0, 0),), "only once"),
        (((0,), (0, 1)), "only once"),
        (((-1,),), "index"),
        (((2,),), "index"),
        (((True,),), "index"),
    ],
)
def test_inconsistent_path_evidence(paths, error):
    with pytest.raises(ValueError, match=error):
        _review("EE", paths=paths)


def test_unsupported_scheme_and_incomplete_context():
    with pytest.raises(TypeError, match="ordered"):
        _review("EE", paths=({0, 1},))
    with pytest.raises(ValueError, match="simplified"):
        _review("EB")
    with pytest.raises(ValueError, match="per original group"):
        _review("EE", chain_index=(0,))
    with pytest.raises(ValueError, match="chain indices"):
        _review("EE", chain_index=(None, None))
    with pytest.raises(ValueError, match="protein groups"):
        _review(["NA"], molecule_type=("water",))


def test_only_identical_pairs_with_two_assignments_can_vote():
    report = _review(["C", "E", "E", "NA", "C", "H", "C", "E", "H", "C", "C"])
    positions = PositionEvidence(
        "molsysmt.invariant_sequence_pairs@1",
        "synthetic",
        "evaluated",
        "fixture",
        (0, 1, 2, 3, 4, 5),
        (6, 7, 8, 9, 10),
        (6, 7, 8, 9, None, None),
        ("identical", "substitution", "identical", "identical", "gap", "ambiguous"),
    )
    comparison = compare_assignments(report, positions)
    assert comparison.matching == ((0, 6),)
    assert comparison.differing == ((2, 8),)
    assert comparison.unassigned == ((3, 9),)
    assert comparison.unpaired_query == (4, 5)
    assert comparison.unpaired_reference == (10,)
    assert comparison.agreement == 0.5
    assert comparison.positions.pair_status == positions.pair_status
    with pytest.raises(ValueError, match="assignment axis"):
        compare_assignments(
            report, replace(positions, selected_reference_indices=(6, 7, 8, 9, 11))
        )


@pytest.fixture(scope="module")
def msm():
    owner = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    return owner


def test_two_copies_in_the_original_system(msm):
    pytest.importorskip("Bio")
    molsys, paths = load_1tcd()
    original = msm.copy(molsys)
    first = get_structural_regions(molsys, paths=paths[:1], selection=[5, 7])
    (region,) = first.regions
    assert first.structure_index == 0
    assert (region.molecule_index, region.chain_index, region.assignment) == (0, 0, "E")
    assert region.groups == (4, 5, 6, 7, 8) and region.overlap == (5, 7)
    assert region.left == Boundary("class_change", 3, "C")
    assert region.right == Boundary("class_change", 9, "C")

    both = get_structural_regions(
        molsys, paths=paths, selection=[7, 5, 7, 1, 254, 256, 497]
    )
    assert both.assignments == first.assignments
    assert both.regions[1] == region
    assert both.regions[0].left == Boundary("unknown_continuity")
    assert both.regions[2].molecule_index == 1
    assert both.regions[2].groups == (253, 254, 255, 256, 257)
    assert [p.region_index for p in both.requested_positions] == [
        1,
        1,
        1,
        0,
        2,
        2,
        None,
    ]
    assert both.requested_positions[-1].issue == "outside_paths"
    assert both.assignments[497] == "NA"

    automatic = get_structural_regions(molsys, selection=[7, 5, 7, 1, 254, 256, 497])
    assert both.backbone is None
    assert tuple(p.groups for p in automatic.backbone.paths) == paths
    assert automatic.backbone.unassessed == ()
    assert automatic.assignments == both.assignments
    assert automatic.requested_positions == both.requested_positions
    assert automatic.regions[1:] == both.regions[1:]
    assert automatic.regions[0] == replace(
        both.regions[0], left=Boundary("free_n_terminus", 0)
    )

    mapping = msm.topology.get_invariant_sequence_pairs(
        molsys, molsys, selection=paths[0], reference_selection=paths[1]
    )
    positions = PositionEvidence.from_report(mapping)
    # The identifier cross-check is specific to the pinned 1TCD file.
    ids = msm.get(molsys, element="group", group_id=True)
    assert all(len({ids[g] for g in path}) == len(path) for path in paths)
    assert positions.query_indices == paths[0]
    assert positions.exact_positions == paths[1][1:]
    assert all(ids[i] == ids[j] for i, j in mapping["identical_group_pairs"])
    comparison = compare_assignments(both, positions)
    assert len(comparison.matching) == 239 and len(comparison.differing) == 9
    assert comparison.agreement == 239 / 248
    assert comparison.unpaired_query == () and comparison.unpaired_reference == (248,)
    assert not comparison.unassigned
    assert msm.compare(molsys, original)
    assert msm.compare(molsys, original, coordinates=True, box=True)


def test_181l_on_a_loaded_system_without_supplied_paths(msm):
    molsys = load_181l()
    original = msm.copy(molsys)
    view = get_structural_regions(molsys, selection=[9, 4, 9, 0, 161, 162])
    assert view.backbone.method == "stored_backbone_connectivity"
    expected = (
        "MolSysMT"
        if hasattr(msm.structure, "get_secondary_structure_segments")
        else "ProteinMT"
    )
    assert view.segment_source == expected
    assert view.backbone.chemical_state_index == 0
    assert view.backbone.connectivity_completeness == "complete"
    assert view.backbone.untyped_stored_bonds == 1322
    assert not view.backbone.unassessed
    (path,) = view.backbone.paths
    assert path.groups == tuple(range(162)) and not path.cyclic
    first, helix, last = view.regions
    assert first.left == Boundary("free_n_terminus", 0)
    assert last.right == Boundary("free_c_terminus", 161)
    # The opening stretch in MolSysMT's independent 181L-A DSSP control.
    assert helix.assignment == "H" and helix.groups == tuple(range(2, 11))
    assert helix.left == Boundary("class_change", 1, "C")
    assert helix.right == Boundary("class_change", 11, "C")
    assert helix.overlap == (4, 9)
    assert [p.region_index for p in view.requested_positions] == [1, 1, 1, 0, 2, None]
    assert view.requested_positions[-1].issue == "outside_paths"

    full = get_structural_regions(molsys, selection="molecule_type=='protein'")
    assert full.assignments == view.assignments and full.backbone == view.backbone
    assert len(full.regions) == 29
    assert tuple(g for region in full.regions for g in region.groups) == path.groups
    assert replace(helix, overlap=helix.groups) == full.regions[1]
    assert msm.compare(molsys, original)
    assert msm.compare(molsys, original, coordinates=True, box=True)


def test_same_protein_from_pdb_without_inferred_bonds_keeps_labels_only(msm):
    molsys = load_partial_181l()
    before = msm.copy(molsys)
    report = get_structural_regions(molsys, selection=[9, 4, 9])
    assert report.backbone.connectivity_completeness == "partial"
    assert report.backbone.paths == () and report.regions == ()
    (chain,) = report.backbone.unassessed
    assert chain.chain_index == 0 and chain.members == frozenset(range(162))
    assert chain.reason
    assert report.assignments[2:11] == ("H",) * 9
    assert all(p.issue == "unassessed_chain" for p in report.requested_positions)
    assert msm.compare(molsys, before)
    assert msm.compare(molsys, before, coordinates=True, box=True)


def test_structure_index_is_on_the_loaded_axis(msm):
    source = msm.systems["T4 lysozyme L99A"]["181l.h5msm"]
    molsys = msm.convert(source, structure_indices=[0, 0])
    view = get_structural_regions(molsys, selection=[9, 4, 9], structure_index=1)
    assert view.structure_index == 1
    assert view.backbone.chemical_state_index == 0
    assert view.regions[0].groups == tuple(range(2, 11))


def test_separately_stored_capped_model_uses_its_own_indices(msm):
    molsys = load_capped_model()
    result = get_structural_regions(molsys, selection=[0, 1, 162, 163])
    (path,) = result.backbone.paths
    assert path.groups == tuple(range(1, 163))
    first, last = result.regions
    assert first.left == Boundary("capped_n_terminus", 1)
    assert last.right == Boundary("capped_c_terminus", 162)
    assert [p.issue for p in result.requested_positions] == [
        "outside_paths",
        None,
        None,
        "outside_paths",
    ]


def test_invalid_segment_axes_never_trigger_a_second_assignment(msm, monkeypatch):
    source = load_181l()

    def wrong_frame(*args, **options):
        assert options["structure_indices"] == [0]
        assert options["chemical_state"] == "structure"
        return {"structure_index": 1, "chemical_state_index": 0}

    monkeypatch.setattr(
        msm.structure, "get_secondary_structure_segments", wrong_frame, raising=False
    )
    with pytest.raises(ValueError, match="segment frame or state"):
        get_structural_regions(source, selection=[9, 4, 9])
    explicit = get_structural_regions(source, selection=[4], paths=[(3, 4, 5)])
    assert explicit.segment_source == "ProteinMT" and not explicit.regions[0].bounded


def test_inconsistent_owner_membership_and_boundaries_are_rejected(msm, monkeypatch):
    if not hasattr(msm.structure, "get_secondary_structure_segments"):
        pytest.skip("requires MolSysMT segment reports")
    source = load_181l()
    report = msm.structure.get_secondary_structure_segments(
        source, selection="all", structure_indices=[0], chemical_state="structure"
    )
    monkeypatch.setattr(
        msm.structure, "get_secondary_structure_segments", lambda *a, **kw: report
    )
    position = report["selection"][9]
    helix = report["segments"][position["segment_index"]]
    assert position["status"] == "assigned" and helix["complete"]
    helix["complete"] = False
    with pytest.raises(ValueError, match="boundary evidence"):
        get_structural_regions(source, selection=[9])
    helix["complete"] = True
    position["status"] = "unassessed_path"
    with pytest.raises(ValueError, match="segment references"):
        get_structural_regions(source, selection=[9])


def test_unassessed_copy_has_no_inferred_path_and_leaves_the_other_available(msm):
    molsys, _ = load_1tcd()
    incomplete = msm.extract(molsys, element="group", selection="group_index!=6")
    owner = msm.chemical_states.get_peptide_termini(
        incomplete,
        chemical_state="structure",
        structure_indices=[0],
        on_ambiguous="report",
    )
    rejected, assessed = owner["chains"]
    assert (rejected["status"], assessed["status"]) == ("unassessed", "assessed")
    result = get_structural_regions(incomplete, selection=[5, 7, 5, 253, 255])
    (unresolved,) = result.backbone.unassessed
    assert unresolved.chain_index == 0 and unresolved.reason == rejected["reason"]
    assert unresolved.members == frozenset(rejected["group_indices"])
    assert [p.issue for p in result.requested_positions] == ["unassessed_chain"] * 3 + [
        None,
        None,
    ]
    assert result.assignments[5] != "NA"
    (path,) = result.backbone.paths
    assert path.groups == tuple(assessed["group_indices"])
    (region,) = result.regions
    assert region.chain_index == 1 and region.groups == (252, 253, 254, 255, 256)


def test_output_selection_and_missing_continuity_on_the_same_structure(msm):
    molsys, paths = load_1tcd()
    partial = get_structural_regions(
        molsys,
        paths=(paths[0][:7], paths[0][7:]),
        selection="group_index in [5, 7]",
    )
    left, right = partial.regions
    assert left.groups == (4, 5, 6) and right.groups == (7, 8)
    assert left.right == right.left == Boundary("unknown_continuity")
    assert left.left.reason == right.right.reason == "class_change"
    with pytest.raises(TypeError, match="one integer"):
        get_structural_regions(molsys, paths=paths, structure_index=[0])


def test_ambiguous_and_unevaluated_placements_give_no_agreement(msm):
    pytest.importorskip("Bio")
    report = _review("EEEEE")
    mapping = msm.topology.get_invariant_sequence_pairs("AAAAA", "AAAA")
    repeated = compare_assignments(report, PositionEvidence.from_report(mapping))
    assert repeated.positions.pair_status == ("ambiguous",) * 5
    assert repeated.agreement is None
    limited = msm.topology.get_invariant_sequence_pairs(
        "AAAAA", "AAAAA", max_alignment_cells=1
    )
    result = compare_assignments(report, PositionEvidence.from_report(limited))
    assert result.positions.stop_reason == "alignment_cell_budget"
    assert result.positions.pair_status == ("unresolved",) * 5
    assert (
        result.agreement is result.unpaired_reference is result.unpaired_query is None
    )


def test_region_example_under_offline_guards(msm):
    pytest.importorskip("Bio")
    script = """
import runpy
import sys
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
runpy.run_module("devguide.evidence.region_example", run_name="__main__")
"""
    output = subprocess.check_output(
        [sys.executable, "-B", "-c", script],
        cwd=Path(__file__).resolve().parents[2],
        text=True,
        timeout=60,
    )
    assert "E (4, 5, 6, 7, 8)  selected (5, 7)" in output
    assert "H (2, 3, 4, 5, 6, 7, 8, 9, 10)  selected (4, 9)" in output
    assert "free_c_terminus  161" in output
    assert "Matching assignments 239" in output
    assert "Different assignments 9" in output
    assert "Unpaired groups in copy 1 (248,)" in output
