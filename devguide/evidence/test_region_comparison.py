"""Region comparison controls on separate axes, copies and frames."""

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
from devguide.evidence.series_example import load_example
from proteinmt.characterization import (
    PositionEvidence,
    ProteinPath,
    compare_assignments,
    compare_structural_regions,
)
from proteinmt.characterization._region_comparison import _compare_regions
from proteinmt.characterization._structural_regions import _interpret


@pytest.fixture(scope="module")
def msm():
    owner = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    return owner


@pytest.fixture(scope="module")
def forms(msm):
    return load_181l(), load_capped_model()


def test_separate_forms_preserve_both_axes_and_chemical_context(forms, msm):
    free, capped = forms
    originals = [msm.copy(item) for item in forms]
    comparison = compare_structural_regions(free, capped)
    assert not comparison.issues
    assert comparison.counts == {"same": 29}
    assert comparison.query_chain.molecule_indices == (0,)
    assert comparison.reference_chain.molecule_indices == (0,)
    assert comparison.query_chain.left.reason == "free_n_terminus"
    assert comparison.reference_chain.left.reason == "capped_n_terminus"
    assert comparison.query_chain.right.reason == "free_c_terminus"
    assert comparison.reference_chain.right.reason == "capped_c_terminus"

    pairs = comparison.assignments
    assert pairs.matching == tuple((i, i + 1) for i in range(162))
    assert pairs.agreement == 1
    assert pairs.unpaired_query == pairs.unpaired_reference == ()
    for field in ("group_id", "group_name"):
        # Independent fixture check. Neither field defines the comparison map.
        left, right = [
            msm.get(item, element="group", selection=axis, **{field: True})
            for item, axis in ((free, list(range(162))), (capped, list(range(1, 163))))
        ]
        assert left == right

    match = comparison.for_group(4)
    assert match is comparison.for_group(9)
    assert match.query.groups == tuple(range(2, 11))
    assert match.references[0].groups == tuple(range(3, 12))
    assert match.references[0].assignment == match.query.assignment == "H"
    reverse = compare_structural_regions(capped, free)
    assert reverse.counts == comparison.counts
    assert reverse.for_group(5).references == (match.query,)
    with pytest.raises(ValueError, match="outside the query chain"):
        reverse.for_group(0)
    with pytest.raises(TypeError, match="integer query"):
        comparison.for_group(True)
    for item, original in zip(forms, originals, strict=True):
        assert msm.compare(item, original)
        assert msm.compare(item, original, coordinates=True, box=True)
        assert msm.get(item, structure_chemical_state_index=True) == msm.get(
            original, structure_chemical_state_index=True
        )


def test_unassessed_chain_blocks_correspondence_even_with_matching_labels(
    forms, msm, monkeypatch
):
    free, _ = forms
    partial = load_partial_181l()

    def forbid_alignment(*args, **kwargs):
        pytest.fail("unordered membership cannot supply an alignment axis")

    monkeypatch.setattr(msm.topology, "get_invariant_sequence_pairs", forbid_alignment)
    comparison = compare_structural_regions(free, partial)
    assert comparison.query.assignments[2:11] == comparison.reference.assignments[2:11]
    assert comparison.reference_chain.reason
    assert comparison.assignments is None
    assert comparison.for_group(4).issues == ("unassessed_reference_chain",)
    assert comparison.counts == {"unresolved": 29}
    reverse = compare_structural_regions(partial, free)
    assert reverse.issues == ("unassessed_query_chain",)
    assert reverse.for_group(4) is None
    assert reverse.regions == () and reverse.assignments is None


def test_copies_show_a_boundary_shift_a_split_and_missing_coverage(msm):
    molsys, _ = load_1tcd()
    comparison = compare_structural_regions(
        molsys, molsys, chain_index=0, reference_chain_index=1
    )
    assert comparison.query is comparison.reference
    assert comparison.counts == {"same": 39, "changed": 11, "unresolved": 1}
    assert sum(r.differences == ("extent",) for r in comparison.regions) == 6
    assert (
        sum(r.differences == ("assignment", "extent") for r in comparison.regions) == 5
    )
    assert comparison.assignments.agreement == 239 / 248
    assert comparison.assignments.unpaired_reference == (248,)
    first = comparison.for_group(0)
    assert first.status == "unresolved" and first.issues == ("unpaired_reference",)
    assert first.differences is None
    assert first.references[0].groups == tuple(range(248, 253))
    unchanged = comparison.for_group(7)
    assert unchanged.status == "same"
    assert unchanged.differences == ()
    assert unchanged.references[0].groups == tuple(range(253, 258))

    longer = comparison.for_group(77)
    assert longer.status == "changed"
    assert longer.differences == ("extent",)
    assert longer.query.groups == tuple(range(77, 83))
    assert longer.references[0].groups == tuple(range(326, 333))
    assert all(
        (i, i + 249) in comparison.assignments.matching for i in longer.query.groups
    )
    assert (83, 332) in comparison.assignments.differing
    split = comparison.for_group(204)
    assert split.status == "changed"
    assert split.differences == ("assignment", "extent")
    assert [r.assignment for r in split.references] == ["C", "E", "C"]
    assert split.references[1].groups == (454, 455, 456)
    reverse = compare_structural_regions(
        molsys, molsys, chain_index=1, reference_chain_index=0
    )
    assert reverse.for_group(248).issues == ("gap",)
    assert reverse.assignments.unpaired_query == (248,)


def test_copies_require_a_choice_on_each_side(msm):
    molsys, _ = load_1tcd()
    with pytest.raises(ValueError, match="specify the chain"):
        compare_structural_regions(molsys, molsys, chain_index=1)
    with pytest.raises(ValueError, match="chain outside"):
        compare_structural_regions(
            molsys, molsys, chain_index=2, reference_chain_index=1
        )
    with pytest.raises(TypeError, match="integer chain"):
        compare_structural_regions(molsys, molsys, chain_index=False)


@pytest.mark.parametrize("same_system", [True, False])
def test_different_frames_use_independent_assignment_rows(msm, same_system):
    molsys = load_example("Trp-Cage")
    comparison = compare_structural_regions(
        molsys,
        molsys if same_system else msm.copy(molsys),
        molecule_type="peptide",
        structure_index=None,
        reference_structure_index=1,
    )
    assert (comparison.query.structure_index, comparison.reference.structure_index) == (
        0,
        1,
    )
    assert comparison.assignments.differing == ((1, 1),)
    assert comparison.counts == {"same": 3, "changed": 2}
    helix = comparison.for_group(4)
    assert helix.query.groups == tuple(range(1, 8))
    assert helix.references[1].groups == tuple(range(2, 8))
    assert helix.status == "changed"


def test_budget_exhaustion_preserves_the_owner_status(forms):
    comparison = compare_structural_regions(*forms, max_alignment_cells=10)
    assert comparison.issues == ("alignment_cell_budget",)
    assert comparison.assignments.positions.status == "unevaluated"
    assert comparison.assignments.agreement is None
    assert comparison.assignments.unpaired_query is None
    assert comparison.counts == {"unresolved": 29}


def _report(labels):
    groups = tuple(range(len(labels)))
    return _interpret(
        structure_index=0,
        chemical_state_index=0,
        assignments=labels,
        paths=(groups,),
        context={
            "molecule_index": (0,) * len(groups),
            "chain_index": (0,) * len(groups),
            "molecule_type": ("protein",) * len(groups),
        },
        requested=groups,
    )


def _positions(middle="identical"):
    axis = tuple(range(5))
    return PositionEvidence(
        "molsysmt.invariant_sequence_pairs@1",
        "synthetic",
        "evaluated",
        "completed",
        axis,
        axis,
        axis if middle in ("identical", "substitution") else (0, 1, None, 3, 4),
        ("identical", "identical", middle, "identical", "identical"),
    )


@pytest.mark.parametrize("status", ["gap", "ambiguous", "substitution"])
def test_incomplete_map_inside_an_otherwise_equal_run(status):
    positions = _positions(status)
    path = ProteinPath(positions.query_indices, chain_index=0)
    report = _report("CEEEC")
    comparison = _compare_regions(report, report, path, path, positions)
    assert len(comparison.assignments.matching) == 4
    match = comparison.for_group(1)
    assert match.status == "unresolved" and status in match.issues
    if status == "substitution":
        assert match.issues == ("substitution",)
        assert comparison.assignments.unpaired_reference == ()


def test_missing_assignments_open_ends_and_a_change_of_class():
    positions = _positions()
    path = ProteinPath(positions.query_indices, chain_index=0)
    complete = _report("CEEEC")
    missing = _report(("C", "E", "NA", "E", "C"))
    partial = _compare_regions(complete, missing, path, path, positions)
    assert partial.assignments.unassigned == ((2, 2),)
    assert partial.assignments.agreement == 1
    assert partial.for_group(2).status == "unresolved"
    assert "unassigned_reference" in partial.for_group(2).issues
    reverse = _compare_regions(missing, complete, path, path, positions)
    assert reverse.for_group(2) is None
    assert "unassigned_query" in reverse.for_group(1).issues
    changed = _compare_regions(complete, _report("CHHHC"), path, path, positions)
    assert changed.for_group(2).status == "changed"
    assert changed.for_group(2).differences == ("assignment",)
    assert changed.for_group(0).status == "unresolved"
    assert "open_query_boundary" in changed.for_group(0).issues


def test_incompatible_axes_schemes_and_unsupported_cycles():
    positions = _positions()
    report = _report("CEEEC")
    path = ProteinPath(positions.query_indices, chain_index=0)
    with pytest.raises(ValueError, match="position axes"):
        _compare_regions(report, report, path, replace(path, groups=(1, 2)), positions)
    with pytest.raises(ValueError, match="assignment axis"):
        compare_assignments(report, positions, reference_report=_report("CCC"))
    with pytest.raises(ValueError, match="assignment axis"):
        compare_assignments(_report("CCC"), positions, reference_report=report)
    with pytest.raises(ValueError, match="schemes"):
        compare_assignments(
            report, positions, reference_report=replace(report, scheme="other")
        )
    cycle = _compare_regions(report, report, replace(path, cyclic=True), path, None)
    assert cycle.issues == ("cyclic_query_chain",) and cycle.assignments is None


def test_a_chain_spanning_two_molecules_cannot_be_aligned_as_one_copy():
    report = _report("CEEEC")
    path = ProteinPath(tuple(range(5)), chain_index=0, molecule_indices=(0,))
    mixed = replace(path, molecule_indices=(0, 1))
    comparison = _compare_regions(report, report, path, mixed, None)
    assert comparison.assignments is None
    assert comparison.issues == ("multiple_reference_molecules",)
    assert comparison.for_group(2).differences is None


def test_comparison_example_under_offline_guards(msm):
    script = """
import runpy
import sys
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
runpy.run_module("devguide.evidence.comparison_example", run_name="__main__")
"""
    output = subprocess.check_output(
        [sys.executable, "-B", "-c", script],
        cwd=Path(__file__).resolve().parents[2],
        text=True,
        timeout=80,
    )
    assert "181L and the capped model {'same': 29}" in output
    assert "unassessed_reference_chain" in output
    assert "1TCD copies" in output and "'changed': 11" in output
