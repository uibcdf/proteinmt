"""Counts, repeated frames and conditional denominators without a molecular engine."""

from dataclasses import replace

import pytest

import proteinmt as pmt

c = pmt.characterization


def frame(index, *, state=0, groups=(1, 2, 3), assignment="H", bounded=True):
    region = c.Region(
        0,
        0,
        assignment,
        groups,
        (1,),
        c.Boundary("class_change" if bounded else "unknown_continuity"),
        c.Boundary("class_change"),
    )
    requested = (
        c.RequestedPosition(1, 0, None),
        c.RequestedPosition(1, 0, None),
        c.RequestedPosition(4, None, "unassessed_chain"),
        c.RequestedPosition(5, None, "outside_paths"),
    )
    report = c.RegionReport(
        index,
        ("C", assignment, "H", "H", "E", "NA"),
        (region,),
        requested,
        state,
        "protein",
        structure_id="same",
    )
    one = c.ResidueEnvironment(
        group_index=1,
        group_id="14",
        group_name="ALA",
        group_type="amino acid",
        molecule_index=0,
        molecule_type="protein",
        chain_index=0,
        chain_id="A",
        assignment=assignment,
        heavy_atom_status="assessed",
        missing_heavy_atoms=(),
        coverage_reasons=(),
        region=region,
        region_issue=None,
        sasa=None,
        sasa_issue="no_area",
    )
    other = replace(
        one,
        group_index=4,
        chain_index=1,
        chain_id="B",
        region=None,
        region_issue="unassessed_chain",
        assignment="E",
        heavy_atom_status="incomplete",
        missing_heavy_atoms=("CB",),
        sasa_issue=None,
    )
    water = replace(
        other,
        group_index=5,
        group_type="water",
        assignment="NA",
        region_issue="outside_paths",
    )
    context = c.SurfaceContext(12, 1, 0, False, 0, (4,))
    return c.EnvironmentReport(report, context, (one, one, other, water), ())


def test_two_chain_scopes_missing_evidence_and_selection_repetitions():
    original = frame(2)
    info = c.summarize_structure(original)
    summary = info.for_structure(2)
    assert summary.report is original
    assert summary.chain_indices == (0, 1)
    assert summary.excluded_groups == (5,)
    assert summary.residues.groups == (1, 4)
    assert summary.residues.assignments == {"H": 1, "E": 1}
    assert summary.residues.coverage == 0.5
    assert summary.residues.supported == {"H": 1}
    assert summary.residues.fraction("E") == 0
    assert summary.residues.region_issues == {4: "unassessed_chain"}
    assert summary.residues.sasa_issues == {1: "no_area", 4: "incomplete_heavy_atoms"}
    assert summary.residues.heavy_atom_issues == {4: "incomplete"}
    assert summary.residues.contact_issues == {1: "not_requested", 4: "not_requested"}
    assert summary.for_chain(0).clipped == original.frame.regions
    assert summary.for_chain(1).fraction("H") is None
    assert info.for_state(0).incomplete_support == (4,)
    assert not info.for_state(0).repeated_support
    with pytest.raises(ValueError, match="assignment|expected H"):
        summary.residues.fraction("NA")
    with pytest.raises(TypeError):
        summary.for_chain(False)
    with pytest.raises(ValueError, match="outside"):
        summary.for_chain(4)


def test_state_and_frame_evidence_does_not_confuse_missing_bounds_with_change():
    first = frame(0)
    other = frame(2, groups=(1, 2))
    open_end = frame(3, groups=(1, 2, 3, 4), bounded=False)
    different = frame(4, state=1, assignment="C")
    result = c.summarize_structure(
        c.EnvironmentSeries((other, first, other, open_end, different), None)
    )
    assert result.structure_indices == (2, 0, 3, 4)
    assert result.for_structure(3).residues.unbounded == (open_end.frame.regions[0],)
    assert result.for_state(0).extent_changes == (1,)
    assert result.for_state(0).repeated_bounds == (1,)
    assert not result.for_state(0).class_changes
    assert not result.for_state(1).repeated_support
    assert result.for_group(1, chemical_state_index=0).counts == {"H": 3}
    with pytest.raises(ValueError, match="chemical_state"):
        result.for_group(1)
    with pytest.raises(ValueError, match="inconsistent"):
        c.summarize_structure(c.EnvironmentSeries((first, frame(0, state=1)), None))
    partial = c.summarize_structure(c.EnvironmentSeries((first, open_end), None))
    assert (
        not partial.states[0].extent_changes and not partial.states[0].repeated_bounds
    )
    assert partial.states[0].repeated_support == (1,)


def test_empty_scopes_and_invalid_requests():
    view = c.summarize_structure(c.EnvironmentSeries((), None))
    assert view.structure_indices == () and not view.states
    single = c.summarize_structure(replace(frame(0), rows=()))
    assert single.frames[0].residues.coverage is None
    with pytest.raises(TypeError):
        c.summarize_structure(None)
    with pytest.raises(TypeError):
        view.for_state(True)
    with pytest.raises(ValueError):
        view.for_state(0)
    with pytest.raises(ValueError):
        view.for_structure(0)
    with pytest.raises(TypeError, match="return_recorda"):
        c.summarize_structure(None, return_recorda=1)
