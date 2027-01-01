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


def _measured(index, area, state=0):
    report = frame(index, state=state)
    original, _, other, water = report.rows
    residue = replace(original, sasa=area, sasa_issue=None)
    region = (
        residue,
        replace(residue, group_index=2, group_name="PRO"),
        replace(residue, group_index=3),
    )
    return replace(
        report,
        rows=(residue, residue, replace(other, sasa="1 nm**2"), water),
        profiles=(region,),
    )


def test_absolute_and_relative_exposure_keep_their_own_denominators():
    import pyunitwizard as puw

    b = pmt.biophysics
    report = _measured(1, "125 angstrom**2")
    scale = {"ALA": "1 nm**2"}
    with puw.context(
        default_form="pint", standard_units=["kcal/mol", "angstrom", "ps"]
    ):
        policy = puw.configure.get_standard_units()
        result = b.review_exposure(report, reference_areas=scale, source="test")
        summary = result.for_structure(1)
        assert summary.coverage == 0.5 and summary.total_area is None
        assert summary.relative_groups == summary.above_reference == (1,)
        assert summary.mean_relative == pytest.approx(1.25)
        assert summary.for_group(4).area_issue == "incomplete_heavy_atoms"
        assert summary.for_group(4).residue.sasa == "1 nm**2"
        assert puw.get_value(
            summary.for_chain(0).total_area, to_unit="nm**2"
        ) == pytest.approx(1.25)
        region = result.region_for_group(1)
        assert region.relative_groups == (1, 3)
        assert region.for_group(2).relative_issue == "missing_reference_area"
        assert region.for_group(2).area is not None
        assert puw.get_value(region.total_area, to_unit="nm**2") == pytest.approx(3.75)
        assert region.selected == (summary.for_group(1),)
        assert result.region_for_group(4).environment.issue == "unassessed_chain"
        assert result.region_for_group(4).coverage is None
        assert puw.configure.get_standard_units() == policy
    scale.clear()
    assert tuple(result.reference_areas) == ("ALA",)
    with pytest.raises(ValueError):
        result.for_group(2)
    with pytest.raises(TypeError):
        result.for_group(True)
    with pytest.raises(TypeError):
        summary.for_chain(True)
    with pytest.raises(ValueError):
        summary.for_chain(5)


def test_exposure_over_models_preserves_zeroes_missing_scales_and_changes_of_state():
    import pyunitwizard as puw

    b = pmt.biophysics
    first = _measured(1, "0 nm**2")
    other = _measured(0, "1 nm**2")
    hidden = replace(
        other,
        frame=replace(other.frame, structure_index=3),
        rows=other.rows[2:],
        profiles=(),
    )
    series = c.EnvironmentSeries(
        (first, other, first, hidden, _measured(2, "2 nm**2", 1)), None
    )
    result = b.review_exposure(
        series, reference_areas={"ALA": "200 angstrom**2"}, source="test"
    )
    with pytest.raises(ValueError, match="chemical_state"):
        result.for_group(1)
    profile = result.for_group(1, chemical_state_index=0)
    assert profile.structure_indices == (1, 0, 3) and profile.relative_indices == (1, 0)
    assert profile.relative_range == pytest.approx((0, 0.5))
    assert profile.for_structure(3) is None
    assert result.for_group(4, chemical_state_index=0).relative_range is None
    change = b.compare_exposure(result, structure_index=1, reference_structure_index=0)
    assert change.area_groups == change.relative_groups == (1,)
    assert change.for_group(4).delta_area is None
    assert change.for_group(4).relative_issues == (
        "query_incomplete_heavy_atoms",
        "reference_incomplete_heavy_atoms",
    )
    assert not change.for_group(1).relative_issues
    assert puw.get_value(change.total_delta_area, to_unit="nm**2") == -1
    assert change.mean_delta_relative == pytest.approx(-0.5)
    missing = b.compare_exposure(result, structure_index=1, reference_structure_index=3)
    assert missing.total_delta_area is None and missing.mean_delta_relative is None
    assert missing.for_group(1) is None and missing.unpaired_query[0].group_index == 1
    with pytest.raises(ValueError, match="chemical state"):
        b.compare_exposure(result, structure_index=2, reference_structure_index=0)
    absolute = b.review_exposure(other)
    assert absolute.for_structure(0).for_group(1).relative_issue == "no_reference_scale"
    assert absolute.for_structure(0).mean_relative is None
    for kwargs in ({"chain_index": 0}, {"chain_index": 0, "reference_chain_index": 1}):
        with pytest.raises(ValueError):
            b.compare_exposure(
                absolute, structure_index=0, reference_structure_index=0, **kwargs
            )


@pytest.mark.parametrize("area", [0.5, "4 ps", "1 nm"])
def test_exposure_requires_a_physical_reference_area(area):
    from smonitor.integrations import CatalogException

    with pytest.raises(CatalogException):
        pmt.biophysics.review_exposure(
            _measured(1, "1 nm**2"), reference_areas={"ALA": area}, source="scale"
        )


@pytest.mark.parametrize("area", ["-1 nm**2", "0 nm**2"])
def test_exposure_requires_a_positive_reference_area(area):
    with pytest.raises(ValueError, match="positive"):
        pmt.biophysics.review_exposure(
            _measured(1, "1 nm**2"), reference_areas={"ALA": area}, source="scale"
        )


def test_exposure_rejects_a_missing_origin_or_scale_and_negative_measurement():
    b = pmt.biophysics
    report = _measured(1, "1 nm**2")
    with pytest.raises(ValueError, match="source"):
        b.review_exposure(report, reference_areas={"ALA": "1 nm**2"})
    with pytest.raises(ValueError, match="source"):
        b.review_exposure(report, source="test")
    with pytest.raises(ValueError, match="CoordinateReview"):
        b.review_exposure(report, observed_only=True)
    with pytest.raises(ValueError, match="nonnegative"):
        b.review_exposure(_measured(0, "-1 nm**2"))
    with pytest.raises(TypeError):
        b.review_exposure(None)
    with pytest.raises(TypeError):
        b.review_exposure(report, return_recorda=1)


def test_exposure_record_reuses_summary_and_preserves_the_session_policy(tmp_path):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    b = pmt.biophysics
    env = c.EnvironmentSeries((_measured(1, "0 nm**2"), _measured(0, "2 nm**2")), None)
    path = tmp_path / "exposure.jsonl"
    with rec.session("exposure", path=path):
        result, e = b.review_exposure(
            env,
            reference_areas={"ALA": "1 nm**2"},
            source="area table",
            return_recorda=True,
        )
        change, d = b.compare_exposure(
            result, structure_index=1, reference_structure_index=0, return_recorda=True
        )
    for view in [e, d]:
        assert rec.inspect_operation(path, view.operation_id) == view
    outer, child = e.operations
    assert child["outputs"]["summary"]["frames"] == 2
    assert outer["outputs"]["exposure"]["relative"] == 2
    assert outer["outputs"]["exposure"]["above_reference"] == 1
    assert d.operations[0]["outputs"]["comparison"]["area_groups"] == list(
        change.area_groups
    )
    with rec.session(
        "hidden",
        path=tmp_path / "hidden.jsonl",
        capture_policy=rec.CapturePolicy(inputs=False),
    ):
        _, view = b.compare_exposure(
            result, structure_index=1, reference_structure_index=0, return_recorda=True
        )
    assert "area table" not in view.to_json()
