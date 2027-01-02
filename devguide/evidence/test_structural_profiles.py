"""Check real molecular axes, moving selections and the two pinned panel readers."""

import os
from dataclasses import replace
from pathlib import Path

import pytest

import proteinmt as pmt
from devguide.evidence import early_archive, family_archives
from devguide.evidence import myoglobin_family as mb
from devguide.evidence.series_example import load_pdb_models

b = pmt.biophysics


@pytest.fixture(scope="module")
def models():
    msm = pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    pytest.importorskip("Bio")
    system = load_pdb_models(get_missing_bonds=True)
    return system, msm.convert(system, to_form="string:amino_acids_1")


def comparison(sequence):
    labels = b.PositionLabels(
        reference=pmt.variant.ProteinForm("control", sequence, None, None, None),
        endpoint="coverage exercise",
        source="mask v1",
        labels=(0, 1) * 10,
    )
    saved = b.PositionProfile(
        method="control 1",
        endpoint=labels.endpoint,
        scale="index",
        effective_sequence=sequence,
        values=(0,) * 20,
    )
    partial = replace(saved, method="control 2", values=(0, None) + (0,) * 18)
    return b.compare_position_profiles(
        labels, [saved, partial], higher_is_positive=True
    )


def place(system, sequence, selection, **kwargs):
    return pmt.family.project_family_environment(
        system,
        None,
        reference_sequence=sequence,
        molecule_type="peptide",
        selection=selection,
        **kwargs,
    )


def test_moving_selection_preserves_frame_absences_and_does_not_expand_scores(models):
    system, sequence = models
    moving = place(
        system,
        sequence,
        "group_index != 0 within 0.4 nm of group_index == 0",
        structure_indices=[1, 0, 2, 0],
    )
    view = b.project_position_profiles(moving, comparison(sequence))
    assert view.structure_indices == (1, 0, 2)
    first, observed, last = view.regions_for_group(4)
    assert first is last is None
    assert observed.environment.structure_index == 0
    assert observed.coverage.positions == tuple(range(1, 8))
    assert observed.coverage.shared_positions == tuple(range(2, 8))
    assert observed.coverage.shared_positives == 3
    assert len(view.positions) == len(sequence)
    with pytest.raises(ValueError, match="structure_index"):
        view.region_for_group(4)
    with pytest.raises(ValueError, match="selection"):
        view.region_for_group(4, structure_index=1)
    history = pmt.family.review_coordinate_evidence(moving, system_id="Trp-Cage")
    assert history.for_position(4, structure_index=0)[0].selected
    assert not history.for_position(4, structure_index=1)[0].selected
    assert history.region_for_group(4, structure_index=0).counts == {"unknown": 7}
    with pytest.raises(ValueError, match="selection"):
        history.for_group(4, structure_index=1)
    report = b.characterize_protein(
        moving, form=comparison(sequence).reference.reference
    )
    assert [f.exposure.structure_index for f in report.frames] == [1, 0, 2]
    with pytest.raises(ValueError, match="structure_index"):
        report.for_group(4)
    with pytest.raises(ValueError, match="outside"):
        report.for_group(4, structure_index=1)
    assert report.for_group(4, structure_index=0).position is report.for_position(4)
    assert report.residues_for_position(4, structure_index=1) == ()
    assert report.residues_for_position(4, structure_index=0) == (
        report.for_group(4, structure_index=0),
    )
    region = report.region_for_group(4, structure_index=0)
    assert tuple(p.index for p in region.positions) == tuple(range(1, 8))
    assert len(region.selected) < len(region.rows)


@pytest.mark.parametrize(
    "symbol,reason", [("A", "substitution"), ("X", "unresolved_reference")]
)
def test_unresolved_pair_never_contributes_even_inside_a_region(models, symbol, reason):
    system, original = models
    sequence = original[:4] + symbol + original[5:]
    placed = place(system, sequence, [4, 5])
    view = b.project_position_profiles(placed, comparison(sequence))
    assert view.for_group(4).site.status == reason
    assert view.for_group(4).support is None
    assert view.for_position(4).shared is True
    assert view.for_group(5).support is view.for_position(5)
    context = view.region_for_group(5)
    assert context.support[context.environment.region.groups.index(4)] is None
    assert 4 not in context.coverage.positions
    assert context.selected_coverage.shared_positions == (5,)
    history = pmt.family.review_coordinate_evidence(placed, system_id="Trp-Cage")
    assert history.for_group(4) is None and history.for_position(4)[0].status == reason
    region = history.region_for_group(5)
    assert region.unmapped_groups == (4,)
    assert region.selected_counts == {"unknown": 1}
    assert len(region.rows) + 1 == len(region.region.groups)
    report = b.characterize_protein(
        placed, form=pmt.variant.ProteinForm("control", sequence, None, None, None)
    )
    assert report.for_group(4).position is None
    assert report.for_position(4).placements[0].status == reason
    assert report.region_for_group(5).unmapped_groups == (4,)
    context = pmt.function.review_functional_context(
        report, [], profiles={"control": view}
    )
    assert context.for_group(4).position is None
    assert context.for_position(4).profiles["control"].shared is True
    region = context.region_for_group(5)
    assert region.profile_coverage("control") == view.region_for_group(5).coverage
    assert (
        region.profile_coverage("control", selected_only=True)
        == view.region_for_group(5).selected_coverage
    )


def test_unevaluated_map_and_empty_selection_do_not_delete_source_positions(models):
    system, sequence = models
    original = comparison(sequence)
    limited = b.project_position_profiles(
        place(system, sequence, [4], max_alignment_cells=1), original
    )
    assert limited.for_group(4).support is None
    assert limited.copies[0].for_position(4).status == "alignment_cell_budget"
    assert limited.copies[0].coverage.positions == ()
    assert limited.region_for_group(4).coverage.shared_positions == ()
    empty = b.project_position_profiles(place(system, sequence, []), original)
    assert empty.copies == empty.rows == ()
    assert empty.selected_coverage.scored == (0, 0)
    assert empty.positions == limited.positions
    form = original.reference.reference
    result = b.characterize_protein(empty.environment, form=form)
    assert result.frames[0].rows == () and len(result.positions) == 20
    assert result.for_position(4).placements == ()
    unresolved = b.characterize_protein(limited.environment, form=form)
    assert unresolved.for_group(4).position is None
    assert unresolved.for_position(4).placements[0].status == "alignment_cell_budget"


def test_recorded_projection_has_no_extra_alignment(models, tmp_path):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    system, sequence = models
    env = place(system, sequence, [4, 1, 4], structure_indices=[1, 0, 1])
    source = comparison(sequence)
    path = tmp_path / "projection.jsonl"
    with rec.session("mapping", path=path):
        result, record = b.project_position_profiles(env, source, return_recorda=True)
    assert rec.inspect_operation(path, record.operation_id) == record
    assert len(record.operations) == 1 and sequence not in record.to_json()
    output = record.operations[0]["outputs"]["projection"]
    assert output["structure_indices"] == [1, 0]
    assert output["selected_groups"] == [4, 1] and output["shared"] == 1
    assert result.for_group(1).support.shared is False


@pytest.fixture(scope="module")
def directory():
    directory = os.getenv("PROTEINMT_PROFILE_DATA")
    if not directory:
        pytest.skip("supply the pinned CAID3 and Benchmark30 input directory")
    return Path(directory)


def test_real_disorder_panel_keeps_one_class_and_missing_annotations(directory):
    panel = family_archives.disorder_panel(
        directory / "disorder_pdb.fasta", directory / "predictions.zip"
    )
    assert (len(panel.comparisons), panel.shared_positions, len(panel.excluded)) == (
        318,
        99118,
        86,
    )
    assert all(
        panel.for_protein(k).shared_issues == ("single_class",) for k in panel.excluded
    )
    assert len(panel.partition.blocks) == 228
    assert panel.partition.repeated_sequences == ()
    assert panel.partition.issues == ("unknown_development", "missing_families")
    for summary, n, units, difference, low, high in [
        (panel.by_protein, 232, 232, 0.068168, 0.064139, 0.071275),
        (panel.by_annotated_protein, 222, 222, 0.068938, 0.064730, 0.072189),
        (panel.by_family, 222, 181, 0.069335, 0.064171, 0.073329),
    ]:
        assert summary.proteins == n and len(summary.units) == units
        assert tuple(
            round(v, 6) for v in (summary.difference, *summary.omission_range)
        ) == (difference, low, high)


def test_replay_benchmark_and_project_onto_a_different_specimen(directory):
    panel = early_archive.panel(directory)
    assert panel.by_protein.proteins == 30 and panel.shared_positions == 3398
    assert tuple(round(x, 6) for x in panel.by_protein.omission_range) == (
        0.020986,
        0.031551,
    )
    context = mb.assess_folding_evidence(
        mb.load_1mbo(),
        mb.APO_FORM,
        structure_form=mb.OXY_FORM,
        family=mb.myoglobin_profile(),
        family_start=mb.FAMILY_START,
        protection=mb.pulse_observations(),
        selection=[9, 65, 142],
    )
    comparison = panel.for_protein("1mbc")
    assert comparison.reference.reference not in (mb.APO_FORM, mb.OXY_FORM)
    placed = b.project_position_profiles(context.environment, comparison)
    assert len(placed.copies[0].coverage.positions) == 153
    assert [row.site.column_index for row in placed.rows] == [None, 276, None]
    assert [
        len(placed.region_for_group(g).coverage.shared_positions) for g in (9, 65, 142)
    ] == [32, 18, 25]
    assert len(context.protection) == 3
    with pytest.raises(ValueError, match="sequence"):
        b.project_position_profiles(context.environment, panel.for_protein("1ymb"))
