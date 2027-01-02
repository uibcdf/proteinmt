"""Original declarations and independent observations on two copies of 1TCD."""

from copy import deepcopy
from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence import coordinate_history as study
from devguide.evidence.dcx_domains import PDB_DIGEST, load_5ip4
from devguide.evidence.region_example import verified_path

f = pmt.family


@pytest.fixture(scope="module")
def original():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")
    pytest.importorskip("mdtraj")
    return study.original()


@pytest.fixture(scope="module")
def mapped(original):
    import molsysmt as msm

    before = msm.copy(original[0])
    projection = study.project(*original[:3], [254, 5, 248, 0, 249, 5])
    assert msm.compare(original[0], before)
    assert msm.compare(original[0], before, coordinates=True, box=True)
    return projection


def check(env, declaration, **options):
    return f.review_deposited_sequence(
        env, declaration, source="1TCD BinaryCIF", **options
    )


def test_deposit_and_loaded_axes_are_distinct_and_history_is_supplied(original, mapped):
    import molsysmt as msm

    system, sequence, profile, declaration = original
    before = msm.copy(system)
    snapshot = deepcopy(declaration)
    result = check(mapped, declaration)
    assert len(sequence) == 249 and [len(c.rows) for c in result.chains] == [249, 249]
    a, b = result.for_position(0)
    assert (a.pdb_sequence_id, a.author_sequence_id, a.status, a.group_index) == (
        "3",
        None,
        "gap",
        None,
    )
    assert (b.pdb_sequence_id, b.author_sequence_id, b.status, b.group_index) == (
        "3",
        "3",
        "identical",
        248,
    )
    assert result.for_chain(0).for_label("3", numbering="author") == ()
    assert result.for_chain(1).for_label("3", numbering="author") == (b,)
    assert result.for_chain(0).for_label("1", numbering="label") == (a,)
    for i, g in enumerate((5, 254)):
        row = result.for_group(g)
        assert row is result.for_position(6)[i]
        assert (
            row.author_sequence_id == "9"
            and mapped.for_group(g).column is profile.columns[88]
        )
    records = study.witnesses()
    without_history = f.review_coordinate_evidence(mapped, system_id=study.SYSTEM_ID)
    for chain in (0, 1):
        assert without_history.for_chain(chain).counts == {"unknown": 249}
    for witness in records:
        if witness.group_index is None:
            continue
        row = result.for_group(witness.group_index)
        loaded = mapped.for_group(witness.group_index)
        assert loaded.chain_index == witness.chain_index
        assert row.reference_position == witness.reference_position
        assert row.author_sequence_id == loaded.group_id
        assert row.name == loaded.group_name
    history = f.review_coordinate_evidence(
        mapped, system_id=study.SYSTEM_ID, records=records
    )
    assert [row.origin for row in history.for_position(0)] == [
        "unavailable",
        "observed",
    ]
    assert history.for_group(249).origin == "unknown"
    assert history.for_chain(0).counts == {
        "unavailable": 1,
        "observed": 2,
        "unknown": 246,
    }
    assert history.for_chain(1).counts == {"observed": 2, "unknown": 247}
    assert history.for_group(254).reference_position == 6
    region = history.region_for_group(5)
    assert region.region.groups == (4, 5, 6, 7, 8)
    assert region.issue is None and region.environment.anchor.group_index == 5
    assert region.counts == {
        "unknown": 4,
        "observed": 1,
    } and region.selected_counts == {"observed": 1}
    assert not region.unmapped_groups
    assert declaration == snapshot
    assert msm.compare(system, before, coordinates=True, box=True)
    assert msm.compare(
        system, before, atom_index=True, group_index=True, chain_index=True
    )
    assert tuple(msm.get(system, structure_chemical_state_index=True)) == tuple(
        msm.get(before, structure_chemical_state_index=True)
    )


@pytest.mark.parametrize("selected,chain,matched", [([5], 0, 5), ([254], 1, 254)])
def test_clipping_one_copy_preserves_reference_scope(
    original, selected, chain, matched
):
    env = study.project(*original[:3], selected)
    result = check(env, original[3])
    assert len(result.chains) == 1 and result.for_group(matched).reference_position == 6
    assert env.for_group(matched).column.reference_position == 2
    history = f.review_coordinate_evidence(
        env,
        system_id=study.SYSTEM_ID,
        records=(r for r in study.witnesses() if r.chain_index == chain),
    )
    assert len(history.for_chain(chain).rows) == 249
    assert history.for_chain(chain).selected_counts == {"observed": 1}
    assert not history.for_position(0)[0].selected
    assert (
        env.family is original[2]
        and env.for_group(matched).reference_frequency == 1 / 8
    )


def test_unresolved_declared_component_leaves_the_other_copy_intact(original, mapped):
    declaration = deepcopy(original[3])
    declaration["chains"]["B"][2]["name"] = "UNK"
    result = check(mapped, declaration)
    assert result.for_chain(1).issue == "unresolved_sequence"
    assert result.for_chain(1).rows[2].name == "UNK"
    assert result.for_position(6)[1] is None
    assert result.for_group(5).group_index == 5 and result.for_group(254) is None


def test_integrated_report_keeps_one_source_position_across_copies(
    original, mapped, tmp_path
):
    from devguide.evidence.tim_family import example_strata, panel_rows

    b = pmt.biophysics
    form = pmt.variant.ProteinForm("1TCD", original[1], None, None, None)
    comparison = f.review_family_sampling(
        mapped.family,
        strata=example_strata(panel_rows()),
        min_observed=2,
        min_coverage=0.75,
    )
    deposit = check(mapped, original[3])
    history = f.review_coordinate_evidence(
        mapped, system_id=study.SYSTEM_ID, records=study.witnesses()
    )
    exposure = b.review_exposure(history, observed_only=True)
    report = b.characterize_protein(
        mapped, form=form, comparison=comparison, deposit=deposit, exposure=exposure
    )
    point = report.for_position(6)
    assert point is report.for_group(5).position is report.for_group(254).position
    assert [
        r.group_index for r in report.residues_for_position(6, structure_index=0)
    ] == [254, 5]
    assert report.residues_for_position(7, structure_index=0) == ()
    with pytest.raises(ValueError, match="outside"):
        report.residues_for_position(249, structure_index=0)
    assert point.comparison is comparison.for_position(2)
    assert point.conservation.column_index == 88
    assert point.deposits == deposit.for_position(6)
    assert report.for_position(0).placements[0].status == "gap"
    assert report.for_position(0).comparison is None
    assert report.interval(5, 7)[1] is point
    frame = report.for_structure(0)
    assert len(frame.rows) == 5 and len(frame.positions) == 3
    assert frame.family_positions == (6,)
    assert frame.for_chain(0).family_positions == frame.for_chain(1).family_positions
    assert frame.for_group(249).exposure.area_issue == "unknown_coordinates"
    assert report.region_for_group(5).exposure.coverage == 1 / 5
    with pytest.raises(ValueError, match="same molecular projection"):
        b.characterize_protein(replace(mapped), form=form, deposit=deposit)
    with pytest.raises(ValueError, match="projected family"):
        b.characterize_protein(
            replace(mapped, family=replace(mapped.family)),
            form=form,
            comparison=comparison,
        )
    with pytest.raises(ValueError, match="sequence"):
        b.characterize_protein(mapped, form=replace(form, sequence="AC"))
    with pytest.raises(ValueError, match="interval"):
        report.interval(0, 250)


def test_characterization_record_reopens_nested_exposure_and_respects_policy(
    original, mapped, tmp_path
):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    form = pmt.variant.ProteinForm("1TCD", original[1], None, None, None)
    path = tmp_path / "protein.jsonl"
    with rec.session("characterization", path=path):
        report, view = pmt.biophysics.characterize_protein(
            mapped, form=form, return_recorda=True
        )
    assert rec.inspect_operation(path, view.operation_id) == view
    parent, exposure, summary = view.operations
    result = parent["outputs"]["characterization"]
    assert (
        result["positions"] == 249 and result["groups"] == 5 and result["copies"] == 2
    )
    assert result["family_start"] == 4 and result["family_unit"] == "sample"
    assert result["assays"] is None and result["structure_indices"] == [0]
    assert exposure["outputs"]["exposure"]["selected"] == 5
    assert summary["outputs"]["summary"]["frames"] == 1
    assert form.sequence not in view.to_json()
    with rec.session(
        "hidden",
        path=tmp_path / "private.jsonl",
        capture_policy=rec.CapturePolicy(inputs=False),
    ):
        _, hidden = pmt.biophysics.characterize_protein(
            mapped, form=form, exposure=report.exposure, return_recorda=True
        )
    assert len(hidden.operations) == 1 and form.form_id not in hidden.to_json()


def test_exposure_pairs_each_reference_position_once_and_keeps_the_raw_evidence(mapped):
    import pyunitwizard as puw

    b = pmt.biophysics
    scale = {"ALA": "129 angstrom**2"}
    options = {"reference_areas": scale, "source": "Tien et al. Table 1 excerpt"}
    history = f.review_coordinate_evidence(
        mapped, system_id=study.SYSTEM_ID, records=study.witnesses()
    )
    full = b.review_exposure(mapped, **options)
    declared = b.review_exposure(history, observed_only=True, **options)
    assert full.structure.series is mapped.series
    assert declared.for_structure(0).for_group(249).area_issue == "unknown_coordinates"
    assert declared.for_structure(0).for_group(249).residue.sasa is not None
    assert (
        declared.for_structure(0).for_group(254).coordinates.records[0]
        is history.records[-1]
    )
    assert declared.region_for_group(5).coverage == 1 / 5
    assert declared.region_for_group(5).total_area is None

    def compare(exposure, chain):
        return b.compare_exposure(
            exposure,
            structure_index=0,
            reference_structure_index=0,
            chain_index=chain,
            reference_chain_index=1 - chain,
        )

    assert compare(full, 0).area_groups == (5, 0)
    limited = compare(declared, 0)
    assert limited.area_groups == limited.relative_groups == (5,)
    assert [r.group_index for r in limited.unpaired_reference] == [248]
    assert limited.for_group(5).reference.group_index == 254
    assert limited.for_group(0).delta_area is None
    assert limited.mean_delta_relative == pytest.approx(0.003900608, abs=1e-6)
    reverse = compare(declared, 1)
    assert reverse.for_group(248) is None
    assert reverse.for_group(254).query.relative == 0
    assert reverse.mean_delta_relative == -limited.mean_delta_relative
    assert puw.are_close(reverse.total_delta_area, -limited.total_delta_area)
    conflict = replace(
        history.records[2], source="synthetic disagreement", origin="reconstructed"
    )
    disputed = f.review_coordinate_evidence(
        mapped, system_id=history.system_id, records=(*history.records, conflict)
    )
    changed = b.review_exposure(disputed, observed_only=True, **options)
    assert changed.for_structure(0).for_group(5).area_issue == "conflicting_coordinates"
    assert compare(changed, 0).area_groups == ()


def test_numbering_ambiguity_and_source_disagreement_do_not_reassign_a_chain(
    original, mapped
):
    declaration = deepcopy(original[3])
    rows = declaration["chains"]["B"]
    rows[2].update(author_sequence_id="9", insertion_code="A")
    rows[3].update(author_sequence_id="9")
    review = check(mapped, declaration)
    copy = review.for_chain(1)
    assert [r.deposit_index for r in copy.for_label("9", numbering="author")] == [3, 6]
    assert copy.for_label("9", numbering="author", insertion_code="A") == (
        copy.rows[2],
    )
    assert copy.for_label("3", numbering="label") == (copy.rows[2],)
    rows[3]["name"] = "GLY" if rows[3]["name"] != "GLY" else "ALA"
    different = check(mapped, declaration)
    assert different.for_chain(1).issue == "different_sequence"
    assert different.for_group(254) is None
    assert different.for_group(5).reference_position == 6
    assert copy.rows[3].name != rows[3]["name"]
    with pytest.raises(ValueError, match="repeated loaded"):
        check(
            replace(
                mapped,
                placements=(
                    mapped.placements[0],
                    replace(mapped.placements[1], chain_id="A"),
                ),
            ),
            declaration,
        )


def test_explicit_deposit_offset_and_withheld_mismatch(original, mapped):
    declaration = deepcopy(original[3])
    for chain, rows in declaration["chains"].items():
        declaration["chains"][chain] = [
            dict(row, reference_index=i) for i, row in enumerate(rows[4:248])
        ]
    assert check(mapped, declaration).for_chain(0).issue == "different_length"
    clipped = check(mapped, declaration, reference_start=4)
    assert clipped.for_position(3) == (None, None)
    assert clipped.for_position(248) == (None, None)
    assert clipped.for_group(5).deposit_index == 2
    assert clipped.for_group(0) is None
    assert (
        check(mapped, declaration, reference_start=3).for_chain(0).issue
        == "different_sequence"
    )


def test_real_deposit_operation_reopens_with_provider_and_excludes_identifiers(
    original, mapped, tmp_path
):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    path = tmp_path / "document.jsonl"
    with rec.session("review", path=path):
        result, view = check(mapped, original[3], return_recorda=True)
    assert rec.inspect_operation(path, view.operation_id) == view
    parent = view.operations[0]
    output = parent["outputs"]["deposit"]
    assert (
        output["provider"] == "molsysmt.convert" and output["converted_sequences"] == 1
    )
    assert output["placements"] == {"gap": 1, "identical": 497}
    assert (
        parent["inputs"]["source"] == result.source
        and original[1] not in view.to_json()
    )


def test_pdb_declaration_without_author_numbers_preserves_both_5ip4_copies():
    from importlib.resources import files

    msm = pytest.importorskip("molsysmt")
    system, form, _ = load_5ip4()
    env = f.project_family_environment(
        system, None, reference_sequence=form.sequence, selection=[298, 378, 379]
    )
    path = verified_path(files("molsysmt.data.pdb").joinpath("5ip4.pdb"), PDB_DIGEST)
    result = f.review_deposited_sequence(
        env, msm.topology.get_deposited_sequence(path), source="5IP4 SEQRES"
    )
    assert [r.placement.chain_id for r in result.chains] == ["D", "E"]
    left, right = result.for_position(84)
    assert left.numbering_status == right.numbering_status == "unavailable"
    assert left.status == "gap" and right.group_index == 379
    assert result.for_chain(3).for_label("335", numbering="author") == ()
