"""Coordinate history is supplied independently of the family mapping."""

from dataclasses import replace

import pytest

import proteinmt as pmt

c, f = pmt.characterization, pmt.family


def environment():
    axis = c.PositionEvidence(
        "molsysmt.invariant_sequence_pairs@1",
        "control",
        "evaluated",
        "",
        (0, 1, 2, 3),
        (12, 13, 14),
        (None, 12, 13, None),
        ("gap", "identical", "substitution", "ambiguous"),
    )
    copy = f.ChainPlacement(c.ProteinPath((12, 13, 14), chain_index=2), axis, None, "D")
    context = c.SurfaceContext(30, 0, 0, False, 0, ())
    frames = tuple(
        c.EnvironmentReport(
            c.RegionReport(i, (), (), (), 0, "protein"), context, (), ()
        )
        for i in (2, 1, 2)
    )
    return f.FamilyEnvironment(
        family=None,
        series=c.EnvironmentSeries(frames, None),
        placements=(copy,),
        rows=(),
        folding=(),
        reference_sequence="ACDE",
    )


ORIGINAL = f.CoordinateRecord(
    system_id="sample.1",
    source="source observation",
    structure_index=2,
    chain_index=2,
    reference_position=1,
    group_index=12,
    origin="observed",
)
ABSENT = replace(ORIGINAL, reference_position=0, group_index=None, origin="unavailable")
REBUILT = replace(ORIGINAL, origin="reconstructed", source="illustrative history")


def read(env, *records, **kw):
    return f.review_coordinate_evidence(
        env, system_id="sample.1", records=iter(records), **kw
    )


def test_no_evidence_means_unknown_even_on_a_gap_and_distinct_frame_labels():
    env = environment()
    before = read(env)
    assert before.for_chain(2, structure_index=2).counts == {"unknown": 4}
    (first,) = before.for_position(0, structure_index=2)
    assert first.status == "gap" and first.origin == "unknown"
    current = read(env, ABSENT, REBUILT)
    assert current.for_chain(2, structure_index=1).counts == {"unknown": 4}
    interval = current.for_chain(2, start=0, stop=2, structure_index=2)
    assert interval.counts == {"unavailable": 1, "reconstructed": 1}
    assert interval.selected_counts == {}
    assert current.for_position(2, structure_index=2)[0].status == "substitution"
    assert current.for_position(3, structure_index=2)[0].status == "ambiguous"
    with pytest.raises(ValueError, match="structure_index"):
        current.for_position(0)
    with pytest.raises(ValueError, match="interval"):
        current.for_chain(2, start=2, stop=2, structure_index=1)
    with pytest.raises(TypeError):
        current.for_position(0, structure_index=True)
    with pytest.raises(ValueError):
        current.for_chain(5, structure_index=1)
    with pytest.raises(ValueError):
        current.for_chain(2, structure_index=9)


def test_conflicts_and_revision_scope_include_source_changes_and_withdrawals():
    env = environment()
    original = read(env, ORIGINAL, ABSENT)
    extra = replace(ORIGINAL, source="another source")
    corroborated = read(env, extra, ABSENT, ORIGINAL)
    revision = f.compare_coordinate_evidence(original, corroborated)
    assert len(revision.changes) == 1 and not revision.origin_changes
    assert not f.compare_coordinate_evidence(
        corroborated, read(env, ORIGINAL, ABSENT, extra)
    ).changes
    conflict = read(env, ORIGINAL, extra, REBUILT)
    assert conflict.for_chain(2, structure_index=2).counts == {
        "unknown": 3,
        "conflicting": 1,
    }
    diff = f.compare_coordinate_evidence(original, conflict)
    assert [(r.before.origin, r.after.origin) for r in diff.origin_changes] == [
        ("unavailable", "unknown"),
        ("observed", "conflicting"),
    ]
    assert original.for_position(1, structure_index=2)[0].origin == "observed"
    with pytest.raises(ValueError, match="same projection"):
        f.compare_coordinate_evidence(original, read(environment(), ORIGINAL))
    with pytest.raises(ValueError, match="same projection"):
        f.compare_coordinate_evidence(
            original, f.review_coordinate_evidence(env, system_id="other")
        )


@pytest.mark.parametrize(
    "change",
    [
        {"system_id": "other"},
        {"chain_index": 1},
        {"structure_index": 0},
        {"reference_position": 4},
        {"group_index": 14},
        {"reference_position": 2, "group_index": 13},
        {"reference_position": 3, "group_index": None, "origin": "unavailable"},
        {"reference_position": 0},
        {"group_index": None, "origin": "unavailable"},
    ],
)
def test_reject_wrong_copy_frame_or_pair(change):
    with pytest.raises(ValueError):
        read(environment(), replace(ORIGINAL, **change))


@pytest.mark.parametrize(
    "change",
    [
        {"source": " "},
        {"reference_position": True},
        {"structure_index": -1},
        {"origin": "guess"},
        {"group_index": None},
        {"origin": "unavailable"},
        {"chain_index": 0.5},
    ],
)
def test_record_axes_are_explicit(change):
    with pytest.raises((ValueError, TypeError)):
        replace(ORIGINAL, **change)


def test_reject_duplicate_witness_unordered_history_and_ambiguous_axes():
    env = environment()
    with pytest.raises(ValueError, match="duplicate source"):
        read(env, ORIGINAL, ORIGINAL)
    with pytest.raises(TypeError):
        f.review_coordinate_evidence(env, system_id="sample.1", records={ORIGINAL})
    with pytest.raises(ValueError, match="unique"):
        read(replace(env, placements=2 * env.placements))
    with pytest.raises(ValueError, match="axis"):
        first = env.placements[0]
        read(
            replace(
                env,
                placements=(
                    replace(
                        first,
                        positions=replace(first.positions, query_indices=(3, 2, 1, 0)),
                    ),
                ),
            )
        )


def test_unavailable_and_alternative_declarations_are_not_coordinate_evidence():
    env = environment()
    declaration = {
        "schema": "molsysmt.deposited_sequence@1",
        "status": "unavailable",
        "chains": {},
    }
    absent = f.review_deposited_sequence(env, declaration, source="none")
    assert absent.for_chain(2).issue == "missing_declaration"
    assert absent.for_position(1) == (None,)
    row = {
        "reference_index": 0,
        "label_sequence_id": "8",
        "pdb_sequence_id": None,
        "author_sequence_id": None,
        "insertion_code": None,
        "name": None,
        "alternative_names": ["ASP", "ASN"],
        "numbering_status": "ambiguous",
    }
    declared = {**declaration, "status": "available", "chains": {"D": [row]}}
    copy = f.review_deposited_sequence(env, declared, source="control").for_chain(2)
    assert copy.issue == "alternative_monomers"
    assert copy.for_label("8", numbering="label") == copy.rows
    assert copy.rows[0].reference_position is None and copy.rows[
        0
    ].alternative_names == ("ASP", "ASN")
    assert copy.for_label("8", numbering="pdb") == ()
    with pytest.raises(ValueError):
        copy.for_label("8", numbering="label", insertion_code="B")
    with pytest.raises(TypeError):
        absent.for_chain(True)
    with pytest.raises(ValueError):
        absent.for_chain(0)
    for change in [
        {"reference_index": 1},
        {"author_sequence_id": "3"},
        {"numbering_status": "available"},
        {"numbering_status": "partial"},
        {
            "numbering_status": "partial",
            "author_sequence_id": "9",
            "pdb_sequence_id": "3",
        },
    ]:
        malformed = {**declared, "chains": {"D": [{**row, **change}]}}
        with pytest.raises(ValueError):
            f.review_deposited_sequence(env, malformed, source="bad")
    with pytest.raises(ValueError):
        f.review_deposited_sequence(env, {}, source="bad")


def test_recorded_history_keeps_axes_counts_and_omissions(tmp_path):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    path = tmp_path / "record.jsonl"
    env = environment()
    old = read(env, ABSENT)
    with rec.session("evidence", path=path):
        new, history = read(env, ABSENT, ORIGINAL, REBUILT, return_recorda=True)
        diff, revision = f.compare_coordinate_evidence(old, new, return_recorda=True)
        _, summary = c.summarize_structure(env.series, return_recorda=True)
    for view in [history, revision, summary]:
        assert rec.inspect_operation(path, view.operation_id) == view
        assert env.reference_sequence not in view.to_json()
    parent = history.operations[0]
    assert parent["inputs"]["sources_omitted"] is True
    output = parent["outputs"]["coordinates"]
    assert output["structure_indices"] == [2, 1] and output["unknown"] == 6
    assert output["origins"] == {"unavailable": 1, "conflicting": 1}
    assert (
        revision.operations[0]["outputs"]["revision"]["origin_changes"]
        == len(diff.origin_changes)
        == 1
    )
    private = tmp_path / "private.jsonl"
    with rec.session(
        "private", path=private, capture_policy=rec.CapturePolicy(inputs=False)
    ):
        _, hidden = f.compare_coordinate_evidence(old, new, return_recorda=True)
    assert (
        ORIGINAL.source not in hidden.to_json()
        and ORIGINAL.system_id not in hidden.to_json()
    )
    failure = tmp_path / "failed.jsonl"
    with rec.session("failure", path=failure):
        with pytest.raises(ValueError):
            read(env, replace(ORIGINAL, group_index=20), return_recorda=True)
    (op,) = rec.inspect(failure).operations
    assert rec.inspect_operation(failure, op["id"]).status == "failed"
