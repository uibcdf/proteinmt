"""Use reciprocal maps and real journals for supplied proteoform reports."""

from dataclasses import replace

import pytest

import proteinmt as pmt

v = pmt.variant
REF = v.ProteinForm("r", "ACDE", "panel", "intact", "one")
ALT = replace(REF, form_id="a", sequence="ACDF")
READOUT = v.Readout("assay", "ratio", "buffer A", "relative")
PAIR = v.VariantObservation(
    v.Reading("left", "r", READOUT, 100.125, None),
    v.Reading("right", "a", READOUT, 101.125, None),
)


@pytest.fixture(scope="module")
def provider():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")


def test_both_axes_localization_and_ambiguity_are_independent(provider):
    precursor = replace(REF, sequence="MACCDE")
    mature = replace(ALT, processing="processed")
    cut = v.ProteoformFeature(precursor, "table-1", "processing", "removed", ((0, 1),))
    alternatives = v.ProteoformFeature(
        precursor, "table-2", "modification", "reported", ((2, 3), (4, 5)), 0.35
    )
    segment = v.ProteoformFeature(mature, "table-3", "isoform", "segment", ((2, 4),))
    result = v.compare_proteoforms(
        precursor, mature, features=[cut, alternatives, segment, cut]
    )
    removed, ambiguous, unique, back, repeated = result.feature_placements
    assert repeated == removed and removed.feature is cut
    assert removed.other_positions == (None,) and removed.issues == ("gap",)
    assert ambiguous.issues == ("alternative_localization", "ambiguous")
    assert unique.issues == ("alternative_localization",)
    assert unique.other_positions == (2,) and unique.feature is ambiguous.feature
    assert unique.feature.occupancy == 0.35 and unique.other_form is mature
    assert back.other_positions == (4, 5)
    assert back.pair_status == ("identical", "substitution")
    assert back.other_form is precursor
    assert result.issues == ("ambiguous_correspondence",)
    assert result.forms.differences == ("sequence", "processing")
    assert mature.chemical_state == "one"


def test_noncontiguous_unresolved_and_unevaluated_maps(provider):
    site = v.ProteoformFeature(REF, "table", "isoform", "span", ((1, 3),))
    extended = replace(ALT, sequence="ACGDE")
    (placement,) = v.compare_proteoforms(
        REF, extended, features=[site]
    ).feature_placements
    assert placement.other_positions == (1, 3)
    assert placement.issues == ("discontinuous",)
    limited = v.compare_proteoforms(REF, ALT, features=[site], max_alignment_cells=1)
    (blocked,) = limited.feature_placements
    assert blocked.other_positions == (None, None)
    assert blocked.issues == ("alignment_cell_budget",)
    uncertain = replace(REF, sequence="ACXE")
    result = v.compare_proteoforms(
        uncertain, ALT, features=[replace(site, form=uncertain)]
    )
    assert "unresolved_sequence" in result.feature_placements[0].issues


def test_form_contrasts_survive_other_context_changes(provider):
    def compare(form, **options):
        return v.compare_proteoforms(REF, form, **options)

    complete = compare(ALT)
    limited = compare(ALT, max_alignment_cells=1)
    result = v.assess_variant_effects(
        REF, [complete, limited, ALT], readout=READOUT, observations=[PAIR] * 3
    )
    first, second, third = result.rows
    assert [row.difference for row in result.observed] == [1, 1, 1]
    assert first.substitution is complete.changes[0] and first.substitution_issues == ()
    assert second.substitution is third.substitution is None
    assert second.substitution_issues == ("alignment_cell_budget",)
    assert third.substitution_issues == ("missing_sequence_comparison",)
    for form, issue in (
        (replace(ALT, chemical_state="other"), "different_chemical_state"),
        (replace(ALT, sequence="AGDF"), "no_single_substitution"),
        (replace(ALT, sequence="ACE"), "no_single_substitution"),
    ):
        (row,) = v.assess_variant_effects(
            REF, [compare(form)], readout=READOUT, observations=[PAIR]
        ).observed
        assert row.difference == 1 and row.substitution is None
        assert row.substitution_issues == (issue,)


def test_record_reopens_with_children_sources_and_partial_results(provider, tmp_path):
    recorda = pytest.importorskip("recorda")
    path = tmp_path / "variants.jsonl"
    event = v.ProteoformFeature(REF, "table-1", "isoform", "reported span", ((1, 3),))
    with recorda.session("variants", path=path):
        with recorda.call("outer", return_recorda=True) as outer:
            pair, maps = v.compare_proteoforms(
                REF, ALT, features=[event], return_recorda=True
            )
            native = v.assess_variant_effects(
                REF, [pair], readout=READOUT, observations=[PAIR]
            )
            result, view = v.assess_variant_effects(
                REF,
                [pair, ALT],
                readout=READOUT,
                observations=[PAIR, replace(PAIR, alternate_reading=None)],
                return_recorda=True,
            )
    assert native.rows == result.observed
    for record in (maps, view):
        assert recorda.inspect_operation(path, record.operation_id) == record
        assert record.operations[0]["parent_id"] == outer.record.operation_id
        assert "100.125" not in record.to_json()
        assert REF.sequence not in record.to_json()
    assert maps.operations[0]["inputs"]["feature_source_0"] == "table-1"
    assert maps.operations[0]["outputs"]["comparison"]["features"] == 1
    assert (
        sum(
            op["name"] == "molsysmt.topology.get_invariant_sequence_pairs"
            for op in maps.operations
        )
        == 2
    )
    summary = view.operations[0]["outputs"]["effects"]
    assert summary["observed"] == 1 and summary["occurrences"] == 2
    inputs = view.operations[0]["inputs"]
    assert inputs["reference_source_0"] == inputs["reference_source_1"] == "left"
    assert (
        inputs["alternate_source_0"] == "right" and "alternate_source_1" not in inputs
    )
    assert summary["alternate_issues"] == {"missing_reading": 1}
    assert len(view.operations) == 1


def test_recording_policy_bounded_summary_and_failure(tmp_path, monkeypatch):
    recorda = pytest.importorskip("recorda")
    monkeypatch.setenv("RECORDA_JOURNAL_DIR", str(tmp_path))
    options = dict(readout=READOUT, observations=[PAIR] * 33, return_recorda=True)
    with pytest.raises(TypeError, match="return_recorda"):
        v.compare_proteoforms(REF, ALT, return_recorda=1)
    native, private = v.assess_variant_effects(REF, [ALT] * 33, **options)
    assert len(native.rows) == 33
    assert private.operations[0]["inputs"]["sources_omitted"] is True
    with recorda.session(
        "counts",
        path=tmp_path / "counts.jsonl",
        capture_policy=recorda.CapturePolicy(inputs=False),
    ):
        _, counts = v.assess_variant_effects(
            REF, [ALT], readout=READOUT, observations=[PAIR], return_recorda=True
        )
    assert counts.operations[0]["outputs"]["effects"]["observed"] == 1
    assert not counts.operations[0]["inputs"] and "right" not in counts.to_json()
    generated, view = v.assess_variant_effects(
        REF,
        iter([ALT]),
        readout=READOUT,
        observations=iter([PAIR]),
        return_recorda=True,
    )
    assert generated.observed[0].observation is PAIR
    assert view.operations[0]["inputs"]["sources_omitted"] is True
    assert private == recorda.inspect_operation(
        private.journal_path, private.operation_id
    )
    for name, policy in (
        ("hidden", recorda.CapturePolicy(inputs=False, outputs=False)),
        ("excluded", recorda.CapturePolicy(profiles=("other",))),
    ):
        with recorda.session(
            name, path=tmp_path / (name + ".jsonl"), capture_policy=policy
        ):
            result, view = v.assess_variant_effects(REF, [ALT] * 33, **options)
        assert result == native
        if name == "excluded":
            assert view.status == "excluded_by_policy"
        else:
            assert view.operations and all(
                not op["inputs"] and not op["outputs"] for op in view.operations
            )
    path = tmp_path / "failed.jsonl"
    with recorda.session("failure", path=path):
        with pytest.raises(ValueError, match="one observation"):
            v.assess_variant_effects(REF, [ALT], **options)
    (failed,) = recorda.inspect(path).operations
    assert recorda.inspect_operation(path, failed["id"]).status == "failed"
