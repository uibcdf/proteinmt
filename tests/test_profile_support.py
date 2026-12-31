"""Review position support, label corrections and paired protein panels."""

from dataclasses import replace
from statistics import fmean

import pytest

import proteinmt as pmt

b = pmt.biophysics
f = pmt.family
A = b.PositionProfile(
    method="baseline v1",
    endpoint="mark",
    scale="index",
    effective_sequence="ACDE",
    values=(0, 1, 4, 3),
)
B = replace(A, method="other v2", values=(1, 0, 4, None))


def compare(name="a", first=A, second=B, *, labels=(1, 0, None, 1), direction=True):
    source = b.PositionLabels(
        reference=pmt.variant.ProteinForm(name, "ACDE", None, None, None),
        endpoint="mark",
        labels=labels,
        source="annotation v1",
    )
    return b.compare_position_profiles(
        source, [first, second], higher_is_positive=direction
    )


def test_read_positions_including_unlabelled_excluded_and_incompatible():
    result = compare()
    zero = result.for_position(0)
    assert zero.scores[0].value == 0 and zero.shared
    assert zero.eligible == (True, True)
    masked = result.for_position(2)
    assert masked.label is None and masked.eligible == (False, False)
    assert masked.scores[1].value == 4 and not masked.shared
    assert result.for_position(3).scores[1].status == "unscored"
    clipped = result.for_interval(1, 4)
    assert clipped.positions == (1, 2, 3) and clipped.scored == (3, 2)
    assert clipped.labelled == 2 and clipped.shared_positions == (1,)
    assert clipped.shared_positives == 0
    assert result.for_interval(0, 4).shared_positions == result.shared_positions
    shorter = replace(
        B, effective_sequence="AE", source_positions=(0, 3), values=(0, 1)
    )
    assert compare(second=shorter).for_position(1).scores[1].status == "excluded"
    mismatch = compare(second=replace(B, conditions="other", endpoint="different"))
    row = mismatch.for_position(0)
    assert row.scores[1].status == "scored" and row.eligible == (True, False)
    assert "different_endpoint" in mismatch.rows[1].issues
    with pytest.raises(TypeError, match="integer"):
        result.for_position(False)
    for bounds in [(-1, 2), (1, 1), (1, 5)]:
        with pytest.raises(ValueError, match="interval"):
            result.for_interval(*bounds)


def test_label_correction_preserves_scores_and_reports_coverage_separately():
    original = compare()
    revised = replace(original.reference, source="v2", labels=(0, None, 1, None))
    change = b.review_label_revision(original, revised)
    assert change.before is original and change.after.reference is revised
    assert change.added == (2,) and change.withdrawn == (1, 3)
    assert change.reclassified == change.retained == (0,)
    assert change.gained == (2,) and change.lost == (1,)
    assert original.reference.labels == (1, 0, None, 1)
    assert change.after.shared_positions == (0, 2)
    assert [r.shared_auroc for r in change.after.rows] == [1, 1]
    assert [r.shared_auroc for r in original.rows] == [0, 1]
    assert change.after.rows[0].review.profile is A
    assert change.after.rows[1].review.profile is B
    single = b.review_label_revision(original, replace(revised, labels=(1, 1, 1, 1)))
    assert single.after.shared_issues == ("single_class",)
    assert single.after.rows[0].shared_auroc is None
    restored = b.review_label_revision(change.after, original.reference)
    assert restored.after == original and restored.added == change.withdrawn
    for invalid in (
        replace(revised, reference=replace(revised.reference, processing="other")),
        replace(revised, conditions="other"),
        replace(revised, endpoint="other"),
    ):
        with pytest.raises(ValueError, match="same"):
            b.review_label_revision(original, invalid)


def test_family_partition_keeps_bridges_absences_and_exact_letter_matches_separate():
    inventory = {"A": ["x"], "B": iter(["x", "y"]), "C": ["y"], "x": ["z"], "D": []}
    letters = {"A": "AE", "B": "AD", "C": "AG", "D": "AC", "x": "AC"}
    result = f.review_family_partition(
        inventory,
        source="release 1",
        development=["A", "D"],
        evaluation=["C", "x", "B"],
        sequences=letters,
    )
    inventory["A"].clear()
    letters.clear()
    assert result.blocks == (("A", "B", "C"), ("x",))
    assert result.block_for("D") is None and result.unassigned == ("D",)
    assert result.shared_blocks == (result.block_for("C"),)
    assert result.shared_sequences == (("D", "x"),)
    assert result.issues == ("missing_families", "shared_families", "shared_sequences")
    assert result.annotations["A"] == {"x"} and result.sequences["A"] == "AE"
    with pytest.raises(KeyError):
        result.block_for("absent")
    unknown = f.review_family_partition({"A": [], "B": []}, source="test")
    assert unknown.blocks == () and unknown.shared_blocks is None
    assert unknown.shared_sequences is unknown.repeated_sequences is None
    assert unknown.issues == (
        "unknown_development",
        "missing_families",
        "unknown_sequences",
    )


@pytest.mark.parametrize(
    "change",
    [
        {"development": ["A"]},
        {"evaluation": ["A"]},
        {"development": [], "evaluation": ["A", "B"]},
        {"development": ["A"], "evaluation": ["A", "B"]},
        {"development": ["A", "A"], "evaluation": ["B"]},
        {"development": ["A"], "evaluation": ["C"]},
        {"sequences": {"A": "AA"}},
        {"sequences": {"A": "AA", "B": "-"}},
        {"annotations": {}},
        {"annotations": {"A": "family"}},
        {"annotations": {"A": [""]}},
        {"annotations": {"A": ["z", "z"]}},
    ],
)
def test_incomplete_inventories_do_not_pass_as_clean_splits(change):
    request = {"annotations": {"A": ["x"], "B": ["z"]}, "source": "v1", **change}
    with pytest.raises((TypeError, ValueError)):
        f.review_family_partition(**request)


def test_paired_protein_and_family_means_with_unscored_bridge_and_reordered_methods():
    cases = [
        compare("a"),
        compare("b", B, A),
        compare("c", direction=True, labels=(0, 1, 1, None)),
        compare("d", labels=(1, 1, 1, 1)),
        compare("e", labels=(1, 0, 1, 0)),
    ]
    # d links a and b even though d lacks a two-class contrast. e is unannotated.
    inventory = {"a": ["x"], "b": ["y"], "c": ["z"], "d": ["x", "y"], "e": []}
    split = f.review_family_partition(inventory, source="release 3")
    result = b.compare_profile_panel(iter(cases), baseline=A.method, partition=split)
    assert result.other == B.method and result.excluded == ("d",)
    assert result.repeated_sequences == (("a", "b", "c", "d", "e"),)
    assert result.for_protein("d") is cases[3]
    assert result.shared_positions == 13
    with pytest.raises(KeyError):
        result.for_protein("absent")
    assert result.by_protein.proteins == 4
    assert result.by_annotated_protein.proteins == result.by_family.proteins == 3
    assert result.by_annotated_protein.difference == pytest.approx((1 + 1 - 0.5) / 3)
    left, right = result.by_family.units
    assert left.proteins == ("a", "b") and right.proteins == ("c",)
    assert result.by_family.difference == 0.25
    assert result.by_family.omission_range == (-0.5, 1)
    for summary in (result.by_protein, result.by_annotated_protein, result.by_family):
        for unit in summary.units:
            assert unit.without_difference == pytest.approx(
                fmean(u.difference for u in summary.units if u != unit)
            )
    reversed_panel = b.compare_profile_panel(
        reversed(cases), baseline=B.method, partition=split
    )
    assert reversed_panel.by_family.difference == -result.by_family.difference
    assert reversed_panel.by_protein.difference == -result.by_protein.difference


def test_development_bridge_links_evaluation_members_without_contributing_a_score():
    split = f.review_family_partition(
        {"a": ["x"], "b": ["y"], "only in development": ["x", "y"]},
        source="linked inventory",
        development=["only in development"],
        evaluation=["a", "b"],
        sequences={"a": "ACDE", "b": "ACDE", "only in development": "KLM"},
    )
    panel = b.compare_profile_panel(
        [compare(), compare("b")], baseline=A.method, partition=split
    )
    assert panel.partition.issues == ("shared_families",)
    assert panel.partition.shared_sequences == ()
    assert panel.repeated_sequences == (("a", "b"),)
    assert panel.by_protein.proteins == 2
    (unit,) = panel.by_family.units
    assert unit.proteins == ("a", "b") and unit.difference == 1
    assert unit.without_difference is None


def test_do_not_treat_single_class_or_absent_families_as_zero():
    missing = compare(second=replace(B, values=(None,) * 4))
    result = b.compare_profile_panel([missing], baseline=A.method)
    assert result.by_protein.difference is None and result.by_protein.units == ()
    assert result.by_family is result.by_annotated_protein is None
    assert result.excluded == ("a",)
    split = f.review_family_partition({"a": []}, source="v1")
    result = b.compare_profile_panel([compare()], baseline=A.method, partition=split)
    assert result.by_protein.difference == 1 and result.by_family.difference is None
    assert result.by_protein.omission_range is None
    assert result.by_protein.units[0].without_difference is None


def test_panel_rejects_drift_in_population_methods_and_reference():
    for cases in (
        [],
        [compare(), compare()],
        [compare(), compare("b", direction=False)],
        [compare(second=A)],
        [compare(), compare("b", second=replace(B, method="other v3"))],
        [compare(), compare("b", second=replace(B, scale="other"))],
        [compare(), compare("b", second=replace(B, conditions="other"))],
    ):
        with pytest.raises(ValueError):
            b.compare_profile_panel(cases, baseline=A.method)
    for inventory, letters in [({"b": []}, None), ({"a": []}, {"a": "AAAA"})]:
        split = f.review_family_partition(inventory, source="v1", sequences=letters)
        with pytest.raises(ValueError):
            b.compare_profile_panel([compare()], baseline=A.method, partition=split)
    with pytest.raises(TypeError):
        b.compare_profile_panel({"a": compare()}, baseline=A.method)
    with pytest.raises(ValueError):
        b.compare_profile_panel([compare()], baseline="unknown")


def test_reopen_panel_partition_and_nested_correction_with_policy(tmp_path):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    original = compare()
    revised = replace(
        original.reference, source="corrected v2", labels=(1, None, None, None)
    )
    path = tmp_path / "panels.jsonl"
    with rec.session("reading", path=path):
        split, s = f.review_family_partition(
            {"a": ["x"]}, source="crosswalk", return_recorda=True
        )
        result, p = b.compare_profile_panel(
            [original], baseline=A.method, partition=split, return_recorda=True
        )
        change, c = b.review_label_revision(original, revised, return_recorda=True)
    for record in (s, p, c):
        assert rec.inspect_operation(path, record.operation_id) == record
        assert A.effective_sequence not in record.to_json()
    assert (
        s.operations[0]["outputs"]["partition"]["provider"]
        == "networkx.connected_components"
    )
    assert (
        p.operations[0]["outputs"]["panel"]["family_difference"]
        == result.by_family.difference
    )
    parent, child = c.operations
    assert parent["outputs"]["revision"]["issues_after"] == ["single_class"]
    assert child["name"] == "proteinmt.biophysics.compare_position_profiles"
    assert child["parent_id"] == c.operation_id
    assert change.after.shared_positions == (0,)
    with rec.session(
        "counts",
        path=tmp_path / "private.jsonl",
        capture_policy=rec.CapturePolicy(inputs=False),
    ):
        _, hidden = b.compare_profile_panel(
            [original], baseline=A.method, partition=split, return_recorda=True
        )
        _, revised = b.review_label_revision(original, revised, return_recorda=True)
    for view in hidden, revised:
        for secret in (
            A.method,
            B.method,
            "annotation v1",
            "crosswalk",
            "corrected v2",
        ):
            assert secret not in view.to_json()


def test_failed_family_partition_and_excluded_panel(tmp_path):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    original = compare()
    path = tmp_path / "failed.jsonl"
    with rec.session("invalid", path=path):
        with pytest.raises(ValueError, match="disjoint"):
            f.review_family_partition(
                {"a": ["x"]},
                source="crosswalk",
                development=["a"],
                evaluation=["a"],
                return_recorda=True,
            )
    (op,) = rec.inspect(path).operations
    assert (
        rec.inspect_operation(path, op["id"]).status == "failed" and not op["outputs"]
    )
    with rec.session(
        "filter",
        path=tmp_path / "filter.jsonl",
        capture_policy=rec.CapturePolicy(profiles=("none",)),
    ):
        result, record = b.compare_profile_panel(
            iter([original]), baseline=A.method, return_recorda=True
        )
    assert result.by_protein.proteins == 1
    assert record.status == "excluded_by_policy" and not record.operations
