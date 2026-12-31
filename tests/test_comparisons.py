"""Public comparisons consume reported numbers and retain the original axes."""

from dataclasses import replace

import pytest

import proteinmt as pmt

b, v = pmt.biophysics, pmt.variant
REF = v.ProteinForm("ref", "ACDEF", "case", "intact", "state A")
ALT = replace(REF, form_id="alt", sequence="ACDDF")
LABELS = b.PositionLabels(
    reference=REF,
    source="deposit",
    endpoint="signal",
    labels=(1, 0, None, 1, 0),
    conditions="buffer 1",
)
SCORES = b.PositionProfile(
    method="A@1",
    endpoint="signal",
    scale="index",
    effective_sequence=REF.sequence,
    values=(1, 1, 0, 3, 2),
    conditions="buffer 1",
)


def compare(*profiles, direction=True):
    return b.compare_position_profiles(
        LABELS, iter(profiles), higher_is_positive=direction
    )


def test_ties_and_noncontiguous_support_preserve_original_positions_and_input_order():
    second = replace(
        SCORES,
        method="B@2",
        effective_sequence="ACDF",
        source_positions=(0, 1, 2, 4),
        values=(0, 1, 3, None),
    )
    result = compare(SCORES, second, SCORES)
    assert result.shared_positions == (0, 1) and result.shared_positives == 1
    assert not result.shared_issues
    a, other, repeated = result.rows
    assert repeated == a and a.review.profile is SCORES
    assert a.positions == (0, 1, 3, 4) and a.auroc == 0.625
    assert a.shared_auroc == 0.5 and other.shared_auroc == other.auroc == 0
    reverse = compare(SCORES, second, direction=False)
    assert reverse.rows[0].auroc == 0.375 and reverse.rows[1].shared_auroc == 1
    assert not a.issues and not other.issues


@pytest.mark.parametrize(
    "change,reason",
    [
        ({"effective_sequence": "ACEEF"}, "different_sequence"),
        ({"endpoint": "other"}, "different_endpoint"),
        ({"conditions": None}, "unknown_conditions"),
        ({"conditions": "other"}, "different_conditions"),
        ({"values": (None, None, 3, None, None)}, "no_labelled_scores"),
    ],
)
def test_abstaining_profile_remains_in_the_denominator(change, reason):
    result = compare(SCORES, replace(SCORES, **change))
    assert result.shared_issues == ("no_shared_labels",)
    first, second = result.rows
    assert first.auroc is not None and first.shared_auroc is None
    assert second.issues == (reason,) and not second.positions
    assert second.auroc is second.shared_auroc is None


def test_single_class_on_intersection_only():
    a = replace(SCORES, values=(3, 1, None, 2, None))
    c = replace(SCORES, values=(2, None, None, 1, 0))
    result = compare(a, c)
    assert result.shared_issues == ("single_class",)
    assert all(row.auroc == 1 and row.shared_auroc is None for row in result.rows)
    only = compare(replace(SCORES, values=(1, None, None, 2, None)))
    assert only.rows[0].issues == ("single_class",)


def test_binary_labels_and_score_direction_are_explicit():
    for labels in [(1,), (0, 1, 2, 1, 1), (0, 1, True, 1, None), (0, 1, 1.0, 1, 0)]:
        with pytest.raises(ValueError):
            replace(LABELS, labels=labels)
    with pytest.raises(TypeError):
        compare(SCORES, direction=1)
    with pytest.raises(ValueError):
        compare()
    with pytest.raises(TypeError):
        compare("A")
    with pytest.raises(TypeError):
        b.compare_position_profiles(LABELS, {SCORES}, higher_is_positive=True)


def ddg(value, kind="measurement", **options):
    fields = dict(
        source="row",
        kind=kind,
        states="F and U",
        conditions="buffer A",
        order="alternate_minus_reference",
        process="folding",
        value=value,
    )
    return b.review_folding_ddg(REF, ALT, **(fields | options))


def test_paired_error_support_keeps_zero_missing_and_different_conditions():
    import pyunitwizard as puw

    zero = ddg("0 kJ/mol")
    measured = ddg("1 kcal/mol")
    estimate = ddg("4 kJ/mol", "prediction")
    other = ddg("-1 kJ/mol", "prediction", conditions="buffer B")
    result = b.compare_folding_predictions(
        iter([zero, measured, measured, measured]),
        {
            "a": iter([estimate, estimate, None, other]),
            "b": [None, estimate, estimate, estimate],
        },
    )
    assert result.shared_indices == (1,)
    assert result.measurements == (zero, measured, measured, measured)
    a, c = result.methods
    assert result.for_method("a") is a
    assert a.issues == ((), (), ("missing_prediction",), ("different_conditions",))
    assert a.comparisons[2] is None and a.comparisons[3].prediction is other
    assert a.available.indices == (0, 1) and c.available.indices == (1, 2, 3)

    def kj(value):
        return puw.get_value(value, to_unit="kJ/mol")

    assert kj(a.available.mean_absolute_error) == pytest.approx(2.092)
    assert kj(a.available.bias) == pytest.approx(1.908)
    for method in result.methods:
        assert method.shared.indices == (1,)
        assert kj(method.shared.bias) == pytest.approx(-0.184)
        assert kj(method.shared.mean_absolute_error) == pytest.approx(0.184)
        assert kj(method.shared.zero_change_mae) == pytest.approx(4.184)
    with pytest.raises(KeyError):
        result.for_method("other")


def test_missing_methods_bounds_and_reversed_roles_produce_no_errors():
    actual = ddg("1 kJ/mol")
    limit = ddg("3 kJ/mol", "prediction", relation="<")
    wrong = b.compare_folding_predictions(
        [actual, limit], {"a": [limit, actual], "b": [None, None]}
    )
    assert set(wrong.methods[0].issues[1]) >= {
        "expected_measurement",
        "expected_prediction",
    }
    assert wrong.methods[0].issues[0] == ("bounded_value",)
    for row in wrong.methods:
        assert not row.shared.indices
        assert (
            row.shared.bias
            is row.shared.mean_absolute_error
            is row.shared.zero_change_mae
            is None
        )


def test_bad_panel_axes_fail_before_pairing():
    actual = ddg("1 kJ/mol")
    for records, series in (
        ([], {"a": []}),
        ([actual], {}),
        ([actual], {"a": []}),
        ([actual], {" ": [None]}),
    ):
        with pytest.raises(ValueError):
            b.compare_folding_predictions(records, series)
    for records, series in (
        ([None], {"a": [None]}),
        ([actual], {"a": {None}}),
        ([actual], [actual]),
    ):
        with pytest.raises(TypeError):
            b.compare_folding_predictions(records, series)
    conflict = replace(
        actual, forms=v.compare_forms(REF, replace(ALT, processing="changed"))
    )
    with pytest.raises(ValueError, match="inconsistent"):
        b.compare_folding_predictions([actual], {"a": [conflict]})


def test_journals_preserve_support_and_exclusions_without_vectors(tmp_path):
    rec = pytest.importorskip("recorda")
    if not hasattr(rec, "call"):
        pytest.skip("requires recorda.call")
    path = tmp_path / "panels.jsonl"
    actual, estimate = ddg("1 kJ/mol"), ddg("0 kJ/mol", "prediction")
    with rec.session("review", path=path):
        result, a = b.compare_position_profiles(
            LABELS, iter([SCORES]), higher_is_positive=True, return_recorda=True
        )
        panel, c = b.compare_folding_predictions(
            [actual], {"one": [estimate], "two": [None]}, return_recorda=True
        )
    assert result.rows[0].auroc == 0.625
    assert not panel.shared_indices
    for record in (a, c):
        assert rec.inspect_operation(path, record.operation_id) == record
        assert REF.sequence not in record.to_json()
    assert a.operations[0]["inputs"]["methods_omitted"] is True
    assert a.operations[0]["outputs"]["comparison"]["shared_positions"] == [0, 1, 3, 4]
    assert a.operations[0]["outputs"]["comparison"]["shared_auroc"] == [0.625]
    assert c.operations[0]["inputs"]["method_1"] == "two"
    assert c.operations[0]["outputs"]["panel"]["exclusions"] == {
        "missing_prediction": 1
    }
    assert c.operations[0]["outputs"]["panel"]["available"] == [1, 0]
    with rec.session(
        "omit",
        path=tmp_path / "limits.jsonl",
        capture_policy=rec.CapturePolicy(inputs=False),
    ):
        _, hidden = b.compare_position_profiles(
            LABELS, [SCORES] * 33, higher_is_positive=True, return_recorda=True
        )
        _, large = b.compare_folding_predictions(
            [actual] * 129, {"one": [None] * 129}, return_recorda=True
        )
    assert not hidden.operations[0]["inputs"] and "deposit" not in hidden.to_json()
    assert hidden.operations[0]["outputs"]["comparison"]["shared_auroc"] is None
    assert large.operations[0]["outputs"]["panel"]["shared_indices"] == []
