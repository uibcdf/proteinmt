"""Independent counting, alignment and support checks for F3."""

import subprocess
import sys
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

import pytest

from devguide.evidence.family_sampling_example import example_panel
from proteinmt.family import (
    AlignedRow,
    compare_conservation_profiles,
    get_conservation_profile,
    review_family_sampling,
)

LIMITS = {"min_observed": 1, "min_coverage": 0}


def _sample(rows):
    return get_conservation_profile(rows, reference="r0", count_by="sample")


def _comparison(before, after):
    return compare_conservation_profiles(before, after, **LIMITS)


def test_rebalance_changes_the_majority_without_changing_the_raw_counts():
    family, labels = example_panel()
    result = review_family_sampling(
        family, strata=labels, min_observed=3, min_coverage=0.75
    )
    labels.clear()
    assert result.before is result.after is family
    assert result.sampling.strata["s0"] == "A"
    assert result.sampling.weights["s0"] == Fraction(1, 3)
    assert sum(result.sampling.weights.values()) == result.sampling.n_strata == 3
    with pytest.raises(TypeError):
        result.sampling.weights["s0"] = 2
    assert [p.status for p in result.positions] == [
        "unchanged",
        "changed",
        "unchanged",
        "incomparable",
    ]
    changed = result.for_position(1)
    a, b = changed.before, changed.after
    assert a.column is b.column is family.columns[1]
    assert family.occurrence_columns[1].counts == {"C": 4, "S": 2}
    assert a.column.counts == {"C": 3, "S": 2}
    assert b.symbol_weights == {"C": 1, "S": 2}
    assert a.most_frequent == ("C",) and b.most_frequent == ("S",)
    assert b.most_frequent_fraction == Fraction(2, 3)
    assert b.reference_frequency == Fraction(1, 3)
    assert changed.delta_reference_frequency == Fraction(-4, 15)
    assert result.changed_occurrences(1) == ()
    assert result.for_position(0).delta_reference_frequency == 0
    sparse = result.for_position(3)
    assert sparse.before.column_index == sparse.after.column_index == 4
    assert sparse.before.coverage == Fraction(4, 5)
    assert sparse.after.coverage == Fraction(2, 3)
    assert sparse.after.observed_strata == sparse.after.observed_weight == 2
    assert sparse.after.issues == ("insufficient_coverage",)
    assert sparse.delta_reference_frequency is None
    assert family.columns[2].reference_position is None


def test_weights_stay_fixed_when_only_part_of_a_stratum_is_observed():
    rows = [
        AlignedRow("r0", "AC", "s0"),
        AlignedRow("r1", "AX", "s1"),
        AlignedRow("r2", "AS", "s2"),
    ]
    labels = {"s0": "a", "s1": "a", "s2": "b"}
    before = review_family_sampling(_sample(rows), strata=labels, **LIMITS)
    after = review_family_sampling(_sample(reversed(rows)), strata=labels, **LIMITS)
    site = before.for_position(1)
    assert site == after.for_position(1)
    assert site.before.most_frequent == ("C", "S")
    assert site.after.symbol_weights == {"C": Fraction(1, 2), "S": 1}
    assert site.after.observed_strata == 2
    assert site.after.coverage == Fraction(3, 4)
    assert site.after.reference_frequency == Fraction(1, 3)
    assert site.after.column.unresolved_count == 1


def test_equal_stratum_sizes_and_repeated_samples_preserve_estimates():
    family, labels = example_panel()
    for assignments in ({k: k for k in labels}, dict.fromkeys(labels, "one")):
        comparison = review_family_sampling(family, strata=assignments, **LIMITS)
        assert all(row.status == "unchanged" for row in comparison.positions)
    original = review_family_sampling(family, strata=labels, **LIMITS)
    no_repeat = review_family_sampling(
        _sample(family.rows[:-1]), strata=labels, **LIMITS
    )
    assert no_repeat.positions == original.positions


def test_panel_changes_keep_original_occurrences_and_coverage():
    family, _ = example_panel()
    smaller = _sample(r for r in family.rows if r.occurrence_id not in ("r2", "copy"))
    comparison = _comparison(family, smaller)
    assert comparison.changed_occurrences(1) == ("copy", "r2")
    assert comparison.for_position(0).status == "unchanged"
    change = comparison.for_position(1)
    assert change.after.most_frequent == ("C", "S")
    assert change.delta_reference_frequency == Fraction(-1, 10)
    assert _comparison(smaller, family).for_position(
        1
    ).delta_reference_frequency == Fraction(1, 10)
    raw = get_conservation_profile(family.rows, reference="r0")
    counted = _comparison(raw, family)
    assert counted.changed_occurrences(1) == ()
    assert counted.for_position(1).delta_reference_frequency == Fraction(-1, 15)


def test_insertion_shifts_columns_without_moving_residues():
    family, _ = example_panel()
    shifted = _sample(
        replace(r, aligned=r.aligned[:1] + "-" + r.aligned[1:])
        for r in reversed(family.rows)
    )
    result = _comparison(family, shifted)
    assert [p.after.column_index for p in result.positions] == [0, 2, 4, 5]
    for p in result.positions:
        assert p.status == "unchanged"
        assert result.changed_occurrences(p.reference_position) == ()


def test_realignment_tracks_the_original_position_even_when_letters_match():
    reference = AlignedRow("r0", "-AC", "s0")
    other = AlignedRow("r1", "AA-", "s1")
    before = _sample([reference, other])
    after = _sample([reference, replace(other, aligned="-AA")])
    result = _comparison(before, after)
    assert result.changed_occurrences(0) == ("r1",)
    assert result.for_position(0).status == "unchanged"
    assert result.changed_occurrences(1) == ("r1",)
    assert result.for_position(1).after.coverage == 1
    assert result.for_position(1).delta_reference_frequency == Fraction(-1, 2)


def test_failed_grouping_and_unresolved_reference_never_count_as_unchanged():
    rows = [AlignedRow("r0", "XA", "a"), AlignedRow("r1", "-A", "b")]
    family = _sample(rows)
    first = _comparison(family, family).for_position(0)
    assert first.status == "incomparable"
    assert (
        first.before.reference_frequency is first.after.most_frequent_fraction is None
    )
    assert first.after.coverage == 0 and first.after.most_frequent == ()
    assert first.after.issues == ("unresolved_reference", "insufficient_observations")
    conflict = _sample([*rows, AlignedRow("other", "AC", "b")])
    second = _comparison(family, conflict).for_position(1)
    assert second.status == "incomparable"
    assert second.after.issues == ("sample_counts_unavailable",)
    assert (
        second.after.column
        is second.after.coverage
        is second.delta_reference_frequency
        is None
    )
    with pytest.raises(ValueError, match="resolve sample"):
        review_family_sampling(conflict, strata={}, **LIMITS)
    empty = _sample([AlignedRow("r0", "--", "a")])
    assert _comparison(empty, empty).positions == ()


def test_require_original_reference_occurrence_and_stable_row_identities():
    family, _ = example_panel()
    other = get_conservation_profile(family.rows, reference="copy")
    with pytest.raises(ValueError, match="same reference"):
        _comparison(family, other)
    for i in (0, 1):
        with pytest.raises(ValueError, match="identity of occurrence"):
            _comparison(
                family,
                _sample([*family.rows[:i], replace(family.rows[i], aligned="AAGGT")]),
            )
    with pytest.raises(ValueError, match="identity of sample"):
        _comparison(
            family, _sample([family.rows[0], AlignedRow("other", "AT-GT", "s1")])
        )
    with pytest.raises(ValueError, match="outside"):
        _comparison(family, family).for_position(-1)


def test_require_complete_sampling_assignments_and_valid_limits():
    family, labels = example_panel()
    raw = get_conservation_profile(family.rows, reference="r0")
    with pytest.raises(ValueError, match="counted by sample"):
        review_family_sampling(raw, strata=labels, **LIMITS)
    for bad in (
        {},
        {**labels, "extra": "B"},
        {**labels, "s0": " "},
        {**labels, "s3": 3},
    ):
        with pytest.raises(ValueError, match="stratum"):
            review_family_sampling(family, strata=bad, **LIMITS)
    with pytest.raises(ValueError, match="min_observed"):
        compare_conservation_profiles(family, family, min_observed=True, min_coverage=0)
    with pytest.raises(ValueError, match="min_coverage"):
        review_family_sampling(
            family, strata=labels, min_observed=2, min_coverage=float("nan")
        )


def test_sampling_example_with_no_site_packages_or_network():
    script = """
import runpy, sys
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
runpy.run_module("devguide.evidence.family_sampling_example", run_name="__main__")
"""
    report = subprocess.check_output(
        [sys.executable, "-B", "-E", "-S", "-c", script],
        cwd=Path(__file__).resolve().parents[2],
        text=True,
        timeout=10,
    )
    assert "3/5 → 1/3" in report and "C → S" in report
    assert "incomparable" in report and "insufficient_coverage" in report
