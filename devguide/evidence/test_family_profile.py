"""Offline checks for the supplied-family example and its counting rules."""

import subprocess
import sys
from dataclasses import replace
from itertools import permutations
from pathlib import Path

import pytest

from proteinmt.family import AlignedRow, SampleIssue, get_conservation_profile

ROWS = (
    AlignedRow("r0", "AC-G-", "s0"),
    AlignedRow("r1", "A-DG-", "s1"),
    AlignedRow("r2", "ASD--", "s2"),
)


def test_five_columns_and_reference_axis_survive_all_row_orders():
    for order in permutations(ROWS):
        result = get_conservation_profile(iter(order), reference="r0")
        assert result.rows == order
        assert result.reference == "r0"
        assert result.count_by == "occurrence"
        assert not result.issues
        assert result.reference_columns == (0, 1, 3)
        columns = result.columns
        assert columns == result.occurrence_columns
        assert [c.index for c in columns] == [0, 1, 2, 3, 4]
        assert [c.reference_position for c in columns] == [0, 1, None, 2, None]
        assert [c.observed for c in columns] == [3, 2, 2, 2, 0]
        assert [c.requested for c in columns] == [3] * 5
        assert [c.gap_count for c in columns] == [0, 1, 1, 1, 3]
        assert [c.coverage for c in columns] == [1, 2 / 3, 2 / 3, 2 / 3, 0]
        assert [c.counts for c in columns] == [
            {"A": 3},
            {"C": 1, "S": 1},
            {"D": 2},
            {"G": 2},
            {},
        ]
        assert [c.most_frequent for c in columns] == [
            ("A",),
            ("C", "S"),
            ("D",),
            ("G",),
            (),
        ]
        assert [c.most_frequent_fraction for c in columns] == [1, 0.5, 1, 1, None]
        assert result.reference_frequencies == (1, 0.5, None, 1, None)


def test_changing_the_reference_does_not_change_the_sample_or_the_majority():
    rows = (*ROWS, replace(ROWS[2], occurrence_id="copy"))
    for ref, symbol, fraction in (("r0", "C", 1 / 3), ("r2", "S", 2 / 3)):
        profile = get_conservation_profile(rows, reference=ref, count_by="sample")
        raw = profile.occurrence_columns[1]
        grouped = profile.columns[1]
        assert profile.reference_row.aligned[1] == symbol
        assert raw.coverage == 3 / 4 and raw.most_frequent_fraction == 2 / 3
        assert profile.occurrence_reference_frequencies[1] == fraction
        assert grouped.coverage == 2 / 3 and grouped.most_frequent == ("C", "S")
        assert profile.reference_frequencies[1] == 1 / 2


@pytest.mark.parametrize(
    "source, observed, modes, fraction",
    [(0, 3, ("C",), 2 / 3), (1, 2, ("C", "S"), 0.5), (2, 3, ("S",), 2 / 3)],
)
def test_sample_identity_decides_whether_a_repeat_votes(
    source, observed, modes, fraction
):
    original = get_conservation_profile(ROWS, reference="r0")
    copy = replace(ROWS[source], occurrence_id="copy")
    for order in permutations((*ROWS, copy)):
        raw = get_conservation_profile(order, reference="r0")
        c = raw.columns[1]
        assert (c.observed, c.requested) == (observed, 4)
        assert (c.most_frequent, c.most_frequent_fraction) == (modes, fraction)
        grouped = get_conservation_profile(order, reference="r0", count_by="sample")
        assert grouped.rows == order
        assert grouped.occurrence_columns == raw.columns
        assert grouped.columns == original.columns
        assert grouped.reference == "r0"
        assert grouped.count_by == "sample"
        assert not grouped.issues

    distinct = (*ROWS, replace(copy, sample_id="independent"))
    grouped = get_conservation_profile(distinct, reference="r0", count_by="sample")
    assert grouped.columns == raw.columns


def test_copy_can_itself_be_the_reference():
    rows = (*ROWS, replace(ROWS[1], occurrence_id="copy"))
    result = get_conservation_profile(rows, reference="copy", count_by="sample")
    assert result.reference == "copy"
    assert result.reference_columns == (0, 2, 3)
    assert result.columns[1].reference_position is None
    assert result.columns[2].reference_position == 1
    assert result.columns[2].observed == 2


@pytest.mark.parametrize(
    "extra, reason",
    [
        (AlignedRow("new", "ASD--"), "missing_sample_id"),
        (AlignedRow("new", "ASD--", "s0"), "conflicting_rows"),
    ],
)
def test_one_bad_sample_prevents_a_partial_sample_estimate(extra, reason):
    result = get_conservation_profile((*ROWS, extra), reference="r0", count_by="sample")
    assert result.columns is None
    assert [issue.reason for issue in result.issues] == [reason]
    assert result.occurrence_columns[1].requested == 4
    assert result.reference_frequencies is None
    assert result.occurrence_reference_frequencies[1] == 1 / 3


@pytest.mark.parametrize("missing", [None, "", "  "])
def test_invalid_grouping_keeps_all_rows_and_identifies_every_problem(missing):
    rows = (
        *ROWS,
        AlignedRow("unlabelled", "AC-G-", missing),
        AlignedRow("same-letters-different-gaps", "A-CG-", "s0"),
        replace(ROWS[0], occurrence_id="again"),
    )
    result = get_conservation_profile(rows, reference="r1", count_by="sample")
    assert result.count_by == "sample"
    assert result.columns is None
    assert result.issues == (
        SampleIssue("missing_sample_id", None, ("unlabelled",)),
        SampleIssue(
            "conflicting_rows", "s0", ("r0", "same-letters-different-gaps", "again")
        ),
    )
    raw = get_conservation_profile(rows, reference="r1")
    assert result.rows == rows
    assert result.occurrence_columns == raw.columns
    assert result.reference_columns == raw.reference_columns
    assert not raw.issues


def test_unresolved_positions_and_gaps_are_distinct():
    rows = (AlignedRow("ref", "X-JBZA"), AlignedRow("other", "XCA--X"))
    result = get_conservation_profile(rows, reference="ref")
    assert result.reference_columns == (0, 2, 3, 4, 5)
    assert [c.unresolved_count for c in result.columns] == [2, 0, 1, 1, 1, 1]
    assert [c.gap_count for c in result.columns] == [0, 1, 0, 1, 1, 0]
    assert [c.counts for c in result.columns] == [
        {},
        {"C": 1},
        {"A": 1},
        {},
        {},
        {"A": 1},
    ]
    assert result.columns[0].most_frequent_fraction is None
    assert result.columns[0].coverage == 0
    assert result.columns[2].coverage == 0.5
    assert result.columns[2].most_frequent_fraction == 1
    assert result.reference_row == rows[0]
    assert result.reference_frequencies == (None, None, None, None, None, 1)
    for c in result.columns:
        assert c.observed + c.gap_count + c.unresolved_count == c.requested


def test_rank_resolved_positions_with_separate_depth_and_coverage_floors():
    family = get_conservation_profile(
        [
            AlignedRow(str(i), row)
            for i, row in enumerate(("AC-DEX", "ASADF-", "ASADF-", "ASDE--"))
        ],
        reference="0",
    )
    assert family.reference_sequence == "ACDEX"
    limits = {"min_observed": 3, "min_coverage": 0.75}
    ref = family.ranked_columns(**limits)
    modes = family.ranked_columns(by="most_frequent_fraction", **limits)
    assert [c.index for c in ref] == [0, 3, 4, 1]
    assert [c.index for c in modes] == [0, 1, 3, 4]
    assert family.ranked_columns(min_observed=5, min_coverage=0) == ()
    assert [c.index for c in family.ranked_columns(min_observed=1, min_coverage=1)] == [
        0,
        3,
        1,
    ]
    missing = get_conservation_profile(family.rows, reference="0", count_by="sample")
    assert missing.ranked_columns(**limits) is None


@pytest.mark.parametrize(
    "bad",
    [
        {"by": "stability"},
        {"min_observed": 0},
        {"min_observed": True},
        {"min_coverage": 1.01},
        {"min_coverage": float("nan")},
    ],
)
def test_rank_rejects_unknown_quantities_and_invalid_support(bad):
    family = get_conservation_profile(ROWS, reference="r0")
    with pytest.raises(ValueError):
        family.ranked_columns(**({"min_observed": 1, "min_coverage": 0.5} | bad))


def test_empty_projection_still_retains_the_complete_table():
    rows = (AlignedRow("ref", "--"), AlignedRow("other", "A-"))
    result = get_conservation_profile(rows, reference="ref")
    assert result.reference_columns == ()
    assert [c.reference_position for c in result.columns] == [None, None]
    assert [c.observed for c in result.columns] == [1, 0]


def test_empty_insertion_changes_column_numbers_but_not_reference_observations():
    shifted = [
        replace(row, aligned=row.aligned[:3] + "-" + row.aligned[3:]) for row in ROWS
    ]
    before = get_conservation_profile(ROWS, reference="r0")
    after = get_conservation_profile(shifted, reference="r0")
    assert after.reference_columns == (0, 1, 4)
    assert after.columns[3].most_frequent_fraction is None
    assert replace(before.columns[3], index=4) == after.columns[4]


def test_result_is_detached_and_preserves_the_supplied_evidence():
    rows = list(ROWS)
    result = get_conservation_profile(rows, reference="r0")
    rows.clear()
    assert result.rows == ROWS
    with pytest.raises(TypeError):
        result.columns[1].counts["C"] = 100


@pytest.mark.parametrize(
    "rows, reference, error",
    [
        ((), "r0", "at least one"),
        ((*ROWS, ROWS[0]), "r0", "duplicate occurrence_id"),
        ((*ROWS, AlignedRow("short", "A")), "r0", "width mismatch"),
        (ROWS, "s0", "unknown reference"),
        (ROWS, "", "nonblank"),
    ],
)
def test_invalid_alignment(rows, reference, error):
    with pytest.raises(ValueError, match=error):
        get_conservation_profile(rows, reference=reference)


@pytest.mark.parametrize("symbol", ["a", ".", " ", "*", "\n", "É"])
def test_no_silent_alignment_normalization(symbol):
    with pytest.raises(ValueError, match="column 1"):
        AlignedRow("example", "A" + symbol)


def test_invalid_inputs_are_rejected_before_counting():
    with pytest.raises(ValueError, match="count_by"):
        get_conservation_profile(ROWS, reference="r0", count_by="sequence")
    with pytest.raises(TypeError, match="row 0"):
        get_conservation_profile(["AC"], reference="r0")
    with pytest.raises(ValueError, match="occurrence_id"):
        AlignedRow(" ", "AC")
    with pytest.raises(ValueError, match="nonempty"):
        AlignedRow("r", "")
    with pytest.raises(TypeError, match="sample_id"):
        AlignedRow("r", "AC", 1)


def test_example_runs_without_site_packages_model_imports_or_python_networking():
    script = """
import runpy
import sys
from devguide.evidence.offline_guard import BlockModels, deny_network
sys.meta_path.insert(0, BlockModels())
sys.addaudithook(deny_network)
runpy.run_module("devguide.evidence.family_example", run_name="__main__")
"""
    report = subprocess.check_output(
        [sys.executable, "-B", "-E", "-S", "-c", script],
        cwd=Path(__file__).resolve().parents[2],
        text=True,
        timeout=10,
    )
    assert "undefined" in report
    assert "Per occurrence  3/4 observed  {'C': 2, 'S': 1}" in report
    assert "Per sample  2/3 observed  {'C': 1, 'S': 1}" in report
