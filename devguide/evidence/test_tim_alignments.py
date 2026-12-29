"""Hold the supplied sample identities fixed across different alignments."""

from collections import Counter

import pytest

from devguide.evidence.tim_alignments import pair_reviews, revised_rows
from devguide.evidence.tim_family import REFERENCE, panel_rows
from proteinmt.family import compare_conservation_profiles, get_conservation_profile


@pytest.fixture(scope="module")
def panels():
    pytest.importorskip("Bio")
    return tuple(
        get_conservation_profile(rows, reference=REFERENCE, count_by="sample")
        for rows in (panel_rows(), revised_rows())
    )


def test_the_same_eight_samples_have_two_independent_column_axes(panels):
    before, after = panels
    assert (len(before.columns), len(after.columns)) == (1423, 248)
    assert len(before.rows) == len(after.rows) == 8
    for a, b in zip(before.rows, after.rows, strict=True):
        assert (a.occurrence_id, a.sample_id) == (b.occurrence_id, b.sample_id)
        assert a.aligned.replace("-", "") == b.aligned.replace("-", "")
    review = compare_conservation_profiles(*panels, min_observed=2, min_coverage=0.75)
    assert Counter(p.status for p in review.positions) == {
        "unchanged": 233,
        "changed": 4,
        "incomparable": 7,
    }
    same = review.for_position(2)
    assert (same.before.column_index, same.after.column_index) == (88, 2)
    assert same.status == "unchanged" and review.changed_occurrences(2) == ()
    assert review.for_position(0).status == "incomparable"
    assert review.for_position(0).delta_reference_frequency is None
    changed = review.for_position(30)
    assert (changed.before.coverage, changed.after.coverage) == (7 / 8, 1)
    assert changed.status == "changed"
    assert review.changed_occurrences(30) == ("TPIS_ARATH/5-248", "TPIS_YEAST/5-247")


def test_requiring_all_samples_withholds_the_four_changes(panels):
    strict = compare_conservation_profiles(*panels, min_observed=8, min_coverage=1)
    assert Counter(p.status for p in strict.positions) == {
        "unchanged": 233,
        "incomparable": 11,
    }
    assert strict.for_position(30).status == "incomparable"
    assert strict.changed_occurrences(30) == ("TPIS_ARATH/5-248", "TPIS_YEAST/5-247")


def test_all_optima_and_a_changed_source_with_identical_counts():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")
    counts = Counter()
    for name, index, review in pair_reviews():
        assert index == counts[name]
        counts[name] += 1
        assert len(review.before.rows) == len(review.after.rows) == 2
        assert len(review.positions) == 244
        if name == "TPIS_DROME/5-246":
            pair = review.for_position(49)
            assert pair.status == "unchanged"
            assert pair.before.column.counts == pair.after.column.counts
            assert review.changed_occurrences(49) == (name,)
            assert review.before.source_positions(pair.before.column_index)[name] == 49
            assert review.after.source_positions(pair.after.column_index)[name] == 48
    assert counts == {
        "TPIS_CAEEL/5-246": 1,
        "TPIS_CHICK/6-247": 2,
        "TPIS_HUMAN/7-248": 2,
        "TPIS_DROME/5-246": 2,
        "TPIS_MOUSE/7-248": 2,
        "TPIS_YEAST/5-247": 4,
        "TPIS_ARATH/5-248": 3,
    }
