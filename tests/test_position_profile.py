"""A supplied single-sequence profile is readable without molecular or model imports."""

import sys
from dataclasses import replace

import pytest

import proteinmt as pmt

bio = pmt.biophysics
SEQUENCE = "ACDDEF"
PROFILE = bio.PositionProfile(
    method="exercise v1",
    endpoint="disorder",
    scale="dimensionless example score",
    effective_sequence="ACDEF",
    source_positions=(0, 1, 3, 4, 5),
    values=(0.2, None, 0.0, 0.5, 0.6),
    uncertainties=(None, None, 0.02, 0.0, None),
    uncertainty_definition="illustrative spread",
)


def test_internal_exclusion_missing_result_and_zero_have_separate_meanings(monkeypatch):
    for absent in ("molsysmt", "Bio", "mdtraj", "torch", "tensorflow", "metapredict"):
        monkeypatch.setitem(sys.modules, absent, None)
    review = bio.review_position_profile(SEQUENCE, PROFILE)
    assert review.profile is PROFILE and review.sequence == SEQUENCE
    assert review.mismatch_positions == ()
    assert review.input_coverage == 5 / 6 and review.coverage == 4 / 6
    assert review.values == (0.2, None, None, 0, 0.5, 0.6)
    assert review.scored_mask == (True, False, False, True, True, True)
    assert [(r.position, r.symbol) for r in review.rows] == list(enumerate(SEQUENCE))
    assert review.for_position(1) == bio.ProfilePosition(
        1, "C", 1, "unscored", None, None
    )
    assert review.for_position(2) == bio.ProfilePosition(
        2, "D", None, "excluded", None, None
    )
    assert review.for_position(3) == bio.ProfilePosition(3, "D", 2, "scored", 0, 0.02)
    assert review.for_position(4).uncertainty == 0
    assert review.for_position(0).uncertainty is None
    renamed = bio.review_position_profile(SEQUENCE, replace(PROFILE, label="new label"))
    assert renamed.rows == review.rows


def test_repeat_needs_explicit_positions_even_if_the_sequence_looks_unique():
    with pytest.raises(ValueError, match="source_positions"):
        bio.review_position_profile(SEQUENCE, replace(PROFILE, source_positions=None))
    first = replace(PROFILE, source_positions=(0, 1, 2, 4, 5))
    review = bio.review_position_profile(SEQUENCE, first)
    assert review.for_position(2).value == 0
    assert review.for_position(3).status == "excluded"


def test_incompatible_context_withholds_values_without_losing_the_saved_input():
    changed = replace(PROFILE, effective_sequence="AWDEG")
    review = bio.review_position_profile(SEQUENCE, changed)
    assert review.mismatch_positions == (1, 5)
    assert review.values is review.scored_mask is review.coverage is None
    assert review.input_coverage == 5 / 6
    assert review.for_position(1).status == "unscored"
    assert review.for_position(2).status == "excluded"
    assert review.for_position(3).status == "incompatible"
    assert all(r.value is r.uncertainty is None for r in review.rows)
    assert review.profile.values == PROFILE.values
    assert review.profile.uncertainties == PROFILE.uncertainties
    assert bio.review_position_profile(SEQUENCE, PROFILE).for_position(3).value == 0


def test_full_input_with_no_reports_keeps_a_known_zero_coverage():
    empty = replace(
        PROFILE,
        source_positions=None,
        values=(None,) * 5,
        uncertainties=None,
        uncertainty_definition=None,
    )
    review = bio.review_position_profile("ACDEF", empty)
    assert review.input_coverage == 1 and review.coverage == 0
    assert review.scored_mask == (False,) * 5
    assert review.values == (None,) * 5
    assert all(row.position == row.effective_position for row in review.rows)
    assert bio.review_position_profile("ACDEP", empty).mismatch_positions == (4,)


def test_inputs_are_snapshots_and_sequence_positions_are_checked():
    values, axis = list(PROFILE.values), list(PROFILE.source_positions)
    supplied = replace(PROFILE, values=values, source_positions=axis)
    values[2], axis[2] = 1, 2
    assert supplied == PROFILE
    review = bio.review_position_profile(SEQUENCE, supplied)
    for position in (True, 1.0, "1"):
        with pytest.raises(TypeError, match="integer"):
            review.for_position(position)
    for position in (-1, len(SEQUENCE)):
        with pytest.raises(ValueError, match="outside"):
            review.for_position(position)
    with pytest.raises(TypeError, match="PositionProfile"):
        bio.review_position_profile(SEQUENCE, PROFILE.values)
    with pytest.raises(ValueError, match="outside"):
        bio.review_position_profile("ACDEF", PROFILE)
    for sequence in ("", "AC-D", "acde", None):
        with pytest.raises(ValueError, match="sequence"):
            bio.review_position_profile(sequence, PROFILE)
        with pytest.raises(ValueError, match="sequence"):
            replace(PROFILE, effective_sequence=sequence)


@pytest.mark.parametrize(
    "fields, error, message",
    [
        ({"source_positions": (0, 1, 2, 2, 5)}, ValueError, "increasing"),
        ({"source_positions": (0, 2, 1, 3, 5)}, ValueError, "increasing"),
        ({"source_positions": (-1, 1, 2, 3, 4)}, ValueError, "nonnegative"),
        ({"source_positions": (False, 1, 2, 3, 4)}, TypeError, "integer"),
        ({"source_positions": (0, 1, 2, 3.0, 4)}, TypeError, "integer"),
        ({"source_positions": (0, 1)}, ValueError, "effective position"),
        ({"values": {1, 2, 3, 4, 5}}, TypeError, "ordered"),
        ({"values": (0,)}, ValueError, "effective position"),
        ({"values": (True,) * 5}, ValueError, "finite"),
        ({"values": (float("nan"),) * 5}, ValueError, "finite"),
        ({"uncertainties": (0.1,) * 5}, ValueError, "reported score"),
        ({"uncertainties": (-1,) * 5}, ValueError, "nonnegative"),
        ({"uncertainties": (float("inf"),) * 5}, ValueError, "finite"),
        ({"uncertainties": (None,)}, ValueError, "effective position"),
        ({"uncertainty_definition": None}, ValueError, "uncertainty_definition"),
    ],
)
def test_require_one_ordered_entry_per_input_and_well_defined_scores(
    fields, error, message
):
    with pytest.raises(error, match=message):
        replace(PROFILE, **fields)


def test_record_metadata_cannot_be_blank():
    for name in (
        "method",
        "endpoint",
        "scale",
        "conditions",
        "label",
        "uncertainty_definition",
    ):
        with pytest.raises(ValueError, match=name):
            replace(PROFILE, **{name: " "})
