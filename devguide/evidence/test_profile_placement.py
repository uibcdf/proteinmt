"""Place a saved teaching profile on the two copies in the local 5IP4 study."""

from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4


@pytest.fixture(scope="module")
def review():
    # Review the supplied sequence before any structure is available.
    full, _, _ = dcx_intervals()
    sequence = full.sequence[169:260]
    profile = pmt.biophysics.PositionProfile(
        method="exercise v1",
        endpoint="disorder",
        scale="illustrative index",
        effective_sequence="IAGPEKF",
        source_positions=(80, 81, 83, 84, 85, 86, 87),
        values=(0.1, None, 0.0, 0.4, 0.5, 0.6, 0.7),
    )
    return pmt.biophysics.review_position_profile(sequence, profile)


@pytest.fixture(scope="module")
def projection(review):
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")
    pytest.importorskip("mdtraj")
    system, construct, _ = load_5ip4()
    assert construct.sequence == review.sequence
    return pmt.family.project_family_environment(
        system,
        None,
        reference_sequence=review.sequence,
        selection=[379, 296, 297, 298, 378, 379],
    )


def test_one_original_axis_after_projection_on_two_chains(review, projection):
    assert projection.family is None
    assert review.input_coverage == 7 / 91
    assert review.coverage == 6 / 91
    assert review.for_group(projection, 296).status == "unscored"
    assert review.for_group(projection, 297).status == "excluded"
    zero = review.for_position(83)
    assert zero.value == 0 and zero.effective_position == 2
    assert (
        review.for_group(projection, 298) is review.for_group(projection, 378) is zero
    )
    left, right = review.placements_for_position(projection, 84)
    assert (left.chain_index, left.status, left.group_index) == (2, "gap", None)
    assert (right.chain_index, right.status, right.group_index) == (3, "identical", 379)
    assert right.site is projection.for_group(379)
    assert review.for_group(projection, 379) is review.for_position(84)
    assert review.for_position(84).value == 0.4
    outside = review.placements_for_position(projection, 80)
    assert [(p.group_index, p.status, p.site) for p in outside] == [
        (295, "identical", None),
        (375, "identical", None),
    ]
    assert review.coverage == 6 / 91 and len(review.rows) == 91


def test_incompatible_score_input_leaves_the_molecular_map_intact(review, projection):
    different = replace(review.profile, effective_sequence="IAGPEKW")
    result = pmt.biophysics.review_position_profile(review.sequence, different)
    assert result.mismatch_positions == (87,)
    assert result.for_group(projection, 298).value is None
    assert result.for_group(projection, 379).status == "incompatible"
    assert result.placements_for_position(
        projection, 84
    ) == review.placements_for_position(projection, 84)
    assert result.profile.values[3] == review.for_group(projection, 379).value == 0.4


def test_sequence_and_axis_checks_precede_the_lookup(review, projection):
    for view in (review.for_group, review.placements_for_position):
        with pytest.raises(TypeError, match="FamilyEnvironment"):
            view(None, 0)
        with pytest.raises(ValueError, match="sequence"):
            view(replace(projection, reference_sequence=review.sequence[::-1]), 0)
    with pytest.raises(ValueError, match="selection"):
        review.for_group(projection, 295)
    with pytest.raises(ValueError, match="outside"):
        review.placements_for_position(projection, 91)
    with pytest.raises(TypeError, match="integer"):
        review.placements_for_position(projection, True)
    first = projection.placements[0]
    shifted = replace(first.positions, query_indices=tuple(range(1, 92)))
    invalid = replace(projection, placements=(replace(first, positions=shifted),))
    with pytest.raises(ValueError, match="ordered subject"):
        review.placements_for_position(invalid, 83)


def test_unavailable_copy_and_nonidentical_group_leave_the_score_alone(
    review, projection
):
    copy = replace(projection.placements[0], positions=None, issue="unknown_continuity")
    unavailable = replace(projection, placements=(copy,), rows=())
    (placement,) = review.placements_for_position(unavailable, 83)
    assert placement.status == "unknown_continuity" and placement.group_index is None
    site = replace(projection.for_group(298), status="substitution")
    assert review.for_group(replace(projection, rows=(site,)), 298) is None
    assert review.for_position(83).value == 0
