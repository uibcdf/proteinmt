"""Contracts available to an installed reader without a molecular provider."""

from dataclasses import replace

import pytest

import proteinmt as pmt

FORM = pmt.variant.ProteinForm("parent.1", "ACDE", None, None, None)
MATCH = pmt.family.DomainMatch("occ.1", "family.1", FORM, 0, 4)


def test_installed_chain_view_preserves_gaps_and_incomplete_evidence():
    family, context = pmt.family, pmt.characterization
    axis = (0, 1, 2, 3)
    witness = family.DomainWitness(0, axis, ("identical",) * 4)
    match = family.DomainAssessment(
        MATCH, "agreed", "all_optima_examined", 1, 1, 10, 100, (witness,), axis, 4
    )
    chain = context.ProteinPath((20, 22, 29), chain_index=6)
    mapping = context.PositionEvidence(
        "molsysmt.invariant_sequence_pairs@1",
        "control",
        "evaluated",
        "done",
        axis,
        chain.groups,
        (20, None, 22, None),
        ("identical", "gap", "substitution", "ambiguous"),
    )
    placement = family.ChainPlacement(chain, mapping, None)
    projection = family.FamilyEnvironment(
        None, context.EnvironmentSeries((), None), (placement,), (), (), FORM.sequence
    )
    report = family.DomainArchitecture(FORM, (match,))
    (coverage,) = report.for_chain(projection, 6)
    assert coverage.placement is placement and coverage.assessment is match
    assert coverage.represented_groups == (20,) and coverage.gap_positions == (1,)
    assert (
        coverage.interval_length,
        coverage.subject_count,
        coverage.represented_count,
    ) == (4, 4, 1)

    missing = family.ChainPlacement(chain, None, "unknown_continuity")
    (unavailable,) = report.for_chain(replace(projection, placements=(missing,)), 6)
    assert unavailable.subject_count == 4
    assert unavailable.gap_positions is unavailable.represented_count is None
    for invalid in (True, 6.0, "6"):
        with pytest.raises(TypeError, match="chain index"):
            report.for_chain(projection, invalid)
    with pytest.raises(TypeError, match="FamilyEnvironment"):
        report.for_chain(None, 6)
    with pytest.raises(ValueError, match="one placement"):
        report.for_chain(projection, 0)
    with pytest.raises(ValueError, match="one placement"):
        report.for_chain(replace(projection, placements=(placement, placement)), 6)
    shifted = replace(placement, positions=replace(mapping, query_indices=(1, 2, 3, 4)))
    with pytest.raises(ValueError, match="ordered subject"):
        report.for_chain(replace(projection, placements=(shifted,)), 6)


def test_positions_are_occurrence_based_even_with_unresolved_samples():
    row = pmt.family.AlignedRow
    profile = pmt.family.get_conservation_profile(
        [row("r", "A-XC", "s"), row("other", "A-CX", "s"), row("extra", "-ABC")],
        reference="r",
        count_by="sample",
    )
    assert profile.columns is None
    assert profile.source_positions(1) == {"r": None, "other": None, "extra": 0}
    assert profile.source_positions(2) == {"r": 1, "other": 1, "extra": 1}
    assert profile.source_positions(3)["r"] == 2
    for value in (True, 1.5):
        with pytest.raises(TypeError, match="integer"):
            profile.source_positions(value)
    for index in (-1, 4):
        with pytest.raises(ValueError, match="outside"):
            profile.source_positions(index)


@pytest.mark.parametrize("start, stop", [(-1, 1), (0, 5), (1, 1), (3, 2)])
def test_nonempty_domain_must_stay_on_its_source(start, stop):
    with pytest.raises(ValueError, match="interval"):
        replace(MATCH, start=start, stop=stop)


def test_source_identities_and_bounds_are_explicit():
    for changes in ({"start": False}, {"stop": 2.0}, {"complete": 1}):
        with pytest.raises(TypeError):
            replace(MATCH, **changes)
    for field in ("match_id", "family_id"):
        with pytest.raises(ValueError, match=field):
            replace(MATCH, **{field: " "})
    for sequence in (None, "AA-C", "acde"):
        with pytest.raises(ValueError, match="ungapped"):
            replace(MATCH, source=replace(FORM, sequence=sequence))


def test_check_the_whole_request_before_resolving_a_provider():
    review = pmt.family.assess_domain_architecture
    result = review(FORM, iter(()))
    assert result.coverage is None and result.ordered == result.for_position(0) == ()
    with pytest.raises(ValueError, match="outside"):
        result.for_position(4)
    with pytest.raises(TypeError, match="integer"):
        result.for_position(True)
    with pytest.raises(TypeError, match="ProteinForm"):
        review(FORM.sequence, [])
    with pytest.raises(TypeError, match="DomainMatch"):
        review(FORM, [MATCH, object()])
    with pytest.raises(ValueError, match="match_id"):
        review(FORM, iter((MATCH, MATCH)))
    with pytest.raises(ValueError, match="inconsistent"):
        review(replace(FORM, sequence="ACDEF"), [MATCH])
    with pytest.raises(ValueError, match="inconsistent"):
        review(
            replace(FORM, form_id="target"),
            [
                MATCH,
                replace(
                    MATCH, match_id="occ.2", source=replace(FORM, processing="tag")
                ),
            ],
        )
