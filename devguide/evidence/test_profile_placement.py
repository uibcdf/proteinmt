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


def test_copy_scope_region_context_and_repeated_positions(review, projection):
    placed = pmt.biophysics.project_position_profiles(projection, review)
    assert placed.source is review and placed.environment is projection
    first, second = placed.copies
    assert [len(c.coverage.positions) for c in placed.copies] == [80, 84]
    assert first.for_position(84).status == "gap"
    assert second.for_position(84).site is projection.for_group(379)
    assert first.for_position(80).site is None
    assert first.selected_coverage.positions == (81, 82, 83)
    assert second.selected_coverage.positions == (83, 84)
    assert placed.selected_coverage.positions == (84, 81, 82, 83)
    assert placed.selected_coverage.scored == (2,)
    assert (
        placed.selected_coverage.labelled
        is placed.selected_coverage.shared_positions
        is None
    )
    assert (
        placed.for_group(298).support
        is placed.for_group(378).support
        is placed.for_position(83)
    )
    assert placed.for_position(83).shared is None
    assert placed.for_position(83).scores[0].value == 0
    assert placed.for_structure(0)[0] is placed.for_structure(0)[-1]
    region = placed.region_for_group(296)
    assert region.coverage.positions == (78, 79, 80, 81, 82)
    assert region.selected_coverage.positions == (81, 82)
    assert region.coverage.scored == (1,) and region.selected_coverage.scored == (0,)
    assert region.support[2].scores[0] is review.for_position(80)
    with pytest.raises(ValueError, match="selection"):
        placed.for_group(295)


def test_claim_scope_and_profile_support_use_the_same_positions(review, projection):
    fn, b = pmt.function, pmt.biophysics
    source, uniprot, pfam = dcx_intervals()
    form = pmt.variant.ProteinForm("5IP4", review.sequence, None, None, None)
    domains = [pmt.family.assess_domain_architecture(form, m) for m in (uniprot, pfam)]
    protein = b.characterize_protein(projection, form=form, domains=domains)
    claim = fn.FunctionalHypothesis(source, "example", "v1", "A", (250, 262))
    record = fn.FunctionalEvidence("row.1", claim, "exercise", "input", "supports")
    first = fn.assess_functional_annotation(form, claim, [record])
    other = fn.assess_functional_annotation(form, replace(claim, context="B"), [record])
    direct = fn.assess_functional_annotation(
        form, replace(claim, source=form, interval=(83, 85))
    )
    placed = b.project_position_profiles(projection, review)
    context = fn.review_functional_context(
        protein, iter([first, other, direct]), profiles={"index": placed}
    )
    assert context.evidence_ids == ("row.1",) and context.for_evidence("row.1") == (
        first,
        other,
    )
    assert other.rows[0].issues == ("different_context",)
    assert (
        context.for_group(298).position
        is context.for_group(378).position
        is context.for_position(83)
    )
    assert context.for_position(83).claims == (first, other, direct)
    assert context.for_position(83).profiles["index"].scores[0].value == 0
    assert context.for_position(81).profiles["index"].scores[0].status == "unscored"
    assert context.for_position(82).profiles["index"].scores[0].status == "excluded"
    assert context.for_position(80).claims == ()
    scope = context.for_claim(claim)
    assert (
        scope.assessment.subject_status is None
        and scope.assessment.source_status == "supported"
    )
    assert len(scope.positions) == 10 and scope.for_chain(2).represented_count == 3
    assert scope.for_chain(3).represented_count == 7
    assert scope.domain_overlap == {
        uniprot[1].match_id: tuple(range(81, 91)),
        pfam[1].match_id: tuple(range(81, 88)),
    }
    assert scope.profile_coverage("index").scored == (5,)
    assert scope.profile_coverage("index", chain_index=2).positions == (81, 82, 83)
    assert scope.profile_coverage("index", chain_index=2).scored == (1,)
    assert scope.profile_coverage("index", chain_index=3).scored == (5,)
    assert scope.profile_coverage("index", chain_index=3).positions == tuple(
        range(81, 88)
    )
    with pytest.raises(ValueError, match="chain"):
        scope.profile_coverage("index", chain_index=1)
    frame = scope.for_structure(0)
    assert frame.claim_positions[claim] == (84, 81, 82, 83)
    assert frame.profile_coverage("index").scored == (2,)
    assert frame.for_chain(2).profile_coverage("index").scored == (1,)
    assert context.for_domain(pfam[1].match_id, structure_index=0).claim_positions[
        claim
    ] == (84, 81, 82, 83)
    region = context.region_for_group(296)
    assert region.profile_coverage("index").scored == (1,)
    assert region.profile_coverage("index", selected_only=True).scored == (0,)
    assert region.claim_positions[claim] == (81, 82)
    assert region.for_group(295).position is context.for_position(80)
    assert context.for_structure(0).for_group(298).position is context.for_position(83)
    with pytest.raises(ValueError, match="duplicate"):
        fn.review_functional_context(protein, [first, first])
    with pytest.raises(ValueError, match="evidence ID"):
        changed = fn.assess_functional_annotation(
            form, other.hypothesis, [replace(record, outcome="contradicts")]
        )
        fn.review_functional_context(protein, [first, changed])
    with pytest.raises(ValueError, match="same molecular projection"):
        fn.review_functional_context(
            protein,
            [],
            profiles={"other": replace(placed, environment=replace(projection))},
        )
    with pytest.raises(ValueError, match="subject"):
        fn.review_functional_context(protein, [replace(first, subject=source)])
    with pytest.raises(ValueError, match="unknown profile"):
        region.profile_coverage("absent")
    with pytest.raises(ValueError, match="unknown functional"):
        context.for_claim(replace(claim, context="C"))
    with pytest.raises(ValueError, match="unknown evidence"):
        context.for_evidence("absent")
    with pytest.raises(TypeError):
        scope.for_chain(False)
    with pytest.raises(TypeError):
        region.profile_coverage("index", selected_only=1)


def test_context_preserves_distinct_label_and_score_masks(review, projection):
    b, fn = pmt.biophysics, pmt.function
    form = pmt.variant.ProteinForm("5IP4", review.sequence, None, None, None)
    protein = b.characterize_protein(projection, form=form)
    labels = b.PositionLabels(
        reference=form,
        source="exercise",
        endpoint=review.profile.endpoint,
        labels=tuple(i % 2 for i in range(91)),
    )
    comparison = b.compare_position_profiles(
        labels, [review.profile], higher_is_positive=True
    )
    profile = b.project_position_profiles(projection, comparison)
    context = fn.review_functional_context(protein, [], profiles={"labels": profile})
    coverage = context.for_structure(0).profile_coverage("labels")
    assert (
        coverage.labelled == 4
        and coverage.shared_positions == (84, 83)
        and coverage.shared_positives == 1
    )
    assert context.for_position(83).profiles["labels"].shared is True
    with pytest.raises(ValueError, match="reference form"):
        other = b.characterize_protein(projection, form=replace(form, form_id="other"))
        fn.review_functional_context(other, [], profiles={"labels": profile})
    with pytest.raises(TypeError):
        profile.coverage_for_positions({1, 2})


def test_complete_chain_axis_and_selected_rows_must_agree(review, projection):
    project = pmt.biophysics.project_position_profiles
    first = projection.placements[0]
    mapping = first.positions
    moved = replace(
        mapping, selected_reference_indices=mapping.selected_reference_indices[::-1]
    )
    with pytest.raises(ValueError, match="group axis"):
        project(
            replace(projection, placements=(replace(first, positions=moved),)), review
        )
    with pytest.raises(ValueError, match="selected site"):
        project(replace(projection, placements=()), review)
    with pytest.raises(ValueError, match="sequence"):
        project(replace(projection, reference_sequence=review.sequence[::-1]), review)
    with pytest.raises(TypeError, match="ProfileReview"):
        project(projection, review.profile)
    with pytest.raises(TypeError, match="integer"):
        project(projection, review).copies[0].for_position(True)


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
