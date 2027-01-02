"""Independent boundaries and coordinate counts for the 5IP4 checks."""

from collections import Counter
from dataclasses import replace

import pytest

import proteinmt as pmt
from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4
from proteinmt.family import assess_domain_architecture, project_family_environment


def test_two_annotations_keep_their_own_boundaries_and_shared_source():
    full, uniprot, pfam = dcx_intervals()
    assert full.form_id == "O43602.4" and len(full.sequence) == 365
    assert all(m.source is full and m.complete is None for m in (*uniprot, *pfam))
    # One-based inclusive labels from O43602 (entry 229) and InterPro 111.0.
    assert [(m.start + 1, m.stop) for m in uniprot] == [(53, 139), (180, 263)]
    assert [(m.start + 1, m.stop) for m in pfam] == [(72, 132), (198, 257)]
    assert uniprot[1].family_id != pfam[1].family_id


@pytest.fixture(scope="module")
def inputs():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")
    pytest.importorskip("mdtraj")
    return load_5ip4()


@pytest.fixture(scope="module")
def projection(inputs):
    system, subject, _ = inputs
    # Both displayed residues precede either second-domain interval.
    return project_family_environment(
        system, None, reference_sequence=subject.sequence, selection=[299, 219, 299]
    )


def test_published_numbering_and_deposited_sequence_are_distinct(inputs):
    import molsysmt as msm

    system, construct, copies = inputs
    full, uniprot, pfam = dcx_intervals()
    assert len(construct.sequence) == 91
    assert construct.sequence == full.sequence[169:260]
    assert construct.sequence != full.sequence[250:341]
    for matches in (uniprot, pfam):
        parent = assess_domain_architecture(full, matches)
        assert len(parent.ordered) == 2
        assert all(a.interval_coverage == 1 for a in parent.ordered)
    # PDB DBREF D/E 251–341. REMARK 465 has 251–254 missing from both,
    # then 335–341 missing from D and 339–341 missing from E.
    for groups, chain, last in zip(copies, ("D", "E"), (334, 338), strict=True):
        chains, labels = msm.get(
            system, element="group", selection=groups, chain_id=True, group_id=True
        )
        assert set(chains) == {chain}
        assert list(labels) == [str(i) for i in range(255, last + 1)]
        observed = msm.convert(
            system, to_form="string:amino_acids_1", group_indices=groups
        )
        assert observed == construct.sequence[4 : last - 250]


def test_integrated_annotations_preserve_overlap_and_unresolved_searches(
    inputs, projection
):
    _, form, _ = inputs
    _, uniprot, pfam = dcx_intervals()
    first = assess_domain_architecture(form, uniprot)
    second = assess_domain_architecture(form, pfam)
    report = pmt.biophysics.characterize_protein(
        projection, form=form, domains=[first, second]
    )
    assert report.for_position(28).domains == (
        first.assessments[1],
        second.assessments[1],
    )
    assert report.for_position(84).placements[0].status == "gap"
    assert report.for_position(84).placements[1].group_index == 379
    assert report.for_domain(uniprot[0].match_id).positions == ()
    domain = report.for_domain(uniprot[1].match_id)
    assert len(domain.positions) == 81
    assert domain.for_chain(2).represented_count == 74
    assert domain.for_chain(3).represented_count == 78
    assert domain.for_structure(0).rows == ()
    assert report.for_domain(pfam[1].match_id).for_chain(3).represented_count == 60
    limited = assess_domain_architecture(form, uniprot, max_alignment_cells=1)
    other = pmt.biophysics.characterize_protein(
        projection, form=form, domains=[limited]
    )
    assert other.for_domain(uniprot[1].match_id).positions is None
    assert other.for_domain(uniprot[1].match_id).for_chain(2).represented_count is None
    with pytest.raises(ValueError, match="duplicate"):
        pmt.biophysics.characterize_protein(
            projection, form=form, domains=[first, first]
        )
    with pytest.raises(ValueError, match="subject"):
        pmt.biophysics.characterize_protein(
            projection, form=replace(form, form_id="other"), domains=[first]
        )


@pytest.mark.parametrize(
    "index, length, on_subject, first_group_d, first_group_e, gaps_d, gaps_e",
    [
        (1, 84, 81, 225, 305, tuple(range(84, 91)), (88, 89, 90)),
        (2, 60, 60, 243, 323, (84, 85, 86, 87), ()),
    ],
)
def test_full_chain_maps_keep_source_and_coordinate_losses_separate(
    inputs,
    projection,
    index,
    length,
    on_subject,
    first_group_d,
    first_group_e,
    gaps_d,
    gaps_e,
):
    _, construct, _ = inputs
    matches = dcx_intervals()[index]
    report = assess_domain_architecture(construct, matches)
    assert [s.group_index for s in projection.for_structure(0)] == [299, 219, 299]
    assert report.for_group(projection, 219) == report.for_group(projection, 299) == ()
    for chain, start, stop, gaps in (
        (2, first_group_d, 299, gaps_d),
        (3, first_group_e, 383, gaps_e),
    ):
        first, second = report.for_chain(projection, chain)
        assert first.assessment.status == "agreed"
        assert first.subject_count == first.represented_count == 0
        assert first.represented_groups == first.gap_positions == ()
        assert second.interval_length == length and second.subject_count == on_subject
        assert second.represented_groups == tuple(range(start, stop))
        assert second.represented_count == on_subject - len(gaps)
        assert second.gap_positions == gaps
        assert second.assessment is report.assessments[1]
    assert (
        Counter(report.assessments[1].witnesses[0].pair_status)["gap"]
        == length - on_subject
    )


def test_display_and_alignment_budgets_change_different_results(inputs, projection):
    system, construct, (d, _) = inputs
    _, matches, _ = dcx_intervals()
    report = assess_domain_architecture(construct, matches)
    single = project_family_environment(
        system, None, reference_sequence=construct.sequence, selection=[d[-1]]
    )
    assert report.for_chain(single, 2) == report.for_chain(projection, 2)
    assert report.for_group(single, d[-1]) == (report.assessments[1],)
    with pytest.raises(ValueError, match="one placement"):
        report.for_chain(single, 3)
    with pytest.raises(ValueError, match="sequence"):
        report.for_chain(replace(single, reference_sequence=construct.sequence[1:]), 2)

    limited = project_family_environment(
        system,
        None,
        reference_sequence=construct.sequence,
        selection=[219],
        max_alignment_cells=1,
    )
    first, second = report.for_chain(limited, 2)
    assert first.subject_count == 0 and second.subject_count == 81
    assert first.represented_count is second.represented_count is None
    assert second.placement.issue == "alignment_cell_budget"
    blocked = assess_domain_architecture(construct, matches, max_alignment_cells=1)
    _, missing = blocked.for_chain(projection, 2)
    assert missing.interval_length == 84
    assert missing.subject_count is missing.represented_count is None
    assert missing.assessment.stop_reason == "alignment_cell_budget"
