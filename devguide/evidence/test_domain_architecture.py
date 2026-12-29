"""Control ambiguous intervals, agreed identities and the two copies of 1TCD."""

from dataclasses import replace

import pytest

from devguide.evidence.tim_alignments import tim_inputs
from proteinmt.family import (
    AlignedRow,
    DomainMatch,
    assess_domain_architecture,
    get_conservation_profile,
    project_family_environment,
)
from proteinmt.variant import ProteinForm


@pytest.fixture(scope="module", autouse=True)
def providers():
    pytest.importorskip("molsysmt")
    pytest.importorskip("Bio")


def _form(name, sequence):
    return ProteinForm(name, sequence, None, None, None)


FRAGMENT = DomainMatch("hit", "repeat.1", _form("fragment", "ACDE"), 0, 4)
REPEAT = _form("double", "ACDEGGACDE")


def test_repeated_fragment_keeps_conflict_witnesses_without_calling_two_domains():
    result = assess_domain_architecture(REPEAT, [FRAGMENT])
    (item,) = result.assessments
    assert item.status == "conflicting" and item.scope == "unresolved"
    assert item.optimal_alignment_count == item.examined_alignments == 2
    assert {w.subject_positions for w in item.witnesses} == {(0, 1, 2, 3), (6, 7, 8, 9)}
    assert item.covered_positions is item.interval_coverage is result.coverage is None
    assert result.ordered == result.for_position(2) == ()
    triple = assess_domain_architecture(_form("triple", "ACDE" * 3), [FRAGMENT])
    (item,) = triple.assessments
    assert item.optimal_alignment_count == 3 and len(item.witnesses) == 2
    assert triple.coverage is None


@pytest.mark.parametrize(
    "limits, reason, count",
    [
        ({"max_alignment_cells": 1}, "alignment_cell_budget", 0),
        ({"max_alignments": 1}, "alignment_budget", 1),
    ],
)
def test_first_witness_cannot_replace_an_unfinished_search(limits, reason, count):
    result = assess_domain_architecture(REPEAT, [FRAGMENT], **limits)
    (item,) = result.assessments
    assert item.status == "unevaluated" and item.stop_reason == reason
    assert item.examined_alignments == len(item.witnesses) == count
    assert item.covered_positions is None and result.coverage is None
    for name, limit in limits.items():
        assert getattr(item, name) == limit


def test_source_context_resolves_repeats_and_overlaps_count_once():
    left = DomainMatch("left", "repeat.1", REPEAT, 0, 4, complete=True)
    right = replace(left, match_id="right", start=6, stop=10)
    bridge = DomainMatch("bridge", "other.1", REPEAT, 2, 8)
    inputs = (right, FRAGMENT, bridge, left)
    report = assess_domain_architecture(REPEAT, iter(inputs))
    assert tuple(a.match for a in report.assessments) == inputs
    assert tuple(a.match for a in report.ordered) == (left, bridge, right)
    assert tuple(a.match for a in report.for_position(6)) == (bridge, right)
    assert report.coverage == 1 and all(a.scope == "regional" for a in report.ordered)
    family = report.for_family("repeat.1")
    assert len(family.assessments) == 3 and len(family.ordered) == 2
    assert family.coverage == 8 / 10 and family.for_position(5) == ()
    assert report.for_family("missing").coverage is None


@pytest.mark.parametrize(
    "sequence, complete, positions, scope",
    [
        ("ACDE", True, (0, 1, 2, 3), "whole_form"),
        ("ACDE", None, (0, 1, 2, 3), "regional"),
        ("ACDE", False, (0, 1, 2, 3), "partial"),
        ("ACFE", True, (0, 1, 3), "partial"),
        ("ACE", True, (0, 1, 2), "partial"),
        ("ACGDE", True, (0, 1, 3, 4), "regional"),
    ],
)
def test_distinguish_supplied_completeness_and_exact_coverage(
    sequence, complete, positions, scope
):
    report = assess_domain_architecture(
        _form("subject", sequence), [replace(FRAGMENT, complete=complete)]
    )
    (item,) = report.assessments
    assert item.status == "agreed" and item.scope == scope
    assert item.covered_positions == positions
    assert item.interval_coverage == len(positions) / 4
    assert report.coverage == len(positions) / len(sequence)


def test_an_unresolved_letter_keeps_its_source_position_without_coverage():
    form = _form("unknown", "AXDE")
    hit = DomainMatch("hit", "example", form, 1, 2)
    report = assess_domain_architecture(form, [hit])
    (item,) = report.assessments
    assert item.status == "agreed" and item.witnesses[0].subject_positions == (1,)
    assert item.covered_positions == () and report.coverage == 0
    assert report.for_position(1) == ()


def test_tim_on_the_represented_copy_retains_both_group_axes():
    pytest.importorskip("mdtraj")
    system, subject, hit = tim_inputs()
    report = assess_domain_architecture(subject, [hit])
    (item,) = report.assessments
    # DBREF and the Pfam source range give 7–250 within the copy starting at 3.
    assert item.covered_positions == tuple(range(4, 248))
    assert item.scope == "regional" and item.interval_coverage == 1
    assert report.coverage == 244 / 249
    projection = project_family_environment(
        system, None, reference_sequence=subject.sequence, selection=[5, 254, 248, 496]
    )
    for group in (5, 254):
        assert report.for_group(projection, group) == (item,)
        assert projection.for_group(group).reference_position == 6
    for group in (248, 496):
        assert report.for_group(projection, group) == ()
    with pytest.raises(ValueError, match="outside"):
        report.for_group(projection, 1)
    short = project_family_environment(
        system, None, reference_sequence=hit.source.sequence, selection=[248]
    )
    with pytest.raises(ValueError, match="sequence"):
        report.for_group(short, 248)
    fragment = assess_domain_architecture(hit.source, [hit])
    assert fragment.for_group(short, 248) is None
    other = get_conservation_profile(
        [AlignedRow("other", subject.sequence)], reference="other"
    )
    with pytest.raises(ValueError, match="occurrence"):
        report.for_group(replace(projection, family=other), 5)
