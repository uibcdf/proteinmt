"""Validate supplied protein intervals before loading a molecular provider."""

from argdigest import arg_digest

from proteinmt._sequence import _check_reference
from proteinmt.family._domains import DomainMatch
from proteinmt.family._intervals import _check_form_ids
from proteinmt.function import FunctionalEvidence, FunctionalHypothesis


def _subject(value, context):
    _check_reference(value)
    return value


def _matches(value, context):
    matches = tuple(value)
    if not all(isinstance(m, DomainMatch) for m in matches):
        raise TypeError("supply DomainMatch records")
    if len({m.match_id for m in matches}) != len(matches):
        raise ValueError("each domain match needs a distinct match_id")
    return matches


@arg_digest.map(
    argument_digestion=False,
    subject={"kind": "proteinmt", "rules": [_subject]},
    matches={"kind": "proteinmt", "rules": [_matches]},
)
def domain_request(subject, matches):
    """A versioned form ID must retain its identity throughout a review."""
    _check_form_ids((subject, *(match.source for match in matches)))
    return matches


def _hypothesis(value, context):
    if not isinstance(value, FunctionalHypothesis):
        raise TypeError("expected a FunctionalHypothesis")
    return value


def _evidence(value, context):
    records = tuple(value)
    if not all(isinstance(item, FunctionalEvidence) for item in records):
        raise TypeError("supply FunctionalEvidence records")
    if len({item.evidence_id for item in records}) != len(records):
        raise ValueError("each original observation needs a distinct evidence_id")
    return records


@arg_digest.map(
    argument_digestion=False,
    subject={"kind": "proteinmt", "rules": [_subject]},
    hypothesis={"kind": "proteinmt", "rules": [_hypothesis]},
    evidence={"kind": "proteinmt", "rules": [_evidence]},
)
def annotation_request(subject, hypothesis, evidence):
    """Check all occurrence identities, including those excluded from comparison."""
    _check_form_ids(
        (subject, hypothesis.source, *(e.hypothesis.source for e in evidence))
    )
    return evidence
