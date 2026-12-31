"""Check identities and supplied records before interpreting design requirements."""

from collections.abc import Mapping, Set

from argdigest import arg_digest

from proteinmt._peptide_product import PeptideReference, _check_placements
from proteinmt._sequence import _check_form_ids, _check_reference
from proteinmt.biophysics import PropertyComparison, compare_properties
from proteinmt.design import DesignBrief, DesignCandidate
from proteinmt.variant import (
    Contrast,
    Observation,
    ProteinForm,
    ProteoformComparison,
    review_contrast,
    review_observation,
)


def _candidate(value, context):
    if not isinstance(value, DesignCandidate):
        raise TypeError("expected a DesignCandidate")
    return value


def _brief(value, context):
    if not isinstance(value, DesignBrief):
        raise TypeError("expected a DesignBrief")
    return value


def _evidence(value, context):
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise TypeError("supply evidence by requirement ID")
    return value


def _verified_forms(item):
    """Reject stale derived fields when a caller reconstructs a result by hand."""
    if isinstance(item, Observation):
        if review_observation(item.form, item.readout, item.reading) != item:
            raise ValueError("inconsistent observation")
        return (item.form,)
    pair = item.forms.reference, item.forms.alternate
    if isinstance(item, PropertyComparison):
        expected = compare_properties(
            *pair,
            reference_reading=item.reference_reading,
            alternate_reading=item.alternate_reading,
            order=item.order,
            correlation=item.correlation,
        )
        if item != expected:
            raise ValueError("inconsistent property comparison")
    if isinstance(item, Contrast):
        expected = review_contrast(
            *pair,
            readout=item.reference.readout,
            reference_reading=item.reference.reading,
            alternate_reading=item.alternate.reading,
            forecast=item.forecast,
        )
        if item != expected:
            raise ValueError("inconsistent contrast")
    return pair


@arg_digest.map(
    argument_digestion=False,
    candidate={"kind": "proteinmt", "rules": [_candidate]},
    brief={"kind": "proteinmt", "rules": [_brief]},
    evidence={"kind": "proteinmt", "rules": [_evidence]},
)
def design_request(candidate, brief, evidence):
    if candidate.parent != brief.parent:
        raise ValueError("candidate and brief must specify the same parent")
    rules = {r.requirement_id: r for r in brief.requirements}
    forms = [candidate.form]
    if candidate.parent is not None:
        forms.append(candidate.parent)
    records = {}
    for key, supplied in evidence.items():
        if key not in rules:
            raise ValueError(f"unknown requirement {key!r}")
        expected = rules[key]._evidence_type
        if isinstance(
            supplied, (Observation, Contrast, ProteoformComparison, PropertyComparison)
        ):
            supplied = (supplied,)
        if isinstance(supplied, (str, bytes, Mapping)):
            raise TypeError(f"expected {expected.__name__} for {key!r}")
        values = tuple(supplied)
        for item in values:
            if not isinstance(item, expected):
                raise TypeError(f"expected {expected.__name__} for {key!r}")
            forms.extend(_verified_forms(item))
        records[key] = values
    _check_form_ids(forms)
    return records


def _product(value, context):
    if not isinstance(value, ProteinForm):
        raise TypeError("expected a product ProteinForm")
    if value.sequence is not None:
        _check_reference(value)
    return value


def _placements(value, context):
    if isinstance(value, (str, bytes, Mapping, Set)):
        raise TypeError("expected ordered placements")
    values = tuple(value)
    _check_placements(values)
    return values


def _peptide(value, context):
    if not isinstance(value, PeptideReference):
        raise TypeError("expected a PeptideReference")
    return value


@arg_digest.map(
    argument_digestion=False,
    product={"kind": "proteinmt", "rules": [_product]},
    placements={"kind": "proteinmt", "rules": [_placements]},
    peptide={"kind": "proteinmt", "rules": [_peptide]},
)
def product_request(product, placements, assessment, peptide):
    if product.sequence is not None and any(
        p.selection is not None and p.selection[-1] >= len(product.sequence)
        for p in placements
    ):
        raise ValueError("placement outside the product sequence")
    return placements, peptide.resolve(assessment)
