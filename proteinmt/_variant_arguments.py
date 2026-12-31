"""Validate ordered observations and forms before scientific work."""

from collections.abc import Iterable, Mapping, Set
from numbers import Integral

from argdigest import arg_digest

from proteinmt._sequence import _check_form_ids, _check_reference_sequence
from proteinmt.variant import (
    ProteinForm,
    ProteoformComparison,
    Readout,
    VariantObservation,
    _check_features,
    compare_forms,
)


def _form(value, context):
    if not isinstance(value, ProteinForm):
        raise TypeError("expected a ProteinForm")
    if value.sequence is not None:
        _check_reference_sequence(value.sequence)
    return value


def _budget(value, context):
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError("max_alignment_cells must be an integer")
    if value < 1:
        raise ValueError("max_alignment_cells must be positive")
    return int(value)


def _ordered(value, context):
    if not isinstance(value, Iterable) or isinstance(value, (str, bytes, Mapping, Set)):
        raise TypeError("expected an ordered iterable of records")
    return tuple(value)


@arg_digest.map(
    argument_digestion=False,
    reference={"kind": "proteinmt", "rules": [_form]},
    alternate={"kind": "proteinmt", "rules": [_form]},
    features={"kind": "proteinmt", "rules": [_ordered]},
    max_alignment_cells={"kind": "proteinmt", "rules": [_budget]},
)
def proteoform_request(reference, alternate, max_alignment_cells, features):
    forms = compare_forms(reference, alternate)
    _check_features(forms, features)
    return forms, max_alignment_cells, features


def _readout(value, context):
    if not isinstance(value, Readout):
        raise TypeError("expected a Readout")
    return value


@arg_digest.map(
    argument_digestion=False,
    reference={"kind": "proteinmt", "rules": [_form]},
    variants={"kind": "proteinmt", "rules": [_ordered]},
    readout={"kind": "proteinmt", "rules": [_readout]},
    observations={"kind": "proteinmt", "rules": [_ordered]},
)
def variant_request(reference, variants, readout, observations):
    if not variants or len(variants) != len(observations):
        raise ValueError(
            "supply at least one variant and one observation per occurrence"
        )
    pairs = []
    for variant, observation in zip(variants, observations, strict=True):
        if not isinstance(observation, VariantObservation):
            raise TypeError("expected a VariantObservation for each occurrence")
        if isinstance(variant, ProteoformComparison):
            if variant.forms.reference != reference:
                raise ValueError("comparison must use the exact requested reference")
            alternate, comparison = variant.forms.alternate, variant
        else:
            alternate, comparison = _form(variant, None), None
        pairs.append((alternate, comparison, observation))
    _check_form_ids(alternate for alternate, _, _ in pairs)
    return pairs
