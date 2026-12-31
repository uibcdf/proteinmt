"""Validate a family inventory without inferring its development set."""

from collections.abc import Mapping
from types import MappingProxyType

from argdigest import arg_digest

from proteinmt._sequence import _check_reference_sequence
from proteinmt.variant import _require_text


def _entries(value, field):
    if isinstance(value, (str, bytes, Mapping)):
        raise TypeError(f"expected a collection of {field} identifiers")
    ids = tuple(value)
    for key in ids:
        _require_text(field, key)
    if len(set(ids)) != len(ids):
        raise ValueError(f"duplicate {field} identifier")
    return frozenset(ids)


def _inventory(value, context):
    if not isinstance(value, Mapping):
        raise TypeError(
            "annotations must map protein identifiers to family identifiers"
        )
    if not value:
        raise ValueError("empty protein inventory")
    result = {}
    for key, labels in value.items():
        _require_text("protein identifier", key)
        result[key] = _entries(labels, "family")
    return MappingProxyType(result)


@arg_digest.map(
    argument_digestion=False,
    annotations={"kind": "proteinmt", "rules": [_inventory]},
)
def partition_request(annotations, source, development, evaluation, sequences):
    _require_text("source", source)
    if (development is None) != (evaluation is None):
        raise ValueError("supply both development and evaluation, or neither")
    if development is None:
        evaluation = frozenset(annotations)
    else:
        development = _entries(development, "development")
        evaluation = _entries(evaluation, "evaluation")
        if not development or not evaluation:
            raise ValueError("both parts of a declared partition must be nonempty")
        if development & evaluation or development | evaluation != annotations.keys():
            raise ValueError("expected a disjoint and exhaustive protein partition")
    if sequences is not None:
        if not isinstance(sequences, Mapping) or sequences.keys() != annotations.keys():
            raise ValueError("sequences must cover the exact protein inventory")
        sequences = MappingProxyType(dict(sequences))
        for sequence in sequences.values():
            _check_reference_sequence(sequence)
    return annotations, development, evaluation, sequences
