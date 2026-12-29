"""Check the supplied comparison, reviewed energies and optional study labels."""

from collections.abc import Iterable, Mapping

from argdigest import arg_digest

from proteinmt._folding_evidence import FoldingDDG
from proteinmt.variant import ProteoformComparison, _require_text


def _comparison(value, context):
    if not isinstance(value, ProteoformComparison):
        raise TypeError("expected a ProteoformComparison")
    return value


def _records(value, context):
    if isinstance(value, FoldingDDG):
        return (value,)
    if not isinstance(value, Iterable) or isinstance(value, (str, bytes, Mapping)):
        raise TypeError("expected reviewed FoldingDDG records")
    records = tuple(value)
    if not all(isinstance(record, FoldingDDG) for record in records):
        raise TypeError("expected reviewed FoldingDDG records")
    return records


def _label(value, context):
    if value is not None:
        _require_text("study label", value)
    return value


@arg_digest.map(
    argument_digestion=False,
    comparison={"kind": "proteinmt", "rules": [_comparison]},
    folding_ddg={"kind": "proteinmt", "rules": [_records]},
    states={"kind": "proteinmt", "rules": [_label]},
    conditions={"kind": "proteinmt", "rules": [_label]},
)
def proteoform_ddg_request(comparison, folding_ddg, states, conditions):
    return folding_ddg
