"""Validate a proteoform comparison before loading MolSysMT."""

from numbers import Integral

from argdigest import arg_digest

from proteinmt._sequence import _check_reference_sequence
from proteinmt.variant import ProteinForm, compare_forms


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


@arg_digest.map(
    argument_digestion=False,
    reference={"kind": "proteinmt", "rules": [_form]},
    alternate={"kind": "proteinmt", "rules": [_form]},
    max_alignment_cells={"kind": "proteinmt", "rules": [_budget]},
)
def proteoform_request(reference, alternate, max_alignment_cells):
    return compare_forms(reference, alternate), max_alignment_cells
