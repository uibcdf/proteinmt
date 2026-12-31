"""Check the supplied comparison, reviewed energies and optional study labels."""

from collections.abc import Iterable, Mapping, Set

from argdigest import arg_digest

from proteinmt._folding_evidence import FoldingDDG
from proteinmt._sequence import _check_form_ids
from proteinmt.biophysics._folding_review import FoldingReview
from proteinmt.variant import ProteoformComparison, _require_text


def _comparison(value, context):
    if not isinstance(value, ProteoformComparison):
        raise TypeError("expected a ProteoformComparison")
    return value


def _records(value, context):
    if isinstance(value, FoldingReview):
        return value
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


def _column(value, *, allow_missing):
    if not isinstance(value, Iterable) or isinstance(value, (str, bytes, Mapping, Set)):
        raise TypeError("expected an ordered series of folding records")
    items = tuple(value)
    if not all(
        isinstance(item, FoldingDDG) or (allow_missing and item is None)
        for item in items
    ):
        raise TypeError("expected reviewed FoldingDDG records")
    return items


def _measurements(value, context):
    return _column(value, allow_missing=False)


def _predictions(value, context):
    if not isinstance(value, Mapping):
        raise TypeError("expected predictions keyed by method revision")
    columns = []
    for name, items in value.items():
        _require_text("method revision", name)
        columns.append((name, _column(items, allow_missing=True)))
    return tuple(columns)


@arg_digest.map(
    argument_digestion=False,
    measurements={"kind": "proteinmt", "rules": [_measurements]},
    predictions={"kind": "proteinmt", "rules": [_predictions]},
)
def prediction_request(measurements, predictions):
    if not measurements or not predictions:
        raise ValueError("supply at least one measurement and one method")
    for name, items in predictions:
        if len(items) != len(measurements):
            raise ValueError(f"expected one entry per measurement for {name!r}")
    _check_form_ids(
        form
        for records in (measurements, *(items for _, items in predictions))
        for record in records
        if record is not None
        for form in (record.forms.reference, record.forms.alternate)
    )
    return measurements, predictions


@arg_digest.map(
    argument_digestion=False,
    comparison={"kind": "proteinmt", "rules": [_comparison]},
    folding_ddg={"kind": "proteinmt", "rules": [_records]},
    states={"kind": "proteinmt", "rules": [_label]},
    conditions={"kind": "proteinmt", "rules": [_label]},
)
def proteoform_ddg_request(comparison, folding_ddg, states, conditions):
    if isinstance(folding_ddg, FoldingReview):
        if folding_ddg.reference != comparison.forms.reference:
            raise ValueError("the loaded review must use the same reference form")
        return folding_ddg.folding_ddg, folding_ddg
    return folding_ddg, None
