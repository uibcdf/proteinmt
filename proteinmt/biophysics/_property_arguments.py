"""Validate the public property comparison before loading PyUnitWizard."""

from collections.abc import Mapping, Set
from math import isfinite
from numbers import Real

from argdigest import arg_digest

from proteinmt.biophysics._properties import PropertyReading
from proteinmt.variant import ProteinForm, compare_forms


def _reading(value, context):
    if value is not None and not isinstance(value, PropertyReading):
        raise TypeError("expected a PropertyReading or None")
    return value


def _order(value, context):
    if value not in ("alternate_minus_reference", "reference_minus_alternate"):
        raise ValueError("specify the subtraction order")
    return value


def _correlation(value, context):
    if value is not None and (
        isinstance(value, bool)
        or not isinstance(value, Real)
        or not isfinite(value)
        or not -1 <= value <= 1
    ):
        raise ValueError("correlation must be between -1 and 1 or None")
    return value


@arg_digest.map(
    argument_digestion=False,
    reference_reading={"kind": "proteinmt", "rules": [_reading]},
    alternate_reading={"kind": "proteinmt", "rules": [_reading]},
    order={"kind": "proteinmt", "rules": [_order]},
    correlation={"kind": "proteinmt", "rules": [_correlation]},
)
def property_request(
    reference, alternate, reference_reading, alternate_reading, order, correlation
):
    """Retain the caller's declared pair independently of the measured pair."""
    return compare_forms(reference, alternate)


def _ordered(value, kind):
    if isinstance(value, (str, bytes, Mapping, Set)):
        raise TypeError(f"expected ordered {kind.__name__} inputs")
    records = tuple(value)
    if not all(isinstance(r, kind) for r in records):
        raise TypeError(f"expected {kind.__name__} records")
    return records


def _readings(value, context):
    records = _ordered(value, PropertyReading)
    if len({r.source for r in records}) != len(records):
        raise ValueError("expected a distinct source per reading")
    return records


@arg_digest.map(
    argument_digestion=False,
    readings={"kind": "proteinmt", "rules": [_readings]},
)
def series_request(form, readings, exposure, structure_form):
    from proteinmt.biophysics._exposure import ExposureReview
    from proteinmt.family._family_environment import _check_projection_sequence

    if not isinstance(form, ProteinForm):
        raise TypeError("expected a ProteinForm")
    if (exposure is None) != (structure_form is None):
        raise ValueError("supply exposure and structure_form together")
    comparison = None
    if exposure is not None:
        if not isinstance(exposure, ExposureReview) or exposure.projection is None:
            raise TypeError("expected an exposure review with a molecular projection")
        if not isinstance(structure_form, ProteinForm):
            raise TypeError("expected a structural ProteinForm")
        _check_projection_sequence(form.sequence, exposure.projection)
        _check_projection_sequence(structure_form.sequence, exposure.projection)
        if form != structure_form:
            comparison = compare_forms(form, structure_form)
    return readings, comparison


def _pairs(value, context):
    from proteinmt.biophysics._property_series import PropertyPair

    rows = _ordered(value, PropertyPair)
    seen = set()
    for row in rows:
        key = row.reference_source, row.alternate_source
        if key in seen:
            raise ValueError("repeated measurement pair")
        seen.add(key)
        _correlation(row.correlation, context)
    return rows


@arg_digest.map(
    argument_digestion=False,
    pairs={"kind": "proteinmt", "rules": [_pairs]},
    order={"kind": "proteinmt", "rules": [_order]},
)
def series_pair_request(reference, alternate, pairs, order):
    from proteinmt.biophysics._property_series import PropertySeries

    if not isinstance(reference, PropertySeries) or not isinstance(
        alternate, PropertySeries
    ):
        raise TypeError("expected two property series")
    forms = compare_forms(reference.form, alternate.form)
    # Reject a bad source before executing any comparison.
    return forms, tuple(
        (
            reference.for_source(p.reference_source),
            alternate.for_source(p.alternate_source),
            p.correlation,
        )
        for p in pairs
    )
