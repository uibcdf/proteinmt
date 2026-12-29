"""Validate the public property comparison before loading PyUnitWizard."""

from math import isfinite
from numbers import Real

from argdigest import arg_digest

from proteinmt.biophysics._properties import PropertyReading
from proteinmt.variant import compare_forms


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
