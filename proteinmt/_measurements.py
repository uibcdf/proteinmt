"""Common checks for scalar measurements and one-sided limits."""

from math import isfinite

_REVERSE_RELATION = {"=": "=", "<": ">", "<=": ">=", ">": "<", ">=": "<="}


def _scalar_quantity(value, unit, name):
    """Validate a reported scalar in the explicit unit required by the endpoint."""
    from proteinmt._providers import quantities

    puw = quantities()
    quantity = puw.ensure_quantity(
        value,
        dimensionality=puw.get_dimensionality("1 " + unit),
        to_unit=unit,
        standardized=False,
    )
    if not puw.check(quantity, shape=()) or not isfinite(
        puw.get_value(quantity, to_unit=unit)
    ):
        raise ValueError(f"expected a finite scalar {name}")
    return quantity
