"""Resolve an explicit family interval before any molecular operations."""

from numbers import Integral

from argdigest import arg_digest

from proteinmt._sequence import _check_reference_sequence
from proteinmt.family._family_profile import ConservationProfile


def _start(value, context):
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError("family_start must be a zero-based integer")
    if value < 0:
        raise ValueError("family_start must be nonnegative")
    return int(value)


@arg_digest.map(
    argument_digestion=False,
    family_start={"kind": "proteinmt", "rules": [_start]},
)
def family_axis(family, reference_sequence, family_start):
    """Keep the full sequence authoritative and never infer a fragment location."""
    if family is None:
        if family_start is not None:
            raise ValueError("family_start requires a family profile")
        _check_reference_sequence(reference_sequence)
        return reference_sequence, None
    if not isinstance(family, ConservationProfile):
        raise TypeError("supply a ConservationProfile")
    fragment = family.reference_sequence
    if family_start is None:
        if reference_sequence is not None and reference_sequence != fragment:
            raise ValueError(
                "reference sequence differs from the ungapped family reference"
            )
        return fragment, 0
    if reference_sequence is None:
        raise ValueError("family_start requires the complete reference_sequence")
    _check_reference_sequence(reference_sequence)
    if not fragment or not reference_sequence.startswith(fragment, family_start):
        raise ValueError("family reference must match the interval at family_start")
    return reference_sequence, family_start
