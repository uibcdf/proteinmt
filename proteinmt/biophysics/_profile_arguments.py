"""Validate an original sequence and the declared profile axis before inspection."""

from argdigest import arg_digest

from proteinmt._sequence import _check_reference_sequence
from proteinmt.biophysics._position_profile import PositionProfile


def _sequence(value, context):
    _check_reference_sequence(value)
    return value


def _profile(value, context):
    if not isinstance(value, PositionProfile):
        raise TypeError("expected a PositionProfile")
    return value


@arg_digest.map(
    argument_digestion=False,
    sequence={"kind": "proteinmt", "rules": [_sequence]},
    profile={"kind": "proteinmt", "rules": [_profile]},
)
def profile_request(sequence, profile):
    """Only a full-length input can use an implicit source axis."""
    positions = profile.source_positions
    if positions is None:
        if len(profile.effective_sequence) != len(sequence):
            raise ValueError("supply source_positions when the input length differs")
        return range(len(sequence))
    if positions[-1] >= len(sequence):
        raise ValueError("source position outside the original sequence")
    return positions
