"""Validate an original sequence and the declared profile axis before inspection."""

from collections.abc import Mapping, Set

from argdigest import arg_digest

from proteinmt._sequence import _check_reference_sequence
from proteinmt.biophysics._position_profile import PositionProfile
from proteinmt.biophysics._profile_comparison import PositionLabels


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


def _labels(value, context):
    if not isinstance(value, PositionLabels):
        raise TypeError("expected PositionLabels")
    return value


def _profiles(value, context):
    if isinstance(value, (str, bytes, Mapping, Set)):
        raise TypeError("expected an ordered iterable of PositionProfile records")
    profiles = tuple(_profile(p, context) for p in value)
    if not profiles:
        raise ValueError("expected at least one profile")
    return profiles


def _direction(value, context):
    if type(value) is not bool:
        raise TypeError("higher_is_positive must be a bool")
    return value


@arg_digest.map(
    argument_digestion=False,
    reference={"kind": "proteinmt", "rules": [_labels]},
    profiles={"kind": "proteinmt", "rules": [_profiles]},
    higher_is_positive={"kind": "proteinmt", "rules": [_direction]},
)
def comparison_request(reference, profiles, higher_is_positive):
    return profiles
