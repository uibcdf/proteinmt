"""Validate an original sequence and the declared profile axis before inspection."""

from collections.abc import Mapping, Set

from argdigest import arg_digest

from proteinmt._sequence import _check_reference_sequence
from proteinmt.biophysics._position_profile import PositionProfile, ProfileReview
from proteinmt.biophysics._profile_comparison import PositionLabels, ProfileComparison
from proteinmt.family._family_environment import _check_projection_sequence
from proteinmt.family._partition import FamilyPartition
from proteinmt.variant import _require_text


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


def _comparison(value, context):
    if not isinstance(value, ProfileComparison):
        raise TypeError("expected a ProfileComparison")
    return value


@arg_digest.map(
    argument_digestion=False,
    comparison={"kind": "proteinmt", "rules": [_comparison]},
    reference={"kind": "proteinmt", "rules": [_labels]},
)
def revision_request(comparison, reference):
    original = comparison.reference
    if original.reference != reference.reference:
        raise ValueError("label revision requires the same protein form")
    if (original.endpoint, original.conditions) != (
        reference.endpoint,
        reference.conditions,
    ):
        raise ValueError("label revision requires the same endpoint and conditions")
    return original


def _source(value, context):
    if not isinstance(value, (ProfileComparison, ProfileReview)):
        raise TypeError("expected a ProfileReview or ProfileComparison")
    return value


@arg_digest.map(
    argument_digestion=False,
    source={"kind": "proteinmt", "rules": [_source]},
)
def projection_request(environment, source):
    sequence = (
        source.sequence
        if isinstance(source, ProfileReview)
        else source.reference.reference.sequence
    )
    _check_projection_sequence(sequence, environment)


def _comparisons(value, context):
    if isinstance(value, (str, bytes, Mapping, Set)):
        raise TypeError("expected an ordered iterable of ProfileComparison records")
    rows = tuple(_comparison(row, context) for row in value)
    if not rows:
        raise ValueError("expected at least one comparison")
    return rows


@arg_digest.map(
    argument_digestion=False,
    comparisons={"kind": "proteinmt", "rules": [_comparisons]},
)
def panel_request(comparisons, baseline, partition):
    _require_text("baseline", baseline)
    if partition is not None and not isinstance(partition, FamilyPartition):
        raise TypeError("expected a FamilyPartition")
    forms = {}
    expected = comparisons[0]
    definitions = None
    for comparison in comparisons:
        ref = comparison.reference
        key = ref.reference.form_id
        if key in forms:
            raise ValueError("duplicate protein form in panel")
        forms[key] = ref.reference.sequence
        if (ref.endpoint, ref.conditions, comparison.higher_is_positive) != (
            expected.reference.endpoint,
            expected.reference.conditions,
            expected.higher_is_positive,
        ):
            raise ValueError("different endpoint, conditions or score direction")
        methods = {
            p.method: (p.scale, p.endpoint, p.conditions)
            for p in (r.review.profile for r in comparison.rows)
        }
        if len(comparison.rows) != 2 or len(methods) != 2 or baseline not in methods:
            raise ValueError(
                "expected exactly two different methods including the baseline"
            )
        if definitions is None:
            definitions = methods
        elif definitions != methods:
            raise ValueError(
                "different method revisions, score scales, endpoints or conditions"
            )
    if partition is not None:
        if partition.evaluation != forms.keys():
            raise ValueError("evaluation must cover the exact panel of proteins")
        if partition.sequences is not None and any(
            partition.sequences[k] != seq for k, seq in forms.items()
        ):
            raise ValueError("family inventory and panel sequences differ")
    return comparisons, next(key for key in definitions if key != baseline)
