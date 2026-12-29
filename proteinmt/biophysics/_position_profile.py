"""Review supplied dimensionless position scores on an exact protein sequence."""

from collections.abc import Mapping, Set
from dataclasses import dataclass
from math import isfinite
from numbers import Integral, Real
from typing import Literal

from proteinmt._display import _summary
from proteinmt._sequence import _check_position, _check_reference_sequence
from proteinmt.biophysics._positions import CopyPosition, _copy_positions
from proteinmt.family._family_environment import (
    FamilyEnvironment,
    _check_projection_sequence,
)
from proteinmt.variant import _require_text


def _axis(name, items, length):
    if isinstance(items, (str, bytes, Mapping, Set)):
        raise TypeError(f"{name} must be an ordered sequence")
    axis = tuple(items)
    if len(axis) != length:
        raise ValueError(f"{name} must have one entry per effective position")
    return axis


def _check_score(name, value):
    if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value):
        raise ValueError(f"{name} must be a finite dimensionless number or None")


@dataclass(frozen=True, slots=True, kw_only=True)
class PositionProfile:
    """One supplied score series, in order of the method's effective sequence.

    Include the method revision and the meaning of its dimensionless scale.
    Use None for an unscored input. A shortened input needs its original
    zero-based source positions. A display label never selects a sequence.
    """

    method: str
    endpoint: str
    scale: str
    effective_sequence: str
    values: tuple[float | None, ...]
    source_positions: tuple[int, ...] | None = None
    uncertainties: tuple[float | None, ...] | None = None
    uncertainty_definition: str | None = None
    conditions: str | None = None
    label: str | None = None

    def __post_init__(self):
        for field in ("method", "endpoint", "scale"):
            _require_text(field, getattr(self, field))
        for field in ("uncertainty_definition", "conditions", "label"):
            if getattr(self, field) is not None:
                _require_text(field, getattr(self, field))
        _check_reference_sequence(self.effective_sequence)
        length = len(self.effective_sequence)
        values = _axis("values", self.values, length)
        for value in values:
            if value is not None:
                _check_score("value", value)
        object.__setattr__(self, "values", values)

        if self.source_positions is not None:
            positions = _axis("source_positions", self.source_positions, length)
            previous = -1
            for position in positions:
                if isinstance(position, bool) or not isinstance(position, Integral):
                    raise TypeError("expected integer source positions")
                if position <= previous:
                    raise ValueError(
                        "source positions must be nonnegative and strictly increasing"
                    )
                previous = position
            object.__setattr__(self, "source_positions", positions)

        if self.uncertainties is not None:
            errors = _axis("uncertainties", self.uncertainties, length)
            for value, error in zip(values, errors, strict=True):
                if error is None:
                    continue
                _check_score("uncertainty", error)
                if error < 0 or value is None:
                    raise ValueError(
                        "supply a nonnegative uncertainty only for a reported score"
                    )
                if self.uncertainty_definition is None:
                    raise ValueError(
                        "supply an uncertainty_definition for reported uncertainties"
                    )
            object.__setattr__(self, "uncertainties", errors)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            method=self.method,
            endpoint=self.endpoint,
            effective_length=len(self.effective_sequence),
        )


@dataclass(frozen=True, slots=True)
class ProfilePosition:
    """One original sequence position with its optional index in the saved input."""

    position: int
    symbol: str
    effective_position: int | None
    status: Literal["scored", "unscored", "excluded", "incompatible"]
    value: float | None
    uncertainty: float | None


@dataclass(frozen=True, slots=True)
class ProfileReview:
    """A supplied profile and its applicability on the complete source axis."""

    sequence: str
    profile: PositionProfile
    rows: tuple[ProfilePosition, ...]
    mismatch_positions: tuple[int, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            endpoint=self.profile.endpoint,
            positions=len(self.rows),
            mismatches=len(self.mismatch_positions),
            coverage=self.coverage,
        )

    @property
    def input_coverage(self) -> float:
        """Share of source positions included in the declared input map."""
        return len(self.profile.effective_sequence) / len(self.sequence)

    @property
    def values(self) -> tuple[float | None, ...] | None:
        """One score or missing value per original position on a compatible input."""
        if self.mismatch_positions:
            return None
        return tuple(row.value for row in self.rows)

    @property
    def scored_mask(self) -> tuple[bool, ...] | None:
        """Reported scores on the original axis, withheld for incompatible input."""
        if self.mismatch_positions:
            return None
        return tuple(row.status == "scored" for row in self.rows)

    @property
    def coverage(self) -> float | None:
        """Fraction of the original sequence with an applicable, reported score."""
        mask = self.scored_mask
        return None if mask is None else sum(mask) / len(self.sequence)

    def for_position(self, position: int) -> ProfilePosition:
        """Look up a zero-based original position, including excluded residues."""
        _check_position(position, self.sequence)
        return self.rows[position]

    def for_group(
        self, environment: FamilyEnvironment, group_index: int
    ) -> ProfilePosition | None:
        """Look up a selected MolSysMT group through an identical reference pair."""
        _check_projection_sequence(self.sequence, environment)
        site = environment.for_group(group_index)
        if site.status != "identical":
            return None
        return self.for_position(site.reference_position)

    def placements_for_position(
        self, environment: FamilyEnvironment, position: int
    ) -> tuple[CopyPosition, ...]:
        """Inspect the complete molecular copies independently of score availability."""
        _check_projection_sequence(self.sequence, environment)
        _check_position(position, self.sequence)
        return _copy_positions(environment, position)


def review_position_profile(sequence: str, profile: PositionProfile) -> ProfileReview:
    """Read a saved dimensionless property profile without running its method.

    Supply an exact ungapped uppercase sequence. Shortened inputs require
    an explicit map from each effective position to its original position.
    The map is never inferred from letters. A disagreement anywhere in
    the effective input can affect contextual scores everywhere. Keep the
    original report but withhold all scores on the requested sequence.
    """
    from proteinmt.biophysics._profile_arguments import profile_request

    positions = profile_request(sequence, profile)
    mismatches = tuple(
        i
        for i, symbol in zip(positions, profile.effective_sequence, strict=True)
        if sequence[i] != symbol
    )
    effective = {position: i for i, position in enumerate(positions)}
    rows = []
    for position, symbol in enumerate(sequence):
        index = effective.get(position)
        value = uncertainty = None
        if index is None:
            status = "excluded"
        elif profile.values[index] is None:
            status = "unscored"
        elif mismatches:
            status = "incompatible"
        else:
            status = "scored"
            value = profile.values[index]
            if profile.uncertainties is not None:
                uncertainty = profile.uncertainties[index]
        rows.append(
            ProfilePosition(position, symbol, index, status, value, uncertainty)
        )
    return ProfileReview(sequence, profile, tuple(rows), mismatches)
