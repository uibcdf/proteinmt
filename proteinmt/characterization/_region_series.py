"""Descriptive summaries of protein regions on one loaded structure axis."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from numbers import Integral

from proteinmt._display import _summary
from proteinmt.characterization._reports import (
    RegionObservation,
    RegionReport,
    _check_group_index,
)


def _structure_offset(indices, structure_index):
    """Find the first request for a loaded index, independently of stored labels."""
    if isinstance(structure_index, bool) or not isinstance(structure_index, Integral):
        raise TypeError("expected an integer structure index")
    try:
        return indices.index(structure_index)
    except ValueError:
        raise ValueError("structure outside the requested series") from None


@dataclass(frozen=True, slots=True)
class RegionExtent:
    """A fully bounded run with contributing indices and their stored labels."""

    molecule_index: int
    chain_index: int
    assignment: str
    groups: tuple[int, ...]
    structure_indices: tuple[int, ...]
    structure_ids: tuple[str | None, ...]


@dataclass(frozen=True, slots=True)
class RegionProfile:
    """One anchor group and chemical state across distinct structure indices."""

    group_index: int
    chemical_state_index: int
    observations: tuple[RegionObservation, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            group_index=self.group_index,
            chemical_state_index=self.chemical_state_index,
            requested=self.requested,
            observed=self.observed,
            counts=self.counts,
        )

    @property
    def requested(self) -> int:
        return len(self.observations)

    @property
    def observed(self) -> int:
        return sum(item.region is not None for item in self.observations)

    @property
    def coverage(self) -> float:
        return self.observed / self.requested

    @property
    def counts(self) -> dict[str, int]:
        return dict(
            Counter(
                item.region.assignment
                for item in self.observations
                if item.region is not None
            )
        )

    def fraction(self, assignment: str) -> float | None:
        """Share of supported observations carrying this simplified class."""
        if assignment not in ("H", "E", "C"):
            raise ValueError("expected H, E or C")
        total = self.observed
        return self.counts.get(assignment, 0) / total if total else None

    @property
    def bounded(self) -> int:
        return sum(item.bounded for item in self.observations)

    @property
    def extents(self) -> tuple[RegionExtent, ...]:
        """Group exact runs independently of output clipping and repetition."""
        by_extent = defaultdict(list)
        for item in self.observations:
            if item.bounded:
                region = item.region
                key = (
                    region.molecule_index,
                    region.chain_index,
                    region.assignment,
                    region.groups,
                )
                by_extent[key].append(item)
        return tuple(
            RegionExtent(
                *key,
                tuple(item.structure_index for item in items),
                tuple(item.structure_id for item in items),
            )
            for key, items in by_extent.items()
        )


@dataclass(frozen=True, slots=True)
class RegionSeries:
    """Keep requested frame order, including repetitions, for inspection."""

    frames: tuple[RegionReport, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            frames=len(self.frames),
            distinct_structures=len(set(self.structure_indices)),
            chemical_states=len(self.chemical_state_indices),
        )

    @property
    def structure_indices(self) -> tuple[int, ...]:
        return tuple(frame.structure_index for frame in self.frames)

    @property
    def structure_ids(self) -> tuple[str | None, ...]:
        return tuple(frame.structure_id for frame in self.frames)

    @property
    def chemical_state_indices(self) -> tuple[int, ...]:
        return tuple(dict.fromkeys(frame.chemical_state_index for frame in self.frames))

    def for_structure(self, structure_index: int) -> RegionReport:
        """Return a frame by loaded index, even in reordered or repeated requests."""
        return self.frames[_structure_offset(self.structure_indices, structure_index)]

    def for_group(
        self, group_index: int, *, chemical_state_index: int | None = None
    ) -> RegionProfile:
        """Count each distinct loaded structure once within one chemical state."""
        _check_group_index(group_index)
        states = self.chemical_state_indices
        if not states:
            raise ValueError("no structures in the series")
        if chemical_state_index is None:
            if len(states) != 1:
                raise ValueError("select one chemical_state_index from the series")
            chemical_state_index = states[0]
        elif isinstance(chemical_state_index, bool) or not isinstance(
            chemical_state_index, Integral
        ):
            raise TypeError("expected an integer chemical state index")
        if chemical_state_index not in states:
            raise ValueError("chemical state outside the series")
        distinct = {
            frame.structure_index: frame
            for frame in self.frames
            if frame.chemical_state_index == chemical_state_index
        }
        observations = tuple(
            frame._observation(group_index) for frame in distinct.values()
        )
        if all(item.issue == "not_selected" for item in observations):
            raise ValueError("group was never selected in this chemical state")
        return RegionProfile(int(group_index), int(chemical_state_index), observations)
