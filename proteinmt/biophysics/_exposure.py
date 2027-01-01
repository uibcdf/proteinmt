"""Interpret measured solvent exposure on existing protein environments."""

from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass, field
from math import fsum, isfinite
from numbers import Integral
from types import MappingProxyType

from proteinmt._display import _summary
from proteinmt._measurements import _scalar_quantity
from proteinmt._recording import _operation
from proteinmt.characterization import (
    EnvironmentReport,
    EnvironmentSeries,
    RegionEnvironment,
    ResidueEnvironment,
    StructureSummary,
    summarize_structure,
)
from proteinmt.characterization._environment_series import _measurement_issues
from proteinmt.characterization._region_series import _structure_offset
from proteinmt.characterization._reports import _check_group_index
from proteinmt.family import CoordinatePosition, CoordinateReview, FamilyEnvironment
from proteinmt.family._coordinates import _group_positions


@dataclass(frozen=True, slots=True)
class ExposureReading:
    """One original residue, its eligible area and optional relative exposure."""

    residue: ResidueEnvironment
    structure_index: int
    selected: bool
    reference_position: int | None
    coordinates: CoordinatePosition | None
    area: object | None
    area_issue: str | None
    reference_area: object | None
    relative: float | None
    relative_issue: str | None

    @property
    def group_index(self) -> int:
        return self.residue.group_index

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            group=self.group_index,
            structure=self.structure_index,
            area=self.area,
            relative=self.relative,
            issue=self.relative_issue,
        )


@dataclass(frozen=True, slots=True)
class ExposureScope:
    """Distinct residues in one frame, one selected chain or a full regional run."""

    structure_index: int
    chemical_state_index: int
    rows: tuple[ExposureReading, ...]
    environment: RegionEnvironment | None = None

    def for_group(self, group_index: int) -> ExposureReading:
        _check_group_index(group_index)
        for row in self.rows:
            if row.group_index == group_index:
                return row
        raise ValueError("group outside this exposure scope")

    def for_chain(self, chain_index: int) -> "ExposureScope":
        if isinstance(chain_index, bool) or not isinstance(chain_index, Integral):
            raise TypeError("expected an integer chain index")
        rows = tuple(r for r in self.rows if r.residue.chain_index == chain_index)
        if not rows:
            raise ValueError("chain outside this exposure scope")
        return ExposureScope(
            self.structure_index, self.chemical_state_index, rows, self.environment
        )

    @property
    def selected(self) -> tuple[ExposureReading, ...]:
        return tuple(r for r in self.rows if r.selected)

    @property
    def measured(self) -> tuple[ExposureReading, ...]:
        return tuple(r for r in self.rows if r.area is not None)

    @property
    def relative_groups(self) -> tuple[int, ...]:
        return tuple(r.group_index for r in self.rows if r.relative is not None)

    @property
    def above_reference(self) -> tuple[int, ...]:
        return tuple(
            r.group_index
            for r in self.rows
            if r.relative is not None and r.relative > 1
        )

    @property
    def coverage(self) -> float | None:
        return len(self.measured) / len(self.rows) if self.rows else None

    @property
    def total_area(self) -> object | None:
        """Sum over this scope only when all its residues have eligible areas."""
        from proteinmt._providers import quantities

        if not self.rows or len(self.measured) != len(self.rows):
            return None
        puw = quantities()
        total = fsum(puw.get_value(r.area, to_unit="nm**2") for r in self.rows)
        return puw.quantity(total, "nm**2")

    @property
    def mean_relative(self) -> float | None:
        """Mean of individual ratios over relative_groups, each counted once."""
        values = [r.relative for r in self.rows if r.relative is not None]
        return fsum(values) / len(values) if values else None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            structure=self.structure_index,
            residues=len(self.rows),
            measured=len(self.measured),
            relative=len(self.relative_groups),
            issue=self.environment.issue if self.environment else None,
        )


@dataclass(frozen=True, slots=True)
class ExposureProfile:
    """One group over distinct structures of a single chemical state."""

    group_index: int
    chemical_state_index: int
    structure_indices: tuple[int, ...]
    observations: tuple[ExposureReading | None, ...]

    @property
    def relative_indices(self) -> tuple[int, ...]:
        return tuple(
            r.structure_index
            for r in self.observations
            if r is not None and r.relative is not None
        )

    @property
    def relative_range(self) -> tuple[float, float] | None:
        values = [
            r.relative
            for r in self.observations
            if r is not None and r.relative is not None
        ]
        return (min(values), max(values)) if values else None

    def for_structure(self, structure_index: int) -> ExposureReading | None:
        return self.observations[
            _structure_offset(self.structure_indices, structure_index)
        ]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            group=self.group_index,
            structures=len(self.structure_indices),
            relative=len(self.relative_indices),
            relative_range=self.relative_range,
        )


@dataclass(frozen=True, slots=True)
class ExposureReview:
    """Measured and relative exposure on the original selection and structural context."""

    structure: StructureSummary
    projection: FamilyEnvironment | None
    coordinates: CoordinateReview | None
    reference_areas: Mapping[str, object]
    source: str | None
    observed_only: bool
    frames: tuple[ExposureScope, ...]
    _readings: Mapping[tuple[int, int], ExposureReading] = field(repr=False)

    def for_structure(self, structure_index: int) -> ExposureScope:
        return self.frames[
            _structure_offset(self.structure.structure_indices, structure_index)
        ]

    def for_group(
        self, group_index: int, *, chemical_state_index: int | None = None
    ) -> ExposureProfile:
        """Read a selected residue across frames, preserving selection absences."""
        _check_group_index(group_index)
        if chemical_state_index is None:
            if len(self.structure.states) != 1:
                raise ValueError("choose one chemical_state_index")
            state = self.structure.states[0]
        else:
            state = self.structure.for_state(chemical_state_index)
        if group_index not in state.groups:
            raise ValueError("group outside the selected amino acids")
        observations = []
        for index in state.structure_indices:
            r = self._readings.get((index, group_index))
            observations.append(r if r is not None and r.selected else None)
        return ExposureProfile(
            group_index,
            state.chemical_state_index,
            state.structure_indices,
            tuple(observations),
        )

    def region_for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> ExposureScope:
        """Recover the complete run, including measured groups outside the selection."""
        region = self.structure.series.region_for_group(
            group_index, structure_index=structure_index
        )
        index = region.structure_index
        self.for_structure(index).for_group(group_index)
        rows = tuple(self._readings[index, r.group_index] for r in region.rows)
        return ExposureScope(index, region.chemical_state_index, rows, region)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            frames=len(self.frames),
            source=self.source,
            observed_only=self.observed_only,
            measured=sum(len(f.measured) for f in self.frames),
        )


def _reading(residue, index, selected, pair, history, scales, observed_only):
    coordinates = None
    if pair is not None:
        if pair[0] != residue.chain_index:
            raise ValueError("chain differs from the molecular projection")
        if history is not None:
            coordinates = history._position(index, *pair)
    issue = _measurement_issues(residue)[0]
    area = None
    if issue is None and residue.sasa is None:
        issue = "missing_area"
    if issue is None and observed_only:
        if coordinates is None:
            issue = "unmapped_group"
        elif coordinates.origin != "observed":
            issue = coordinates.origin + "_coordinates"
    if issue is None:
        from proteinmt._providers import quantities

        area = _scalar_quantity(residue.sasa, "nm**2", "accessible area")
        puw = quantities()
        value = float(puw.get_value(area, to_unit="nm**2"))
        if value < 0:
            raise ValueError("accessible area must be nonnegative")
    maximum = scales.get(residue.group_name)
    relative, reason = None, issue
    if issue is None:
        if maximum is None:
            reason = "missing_reference_area" if scales else "no_reference_scale"
        else:
            relative = value / float(puw.get_value(maximum, to_unit="nm**2"))
            if not isfinite(relative):
                raise ValueError("nonfinite relative exposure")
    return ExposureReading(
        residue,
        index,
        selected,
        pair[1] if pair is not None else None,
        coordinates,
        area,
        issue,
        maximum,
        relative,
        reason,
    )


def _exposure(environment, scales, source, observed_only):
    history = environment if isinstance(environment, CoordinateReview) else None
    base = history.environment if history is not None else environment
    projection = base if isinstance(base, FamilyEnvironment) else None
    groups = {}
    if history is not None:
        groups = history._groups
    elif projection is not None:
        groups = _group_positions(projection)
    structure = summarize_structure(
        projection.series if projection is not None else base
    )
    frames, readings = [], {}
    for frame in structure.frames:
        index = frame.report.frame.structure_index
        selected = {r.group_index: r for r in frame.residues.rows}
        context = dict(selected)
        for profile in frame.report.profiles:
            for residue in profile:
                context.setdefault(residue.group_index, residue)
        for group, residue in context.items():
            readings[index, group] = _reading(
                residue,
                index,
                group in selected,
                groups.get(group),
                history,
                scales,
                observed_only,
            )
        frames.append(
            ExposureScope(
                index,
                frame.report.frame.chemical_state_index,
                tuple(readings[index, g] for g in selected),
            )
        )
    return ExposureReview(
        structure,
        projection,
        history,
        MappingProxyType(scales),
        source,
        observed_only,
        tuple(frames),
        MappingProxyType(readings),
    )


def review_exposure(
    environment: EnvironmentReport
    | EnvironmentSeries
    | FamilyEnvironment
    | CoordinateReview,
    *,
    reference_areas: Mapping[str, object] | None = None,
    source: str | None = None,
    observed_only: bool = False,
    return_recorda: bool = False,
) -> ExposureReview | tuple[ExposureReview, object]:
    """Review solvent exposure without recomputing the molecular environment.

    Match reference areas by exact loaded group name. Supply the scale source
    and positive area quantities. Ratios above one remain visible. An optional
    coordinate review supports restricting the analysis to observed records.
    """
    from proteinmt.biophysics._exposure_arguments import exposure_request

    with _operation(
        "biophysics.review_exposure",
        "protein_exposure",
        return_recorda,
        inputs=lambda: {
            "source": source if isinstance(source, str) else None,
            "system_id": environment.system_id
            if isinstance(environment, CoordinateReview)
            else None,
        },
        parameters={"observed_only": observed_only, "area_unit": "nm**2"},
        omit=("environment", "reference_areas"),
    ) as run:
        scales = exposure_request(environment, reference_areas, source, observed_only)
        result = _exposure(environment, scales, source, observed_only)
        if run is not None and run.captures_outputs:
            rows = [r for frame in result.frames for r in frame.rows]
            run.output(
                "exposure",
                {
                    "provider": "pyunitwizard"
                    if scales
                    or any(r.area is not None for r in result._readings.values())
                    else None,
                    "structures": len(result.frames),
                    "structure_indices": result.structure.structure_indices
                    if len(result.frames) <= 128
                    else None,
                    "selected": len(rows),
                    "context": len(result._readings),
                    "scale_entries": len(scales),
                    "relative": sum(r.relative is not None for r in rows),
                    "above_reference": sum(
                        len(f.above_reference) for f in result.frames
                    ),
                    "area_issues": dict(
                        Counter(r.area_issue for r in rows if r.area_issue)
                    ),
                    "relative_issues": dict(
                        Counter(r.relative_issue for r in rows if r.relative_issue)
                    ),
                },
                structured=True,
            )
    return result if run is None else run.result(result)
