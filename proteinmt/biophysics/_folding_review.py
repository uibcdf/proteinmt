"""Inspect supplied protection and kinetic evidence on a loaded reference."""

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from math import isclose, isfinite
from numbers import Real
from types import MappingProxyType

from proteinmt._display import _summary
from proteinmt._folding_evidence import (
    FoldedFractionChange,
    FoldingDDG,
    _substitution,
)
from proteinmt._measurements import _scalar_quantity
from proteinmt._recording import _operation, _source_inputs
from proteinmt._sequence import _check_position, _check_reference
from proteinmt.biophysics._positions import CopyPosition, _copy_positions
from proteinmt.characterization import Region, RegionEnvironment
from proteinmt.family._coordinates import CoordinateCoverage, CoordinateReview
from proteinmt.family._family_environment import (
    FamilyEnvironment,
    FamilyPosition,
    FamilySite,
    project_family_environment,
)
from proteinmt.family._family_profile import RESOLVED_SYMBOLS, ConservationProfile
from proteinmt.variant import (
    FormComparison,
    ProteinForm,
    _require_text,
    compare_forms,
)


def _elapsed_seconds(value):
    from proteinmt._providers import quantities

    puw = quantities()
    elapsed = _scalar_quantity(value, "s", "elapsed time")
    seconds = puw.get_value(elapsed, to_unit="s")
    if seconds < 0:
        raise ValueError("expected a finite nonnegative elapsed time")
    return seconds


@dataclass(frozen=True, slots=True, kw_only=True)
class ProtonAssignment:
    """The supplied label, reference letter and molecular hydrogen name."""

    source_label: str
    reference_symbol: str
    atom_name: str

    def __post_init__(self):
        _require_text("source_label", self.source_label)
        _require_text("atom_name", self.atom_name)
        if self.reference_symbol not in RESOLVED_SYMBOLS:
            raise ValueError("expected one resolved reference symbol")


@dataclass(frozen=True, slots=True, kw_only=True)
class ExchangeMeasurement(ProtonAssignment):
    """An individual log10 protection factor with a supplied proton assignment."""

    log10_pf: float
    half_life: object | None = None

    def __post_init__(self):
        ProtonAssignment.__post_init__(self)
        if (
            isinstance(self.log10_pf, bool)
            or not isinstance(self.log10_pf, Real)
            or not isfinite(self.log10_pf)
        ):
            raise ValueError("expected a finite log10 protection factor")
        if self.half_life is not None and _elapsed_seconds(self.half_life) <= 0:
            raise ValueError("exchange half-life must be positive")


@dataclass(frozen=True, slots=True, kw_only=True)
class PulseProfile(ProtonAssignment):
    """One published profile across discrete refolding delays before a pulse."""

    refolding_times: tuple[object, ...]
    pulse_duration: object
    curve_comparison: str | None = None

    def __post_init__(self):
        ProtonAssignment.__post_init__(self)
        if not isinstance(self.refolding_times, tuple) or not self.refolding_times:
            raise ValueError("supply a nonempty tuple of refolding times")
        previous = None
        for time in self.refolding_times:
            seconds = _elapsed_seconds(time)
            if previous is not None and (
                seconds <= previous or isclose(seconds, previous, rel_tol=1e-12)
            ):
                raise ValueError("refolding times must be strictly increasing")
            previous = seconds
        if _elapsed_seconds(self.pulse_duration) <= 0:
            raise ValueError("pulse duration must be positive")
        if self.curve_comparison is not None:
            _require_text("curve_comparison", self.curve_comparison)
            if len(self.refolding_times) < 2:
                raise ValueError("a comparison requires at least two refolding times")


@dataclass(frozen=True, slots=True, kw_only=True)
class Protection:
    """One source observation over an inclusive, zero-based interval."""

    source: str
    reference: ProteinForm
    first: int
    last: int
    phase: str
    assay: str
    conditions: str | None
    time_window: tuple[object, object] | None
    result: str | None
    uncertainty: str | None = None
    exchange: ExchangeMeasurement | PulseProfile | None = None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            source=self.source,
            reference=self.reference.form_id,
            first=self.first,
            last=self.last,
            phase=self.phase,
            resolution=self.resolution,
            result=self.result,
            uncertainty=self.uncertainty,
        )

    def __post_init__(self):
        _check_reference(self.reference)
        _require_text("source", self.source)
        _require_text("assay", self.assay)
        for name in ("conditions", "result", "uncertainty"):
            if getattr(self, name) is not None:
                _require_text(name, getattr(self, name))
        for index in (self.first, self.last):
            _check_position(index, self.reference.sequence)
        if self.first > self.last:
            raise ValueError("reversed protection interval")
        if self.exchange is not None:
            if not isinstance(self.exchange, (ExchangeMeasurement, PulseProfile)):
                raise TypeError("expected an ExchangeMeasurement or PulseProfile")
            if self.first != self.last:
                raise ValueError("a named proton requires one position")
            if self.reference.sequence[self.first] != self.exchange.reference_symbol:
                raise ValueError("exchange symbol differs from the reference")
        if self.phase not in ("early", "native"):
            raise ValueError("phase must be early or native")
        if isinstance(self.exchange, PulseProfile):
            if self.phase != "early":
                raise ValueError("a refolding profile requires the early phase")
            if self.time_window is not None:
                raise ValueError(
                    "discrete refolding times cannot define a continuous window"
                )
        if self.time_window is not None:
            start, end = self.time_window
            if _elapsed_seconds(start) > _elapsed_seconds(end):
                raise ValueError("reversed time window")

    @property
    def resolution(self):
        if self.exchange is not None:
            return "atom"
        return "residue" if self.first == self.last else "interval"


@dataclass(frozen=True, slots=True)
class ExchangePlacement:
    """Preserve the observation even when its proton has no unique match."""

    observation: Protection
    status: str
    atom_index: int | None


def _exchange_hydrogens(system, environment, protection):
    """Read the original hydrogen names and indices for selected exchange sites."""
    positions = {p.first for p in protection if p.exchange is not None}
    groups = [
        row.group_index
        for row in environment.rows
        if row.status == "identical" and row.reference_position in positions
    ]
    if not groups:
        return MappingProxyType({})
    import molsysmt as msm

    group_indices, indices, names, types = msm.get(
        system,
        element="group",
        selection=groups,
        group_index=True,
        atom_index=True,
        atom_name=True,
        atom_type=True,
    )
    if len(group_indices) != len(groups) or set(group_indices) != set(groups):
        raise ValueError("exchange groups changed during atom lookup")
    return MappingProxyType(
        {
            g: tuple(
                (index, name)
                for index, name, element in zip(ids, labels, elements, strict=True)
                if element == "H"
            )
            for g, ids, labels, elements in zip(
                group_indices, indices, names, types, strict=True
            )
        }
    )


@dataclass(frozen=True, slots=True, kw_only=True)
class PhiObservation:
    """One reported dimensionless Φ, including its stated interpretation."""

    source: str
    reference: ProteinForm
    alternate: ProteinForm
    kind: str
    assay: str
    conditions: str | None
    kinetic_model: str | None
    definition: str | None
    value: float | None
    uncertainty: str | None = None
    source_details: str | None = None
    method_revision: str | None = None
    applicability: str | None = None
    reference_position: int | None = field(init=False)
    issues: tuple[str, ...] = field(init=False)

    def __post_init__(self):
        _check_reference(self.reference)
        position, issues = _substitution(compare_forms(self.reference, self.alternate))
        _require_text("source", self.source)
        _require_text("assay", self.assay)
        if self.kind not in ("measurement", "prediction"):
            raise ValueError("kind must be measurement or prediction")
        if self.kind == "prediction":
            _require_text("method_revision", self.method_revision)
            _require_text("applicability", self.applicability)
        for name in (
            "conditions",
            "kinetic_model",
            "definition",
            "uncertainty",
            "source_details",
            "method_revision",
            "applicability",
        ):
            if getattr(self, name) is not None:
                _require_text(name, getattr(self, name))
        if self.value is not None and (
            isinstance(self.value, bool)
            or not isinstance(self.value, Real)
            or not isfinite(self.value)
        ):
            raise ValueError("expected a finite dimensionless Φ or None")

        for name in ("conditions", "kinetic_model", "definition"):
            if getattr(self, name) is None:
                issues.append(f"unknown_{name}")
        if self.value is None:
            issues.append("missing_value")
        object.__setattr__(self, "reference_position", position)
        object.__setattr__(self, "issues", tuple(issues))


@dataclass(frozen=True, slots=True)
class FoldingPosition:
    """Source records at one position, independent of the number of copies."""

    reference_position: int
    reference_symbol: str
    placements: tuple[CopyPosition, ...]
    protection: tuple[Protection, ...]
    phi: tuple[PhiObservation, ...]
    folding: tuple[FoldedFractionChange, ...]
    folding_ddg: tuple[FoldingDDG, ...]
    structure_comparison: FormComparison | None = None
    conservation: FamilyPosition | None = None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference_position=self.reference_position,
            symbol=self.reference_symbol,
            family_column=self.conservation.column_index if self.conservation else None,
            placements=len(self.placements),
            protection=len(self.protection),
            phi=len(self.phi),
            folding=len(self.folding),
            folding_ddg=len(self.folding_ddg),
        )

    @property
    def early_protection(self) -> tuple[Protection, ...]:
        """Early records resolved to this residue or a named atom."""
        return tuple(
            row
            for row in self.protection
            if row.phase == "early" and row.resolution != "interval"
        )

    @property
    def native_protection(self) -> tuple[Protection, ...]:
        """Native records resolved to this residue or a named atom."""
        return tuple(
            row
            for row in self.protection
            if row.phase == "native" and row.resolution != "interval"
        )

    @property
    def interval_protection(self) -> tuple[Protection, ...]:
        """Overlapping intervals in either phase, each at its original resolution."""
        return tuple(row for row in self.protection if row.resolution == "interval")

    @property
    def measured_phi(self):
        """Reported measurements with a resolved contrast and kinetic context."""
        return tuple(p for p in self.phi if p.kind == "measurement" and not p.issues)

    @property
    def predicted_phi(self):
        return tuple(p for p in self.phi if p.kind == "prediction")

    @property
    def measured_ddg(self) -> tuple[FoldingDDG, ...]:
        """Measured single-substitution differences, including normalized limits."""
        return self._resolved_ddg("measurement")

    @property
    def predicted_ddg(self) -> tuple[FoldingDDG, ...]:
        """Supplied predictions with a usable single-substitution comparison."""
        return self._resolved_ddg("prediction")

    def _resolved_ddg(self, kind):
        return tuple(
            record
            for record in self.folding_ddg
            if record.kind == kind
            and record.reference_position == self.reference_position
            and not record.issues
            and record.value is not None
            and record.relation is not None
        )


def _record_groups(sites, record):
    """Intersect the reported support with selected identical pairs on one path."""
    if isinstance(record, Protection):
        first, last = record.first, record.last
    else:
        first = last = record.reference_position
        if first is None:
            return ()
    return tuple(
        site.group_index
        for site in sites
        if site.status == "identical" and first <= site.reference_position <= last
    )


@dataclass(frozen=True, slots=True)
class FoldingCoverage:
    """Coverage on the original group axis of one region, copy and frame.

    Each tuple follows path order. A group can have both an individual
    observation and interval coverage. None denotes unavailable coverage.
    """

    extent: int | None
    selected_groups: tuple[int, ...]
    identical_groups: tuple[int, ...]
    family_groups: tuple[int, ...] | None
    counted_groups: tuple[int, ...] | None
    individual_groups: tuple[int, ...]
    interval_groups: tuple[int, ...]
    issue: str | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            extent=self.extent,
            selected=len(self.selected_groups),
            identical=len(self.identical_groups),
            aligned=None if self.family_groups is None else len(self.family_groups),
            counted=None if self.counted_groups is None else len(self.counted_groups),
            individual=len(self.individual_groups),
            interval=len(self.interval_groups),
            issue=self.issue,
        )


@dataclass(frozen=True, slots=True)
class FoldingRegion:
    """One structural region with the original source records it intersects.

    The environment retains the full path. The anchor site preserves the
    query's mapping status. Sites follow the selected overlap in path order,
    including mapping failures. Each endpoint retains the original records
    that intersect at least one identical selected pair, in source order.
    Check issue and the individual sites before interpreting an empty tuple.
    """

    reference: ProteinForm
    environment: RegionEnvironment
    anchor_site: FamilySite
    sites: tuple[FamilySite, ...]
    protection: tuple[Protection, ...]
    phi: tuple[PhiObservation, ...]
    folding: tuple[FoldedFractionChange, ...]
    folding_ddg: tuple[FoldingDDG, ...]
    structure_comparison: FormComparison | None
    family: ConservationProfile | None = field(default=None, repr=False)

    @property
    def region(self) -> Region | None:
        return self.environment.region

    @property
    def reference_positions(self) -> tuple[int, ...]:
        """Identically placed reference positions in the region's selected overlap."""
        return tuple(
            s.reference_position for s in self.sites if s.status == "identical"
        )

    @property
    def coverage(self) -> FoldingCoverage:
        """Count positions with reported measurements at their original resolution.

        Keep the source records and their interpretation issues on this
        region. Use groups_for to inspect each assay individually.
        """
        selected = tuple(site.group_index for site in self.sites)
        matched = tuple(site for site in self.sites if site.status == "identical")
        identical = tuple(site.group_index for site in matched)
        aligned = counted = None
        if self.family is not None:
            aligned = tuple(
                s.group_index for s in matched if s.column_index is not None
            )
            if self.family.columns is not None:
                counted = tuple(s.group_index for s in matched if s.column is not None)

        individual = set()
        intervals = set()
        for row in self.protection:
            if row.result is None and not (
                isinstance(row.exchange, ExchangeMeasurement)
                or isinstance(row.exchange, PulseProfile)
                and row.exchange.curve_comparison
            ):
                continue
            groups = _record_groups(matched, row)
            if row.resolution == "interval":
                intervals.update(groups)
            else:
                individual.update(groups)
        for row in self.phi:
            if row.kind == "measurement" and row.value is not None:
                individual.update(_record_groups(matched, row))
        for row in self.folding:
            if row.delta is not None:
                individual.update(_record_groups(matched, row))
        for row in self.folding_ddg:
            if row.kind == "measurement" and row.reported_value is not None:
                individual.update(_record_groups(matched, row))

        return FoldingCoverage(
            extent=None if self.region is None else len(self.region.groups),
            selected_groups=selected,
            identical_groups=identical,
            family_groups=aligned,
            counted_groups=counted,
            individual_groups=tuple(g for g in identical if g in individual),
            interval_groups=tuple(g for g in identical if g in intervals),
            issue=self.issue,
        )

    @property
    def issue(self) -> str | None:
        """The reason no comparison with reference observations was possible."""
        if self.region is None:
            return self.environment.issue
        if not self.reference_positions:
            return "no_identical_positions"
        return None

    def groups_for(
        self, record: Protection | PhiObservation | FoldedFractionChange | FoldingDDG
    ) -> tuple[int, ...]:
        """Return original groups intersecting one of this view's source objects.

        Pass the record itself. Its interval and experimental resolution stay
        unchanged, including when only part of that interval is visible.
        """
        if not any(
            record is item
            for rows in (self.protection, self.phi, self.folding, self.folding_ddg)
            for item in rows
        ):
            raise ValueError("expected an original record from this region")
        return _record_groups(self.sites, record)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            structure_index=self.environment.structure_index,
            group_index=self.anchor_site.group_index,
            anchor_status=self.anchor_site.status,
            assignment=None if self.region is None else self.region.assignment,
            extent=None if self.region is None else len(self.region.groups),
            selected=len(self.sites),
            identical=len(self.reference_positions),
            protection=len(self.protection),
            phi=len(self.phi),
            folding=len(self.folding),
            folding_ddg=len(self.folding_ddg),
            issue=self.issue,
        )


@dataclass(frozen=True, slots=True)
class FoldingGroup:
    """One loaded residue and frame, with separate positional and regional evidence."""

    region: FoldingRegion
    position: FoldingPosition | None
    exchange: tuple[ExchangePlacement, ...] | None

    @property
    def site(self) -> FamilySite:
        """Original selected group, including a possible failed correspondence."""
        return self.region.anchor_site

    def _repr_pretty_(self, printer, cycle):
        point = self.position
        _summary(
            printer,
            self,
            group_index=self.site.group_index,
            group_id=self.site.group_id,
            structure_index=self.region.environment.structure_index,
            status=self.site.status,
            reference_position=self.site.reference_position,
            family_column=self.site.column_index,
            early=None if point is None else len(point.early_protection),
            native=None if point is None else len(point.native_protection),
            intervals=None if point is None else len(point.interval_protection),
            measured_phi=None if point is None else len(point.measured_phi),
            measured_ddg=None if point is None else len(point.measured_ddg),
            region_issue=self.region.issue,
        )


def _record_identity(row):
    if isinstance(row, Protection):
        return row.reference, None, row.source
    if isinstance(row, PhiObservation):
        return row.reference, row.alternate, row.source
    if isinstance(row, FoldedFractionChange):
        # A contrast can share a reference reading with another contrast.
        pair = tuple(
            obs.reading.source if obs.reading else None
            for obs in (row.contrast.reference, row.contrast.alternate)
        )
        source = (row.forms.alternate.form_id, *pair)
    else:
        source = row.source
    return row.forms.reference, row.forms.alternate, source


@dataclass(frozen=True, slots=True)
class FoldingReview:
    """Link source records to complete chain maps without expanding intervals."""

    reference: ProteinForm
    environment: FamilyEnvironment
    protection: tuple[Protection, ...]
    phi: tuple[PhiObservation, ...]
    _hydrogens: Mapping[int, tuple[tuple[int, str], ...]] = field(
        default_factory=lambda: MappingProxyType({}), repr=False
    )
    structure_comparison: FormComparison | None = None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.reference.form_id,
            groups=len(self.environment.rows),
            protection=len(self.protection),
            phi=len(self.phi),
            folding=len(self.environment.folding),
            folding_ddg=len(self.environment.folding_ddg),
        )

    def __post_init__(self):
        _check_reference(self.reference)
        if self.reference.sequence != self.environment.reference_sequence:
            raise ValueError("reference sequence differs from the molecular projection")
        if (
            self.structure_comparison is not None
            and self.structure_comparison.reference != self.reference
        ):
            raise ValueError(
                "the structural comparison uses a different reference form"
            )
        forms = {}
        for rows, expected in (
            (self.protection, Protection),
            (self.phi, PhiObservation),
            (self.environment.folding_ddg, FoldingDDG),
            (self.environment.folding, FoldedFractionChange),
        ):
            sources = set()
            for row in rows:
                if not isinstance(row, expected):
                    raise TypeError(f"expected a {expected.__name__} record")
                form, alternate, source = _record_identity(row)
                if form != self.reference:
                    raise ValueError("record belongs to a different reference form")
                if (
                    alternate is not None
                    and forms.setdefault(alternate.form_id, alternate) != alternate
                ):
                    raise ValueError(
                        "conflicting descriptions for one alternate form ID"
                    )
                if source in sources:
                    raise ValueError(f"duplicate {expected.__name__} source")
                sources.add(source)

    @property
    def folding_ddg(self) -> tuple[FoldingDDG, ...]:
        """All supplied ΔΔG records, including those without a substitution site."""
        return self.environment.folding_ddg

    def for_group(self, group_index: int) -> FoldingPosition | None:
        """Only an identical pair supports lookup from the original group."""
        site = self.environment.for_group(group_index)
        if site.status != "identical":
            return None
        return self.for_position(site.reference_position)

    def inspect_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> FoldingGroup:
        """Inspect a selected residue and its region without repeating molecular work.

        Use the original MolSysMT group index. Choose an original frame for
        multiple structures. A nonidentical anchor retains the local environment
        and regional coverage but cannot inherit a neighbor's observations.
        """
        region = self.region_for_group(group_index, structure_index=structure_index)
        site = region.anchor_site
        if site.status != "identical":
            return FoldingGroup(region, None, None)
        position = self.for_position(site.reference_position)
        return FoldingGroup(region, position, self._exchange_at(group_index, position))

    def region_for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> FoldingRegion:
        """Inspect a selected group's region in one originally loaded frame.

        Specify structure_index for multiple distinct frames. Only sites
        selected in that frame and on this copy can contribute records.
        The structural context includes the complete supported region.
        """
        view = self.environment.series.region_for_group(
            group_index, structure_index=structure_index
        )
        by_group = {site.group_index: site for site in self.environment.rows}
        sites = ()
        if view.region is not None:
            sites = tuple(by_group[g] for g in view.region.overlap)
        return self._region_view(view, by_group[group_index], sites)

    def regions_for_structure(self, structure_index: int) -> tuple[FoldingRegion, ...]:
        """Inspect each region intersecting the selection once, in frame order.

        Use the original loaded index. The first selected group in path
        order anchors each view. Regions without observations stay visible.
        Check the frame's requested_positions for groups lacking a region.
        """
        return self._regions(structure_index)

    def coordinates_for_protection(
        self,
        record: Protection,
        history: CoordinateReview,
        *,
        structure_index: int | None = None,
    ) -> tuple[CoordinateCoverage, ...]:
        """Read coordinate origins across a protection interval, once per copy.

        The original record retains its experimental form and resolution.
        Positions outside the display remain part of the interval.
        """
        if not any(record is item for item in self.protection):
            raise ValueError("expected an original protection record from this review")
        if not isinstance(history, CoordinateReview):
            raise TypeError("expected a CoordinateReview")
        if history.environment is not self.environment:
            raise ValueError(
                "coordinate history requires this review's molecular projection"
            )
        frame = history._frame(structure_index)
        return tuple(
            history.for_chain(
                placement.chain.chain_index,
                start=record.first,
                stop=record.last + 1,
                structure_index=frame,
            )
            for placement in self.environment.placements
        )

    def regions_for_record(
        self,
        record: Protection | PhiObservation | FoldedFractionChange | FoldingDDG,
        *,
        structure_index: int,
    ) -> tuple[FoldingRegion, ...]:
        """Follow one original observation to its selected matches in a frame.

        A single interval may reach several regions or copies. An empty
        result means no selected identical match within a region. Use the
        returned views' groups_for(record) to inspect the actual overlap.
        """
        if not any(
            record is item
            for rows in (
                self.protection,
                self.phi,
                self.environment.folding,
                self.folding_ddg,
            )
            for item in rows
        ):
            raise ValueError("expected an original record from this review")
        return self._regions(structure_index, record)

    def _regions(self, structure_index, record=None):
        frame = self.environment.series.for_structure(structure_index)
        by_group = {site.group_index: site for site in self.environment.rows}
        views = []
        for region in frame.frame.regions:
            sites = tuple(by_group[group] for group in region.overlap)
            if record is None or _record_groups(sites, record):
                view = frame.region_for_group(region.overlap[0])
                views.append(self._region_view(view, sites[0], sites))
        return tuple(views)

    def _region_view(self, view, anchor, sites):
        def intersect(records):
            return tuple(record for record in records if _record_groups(sites, record))

        return FoldingRegion(
            self.reference,
            view,
            anchor,
            sites,
            intersect(self.protection),
            intersect(self.phi),
            intersect(self.environment.folding),
            intersect(self.environment.folding_ddg),
            self.structure_comparison,
            self.environment.family,
        )

    def pulse_profiles_at(self, refolding_time) -> tuple[Protection, ...]:
        """Return whole source profiles sampled at this delay, regardless of selection."""
        seconds = _elapsed_seconds(refolding_time)
        return tuple(
            row
            for row in self.protection
            if isinstance(row.exchange, PulseProfile)
            and any(
                isclose(_elapsed_seconds(t), seconds, rel_tol=1e-12)
                for t in row.exchange.refolding_times
            )
        )

    def exchange_for_group(
        self, group_index: int
    ) -> tuple[ExchangePlacement, ...] | None:
        """Match a unique named hydrogen on the selected residue.

        None denotes an unresolved residue correspondence. An empty tuple
        means the supplied excerpt has no individual record at this site.
        Check each placement's status before using its original atom index.
        """
        point = self.for_group(group_index)
        if point is None:
            return None
        return self._exchange_at(group_index, point)

    def _exchange_at(
        self, group_index: int, point: FoldingPosition
    ) -> tuple[ExchangePlacement, ...]:
        atoms = self._hydrogens.get(group_index)
        placements = []
        for row in point.protection:
            if row.exchange is None:
                continue
            if atoms is None:
                placements.append(ExchangePlacement(row, "unassessed_atoms", None))
                continue
            matches = [i for i, name in atoms if name == row.exchange.atom_name]
            if len(matches) == 1:
                placements.append(ExchangePlacement(row, "matched", matches[0]))
            else:
                status = "ambiguous_atom" if matches else "missing_atom"
                placements.append(ExchangePlacement(row, status, None))
        return tuple(placements)

    def for_position(self, position: int) -> FoldingPosition:
        """Keep family evidence on the complete reference independently of copy maps."""
        conservation = self.environment.conservation_at(position)
        return self._position(
            position, _copy_positions(self.environment, position), conservation
        )

    def _position(self, position, placements, conservation):
        """Reuse an indexed copy map when traversing a complete reference."""
        sequence = self.reference.sequence
        return FoldingPosition(
            position,
            sequence[position],
            placements,
            tuple(p for p in self.protection if p.first <= position <= p.last),
            tuple(p for p in self.phi if p.reference_position == position),
            tuple(
                p for p in self.environment.folding if p.reference_position == position
            ),
            tuple(
                p
                for p in self.environment.folding_ddg
                if p.reference_position == position
            ),
            self.structure_comparison,
            conservation,
        )


def _record_review(run, review):
    """Describe the placement decision without serializing systems or measurements."""
    env = review.environment
    rows = env.rows
    placements = env.placements
    frames = env.series.frames
    exchange = Counter()
    for row in rows:
        for match in review.exchange_for_group(row.group_index) or ():
            exchange[match.status] += 1
    run.output(
        "placement",
        {
            "reference_length": len(review.reference.sequence),
            "groups": len(rows),
            "group_indices": [row.group_index for row in rows]
            if len(rows) <= 128
            else None,
            "pair_status": dict(Counter(row.status for row in rows)),
            "exchange_placements": dict(exchange),
            "copies": len(placements),
            "copy_issues": dict(Counter(p.issue for p in placements if p.issue)),
            "map_methods": sorted(
                {p.positions.method for p in placements if p.positions}
            ),
            "frames": len(frames),
            "structure_indices": env.series.structure_indices
            if len(frames) <= 128
            else None,
            "assignment_schemes": sorted({frame.frame.scheme for frame in frames}),
            "molsysmt_versions": sorted(
                {
                    frame.frame.backbone.molsysmt_version
                    for frame in frames
                    if frame.frame.backbone is not None
                }
            ),
            "region_issues": dict(
                Counter(
                    row.region_issue
                    for frame in frames
                    for row in frame.rows
                    if row.region_issue
                )
            ),
        },
        structured=True,
    )
    run.output(
        "evidence",
        {
            "form_differences": (
                None
                if review.structure_comparison is None
                else review.structure_comparison.differences
            ),
            "family_start": env.family_start,
            "protection": len(review.protection),
            "phi": len(review.phi),
            "folded_fraction": len(env.folding),
            "folding_ddg": len(env.folding_ddg),
            "missing_protection": sum(row.result is None for row in review.protection),
            "missing_phi": sum(row.value is None for row in review.phi),
            "folded_fraction_issues": dict(
                Counter(issue for row in env.folding for issue in row.issues)
            ),
            "folding_ddg_issues": dict(
                Counter(issue for row in review.folding_ddg for issue in row.issues)
            ),
            "folded_fraction_sources_omitted": bool(env.folding),
        },
        structured=True,
    )


def assess_folding_evidence(
    molecular_system,
    reference: ProteinForm,
    *,
    structure_form: ProteinForm | None = None,
    protection: Iterable[Protection] = (),
    phi: Iterable[PhiObservation] = (),
    family: ConservationProfile | None = None,
    family_start: int | None = None,
    folding: Iterable[FoldedFractionChange] = (),
    folding_ddg: Iterable[FoldingDDG] = (),
    selection=None,
    structure_indices=(0,),
    molecule_type="protein",
    syntax="MolSysMT",
    contact_threshold=None,
    max_alignment_cells=None,
    return_recorda: bool = False,
) -> FoldingReview | tuple[FoldingReview, object]:
    """Inspect evidence for the reference, keeping a distinct structural form visible.

    Set family_start to the zero-based start of an exact family fragment
    on reference.sequence. All observations stay in full reference order.

    If supplied, the structural form describes all assessed copies. Only its
    sequence can be verified here. Its chemical state and processing are
    declarations independent of the experiment.

    An active Recorda session captures the placement decision under the
    folding_evidence profile. Set return_recorda=True to return the full
    review and its operation record. Use safe form and source identifiers
    when recording. Raw sequences and measurement values stay in the review.
    """
    with _operation(
        "biophysics.assess_folding_evidence",
        "folding_evidence",
        return_recorda,
        revision=2,
        inputs=lambda: {
            "reference": reference.form_id
            if isinstance(reference, ProteinForm)
            else None,
            "structure_form": structure_form.form_id
            if isinstance(structure_form, ProteinForm)
            else None,
            **_source_inputs(
                ("protection", protection, Protection),
                ("phi", phi, PhiObservation),
                ("folding_ddg", folding_ddg, FoldingDDG),
            ),
        },
        omit=("molecular_system",),
        parameters={
            "family_start": family_start,
            "molecule_type": molecule_type,
            "syntax": syntax,
            "max_alignment_cells": max_alignment_cells,
            "contacts_requested": contact_threshold is not None,
        },
    ) as run:
        result = _assess(
            molecular_system,
            reference,
            structure_form=structure_form,
            protection=protection,
            phi=phi,
            family=family,
            family_start=family_start,
            folding=folding,
            folding_ddg=folding_ddg,
            selection=selection,
            structure_indices=structure_indices,
            molecule_type=molecule_type,
            syntax=syntax,
            contact_threshold=contact_threshold,
            max_alignment_cells=max_alignment_cells,
        )
        if run is not None and run.captures_outputs:
            _record_review(run, result)
    return result if run is None else run.result(result)


def _assess(
    molecular_system,
    reference,
    *,
    structure_form,
    protection,
    phi,
    family,
    family_start,
    folding,
    folding_ddg,
    selection,
    structure_indices,
    molecule_type,
    syntax,
    contact_threshold,
    max_alignment_cells,
):
    _check_reference(reference)
    comparison = None
    if structure_form is not None:
        _check_reference(structure_form)
        comparison = compare_forms(reference, structure_form)
    environment = project_family_environment(
        molecular_system,
        family,
        reference_sequence=reference.sequence,
        family_start=family_start,
        selection=selection,
        structure_indices=structure_indices,
        molecule_type=molecule_type,
        syntax=syntax,
        contact_threshold=contact_threshold,
        max_alignment_cells=max_alignment_cells,
        folding=folding,
        folding_ddg=folding_ddg,
    )
    if comparison is not None:
        import molsysmt as msm

        for placement in environment.placements:
            if placement.issue is not None:
                continue
            sequence = msm.convert(
                molecular_system,
                to_form="string:amino_acids_1",
                group_indices=placement.chain.groups,
            )
            if sequence != structure_form.sequence:
                raise ValueError(
                    "structural form sequence differs from the loaded copy"
                )
    protection = tuple(protection)
    if any(not isinstance(p, Protection) for p in protection):
        raise TypeError("expected a Protection record")
    return FoldingReview(
        reference,
        environment,
        protection,
        tuple(phi),
        _exchange_hydrogens(molecular_system, environment, protection),
        comparison,
    )
