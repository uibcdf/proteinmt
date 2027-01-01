"""Interpret supplied coordinate history on the exact loaded copy and frame."""

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from numbers import Integral
from types import MappingProxyType
from typing import Literal

from proteinmt._display import _summary
from proteinmt._recording import _operation, _source_inputs
from proteinmt._sequence import _check_position, _check_sequence_interval
from proteinmt.characterization import Region, RegionEnvironment
from proteinmt.family._family_environment import (
    ChainPlacement,
    FamilyEnvironment,
    _copy_match,
)
from proteinmt.variant import _require_text


def _index(field, value):
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError(f"expected an integer {field}")
    if value < 0:
        raise ValueError(f"negative {field}")


@dataclass(frozen=True, slots=True, kw_only=True)
class CoordinateRecord:
    """One explicit claim about a reference position in a loaded system revision."""

    system_id: str
    source: str
    structure_index: int
    chain_index: int
    reference_position: int
    group_index: int | None
    origin: Literal["observed", "reconstructed", "unavailable"]

    def __post_init__(self):
        _require_text("system_id", self.system_id)
        _require_text("source", self.source)
        for name in ("structure_index", "chain_index", "reference_position"):
            _index(name, getattr(self, name))
        if self.origin not in ("observed", "reconstructed", "unavailable"):
            raise ValueError("unknown coordinate origin")
        if (self.group_index is None) != (self.origin == "unavailable"):
            raise ValueError("only unavailable positions have no group index")
        if self.group_index is not None:
            _index("group_index", self.group_index)

    @property
    def key(self) -> tuple[int, int, int]:
        return self.structure_index, self.chain_index, self.reference_position


@dataclass(frozen=True, slots=True)
class CoordinatePosition:
    """Correspondence and origin are independent. A gap alone has unknown origin."""

    structure_index: int
    chain_index: int
    reference_position: int
    group_index: int | None
    status: str
    selected: bool
    records: tuple[CoordinateRecord, ...]

    @property
    def origin(self) -> str:
        kinds = {r.origin for r in self.records}
        if not kinds:
            return "unknown"
        return next(iter(kinds)) if len(kinds) == 1 else "conflicting"

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            frame=self.structure_index,
            chain=self.chain_index,
            position=self.reference_position,
            group=self.group_index,
            status=self.status,
            origin=self.origin,
            records=len(self.records),
        )


@dataclass(frozen=True, slots=True)
class CoordinateCoverage:
    """One chain interval or the identical pairs of one structural region."""

    structure_index: int
    chain_index: int | None
    rows: tuple[CoordinatePosition, ...]
    environment: RegionEnvironment | None = None
    unmapped_groups: tuple[int, ...] = ()

    @property
    def region(self) -> Region | None:
        """Original run for a regional lookup, if the anchor supports one."""
        return self.environment.region if self.environment is not None else None

    @property
    def issue(self) -> str | None:
        """Keep an unresolved region distinct from an empty coordinate history."""
        return self.environment.issue if self.environment is not None else None

    @property
    def counts(self) -> dict[str, int]:
        """Count each position once, even if several records support it."""
        return dict(Counter(r.origin for r in self.rows))

    @property
    def selected(self) -> tuple[CoordinatePosition, ...]:
        return tuple(r for r in self.rows if r.selected)

    @property
    def selected_counts(self) -> dict[str, int]:
        return dict(Counter(r.origin for r in self.selected))

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            frame=self.structure_index,
            chain=self.chain_index,
            counts=self.counts,
            selected=len(self.selected),
            unmapped=len(self.unmapped_groups),
            region_issue=self.issue,
        )


_Key = tuple[int, int, int]


@dataclass(frozen=True, slots=True)
class CoordinateReview:
    """A declared system revision, the original molecular map and supplied history."""

    environment: FamilyEnvironment
    system_id: str
    records: tuple[CoordinateRecord, ...]
    _chains: Mapping[int, ChainPlacement] = field(repr=False)
    _selected: Mapping[int, frozenset[int]] = field(repr=False)
    _groups: Mapping[int, tuple[int, int]] = field(repr=False)
    _records: Mapping[_Key, tuple[CoordinateRecord, ...]] = field(repr=False)

    def _frame(self, index):
        if index is None:
            if len(self._selected) != 1:
                raise ValueError("choose one structure_index")
            return next(iter(self._selected))
        _index("structure_index", index)
        if index not in self._selected:
            raise ValueError("structure outside the reviewed series")
        return index

    def _position(self, frame, chain, position):
        status, group = _copy_match(
            self._chains[chain], self.environment.reference_sequence, position
        )
        return CoordinatePosition(
            frame,
            chain,
            position,
            group,
            status,
            group in self._selected[frame],
            self._records.get((frame, chain, position), ()),
        )

    def for_position(
        self, position: int, *, structure_index: int | None = None
    ) -> tuple[CoordinatePosition, ...]:
        """Inspect every mapped copy, including gaps and unselected residues."""
        _check_position(position, self.environment.reference_sequence)
        frame = self._frame(structure_index)
        return tuple(self._position(frame, chain, position) for chain in self._chains)

    def for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> CoordinatePosition | None:
        """Trace a selected identical pair. A selected unpaired group returns None."""
        frame = self._frame(structure_index)
        self.environment.series.for_structure(frame).for_group(group_index)
        pair = self._groups.get(group_index)
        return None if pair is None else self._position(frame, *pair)

    def for_chain(
        self,
        chain_index: int,
        *,
        start: int = 0,
        stop: int | None = None,
        structure_index: int | None = None,
    ) -> CoordinateCoverage:
        """Review the complete source interval [start, stop), including unresolved rows."""
        _index("chain_index", chain_index)
        if chain_index not in self._chains:
            raise ValueError("chain outside the reviewed projection")
        frame = self._frame(structure_index)
        sequence = self.environment.reference_sequence
        if stop is None:
            stop = len(sequence)
        _check_sequence_interval(sequence, start, stop)
        return CoordinateCoverage(
            frame,
            chain_index,
            tuple(self._position(frame, chain_index, i) for i in range(start, stop)),
        )

    def region_for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> CoordinateCoverage:
        """Read the full region in path order and retain groups without an identical pair."""
        frame = self._frame(structure_index)
        region = self.environment.series.region_for_group(
            group_index, structure_index=frame
        )
        rows, unmapped = [], []
        for residue in region.rows:
            pair = self._groups.get(residue.group_index)
            if pair is None:
                unmapped.append(residue.group_index)
            else:
                rows.append(self._position(frame, *pair))
        return CoordinateCoverage(
            frame, region.anchor.chain_index, tuple(rows), region, tuple(unmapped)
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            system_id=self.system_id,
            structures=len(self._selected),
            chains=len(self._chains),
            records=len(self.records),
            covered=len(self._records),
        )


def _group_positions(environment):
    """Index only identical pairs on the complete paths, including unselected groups."""
    sequence = environment.reference_sequence
    groups = {}
    for placement in environment.placements:
        chain = placement.chain.chain_index
        for i in range(len(sequence)):
            status, group = _copy_match(placement, sequence, i)
            if status == "identical":
                if group in groups:
                    raise ValueError("group assigned to multiple chains")
                groups[group] = (chain, i)
    for site in environment.rows:
        expected = (
            (site.chain_index, site.reference_position)
            if site.status == "identical"
            else None
        )
        if groups.get(site.group_index) != expected:
            raise ValueError("selected site differs from the complete chain map")
    return groups


def _review(environment, system_id, records):
    chains = {p.chain.chain_index: p for p in environment.placements}
    sequence = environment.reference_sequence
    selected = {}
    for report in environment.series.frames:
        selected.setdefault(
            report.frame.structure_index,
            frozenset(row.group_index for row in report.rows),
        )
    groups = _group_positions(environment)
    by_key = defaultdict(list)
    seen = set()
    for record in records:
        frame, chain, position = record.key
        if record.system_id != system_id:
            raise ValueError("record names a different system revision")
        if frame not in selected or chain not in chains:
            raise ValueError("unreviewed structure or chain")
        _check_position(position, sequence)
        status, group = _copy_match(chains[chain], sequence, position)
        expected_status = "gap" if record.origin == "unavailable" else "identical"
        if status != expected_status or group != record.group_index:
            raise ValueError("record conflicts with the complete chain map")
        identity = (record.key, record.source)
        if identity in seen:
            raise ValueError("duplicate source for one coordinate position")
        seen.add(identity)
        by_key[record.key].append(record)
    return CoordinateReview(
        environment,
        system_id,
        records,
        MappingProxyType(chains),
        MappingProxyType(selected),
        MappingProxyType(groups),
        MappingProxyType({k: tuple(v) for k, v in by_key.items()}),
    )


def review_coordinate_evidence(
    environment: FamilyEnvironment,
    *,
    system_id: str,
    records: Iterable[CoordinateRecord] = (),
    return_recorda: bool = False,
) -> CoordinateReview | tuple[CoordinateReview, object]:
    """Associate explicit coordinate history with the loaded revision and frame.

    The caller identifies the exact system revision. A record must agree
    with an identical pair or, for explicit absence, a gap. The declaration
    and map cannot authenticate a source. Missing evidence stays unknown.
    """
    from proteinmt.family._evidence_arguments import coordinate_request

    with _operation(
        "family.review_coordinate_evidence",
        "coordinate_evidence",
        return_recorda,
        inputs=lambda: {
            "system_id": system_id if isinstance(system_id, str) else None,
            **_source_inputs(("coordinate", records, CoordinateRecord)),
        },
        parameters={"reference_origin": 0},
        omit=("environment",),
    ) as run:
        records = coordinate_request(environment, system_id, records)
        result = _review(environment, system_id, records)
        if run is not None and run.captures_outputs:
            run.output(
                "coordinates",
                {
                    "structures": len(result._selected),
                    "structure_indices": list(result._selected)
                    if len(result._selected) <= 128
                    else None,
                    "chain_count": len(result._chains),
                    "chain_indices": list(result._chains)
                    if len(result._chains) <= 32
                    else None,
                    "positions": len(environment.reference_sequence),
                    "records": len(records),
                    "keys": list(result._records)
                    if len(result._records) <= 32
                    else None,
                    "unknown": len(result._chains)
                    * len(result._selected)
                    * len(environment.reference_sequence)
                    - len(result._records),
                    "origins": dict(
                        Counter(
                            result._position(*key).origin for key in result._records
                        )
                    ),
                },
                structured=True,
            )
    return result if run is None else run.result(result)


@dataclass(frozen=True, slots=True)
class CoordinateChange:
    """A source revision on the same molecular position and frame."""

    before: CoordinatePosition
    after: CoordinatePosition

    @property
    def origin_changed(self) -> bool:
        return self.before.origin != self.after.origin


@dataclass(frozen=True, slots=True)
class CoordinateRevision:
    """Only changed evidence on the exact same molecular projection."""

    before: CoordinateReview
    after: CoordinateReview
    changes: tuple[CoordinateChange, ...]

    @property
    def origin_changes(self) -> tuple[CoordinateChange, ...]:
        return tuple(c for c in self.changes if c.origin_changed)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            changed_records=len(self.changes),
            changed_origins=len(self.origin_changes),
        )


def compare_coordinate_evidence(
    before: CoordinateReview,
    after: CoordinateReview,
    *,
    return_recorda: bool = False,
) -> CoordinateRevision | tuple[CoordinateRevision, object]:
    """Isolate history corrections. A new system or correspondence requires a new review."""
    from proteinmt.family._evidence_arguments import correction_request

    with _operation(
        "family.compare_coordinate_evidence",
        "coordinate_revision",
        return_recorda,
        inputs=lambda: {
            "system_id": before.system_id
            if isinstance(before, CoordinateReview)
            else None,
            **(
                _source_inputs(
                    ("before", before.records, CoordinateRecord),
                    ("after", after.records, CoordinateRecord),
                )
                if isinstance(before, CoordinateReview)
                and isinstance(after, CoordinateReview)
                else {}
            ),
        },
        parameters={"fixed_projection": True},
    ) as run:
        correction_request(before, after)
        keys = before._records.keys() | after._records.keys()
        result = CoordinateRevision(
            before,
            after,
            tuple(
                CoordinateChange(before._position(*k), after._position(*k))
                for k in sorted(keys)
                if frozenset(before._records.get(k, ()))
                != frozenset(after._records.get(k, ()))
            ),
        )
        if run is not None and run.captures_outputs:
            run.output(
                "revision",
                {
                    "changed_positions": len(result.changes),
                    "origin_changes": len(result.origin_changes),
                    "keys": [
                        (
                            c.before.structure_index,
                            c.before.chain_index,
                            c.before.reference_position,
                        )
                        for c in result.changes
                    ]
                    if len(result.changes) <= 32
                    else None,
                    "transitions": dict(
                        Counter(
                            f"{c.before.origin}_to_{c.after.origin}"
                            for c in result.changes
                        )
                    ),
                },
                structured=True,
            )
    return result if run is None else run.result(result)
