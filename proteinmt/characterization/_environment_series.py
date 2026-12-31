"""Describe residue exposure and recurring neighbors in one loaded system."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from numbers import Integral

from proteinmt._display import _summary
from proteinmt.characterization._region_series import (
    RegionProfile,
    RegionSeries,
    _structure_offset,
)
from proteinmt.characterization._reports import (
    ChainResidues,
    EnvironmentReport,
    RegionEnvironment,
    ResidueEnvironment,
    SpatialNeighbor,
)


@dataclass(frozen=True, slots=True)
class EnvironmentObservation:
    """One position on a distinct structure, including selection misses."""

    structure_index: int
    structure_id: str | None
    row: ResidueEnvironment | None
    sasa_issue: str | None
    contact_issue: str | None
    neighbors: tuple[SpatialNeighbor, ...] | None


@dataclass(frozen=True, slots=True)
class AreaSummary:
    """Unweighted area statistics on the indicated structures."""

    structure_indices: tuple[int, ...]
    structure_ids: tuple[str | None, ...]
    mean: object
    std: object
    minimum: object
    maximum: object


@dataclass(frozen=True, slots=True)
class ContactFrequency:
    """A contacting residue and the structures supporting that observation."""

    group_index: int
    structure_indices: tuple[int, ...]
    structure_ids: tuple[str | None, ...]
    evaluated: int
    same_region_indices: tuple[int, ...]
    outside_region_indices: tuple[int, ...]
    unresolved_indices: tuple[int, ...]

    @property
    def fraction(self) -> float:
        return len(self.structure_indices) / self.evaluated


@dataclass(frozen=True, slots=True)
class Neighborhood:
    """Recurrence of an exact set of intrachain residue contacts."""

    groups: tuple[int, ...]
    structure_indices: tuple[int, ...]
    structure_ids: tuple[str | None, ...]
    fraction: float


@dataclass(frozen=True, slots=True)
class EnvironmentProfile:
    """One selected residue on a single chemical state, without time weights."""

    regions: RegionProfile
    observations: tuple[EnvironmentObservation, ...]
    sasa: AreaSummary | None
    contact_threshold: object | None
    chain_residues: ChainResidues | None
    contact_structure_indices: tuple[int, ...]
    contacts: tuple[ContactFrequency, ...] | None
    neighborhoods: tuple[Neighborhood, ...] | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            group_index=self.regions.group_index,
            chemical_state_index=self.regions.chemical_state_index,
            requested=self.requested,
            sasa_observations=0
            if self.sasa is None
            else len(self.sasa.structure_indices),
            contact_threshold=self.contact_threshold,
            contact_observations=len(self.contact_structure_indices),
        )

    @property
    def requested(self) -> int:
        return len(self.observations)

    @property
    def conserved_neighbors(self) -> tuple[int, ...] | None:
        """Residues present at the cutoff in every evaluated neighborhood."""
        if self.contacts is None:
            return None
        return tuple(c.group_index for c in self.contacts if c.fraction == 1)

    def for_neighbor(self, group_index: int) -> ContactFrequency | None:
        """Distinguish an eligible partner never seen from unavailable evidence."""
        if isinstance(group_index, bool) or not isinstance(group_index, Integral):
            raise TypeError("expected an integer neighbor group index")
        if group_index == self.regions.group_index:
            raise ValueError("the query residue cannot be its own neighbor")
        scope = self.chain_residues
        if scope is None or group_index in scope.excluded:
            return None
        if group_index not in scope.assessed:
            raise ValueError("neighbor outside this chain and molecular copy")
        for contact in self.contacts:
            if contact.group_index == group_index:
                return contact
        return ContactFrequency(
            int(group_index), (), (), len(self.contact_structure_indices), (), (), ()
        )


def _measurement_issues(row):
    """Apply one eligibility rule in series and structural summaries."""
    coverage_issue = (
        None
        if row.heavy_atom_status == "assessed"
        else f"{row.heavy_atom_status}_heavy_atoms"
    )
    sasa_issue = row.sasa_issue or coverage_issue
    contact_issue = row.contact_issue or coverage_issue
    if contact_issue is None and row.chain_residues is None:
        contact_issue = "unknown_chain_or_molecule"
    return sasa_issue, contact_issue


def _observation(report, group):
    frame = report.frame
    index, label = frame.structure_index, frame.structure_id
    row = report._find_row(group)
    if row is None:
        return EnvironmentObservation(
            index, label, None, "not_selected", "not_selected", None
        )
    sasa_issue, contact_issue = _measurement_issues(row)
    neighbors = None
    if contact_issue is None:
        neighbors = tuple(
            n for n in row.neighbors if n.group_index in row.chain_residues.assessed
        )
    return EnvironmentObservation(
        index, label, row, sasa_issue, contact_issue, neighbors
    )


def _summarize_sasa(observations):
    from molsysmt import pyunitwizard as puw

    measured = [item for item in observations if item.sasa_issue is None]
    if not measured:
        return None
    areas = [item.row.sasa for item in measured]
    values = puw.utils.sequences.concatenate(
        areas, to_unit=puw.get_unit(areas[0]), value_type="numpy.ndarray"
    )
    return AreaSummary(
        tuple(item.structure_index for item in measured),
        tuple(item.structure_id for item in measured),
        puw.utils.numpy.mean(values, dtype=float),
        puw.utils.numpy.std(values, ddof=0, dtype=float),
        min(areas),
        max(areas),
    )


def _summarize_contacts(observations):
    """Separate changes in group membership from changes in region boundaries."""
    measured = [item for item in observations if item.contact_issue is None]
    if not measured:
        return None, (), None, None
    scope = measured[0].row.chain_residues
    by_partner = defaultdict(list)
    by_set = defaultdict(list)
    for item in measured:
        if item.row.chain_residues != scope:
            raise ValueError(
                "inconsistent chain residue coverage within one chemical state"
            )
        by_set[tuple(n.group_index for n in item.neighbors)].append(
            item.structure_index
        )
        for n in item.neighbors:
            by_partner[n.group_index].append((item.structure_index, n.relation))
    labels = {item.structure_index: item.structure_id for item in measured}
    indices = tuple(labels)
    contacts = tuple(
        ContactFrequency(
            group,
            tuple(i for i, _ in hits),
            tuple(labels[i] for i, _ in hits),
            len(indices),
            tuple(i for i, relation in hits if relation == "same_region"),
            tuple(i for i, relation in hits if relation == "outside_region"),
            tuple(i for i, relation in hits if relation == "unresolved"),
        )
        for group, hits in sorted(by_partner.items())
    )
    neighborhoods = tuple(
        Neighborhood(
            groups,
            tuple(hits),
            tuple(labels[i] for i in hits),
            len(hits) / len(indices),
        )
        for groups, hits in by_set.items()
    )
    return scope, indices, contacts, neighborhoods


@dataclass(frozen=True, slots=True)
class EnvironmentSeries:
    """Reports in request order, with profiles over distinct loaded indices."""

    frames: tuple[EnvironmentReport, ...]
    contact_threshold: object | None

    def _repr_pretty_(self, printer, cycle):
        regions = self.regions
        _summary(
            printer,
            self,
            frames=len(self.frames),
            distinct_structures=len(set(regions.structure_indices)),
            chemical_states=len(regions.chemical_state_indices),
            contact_threshold=self.contact_threshold,
        )

    @property
    def regions(self) -> RegionSeries:
        return RegionSeries(tuple(report.frame for report in self.frames))

    @property
    def structure_indices(self) -> tuple[int, ...]:
        return self.regions.structure_indices

    @property
    def structure_ids(self) -> tuple[str | None, ...]:
        return self.regions.structure_ids

    @property
    def chemical_state_indices(self) -> tuple[int, ...]:
        return self.regions.chemical_state_indices

    def for_structure(self, structure_index: int) -> EnvironmentReport:
        """Return the environment at one originally loaded structure index."""
        return self.frames[_structure_offset(self.structure_indices, structure_index)]

    def region_for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> RegionEnvironment:
        """Inspect one frame's region. Repeated requests for that frame are equivalent."""
        if structure_index is None:
            if not self.frames:
                raise ValueError("no structures in the series")
            if len(set(self.structure_indices)) != 1:
                raise ValueError("choose one structure_index to inspect a region")
            frame = self.frames[0]
        else:
            frame = self.for_structure(structure_index)
        return frame.region_for_group(group_index)

    def for_group(
        self, group_index: int, *, chemical_state_index: int | None = None
    ) -> EnvironmentProfile:
        """Keep the region profile's distinct indices and selection misses."""
        regions = self.regions.for_group(
            group_index, chemical_state_index=chemical_state_index
        )
        reports = {report.frame.structure_index: report for report in self.frames}
        observations = tuple(
            _observation(reports[item.structure_index], group_index)
            for item in regions.observations
        )
        scope, indices, contacts, neighborhoods = _summarize_contacts(observations)
        return EnvironmentProfile(
            regions,
            observations,
            _summarize_sasa(observations),
            self.contact_threshold,
            scope,
            indices,
            contacts,
            neighborhoods,
        )
