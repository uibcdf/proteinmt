"""Single-structure results shared by characterization and series summaries."""

from dataclasses import dataclass, field
from numbers import Integral

from proteinmt._display import _summary


def _check_group_index(group_index):
    if isinstance(group_index, bool) or not isinstance(group_index, Integral):
        raise TypeError("expected an integer group index")


_SUPPORTED_ENDS = frozenset(
    {
        "class_change",
        "free_n_terminus",
        "free_c_terminus",
        "capped_n_terminus",
        "capped_c_terminus",
        "closed_cycle",
    }
)


@dataclass(frozen=True, slots=True)
class Boundary:
    """A neighboring observation or the terminal protein group itself."""

    reason: str
    group_index: int | None = None
    assignment: str | None = None


@dataclass(frozen=True, slots=True)
class ProteinPath:
    """An ordered group axis. Supplied fragments have open ends by default."""

    groups: tuple[int, ...]
    left: Boundary = Boundary("unknown_continuity")
    right: Boundary = Boundary("unknown_continuity")
    cyclic: bool = False
    chain_index: int | None = None
    molecule_indices: tuple[int, ...] = ()


@dataclass(frozen=True, slots=True)
class UnassessedChain:
    """Chain membership carries no path order when MolSysMT abstains."""

    chain_index: int
    members: frozenset[int]
    reason: str


@dataclass(frozen=True, slots=True)
class BackboneEvidence:
    """The parts of MolSysMT's stored-connectivity report used in this frame."""

    paths: tuple[ProteinPath, ...]
    unassessed: tuple[UnassessedChain, ...]
    method: str
    chemical_state_index: int
    connectivity_completeness: str
    untyped_stored_bonds: int
    molsysmt_version: str


@dataclass(frozen=True, slots=True)
class Region:
    molecule_index: int
    chain_index: int
    assignment: str
    groups: tuple[int, ...]
    overlap: tuple[int, ...]
    left: Boundary
    right: Boundary

    @property
    def bounded(self) -> bool:
        """Both ends have evidence for the full extent on this path."""
        return (
            self.left.reason in _SUPPORTED_ENDS and self.right.reason in _SUPPORTED_ENDS
        )


@dataclass(frozen=True, slots=True)
class RequestedPosition:
    group_index: int
    region_index: int | None
    issue: str | None


@dataclass(frozen=True, slots=True)
class RegionObservation:
    """One requested group on one distinct loaded structure."""

    structure_index: int
    structure_id: str | None
    region: Region | None
    issue: str | None
    group_index: int | None = None

    @property
    def bounded(self) -> bool:
        return self.region is not None and self.region.bounded


@dataclass(frozen=True, slots=True)
class RegionReport:
    """Full assignments with ordered positions from the requested selection."""

    structure_index: int
    assignments: tuple[str, ...]
    regions: tuple[Region, ...]
    requested_positions: tuple[RequestedPosition, ...]
    chemical_state_index: int
    molecule_type: str
    scheme: str = "MolSysMT / MDTraj DSSP (simplified)"
    backbone: BackboneEvidence | None = None
    structure_id: str | None = None
    segment_source: str = "ProteinMT"

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            structure_index=self.structure_index,
            chemical_state_index=self.chemical_state_index,
            requested=len(self.requested_positions),
            unresolved=sum(p.region_index is None for p in self.requested_positions),
            regions=len(self.regions),
        )

    def for_group(self, group_index: int) -> RegionObservation:
        """Return the selected group's full region or its reason for abstention."""
        _check_group_index(group_index)
        item = self._observation(group_index)
        if item.issue == "not_selected":
            raise ValueError("group outside the requested selection")
        return item

    def _observation(self, group_index: int) -> RegionObservation:
        """Keep misses explicit when a selection changes across structures."""
        position = next(
            (p for p in self.requested_positions if p.group_index == group_index), None
        )
        region = None
        if position is not None and position.region_index is not None:
            region = self.regions[position.region_index]
        return RegionObservation(
            self.structure_index,
            self.structure_id,
            region,
            "not_selected" if position is None else position.issue,
            int(group_index),
        )


@dataclass(frozen=True, slots=True)
class ChainResidues:
    """Amino acids on this chain and copy, split by heavy-atom coverage."""

    assessed: frozenset[int]
    excluded: frozenset[int]


@dataclass(frozen=True, slots=True)
class SurfaceContext:
    """All supplied atoms occlude, including waters. Coordinates are Cartesian."""

    n_atoms: int
    n_waters: int
    n_explicit_hydrogens: int
    has_box: bool
    reference_chemical_state_index: int | None
    groups_with_missing_heavy_atoms: tuple[int, ...]
    engine: str = "MDTraj"
    probe_radius: str = "1.4 angstroms"
    n_sphere_points: int = 240
    pbc: bool = False


@dataclass(frozen=True, slots=True)
class GroupObservation:
    """Identity and evidence on the original group axis of one structure."""

    group_index: int
    group_id: str | None
    group_name: str | None
    group_type: str | None
    molecule_index: int | None
    molecule_type: str | None
    chain_index: int | None
    chain_id: str | None = field(default=None, kw_only=True)
    assignment: str
    heavy_atom_status: str
    missing_heavy_atoms: tuple[str, ...] | None
    coverage_reasons: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class SpatialNeighbor(GroupObservation):
    """One distinct contacting group relative to the query residue's region."""

    relation: str
    minimum_distance: object | None = None
    minimum_atom_pair: tuple[int, int] | None = None
    atom_contact_count: int | None = None


@dataclass(frozen=True, slots=True)
class ResidueEnvironment(GroupObservation):
    """Areas and contacts describe the atoms present, even for partial residues."""

    region: Region | None
    region_issue: str | None
    sasa: object | None
    sasa_issue: str | None
    neighbors: tuple[SpatialNeighbor, ...] | None = None
    contact_issue: str | None = "not_requested"
    chain_residues: ChainResidues | None = None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            group_index=self.group_index,
            group_name=self.group_name,
            group_id=self.group_id,
            heavy_atoms=self.heavy_atom_status,
            region_issue=self.region_issue,
            sasa=self.sasa,
            sasa_issue=self.sasa_issue,
            neighbors=None if self.neighbors is None else len(self.neighbors),
            contact_issue=self.contact_issue,
        )


@dataclass(frozen=True, slots=True)
class RegionEnvironment:
    """One selected residue and its full regional profile in a single structure.

    The rows follow the supported path, each group once. Only groups in
    region.overlap were selected. If no region can be assigned, rows is
    empty and the anchor retains its own coverage, area and contacts.
    """

    structure_index: int
    structure_id: str | None
    chemical_state_index: int
    context: SurfaceContext
    contact_threshold: object | None
    anchor: ResidueEnvironment
    rows: tuple[ResidueEnvironment, ...]

    @property
    def region(self) -> Region | None:
        return self.anchor.region

    @property
    def issue(self) -> str | None:
        return self.anchor.region_issue

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            structure_index=self.structure_index,
            group_index=self.anchor.group_index,
            assignment=None if self.region is None else self.region.assignment,
            bounded=None if self.region is None else self.region.bounded,
            groups=len(self.rows),
            selected=0 if self.region is None else len(self.region.overlap),
            issue=self.issue,
        )


@dataclass(frozen=True, slots=True)
class EnvironmentReport:
    """Requested rows and one ordered profile per intersecting region."""

    frame: RegionReport
    context: SurfaceContext
    rows: tuple[ResidueEnvironment, ...]
    profiles: tuple[tuple[ResidueEnvironment, ...], ...]
    contact_threshold: object | None = None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            structure_index=self.frame.structure_index,
            chemical_state_index=self.frame.chemical_state_index,
            requested=len(self.rows),
            rows_with_sasa=sum(row.sasa is not None for row in self.rows),
            contact_threshold=self.contact_threshold,
        )

    def for_group(self, group_index: int) -> ResidueEnvironment:
        """Return a requested row by original index, excluding context-only groups."""
        _check_group_index(group_index)
        row = self._find_row(group_index)
        if row is None:
            raise ValueError("group outside the requested selection")
        return row

    def _find_row(self, group_index: int) -> ResidueEnvironment | None:
        return next((r for r in self.rows if r.group_index == group_index), None)

    def region_for_group(self, group_index: int) -> RegionEnvironment:
        """Inspect a selected group's existing profile, including context rows."""
        anchor = self.for_group(group_index)
        rows = ()
        if anchor.region is not None:
            index = self.frame.regions.index(anchor.region)
            rows = self.profiles[index]
            if tuple(row.group_index for row in rows) != anchor.region.groups:
                raise ValueError("profile differs from the original region group axis")
        return RegionEnvironment(
            self.frame.structure_index,
            self.frame.structure_id,
            self.frame.chemical_state_index,
            self.context,
            self.contact_threshold,
            anchor,
            rows,
        )
