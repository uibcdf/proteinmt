"""Place descriptive family evidence on residues of a loaded molecular system."""

from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass, field, replace
from numbers import Integral

from proteinmt._display import _summary
from proteinmt._folding_evidence import FoldedFractionChange, FoldingDDG
from proteinmt._sequence import _check_position
from proteinmt.characterization import (
    EnvironmentProfile,
    EnvironmentSeries,
    PositionEvidence,
    ProteinPath,
    UnassessedChain,
    get_residue_environment,
)
from proteinmt.characterization._region_comparison import _chain_issue
from proteinmt.family._family_profile import (
    RESOLVED_SYMBOLS,
    Column,
    ConservationProfile,
)


@dataclass(frozen=True, slots=True)
class ChainPlacement:
    """Complete chain and MolSysMT outcomes on the ungapped reference axis."""

    chain: ProteinPath | UnassessedChain
    positions: PositionEvidence | None
    issue: str | None
    chain_id: str | None = None


@dataclass(frozen=True, slots=True)
class FamilyPosition:
    """One complete reference position, independent of any molecular copy."""

    profile: ConservationProfile = field(repr=False)
    reference_position: int
    reference_symbol: str
    family_position: int | None

    def _repr_pretty_(self, printer, cycle):
        column = self.column
        _summary(
            printer,
            self,
            reference_position=self.reference_position,
            family_position=self.family_position,
            column=self.column_index,
            count_by=self.profile.count_by,
            observed=column.observed if column else None,
            requested=column.requested if column else None,
            reference_frequency=self.reference_frequency,
            issues=self.issues,
        )

    @property
    def column_index(self) -> int | None:
        """Original alignment column, even when sample counting failed."""
        if self.family_position is None:
            return None
        return self.profile.reference_columns[self.family_position]

    @property
    def column(self) -> Column | None:
        """Counts in the requested unit, without a fallback to occurrences."""
        index = self.column_index
        if index is None or self.profile.columns is None:
            return None
        return self.profile.columns[index]

    @property
    def reference_frequency(self) -> float | None:
        """Share of resolved observations matching the reference letter."""
        column = self.column
        return (
            None
            if column is None
            else column._reference_frequency(self.reference_symbol)
        )

    @property
    def issues(self) -> tuple[str, ...]:
        """Explain absent indices, counts or a missing reference frequency."""
        if self.family_position is None:
            return ("outside_family_interval",)
        reasons = []
        if self.profile.columns is None:
            reasons.append("sample_counts_unavailable")
        if self.reference_symbol not in RESOLVED_SYMBOLS:
            reasons.append("unresolved_reference")
        return tuple(reasons)


def _conservation_at(family, start, sequence, position):
    if family is None or position is None:
        return None
    if start is None:
        if family.reference_sequence != sequence:
            raise ValueError("a family fragment requires an explicit family_start")
        start = 0
    offset = position - start
    if not 0 <= offset < len(family.reference_columns):
        offset = None
    return FamilyPosition(family, position, sequence[position], offset)


@dataclass(frozen=True, slots=True)
class FamilySite:
    """One group with separate full-sequence and ungapped family positions."""

    group_index: int
    group_id: str | None
    group_name: str | None
    chain_index: int | None
    molecule_index: int | None
    status: str
    reference_position: int | None
    reference_symbol: str | None
    column_index: int | None
    column: Column | None
    reference_frequency: float | None
    environment: EnvironmentProfile
    folding: tuple[FoldedFractionChange, ...]
    folding_ddg: tuple[FoldingDDG, ...] = ()
    family_position: int | None = None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            group_index=self.group_index,
            group_id=self.group_id,
            group_name=self.group_name,
            chain_index=self.chain_index,
            status=self.status,
            reference_position=self.reference_position,
            family_position=self.family_position,
            column_index=self.column_index,
            reference_frequency=self.reference_frequency,
            folding=len(self.folding),
            folding_ddg=len(self.folding_ddg),
        )


@dataclass(frozen=True, slots=True)
class FamilyEnvironment:
    """Optional family table, complete copy maps and distinct selected groups."""

    family: ConservationProfile | None
    series: EnvironmentSeries
    placements: tuple[ChainPlacement, ...]
    rows: tuple[FamilySite, ...]
    folding: tuple[FoldedFractionChange, ...]
    reference_sequence: str
    folding_ddg: tuple[FoldingDDG, ...] = ()
    family_start: int | None = None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference_positions=len(self.reference_sequence),
            chains=len(self.placements),
            groups=len(self.rows),
            identical=sum(row.status == "identical" for row in self.rows),
            family=None if self.family is None else self.family.reference,
        )

    def for_group(self, group_index: int) -> FamilySite:
        if isinstance(group_index, bool) or not isinstance(group_index, Integral):
            raise TypeError("expected an integer group index")
        for row in self.rows:
            if row.group_index == group_index:
                return row
        raise ValueError("group outside the requested selection")

    def conservation_at(self, position: int) -> FamilyPosition | None:
        """Read the family at a complete sequence position, including unselected sites.

        Return None only when no profile was supplied. A position beyond
        the aligned fragment has a FamilyPosition with no column.
        """
        _check_position(position, self.reference_sequence)
        return _conservation_at(
            self.family, self.family_start, self.reference_sequence, position
        )

    def for_structure(self, structure_index: int) -> tuple[FamilySite, ...]:
        """Recover the requested group order and repetitions in a loaded frame."""
        report = self.series.for_structure(structure_index)
        by_group = {row.group_index: row for row in self.rows}
        return tuple(by_group[r.group_index] for r in report.rows)

    def ranked_residues(
        self, *, min_observed: int, min_coverage: float, by="reference_frequency"
    ) -> tuple[FamilySite, ...] | None:
        """Order the placed sites by the requested family statistic alone."""
        if self.family is None:
            return None
        columns = self.family.ranked_columns(
            min_observed=min_observed, min_coverage=min_coverage, by=by
        )
        if columns is None:
            return None
        sites = defaultdict(list)
        for row in self.rows:
            if row.column is not None:
                sites[row.column.index].append(row)
        return tuple(site for column in columns for site in sites[column.index])


def _check_projection_sequence(sequence, environment):
    if not isinstance(environment, FamilyEnvironment):
        raise TypeError("expected a FamilyEnvironment projection")
    if environment.reference_sequence != sequence:
        raise ValueError(
            "projection and subject must share the same reference sequence"
        )


def _check_chain_axis(placement, sequence):
    mapping = placement.positions
    if mapping is not None and mapping.query_indices != tuple(range(len(sequence))):
        raise ValueError("chain map must cover the ordered subject axis")
    if mapping is not None and (
        not isinstance(placement.chain, ProteinPath)
        or mapping.selected_reference_indices != placement.chain.groups
    ):
        raise ValueError("chain map differs from the molecular group axis")


def _copy_match(placement, sequence, position):
    """Read one source position after checking the complete chain axis."""
    if placement.issue is not None:
        return placement.issue, None
    if placement.positions is None:
        return "missing_map", None
    group = placement.positions.reference_indices[position]
    status = placement.positions.pair_status[position]
    if group is not None and sequence[position] not in RESOLVED_SYMBOLS:
        status = "unresolved_reference"
    return status, group


def _place(system, chain, sequence, max_alignment_cells):
    """Map the complete ordered chain, independently of display selection."""
    import molsysmt as msm

    issue = _chain_issue(chain, "molecular")
    if issue or not sequence:
        return ChainPlacement(chain, None, issue or "empty_reference")
    options = (
        {}
        if max_alignment_cells is None
        else {"max_alignment_cells": max_alignment_cells}
    )
    report = msm.topology.get_invariant_sequence_pairs(
        "amino_acids_1:" + sequence, system, reference_selection=chain.groups, **options
    )
    positions = PositionEvidence.from_report(report)
    if (
        positions.query_indices != tuple(range(len(sequence)))
        or positions.selected_reference_indices != chain.groups
    ):
        raise ValueError(
            "family reference or molecular group axis changed during mapping"
        )
    issue = None if positions.status == "evaluated" else positions.stop_reason
    return ChainPlacement(chain, positions, issue)


def _mapped_groups(placement):
    if placement.issue:
        return {}
    positions = placement.positions
    return {
        group: (position, status)
        for position, group, status in zip(
            positions.query_indices,
            positions.reference_indices,
            positions.pair_status,
            strict=True,
        )
        if group is not None
    }


def _observations_by_position(observations, expected, sequence):
    by_position = defaultdict(list)
    for observation in observations:
        if not isinstance(observation, expected):
            raise TypeError(f"expected a reviewed {expected.__name__}")
        if observation.forms.reference.sequence != sequence:
            raise ValueError(
                "folding reference differs from the complete reference sequence"
            )
        if observation.reference_position is not None:
            by_position[observation.reference_position].append(observation)
    return by_position


def project_family_environment(
    molecular_system,
    family: ConservationProfile | None,
    *,
    reference_sequence: str | None = None,
    family_start: int | None = None,
    selection=None,
    structure_indices=(0,),
    molecule_type="protein",
    syntax="MolSysMT",
    contact_threshold=None,
    max_alignment_cells=None,
    folding: Iterable[FoldedFractionChange] = (),
    folding_ddg: Iterable[FoldingDDG] = (),
) -> FamilyEnvironment:
    """Map a family or a supplied ungapped sequence in one chemical state.

    For a contiguous fragment, supply the complete reference_sequence and
    its zero-based family_start. The full ungapped family row must match
    there. Without an explicit start, the two sequences must agree in full.
    Uncovered residues retain their structural and experimental evidence.

    Each chain uses its complete supported path. A selection controls only
    which residues are returned. No structural copy or repeated frame adds
    a vote to the family. Folded fractions and free-energy reports remain
    separate, even when several copies share a reference position.
    """
    from proteinmt.family._projection_arguments import family_axis

    sequence, start = family_axis(family, reference_sequence, family_start)
    if structure_indices is None:
        raise ValueError("supply structure indices or use the default first structure")
    folding = tuple(folding)
    folding_ddg = tuple(folding_ddg)
    by_position = _observations_by_position(folding, FoldedFractionChange, sequence)
    energies = _observations_by_position(folding_ddg, FoldingDDG, sequence)

    series = get_residue_environment(
        molecular_system,
        selection=selection,
        structure_indices=structure_indices,
        molecule_type=molecule_type,
        syntax=syntax,
        contact_threshold=contact_threshold,
    )
    if len(series.chemical_state_indices) > 1:
        raise ValueError(
            "select structures from one chemical state for a family projection"
        )
    selected = {}
    for report in series.frames:
        for row in report.rows:
            selected.setdefault(row.group_index, row)
    if not selected:
        return FamilyEnvironment(
            family, series, (), (), folding, sequence, folding_ddg, start
        )

    backbone = series.frames[0].frame.backbone
    reference_state = series.frames[0].context.reference_chemical_state_index
    placements, matches = [], {}
    for chain in (*backbone.paths, *backbone.unassessed):
        groups = chain.groups if isinstance(chain, ProteinPath) else chain.members
        overlap = selected.keys() & set(groups)
        if not overlap:
            continue
        if backbone.chemical_state_index != reference_state:
            placement = ChainPlacement(chain, None, "non_reference_state")
        else:
            placement = _place(molecular_system, chain, sequence, max_alignment_cells)
        labels = {selected[g].chain_id for g in overlap}
        if len(labels) != 1:
            raise ValueError("inconsistent chain labels on the loaded copy")
        placement = replace(placement, chain_id=labels.pop())
        placements.append(placement)
        mapped = _mapped_groups(placement)
        for g in overlap:
            matches[g] = mapped.get(g, (None, placement.issue or "unpaired_group"))

    sites = []
    for group, row in selected.items():
        position, status = matches.get(group, (None, "outside_paths"))
        support = _conservation_at(family, start, sequence, position)
        if position is not None and sequence[position] not in RESOLVED_SYMBOLS:
            status = "unresolved_reference"
        identical = status == "identical"
        sites.append(
            FamilySite(
                group_index=group,
                group_id=row.group_id,
                group_name=row.group_name,
                chain_index=row.chain_index,
                molecule_index=row.molecule_index,
                status=status,
                reference_position=position,
                family_position=support.family_position if support else None,
                reference_symbol=sequence[position] if position is not None else None,
                column_index=support.column_index if support else None,
                column=support.column if identical and support else None,
                reference_frequency=support.reference_frequency
                if identical and support
                else None,
                environment=series.for_group(group),
                folding=tuple(by_position[position]) if identical else (),
                folding_ddg=tuple(energies[position]) if identical else (),
            )
        )
    return FamilyEnvironment(
        family,
        series,
        tuple(placements),
        tuple(sites),
        folding,
        sequence,
        folding_ddg,
        start,
    )
