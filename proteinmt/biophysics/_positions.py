"""Inspect a sequence position across existing molecular copies."""

from dataclasses import dataclass

from proteinmt._display import _summary
from proteinmt._sequence import RESOLVED_SYMBOLS
from proteinmt.family._family_environment import FamilySite, _check_chain_axis


@dataclass(frozen=True, slots=True)
class CopyPosition:
    """One copy's map, with context only for a selected molecular group."""

    chain_index: int | None
    status: str
    group_index: int | None
    site: FamilySite | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            chain_index=self.chain_index,
            status=self.status,
            group_index=self.group_index,
            selected=self.site is not None,
        )


def _copy_position(copy, sequence, position, selected):
    """Read one checked chain map without repeating the alignment."""
    status, group = copy.issue, None
    if status is None and copy.positions is None:
        status = "missing_map"
    if status is None:
        group = copy.positions.reference_indices[position]
        status = copy.positions.pair_status[position]
        if group is not None and sequence[position] not in RESOLVED_SYMBOLS:
            status = "unresolved_reference"
    return CopyPosition(copy.chain.chain_index, status, group, selected.get(group))


def _copy_positions(environment, position):
    """Retain gaps, unassessed chains and matches outside the displayed selection."""
    sequence = environment.reference_sequence
    selected = {row.group_index: row for row in environment.rows}
    placements = []
    for copy in environment.placements:
        _check_chain_axis(copy, sequence)
        placements.append(_copy_position(copy, sequence, position, selected))
    return tuple(placements)
