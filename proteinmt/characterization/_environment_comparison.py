"""Compare residue environments on two protein chains mapped by MolSysMT."""

from collections import Counter
from dataclasses import dataclass
from functools import cache
from math import isfinite
from typing import Literal

from proteinmt._display import _summary
from proteinmt.characterization._region_comparison import (
    RegionComparison,
    compare_structural_regions,
)
from proteinmt.characterization._reports import (
    ResidueEnvironment,
    SurfaceContext,
    _check_group_index,
)
from proteinmt.characterization._residue_environment import (
    _contact_threshold,
    _environment_rows,
    _prepare_environment,
)


@dataclass(frozen=True, slots=True)
class ContactChange:
    """The neighbor's two group indices, even on the side beyond the cutoff."""

    query_group_index: int | None
    reference_group_index: int | None
    status: Literal["retained", "gained", "lost", "unresolved"]
    issue: str | None = None
    query_distance: object | None = None
    reference_distance: object | None = None


@dataclass(frozen=True, slots=True)
class ResidueChange:
    """Query minus reference. Raw rows include neighbors outside the two paths."""

    query: ResidueEnvironment
    reference: ResidueEnvironment | None
    issue: str | None
    delta_sasa: object | None = None
    contacts: tuple[ContactChange, ...] | None = None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            query_group_index=self.query.group_index,
            reference_group_index=None
            if self.reference is None
            else self.reference.group_index,
            issue=self.issue,
            delta_sasa=self.delta_sasa,
            counts=self.counts,
        )

    @property
    def counts(self) -> dict[str, int] | None:
        """Count each observed neighbor once on the two selected paths."""
        if self.contacts is None:
            return None
        return dict(Counter(contact.status for contact in self.contacts))


@dataclass(frozen=True, slots=True)
class EnvironmentComparison:
    """The full correspondence, both coordinate contexts and selected changes."""

    regions: RegionComparison
    query_context: SurfaceContext
    reference_context: SurfaceContext
    contact_threshold: object
    rows: tuple[ResidueChange, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            query_structure_index=self.regions.query.structure_index,
            reference_structure_index=self.regions.reference.structure_index,
            requested=len(self.rows),
            unresolved=sum(row.issue is not None for row in self.rows),
            contact_threshold=self.contact_threshold,
        )

    def for_group(self, group_index: int) -> ResidueChange:
        """Return the selected change by query group, including unresolved rows."""
        _check_group_index(group_index)
        for row in self.rows:
            if row.query.group_index == group_index:
                return row
        raise ValueError("group outside the requested query selection")


def _inventory_issue(query, reference, i, j):
    """Require comparable observed atoms at both ends of a contact."""
    import molsysmt as msm

    left, right = query.evidence[i], reference.evidence[j]
    for side, item in (("query", left), ("reference", right)):
        status = item["heavy_atoms"]["status"]
        if status != "assessed":
            return f"{status}_{side}_heavy_atoms"
    a, b = left["atom_indices"], right["atom_indices"]
    if len(a) != len(b):
        return "atom_inventory_mismatch"
    try:
        msm.topology.get_atom_name_correspondence(
            query.system,
            selection=a,
            reference_molecular_system=reference.system,
            reference_selection=b,
        )
    except msm.StructuralInconsistencyError:
        return "atom_inventory_mismatch"
    return None


def _minimum(source, residue, neighbor, structures):
    """Ask MolSysMT about just this residue pair on its own source axes."""
    import molsysmt as msm

    _, distance = msm.structure.get_minimum_distances(
        source.system,
        selection=source.evidence[residue]["atom_indices"],
        selection_2=source.evidence[neighbor]["atom_indices"],
        structure_indices=structures,
        pbc=source.context.pbc,
    )
    puw = msm.pyunitwizard
    if not puw.is_quantity(distance) or not puw.check(
        distance, dimensionality={"[L]": 1}, shape=(len(structures),)
    ):
        raise ValueError("expected one minimum distance per structure")
    values = puw.get_value(distance, to_unit="nm")
    if any(not isfinite(value) or value < 0 for value in values):
        raise ValueError("expected a finite nonnegative minimum distance")
    return distance


def _contact_changes(left, right, pairs, reverse, inventory_issue, distances):
    """Visit the union of observed neighbors, including unpaired residues."""
    observed = {
        n.group_index: n.minimum_distance
        for n in left.neighbors
        if n.group_index in pairs
    }
    previous = {
        n.group_index: n.minimum_distance
        for n in right.neighbors
        if n.group_index in reverse
    }
    candidates = observed.keys() | {
        reverse[j] for j in previous if reverse[j] is not None
    }
    for i in sorted(candidates):
        j, status = pairs[i]
        issue = inventory_issue(i, j) if status == "identical" else status
        if issue:
            yield ContactChange(i, j, "unresolved", issue)
            continue
        if i not in observed:
            change = "lost"
        elif j not in previous:
            change = "gained"
        else:
            change = "retained"
        a, b = distances(left.group_index, i, observed.get(i), previous.get(j))
        yield ContactChange(i, j, change, query_distance=a, reference_distance=b)
    for j in sorted(previous):
        if reverse[j] is None:
            yield ContactChange(None, j, "unresolved", "unpaired_reference")


def _compare_rows(query, reference, regions, groups, threshold, with_distances):
    """Restrict measurements to requested positions after whole-chain mapping."""
    pairs, reverse = {}, {}
    if not regions.issues:
        positions = regions.assignments.positions
        reverse = dict.fromkeys(positions.selected_reference_indices)
        for i, j, status in zip(
            positions.query_indices,
            positions.reference_indices,
            positions.pair_status,
            strict=True,
        ):
            pairs[i] = j, status
            if j is not None:
                reverse[j] = i

    targets = {pairs[g][0] for g in groups if g in pairs and pairs[g][0] is not None}
    options = {"with_distances": with_distances}
    if regions.query is regions.reference:
        left = right = _environment_rows(
            query, regions.query, targets.union(groups), threshold, **options
        )
    else:
        left = _environment_rows(query, regions.query, groups, threshold, **options)
        right = _environment_rows(
            reference, regions.reference, targets, threshold, **options
        )

    @cache
    def inventory_issue(i, j):
        return _inventory_issue(query, reference, i, j)

    @cache
    def minima(i, neighbor, need_query, need_reference):
        j, other = pairs[i][0], pairs[neighbor][0]
        if (
            need_query
            and need_reference
            and query.system is reference.system
            and (i, neighbor) == (j, other)
        ):
            structures = [query.structure_index, reference.structure_index]
            values = _minimum(query, i, neighbor, structures)
            return values[0], values[1]
        return (
            _minimum(query, i, neighbor, [query.structure_index])[0]
            if need_query
            else None,
            _minimum(reference, j, other, [reference.structure_index])[0]
            if need_reference
            else None,
        )

    def distances(i, neighbor, a, b):
        if not with_distances:
            return None, None
        if a is not None and b is not None:
            return a, b
        x, y = minima(*sorted((i, neighbor)), a is None, b is None)
        return x if a is None else a, y if b is None else b

    rows = {}
    for i in dict.fromkeys(groups):
        a = left[i]
        j, status = pairs.get(i, (None, "outside_query_chain"))
        b = right.get(j)
        if regions.issues:
            issue = regions.issues[0]
        elif status != "identical":
            issue = status
        elif a.contact_issue or b.contact_issue:
            issue = a.contact_issue or b.contact_issue
        else:
            issue = inventory_issue(i, j)
        if issue:
            rows[i] = ResidueChange(a, b, issue)
            continue
        changes = _contact_changes(a, b, pairs, reverse, inventory_issue, distances)
        rows[i] = ResidueChange(a, b, None, a.sasa - b.sasa, tuple(changes))
    return tuple(rows[i] for i in groups)


def compare_residue_environments(
    molecular_system,
    reference_molecular_system,
    *,
    selection,
    contact_threshold,
    chain_index=None,
    reference_chain_index=None,
    structure_index=0,
    reference_structure_index=0,
    molecule_type="protein",
    syntax="MolSysMT",
    with_distances=False,
    max_alignment_cells=None,
) -> EnvironmentComparison:
    """Compare selected residues of one query chain with a reference chain.

    Use the same system twice for separate structures or copies. Selection
    refers to query groups and preserves order and repetitions. The reference
    positions come from MolSysMT's correspondence over both complete paths.

    A gained contact occurs only in the query. A lost contact occurs only
    in the reference. Compare contacts within the chosen chains. All other
    neighbors remain visible on the two raw rows. None means a comparison
    was withheld, whereas an empty tuple means no such contact on either side.

    For requested distances use MolSysMT's grouped minima for contacts
    when available. Measure missing distances separately, including the
    side beyond the cutoff. Areas and distances retain their units.
    """
    from proteinmt._providers import molecular_tools
    from proteinmt.characterization._arguments import comparison_frames

    structure_index, reference_structure_index = comparison_frames(
        molecule_type, structure_index, reference_structure_index
    )
    if not isinstance(with_distances, bool):
        raise TypeError("with_distances must be a boolean")
    msm = molecular_tools()
    threshold = _contact_threshold(contact_threshold)
    if threshold is None:
        raise ValueError("a contact threshold is required for comparison")
    query = _prepare_environment(molecular_system, structure_index)
    reference = _prepare_environment(
        reference_molecular_system, reference_structure_index, reuse=query
    )
    regions = compare_structural_regions(
        molecular_system,
        reference_molecular_system,
        chain_index=chain_index,
        reference_chain_index=reference_chain_index,
        structure_index=structure_index,
        reference_structure_index=reference_structure_index,
        molecule_type=molecule_type,
        max_alignment_cells=max_alignment_cells,
    )
    groups = msm.select(
        molecular_system,
        element="group",
        selection=selection,
        syntax=syntax,
        structure_indices=[regions.query.structure_index],
        chemical_state="structure",
    )
    rows = _compare_rows(query, reference, regions, groups, threshold, with_distances)
    return EnvironmentComparison(
        regions, query.context, reference.context, threshold, rows
    )
