"""Compare secondary-structure regions on two independently loaded group axes."""

from collections import Counter
from dataclasses import dataclass
from numbers import Integral
from typing import Literal

from proteinmt._display import _summary
from proteinmt.characterization._position_evidence import PositionEvidence
from proteinmt.characterization._reports import (
    ProteinPath,
    Region,
    RegionReport,
    UnassessedChain,
)
from proteinmt.characterization._structural_regions import (
    AssignmentComparison,
    compare_assignments,
    get_structural_regions,
)


@dataclass(frozen=True, slots=True)
class RegionMatch:
    """One query run and every reference run reached by an identical pair."""

    query: Region
    references: tuple[Region, ...]
    differences: tuple[Literal["assignment", "extent"], ...] | None
    issues: tuple[str, ...] = ()

    @property
    def status(self) -> Literal["same", "changed", "unresolved"]:
        if self.differences is None:
            return "unresolved"
        return "changed" if self.differences else "same"


@dataclass(frozen=True, slots=True)
class RegionComparison:
    """Count each query region once and retain both complete frame reports."""

    query: RegionReport
    reference: RegionReport
    query_chain: ProteinPath | UnassessedChain
    reference_chain: ProteinPath | UnassessedChain
    assignments: AssignmentComparison | None
    regions: tuple[RegionMatch, ...]
    issues: tuple[str, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            query_structure_index=self.query.structure_index,
            reference_structure_index=self.reference.structure_index,
            counts=self.counts,
            issues=self.issues,
        )

    @property
    def counts(self) -> dict[str, int]:
        return dict(Counter(match.status for match in self.regions))

    def for_group(self, group_index: int) -> RegionMatch | None:
        """Look up an original query group without restricting the alignment."""
        if isinstance(group_index, bool) or not isinstance(group_index, Integral):
            raise TypeError("expected an integer query group index")
        chain = self.query_chain
        groups = chain.groups if isinstance(chain, ProteinPath) else chain.members
        if group_index not in groups:
            raise ValueError("group outside the query chain")
        for match in self.regions:
            if group_index in match.query.groups:
                return match
        return None


def _chain(report, index):
    evidence = report.backbone
    chains = evidence.paths + evidence.unassessed
    if not chains:
        raise ValueError("no chains for the requested molecule type")
    if index is None:
        if len(chains) != 1:
            raise ValueError("specify the chain index when there is no unique chain")
        return chains[0]
    if isinstance(index, bool) or not isinstance(index, Integral):
        raise TypeError("expected an integer chain index")
    for chain in chains:
        if chain.chain_index == index:
            return chain
    raise ValueError("chain outside the requested molecule type")


def _chain_issue(chain, side):
    if isinstance(chain, UnassessedChain):
        return f"unassessed_{side}_chain"
    if chain.cyclic:
        return f"cyclic_{side}_chain"
    if len(chain.molecule_indices) > 1:
        return f"multiple_{side}_molecules"
    return None


def _match_region(region, pairs, reference_runs, reference_issues):
    """Require support for both complete extents, including extra flanks."""
    issues = []
    if not region.bounded:
        issues.append("open_query_boundary")
    mapped = []
    hits = {}
    for group in region.groups:
        target, status = pairs[group]
        if status != "identical":
            issues.append(status)
            continue
        mapped.append(target)
        other = reference_runs.get(target)
        if other is None:
            issues.append("unassigned_reference")
        else:
            hits[other.groups[0]] = other
    for first in hits:
        issues.extend(reference_issues[first])

    references = tuple(hits.values())
    if issues:
        return RegionMatch(region, references, None, tuple(dict.fromkeys(issues)))
    differences = []
    if any(run.assignment != region.assignment for run in references):
        differences.append("assignment")
    if len(references) != 1 or tuple(mapped) != references[0].groups:
        differences.append("extent")
    return RegionMatch(region, references, tuple(differences))


def _reference_issues(region, reverse, labels):
    if not region.bounded:
        yield "open_reference_boundary"
    for group in region.groups:
        if group not in reverse:
            yield "unpaired_reference"
        elif reverse[group][1] != "identical":
            yield "substitution"
        elif labels[reverse[group][0]] == "NA":
            yield "unassigned_query"


def _compare_regions(query, reference, query_chain, reference_chain, positions):
    """Join the two reports only on the original axes certified by MolSysMT."""
    runs = tuple(r for r in query.regions if r.chain_index == query_chain.chain_index)
    issues = tuple(
        issue
        for issue in (
            _chain_issue(query_chain, "query"),
            _chain_issue(reference_chain, "reference"),
        )
        if issue
    )
    assignments = None
    if not issues:
        if (
            positions.query_indices != query_chain.groups
            or positions.selected_reference_indices != reference_chain.groups
        ):
            raise ValueError("position axes differ from the selected backbone paths")
        assignments = compare_assignments(query, positions, reference_report=reference)
        if positions.status != "evaluated":
            issues = (positions.stop_reason,)

    if issues:
        matches = tuple(RegionMatch(r, (), None, issues) for r in runs)
    else:
        pairs = {
            i: (j, status)
            for i, j, status in zip(
                positions.query_indices,
                positions.reference_indices,
                positions.pair_status,
                strict=True,
            )
        }
        reverse = {j: (i, status) for i, (j, status) in pairs.items() if j is not None}
        reference_runs = {}
        reference_issues = {}
        for run in reference.regions:
            if run.chain_index == reference_chain.chain_index:
                reference_runs.update(dict.fromkeys(run.groups, run))
                reference_issues[run.groups[0]] = tuple(
                    dict.fromkeys(_reference_issues(run, reverse, query.assignments))
                )
        matches = tuple(
            _match_region(run, pairs, reference_runs, reference_issues) for run in runs
        )
    return RegionComparison(
        query, reference, query_chain, reference_chain, assignments, matches, issues
    )


def compare_structural_regions(
    molecular_system,
    reference_molecular_system,
    *,
    chain_index=None,
    reference_chain_index=None,
    structure_index=0,
    reference_structure_index=0,
    molecule_type="protein",
    max_alignment_cells=None,
) -> RegionComparison:
    """Compare one complete linear chain per system using MolSysMT correspondence.

    Choose each chain explicitly unless unique. Frame and chain indices refer
    to their respective loaded systems. Inspect the returned regions by query
    group after comparison. Only identical sequence pairs contribute. A class
    or extent difference describes these two frames and has no implied cause.
    """
    from proteinmt._providers import molecular_tools
    from proteinmt.characterization._arguments import comparison_frames

    structure_index, reference_structure_index = comparison_frames(
        molecule_type, structure_index, reference_structure_index
    )
    msm = molecular_tools()

    if molecular_system is reference_molecular_system:
        query, reference = get_structural_regions(
            molecular_system,
            structure_indices=[structure_index, reference_structure_index],
            molecule_type=molecule_type,
        ).frames
    else:
        query = get_structural_regions(
            molecular_system,
            structure_index=structure_index,
            molecule_type=molecule_type,
        )
        reference = get_structural_regions(
            reference_molecular_system,
            structure_index=reference_structure_index,
            molecule_type=molecule_type,
        )
    left = _chain(query, chain_index)
    right = _chain(reference, reference_chain_index)
    positions = None
    if not (_chain_issue(left, "query") or _chain_issue(right, "reference")):
        options = (
            {}
            if max_alignment_cells is None
            else {"max_alignment_cells": max_alignment_cells}
        )
        mapping = msm.topology.get_invariant_sequence_pairs(
            molecular_system,
            reference_molecular_system,
            selection=left.groups,
            reference_selection=right.groups,
            **options,
        )
        positions = PositionEvidence.from_report(mapping)
    return _compare_regions(query, reference, left, right, positions)
