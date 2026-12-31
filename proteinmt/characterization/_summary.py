"""Explain what the selected residues support in each chain and structure."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from numbers import Integral

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt.characterization._environment_series import (
    EnvironmentSeries,
    _measurement_issues,
)
from proteinmt.characterization._region_series import RegionProfile, _structure_offset
from proteinmt.characterization._reports import (
    EnvironmentReport,
    Region,
    ResidueEnvironment,
)


@dataclass(frozen=True, slots=True)
class ResidueSummary:
    """One distinct selection in a frame. The denominator is amino-acid groups."""

    rows: tuple[ResidueEnvironment, ...]

    @property
    def groups(self) -> tuple[int, ...]:
        return tuple(r.group_index for r in self.rows)

    @property
    def assignments(self) -> dict[str, int]:
        """Original DSSP labels including any unavailable assignment."""
        return dict(Counter(r.assignment for r in self.rows))

    @property
    def supported(self) -> dict[str, int]:
        """Counts with a region supported by chain order."""
        return dict(
            Counter(r.region.assignment for r in self.rows if r.region is not None)
        )

    @property
    def coverage(self) -> float | None:
        return sum(self.supported.values()) / len(self.rows) if self.rows else None

    def fraction(self, assignment: str) -> float | None:
        """Share among residues with regional support, conditional on this selection."""
        if assignment not in ("H", "E", "C"):
            raise ValueError("expected H, E or C")
        counts = self.supported
        total = sum(counts.values())
        return counts.get(assignment, 0) / total if total else None

    @property
    def regions(self) -> tuple[Region, ...]:
        """One run per intersecting region, ordered by the first selected member."""
        return tuple(
            dict.fromkeys(row.region for row in self.rows if row.region is not None)
        )

    @property
    def clipped(self) -> tuple[Region, ...]:
        return tuple(r for r in self.regions if len(r.overlap) < len(r.groups))

    @property
    def unbounded(self) -> tuple[Region, ...]:
        return tuple(r for r in self.regions if not r.bounded)

    @property
    def region_issues(self) -> dict[int, str]:
        return {
            r.group_index: r.region_issue
            for r in self.rows
            if r.region_issue is not None
        }

    @property
    def heavy_atom_issues(self) -> dict[int, str]:
        return {
            r.group_index: r.heavy_atom_status
            for r in self.rows
            if r.heavy_atom_status != "assessed"
        }

    @property
    def sasa_issues(self) -> dict[int, str]:
        return {
            r.group_index: issue
            for r in self.rows
            if (issue := _measurement_issues(r)[0]) is not None
        }

    @property
    def contact_issues(self) -> dict[int, str]:
        return {
            r.group_index: issue
            for r in self.rows
            if (issue := _measurement_issues(r)[1]) is not None
        }

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            residues=len(self.rows),
            supported=self.supported,
            regions=len(self.regions),
            clipped=len(self.clipped),
            unbounded=len(self.unbounded),
            heavy_atom_issues=len(self.heavy_atom_issues),
        )


@dataclass(frozen=True, slots=True)
class StructureFrame:
    """Original request and distinct residue counts in one loaded structure."""

    report: EnvironmentReport
    residues: ResidueSummary
    excluded_groups: tuple[int, ...]

    @property
    def chain_indices(self) -> tuple[int | None, ...]:
        return tuple(dict.fromkeys(r.chain_index for r in self.residues.rows))

    def for_chain(self, chain_index: int | None) -> ResidueSummary:
        """Use the loaded chain index. None selects unassigned membership only."""
        if chain_index is not None and (
            isinstance(chain_index, bool) or not isinstance(chain_index, Integral)
        ):
            raise TypeError("expected an integer chain index or None")
        rows = tuple(r for r in self.residues.rows if r.chain_index == chain_index)
        if not rows:
            raise ValueError("chain outside the selected amino acids")
        return ResidueSummary(rows)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            structure_index=self.report.frame.structure_index,
            chemical_state_index=self.report.frame.chemical_state_index,
            requested=len(self.report.rows),
            residues=len(self.residues.rows),
            chains=len(self.chain_indices),
            excluded=len(self.excluded_groups),
        )


@dataclass(frozen=True, slots=True)
class StructureState:
    """Variation by loaded group within a single structure-associated chemical state."""

    chemical_state_index: int
    structure_indices: tuple[int, ...]
    groups: tuple[int, ...]
    selection_changes: tuple[int, ...]
    incomplete_support: tuple[int, ...]
    class_changes: tuple[int, ...]
    extent_changes: tuple[int, ...]
    repeated_support: tuple[int, ...]
    repeated_bounds: tuple[int, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            chemical_state_index=self.chemical_state_index,
            structures=len(self.structure_indices),
            groups=len(self.groups),
            repeated_support=len(self.repeated_support),
            class_changes=len(self.class_changes),
            extent_changes=len(self.extent_changes),
        )


@dataclass(frozen=True, slots=True)
class StructureSummary:
    """Frame-specific composition and within-state changes on an existing environment."""

    series: EnvironmentSeries
    frames: tuple[StructureFrame, ...]
    states: tuple[StructureState, ...]

    @property
    def structure_indices(self) -> tuple[int, ...]:
        return tuple(r.report.frame.structure_index for r in self.frames)

    def for_structure(self, structure_index: int) -> StructureFrame:
        return self.frames[_structure_offset(self.structure_indices, structure_index)]

    def for_state(self, chemical_state_index: int) -> StructureState:
        if isinstance(chemical_state_index, bool) or not isinstance(
            chemical_state_index, Integral
        ):
            raise TypeError("expected an integer chemical state index")
        for state in self.states:
            if state.chemical_state_index == chemical_state_index:
                return state
        raise ValueError("chemical state outside the series")

    def for_group(
        self, group_index: int, *, chemical_state_index: int | None = None
    ) -> RegionProfile:
        """Recover the existing per-frame evidence, including selection absences."""
        return self.series.regions.for_group(
            group_index, chemical_state_index=chemical_state_index
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            requested_frames=len(self.series.frames),
            distinct_frames=len(self.frames),
            chemical_states=len(self.states),
        )


def _frame(report):
    unique = {}
    for row in report.rows:
        unique.setdefault(row.group_index, row)
    rows = tuple(row for row in unique.values() if row.group_type == "amino acid")
    excluded = tuple(i for i, row in unique.items() if row.group_type != "amino acid")
    return StructureFrame(report, ResidueSummary(rows), excluded)


def _state(index, frames):
    selected = Counter()
    supported = Counter()
    classes = defaultdict(set)
    bounds = defaultdict(Counter)
    extents = defaultdict(set)
    for frame in frames:
        for row in frame.residues.rows:
            group, region = row.group_index, row.region
            selected[group] += 1
            if region is None:
                continue
            supported[group] += 1
            classes[group].add(region.assignment)
            if region.bounded:
                bounds[group][region.assignment] += 1
                extents[group, region.assignment].add(
                    (region.chain_index, region.molecule_index, region.groups)
                )
    return StructureState(
        index,
        tuple(f.report.frame.structure_index for f in frames),
        tuple(selected),
        tuple(g for g in selected if selected[g] < len(frames)),
        tuple(g for g in selected if supported[g] < selected[g]),
        tuple(g for g in selected if len(classes[g]) > 1),
        tuple(g for g in selected if any(len(extents[g, a]) > 1 for a in bounds[g])),
        tuple(g for g in selected if supported[g] >= 2),
        tuple(g for g in selected if any(n >= 2 for n in bounds[g].values())),
    )


def summarize_structure(
    environment: EnvironmentReport | EnvironmentSeries,
    *,
    return_recorda: bool = False,
) -> StructureSummary | tuple[StructureSummary, object]:
    """Describe a selected protein using the results of get_residue_environment.

    Count unique amino-acid groups per loaded frame. Compare supported
    classes and bounded extents only within a chemical state. A difference
    between two observed frames implies neither a transition nor a rate.
    """
    from proteinmt.characterization._arguments import summary_request

    with _operation(
        "characterization.summarize_structure",
        "structure_summary",
        return_recorda,
        inputs=lambda: {},
        parameters={"count_by": "distinct_amino_acid_group"},
        omit=("environment",),
    ) as run:
        series = summary_request(environment)
        frames = {}
        by_state = defaultdict(list)
        for report in series.frames:
            i = report.frame.structure_index
            state = report.frame.chemical_state_index
            if i in frames:
                if frames[i].report.frame.chemical_state_index != state:
                    raise ValueError(
                        "inconsistent chemical state for a repeated structure"
                    )
                continue
            frames[i] = _frame(report)
            by_state[state].append(frames[i])
        states = tuple(_state(i, group) for i, group in by_state.items())
        result = StructureSummary(series, tuple(frames.values()), states)
        if run is not None and run.captures_outputs:
            run.output(
                "summary",
                {
                    "requests": len(series.frames),
                    "frames": len(frames),
                    "structure_indices": result.structure_indices
                    if len(frames) <= 128
                    else None,
                    "state_count": len(states),
                    "chemical_state_indices": list(by_state)
                    if len(states) <= 128
                    else None,
                    "selected_residues": sum(
                        len(f.residues.rows) for f in result.frames
                    ),
                    "unsupported": sum(
                        len(f.residues.region_issues) for f in result.frames
                    ),
                    "excluded": sum(len(f.excluded_groups) for f in result.frames),
                    "class_changes": sum(len(s.class_changes) for s in states),
                    "extent_changes": sum(len(s.extent_changes) for s in states),
                },
                structured=True,
            )
    return result if run is None else run.result(result)
