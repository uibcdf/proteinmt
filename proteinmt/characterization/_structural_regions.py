"""Interpret simplified MolSysMT assignments on supported paths per frame."""

from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from itertools import groupby
from numbers import Integral

from proteinmt._display import _summary
from proteinmt.characterization._position_evidence import PositionEvidence
from proteinmt.characterization._region_series import RegionSeries
from proteinmt.characterization._reports import (
    BackboneEvidence,
    Boundary,
    ProteinPath,
    Region,
    RegionReport,
    RequestedPosition,
    UnassessedChain,
)


@dataclass(frozen=True, slots=True)
class AssignmentComparison:
    positions: PositionEvidence
    matching: tuple[tuple[int, int], ...]
    differing: tuple[tuple[int, int], ...]
    unassigned: tuple[tuple[int, int], ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            status=self.positions.status,
            matching=len(self.matching),
            differing=len(self.differing),
            unassigned=len(self.unassigned),
            agreement=self.agreement,
        )

    @property
    def agreement(self) -> float | None:
        eligible = len(self.matching) + len(self.differing)
        return len(self.matching) / eligible if eligible else None

    @property
    def unpaired_query(self) -> tuple[int, ...] | None:
        if self.positions.status != "evaluated":
            return None
        return tuple(
            i
            for i, j in zip(
                self.positions.query_indices,
                self.positions.reference_indices,
                strict=True,
            )
            if j is None
        )

    @property
    def unpaired_reference(self) -> tuple[int, ...] | None:
        """Reference groups without a certified partner after evaluation."""
        if self.positions.status != "evaluated":
            return None
        paired = set(self.positions.reference_indices)
        return tuple(
            g for g in self.positions.selected_reference_indices if g not in paired
        )


def compare_assignments(
    report: RegionReport,
    positions: PositionEvidence,
    *,
    reference_report: RegionReport | None = None,
) -> AssignmentComparison:
    """Compare mapped labels on separate axes, defaulting to the same frame."""
    if reference_report is None:
        reference_report = report
    if report.scheme != reference_report.scheme:
        raise ValueError("different assignment schemes")
    labels = report.assignments
    reference_labels = reference_report.assignments
    if max(positions.query_indices) >= len(labels) or max(
        positions.selected_reference_indices
    ) >= len(reference_labels):
        raise ValueError("position outside the assignment axis")
    matching, differing, unassigned = [], [], []
    for i, j, status in zip(
        positions.query_indices,
        positions.reference_indices,
        positions.pair_status,
        strict=True,
    ):
        if status != "identical":
            continue
        if "NA" in (labels[i], reference_labels[j]):
            unassigned.append((i, j))
        elif labels[i] == reference_labels[j]:
            matching.append((i, j))
        else:
            differing.append((i, j))
    return AssignmentComparison(
        positions, tuple(matching), tuple(differing), tuple(unassigned)
    )


def _terminal(row, side, group):
    capped = row[f"{side}_capped"]
    if capped is None or row[f"{side}_terminal_group_index"] != group:
        raise ValueError("inconsistent MolSysMT endpoint and group order")
    kind = "capped" if capped else "free"
    return Boundary(f"{kind}_{side}_terminus", group)


def _backbone(report, context):
    """Keep unassessed membership separate from certified path order."""
    paths, unassessed = [], []
    for row in report["chains"]:
        groups = tuple(map(int, row["group_indices"]))
        chain = row["chain_index"]
        chains = context["chain_index"]
        if not groups or any(
            not 0 <= g < len(chains) or chains[g] != chain for g in groups
        ):
            raise ValueError("inconsistent MolSysMT chain and group axes")
        if row["status"] == "unassessed":
            unassessed.append(UnassessedChain(chain, frozenset(groups), row["reason"]))
            continue
        if row["status"] != "assessed" or row["cyclic"] is None:
            raise ValueError("unexpected MolSysMT chain status")
        if row["cyclic"]:
            left = right = Boundary("closed_cycle")
        else:
            left = _terminal(row, "n", groups[0])
            right = _terminal(row, "c", groups[-1])
        paths.append(
            ProteinPath(
                groups,
                left,
                right,
                cyclic=row["cyclic"],
                chain_index=chain,
                molecule_indices=tuple(
                    dict.fromkeys(context["molecule_index"][g] for g in groups)
                ),
            )
        )
    return BackboneEvidence(
        tuple(paths),
        tuple(unassessed),
        report["method"],
        report["chemical_state_index"],
        report["evidence"]["connectivity_completeness"],
        report["evidence"]["untyped_stored_bonds"],
        report["software"]["molsysmt"],
    )


def _checked_path(path, context, seen, molecule_type):
    """Check the supplied axis without inferring any links."""
    if not isinstance(path, Sequence) or isinstance(path, (str, bytes)):
        raise TypeError("expected an ordered sequence of group indices")
    if not path:
        raise ValueError("empty path")
    size = len(context["molecule_type"])
    for g in path:
        if isinstance(g, bool) or not isinstance(g, Integral) or not 0 <= g < size:
            raise ValueError("invalid path group index")
        if g in seen:
            raise ValueError("a group may occur only once across paths")
        if context["molecule_type"][g] != molecule_type:
            raise ValueError(f"supply paths of {molecule_type} groups only")
        if context["molecule_index"][g] is None or context["chain_index"][g] is None:
            raise ValueError("a supported path requires molecule and chain indices")
        seen.add(g)
    return tuple(path)


def _boundary(key, neighbor, labels, context):
    molecule, chain, assignment = key
    if molecule != context["molecule_index"][neighbor]:
        reason = "copy_change"
    elif chain != context["chain_index"][neighbor]:
        reason = "chain_change"
    elif labels[neighbor] == "NA":
        reason = "unassigned"
    elif labels[neighbor] == assignment:
        return Boundary("closed_cycle")
    else:
        reason = "class_change"
    return Boundary(reason, neighbor, labels[neighbor])


def _regions(axis, labels, context, wanted):
    """Group on the complete path, including unassigned runs as separators."""

    def key(g):
        return context["molecule_index"][g], context["chain_index"][g], labels[g]

    path = axis.groups
    if axis.cyclic:
        # Place the display origin at a class change so a run across it stays whole.
        cut = next((i for i, g in enumerate(path) if key(g) != key(path[i - 1])), 0)
        path = path[cut:] + path[:cut]

    stop = 0
    for identity, run in groupby(path, key):
        groups = tuple(run)
        start, stop = stop, stop + len(groups)
        if identity[2] == "NA":
            continue
        overlap = tuple(g for g in groups if g in wanted)
        if not overlap:
            continue
        left, right = axis.left, axis.right
        if start or axis.cyclic:
            left = _boundary(identity, path[start - 1], labels, context)
        if stop < len(path) or axis.cyclic:
            right = _boundary(identity, path[stop % len(path)], labels, context)
        yield Region(*identity, groups, overlap, left, right)


def _reported_boundary(item, terminus):
    """Keep MolSysMT's flank or its separately identified terminal residue."""
    kind = item["kind"]
    if kind in ("terminus", "capped_terminus"):
        if (kind == "capped_terminus") != terminus.reason.startswith("capped_"):
            raise ValueError("inconsistent MolSysMT segment and terminal cap")
        return terminus
    reason = {"class_change": "class_change", "missing_assignment": "unassigned"}[kind]
    return Boundary(reason, item["group_index"], item["assignment"])


def _reported_regions(segments, axes, wanted, labels):
    """Restrict complete owner segments to the requested protein copies."""
    chains = {axis.chain_index: axis for axis in axes}
    positions = {g: i for axis in axes for i, g in enumerate(axis.groups)}
    for segment in segments:
        path = chains.get(segment["chain_index"])
        if path is None:
            continue
        groups = tuple(segment["group_indices"])
        overlap = tuple(g for g in groups if g in wanted)
        if not overlap:
            continue
        if (segment["molecule_index"],) != path.molecule_indices:
            raise ValueError("inconsistent MolSysMT segment and molecule axes")
        start = positions.get(groups[0])
        if (
            start is None
            or path.groups[start : start + len(groups)] != groups
            or any(labels[g] != segment["assignment"] for g in groups)
        ):
            raise ValueError("inconsistent MolSysMT segment and assignment axes")
        region = Region(
            segment["molecule_index"],
            segment["chain_index"],
            segment["assignment"],
            groups,
            overlap,
            _reported_boundary(segment["n_boundary"], path.left),
            _reported_boundary(segment["c_boundary"], path.right),
        )
        if region.bounded != segment["complete"]:
            raise ValueError("inconsistent MolSysMT segment boundary evidence")
        yield region


def _interpret(
    *,
    structure_index,
    chemical_state_index,
    assignments,
    context,
    paths,
    requested,
    molecule_type="protein",
    backbone=None,
    structure_id=None,
    segments=None,
):
    """Return each selected region once and every requested position in order."""
    labels = tuple(assignments)
    if any(len(axis) != len(labels) for axis in context.values()):
        raise ValueError("expected one assignment per original group")
    if set(labels) - {"H", "E", "C", "NA"}:
        raise ValueError("expected simplified DSSP assignments")

    requested = tuple(requested)
    wanted = set(requested)
    seen = set()
    positions = {}
    if backbone is None:
        axes = tuple(
            ProteinPath(_checked_path(path, context, seen, molecule_type))
            for path in paths
        )
    else:
        axes = backbone.paths
        for chain in backbone.unassessed:
            for g in wanted.intersection(chain.members):
                positions[g] = RequestedPosition(g, None, "unassessed_chain")
        for axis in axes:
            _checked_path(axis.groups, context, seen, molecule_type)

    if segments is None:
        regions = tuple(
            region
            for axis in axes
            for region in _regions(axis, labels, context, wanted)
        )
    else:
        linear = []
        for axis in axes:
            if not axis.cyclic and len(axis.molecule_indices) == 1:
                linear.append(axis)
                continue
            # A cycle has no supported segment in the owner report. A path
            # shared by several copies cannot define a single-copy profile.
            issue = "cyclic_path" if axis.cyclic else "multiple_molecules"
            for g in wanted.intersection(axis.groups):
                positions[g] = RequestedPosition(g, None, issue)
        regions = tuple(_reported_regions(segments, linear, wanted, labels))
    for index, region in enumerate(regions):
        for g in region.overlap:
            positions[g] = RequestedPosition(g, index, None)
    for g in wanted.difference(positions):
        if segments is not None and g in seen and labels[g] != "NA":
            raise ValueError("missing MolSysMT segment on an assigned path")
        issue = "unassigned" if g in seen else "outside_paths"
        positions[g] = RequestedPosition(g, None, issue)

    return RegionReport(
        structure_index,
        labels,
        regions,
        tuple(positions[g] for g in requested),
        chemical_state_index,
        molecule_type,
        backbone=backbone,
        structure_id=structure_id,
        segment_source="MolSysMT" if segments is not None else "ProteinMT",
    )


def _frame_axis(molecular_system, structure_indices):
    """Keep each loaded index, optional label and chemical state together."""
    from proteinmt._providers import molecular_tools

    msm = molecular_tools()

    axis = msm.get(
        molecular_system,
        structure_indices=structure_indices,
        structure_index=True,
        structure_id=True,
        structure_chemical_state_index=True,
        output_type="dictionary",
    )
    order = tuple(map(int, axis["structure_index"]))
    ids = axis["structure_id"]
    if ids is None:
        ids = (None,) * len(order)
    by_state = defaultdict(dict)
    for frame, label, state in zip(
        order, ids, axis["structure_chemical_state_index"], strict=True
    ):
        if not isinstance(state, Integral) or isinstance(state, bool) or state < 0:
            raise ValueError(f"structure {frame} has no resolved chemical state")
        by_state[int(state)][frame] = label
    return order, by_state


def _observations(molecular_system, frames, backbone):
    """Read each full assignment axis once, including unselected positions."""
    import molsysmt as msm

    provider = getattr(msm.structure, "get_secondary_structure_segments", None)
    if provider is not None and backbone is not None:
        for frame in frames:
            report = provider(
                molecular_system,
                selection="all",
                structure_indices=[frame],
                chemical_state="structure",
            )
            if (
                report["structure_index"] != frame
                or report["chemical_state_index"] != backbone.chemical_state_index
            ):
                raise ValueError("inconsistent MolSysMT segment frame or state")
            rows = report["selection"]
            if any(row["group_index"] != g for g, row in enumerate(rows)):
                raise ValueError("inconsistent MolSysMT segment group axis")
            for i, segment in enumerate(report["segments"]):
                if segment["segment_index"] != i or any(
                    rows[g]["status"] != "assigned" or rows[g]["segment_index"] != i
                    for g in segment["group_indices"]
                ):
                    raise ValueError("inconsistent MolSysMT segment references")
            yield frame, tuple(row["assignment"] for row in rows), report["segments"]
        return

    # Retain the original control for supplied paths and earlier owner revisions.
    labels = msm.structure.get_secondary_structure(
        molecular_system, structure_indices=frames, simplified=True
    )
    for frame, assignments in zip(frames, labels, strict=True):
        yield frame, assignments.tolist(), None


def _state_reports(
    molecular_system, frame_ids, state, *, molecule_type, selection, syntax, paths
):
    """Reuse state-specific order while resolving the view for each structure."""
    import molsysmt as msm

    frames = list(frame_ids)
    scope = {"structure_indices": frames, "chemical_state": "structure"}
    context = msm.get(
        molecular_system,
        element="group",
        molecule_index=True,
        molecule_type=True,
        chain_index=True,
        get_missing_bonds=False,
        output_type="dictionary",
        **scope,
    )
    backbone = None
    if paths is None:
        evidence = msm.chemical_states.get_peptide_termini(
            molecular_system,
            selection=f"molecule_type=='{molecule_type}'",
            on_ambiguous="report",
            **scope,
        )
        backbone = _backbone(evidence, context)
        if backbone.chemical_state_index != state:
            raise ValueError("inconsistent MolSysMT chemical-state association")
    for frame, assignments, segments in _observations(
        molecular_system, frames, backbone
    ):
        requested = msm.select(
            molecular_system,
            element="group",
            selection=selection,
            syntax=syntax,
            structure_indices=[frame],
            chemical_state="structure",
        )
        yield _interpret(
            structure_index=frame,
            structure_id=frame_ids[frame],
            chemical_state_index=state,
            assignments=assignments,
            segments=segments,
            context=context,
            paths=paths,
            requested=requested,
            molecule_type=molecule_type,
            backbone=backbone,
        )


def get_structural_regions(
    molecular_system,
    *,
    selection="all",
    structure_index=None,
    structure_indices=None,
    syntax="MolSysMT",
    molecule_type="protein",
    paths=None,
) -> RegionReport | RegionSeries:
    """Review a loaded system at one structure or across a requested series.

    With no frame arguments, return frame 0. An integer structure_index
    selects one RegionReport. Supplying structure_indices (including "all")
    returns a RegionSeries in requested order, including repeated frames.
    Stored structure IDs are optional labels and may repeat at different indices.
    Resolve output selections on each frame after full-context assignment.

    Use MolSysMT's segment report when available for linear, single-copy
    stored paths. The segment_source field identifies the route taken.
    MolSysMT supplies paths from each chemical state's stored connectivity.
    Use molecule_type="peptide" explicitly for a small protein classified
    that way by MolSysMT. This leaves the source classification unchanged.
    Optional paths apply to every frame. In that mode the caller establishes
    each link and every supplied end remains open.
    """
    from ._arguments import frame_request

    structure_index, structure_indices = frame_request(
        molecule_type, structure_index, structure_indices
    )
    single = structure_indices is None
    if single:
        structure_indices = [structure_index]

    order, by_state = _frame_axis(molecular_system, structure_indices)
    if paths is not None:
        paths = tuple(paths)
    reports = {}
    for state, frame_ids in by_state.items():
        for report in _state_reports(
            molecular_system,
            frame_ids,
            state,
            molecule_type=molecule_type,
            selection=selection,
            syntax=syntax,
            paths=paths,
        ):
            reports[report.structure_index] = report
    if single:
        return reports[order[0]]
    return RegionSeries(tuple(reports[i] for i in order))
