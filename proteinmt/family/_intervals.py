"""Protein interval coverage from MolSysMT correspondence reports."""

from dataclasses import dataclass
from numbers import Integral
from typing import Literal

from proteinmt._sequence import RESOLVED_SYMBOLS
from proteinmt.family._family_environment import (
    _check_chain_axis,
    _check_projection_sequence,
)


@dataclass(frozen=True, slots=True)
class DomainWitness:
    """One MolSysMT map in source interval order. A gap has no subject position."""

    alignment_index: int
    subject_positions: tuple[int | None, ...]
    pair_status: tuple[Literal["identical", "substitution", "gap"], ...]


def _check_interval(source, start, stop):
    for bound in (start, stop):
        if isinstance(bound, bool) or not isinstance(bound, Integral):
            raise TypeError("expected integer interval boundaries")
    if not 0 <= start < stop <= len(source.sequence):
        raise ValueError("expected a nonempty interval within the source sequence")


def _check_form_ids(forms):
    seen = {}
    for form in forms:
        if seen.setdefault(form.form_id, form) != form:
            raise ValueError(f"inconsistent protein form {form.form_id!r}")


def _check_projection(subject, environment):
    _check_projection_sequence(subject.sequence, environment)
    if (
        environment.family is not None
        and environment.family.reference != subject.form_id
    ):
        raise ValueError("projection names a different reference occurrence")


def _chain_placement(subject, environment, chain_index):
    _check_projection(subject, environment)
    if isinstance(chain_index, bool) or not isinstance(chain_index, Integral):
        raise TypeError("expected an integer chain index")
    placements = [
        p for p in environment.placements if p.chain.chain_index == chain_index
    ]
    if len(placements) != 1:
        raise ValueError("expected one placement for this chain in the projection")
    (placement,) = placements
    _check_chain_axis(placement, subject.sequence)
    return placement


class _ChainCoverage:
    """Use the entire chain map for the assessment's resolved subject positions."""

    __slots__ = ()

    @property
    def subject_count(self) -> int | None:
        """Number of resolved identities supported on the subject sequence."""
        positions = self.assessment.covered_positions
        return None if positions is None else len(positions)

    def _positions_with_status(self, status):
        # FamilyEnvironment validates that the complete query axis is 0..n-1.
        positions = self.assessment.covered_positions
        mapping = self.placement.positions
        if (
            positions is None
            or self.placement.issue
            or mapping is None
            or mapping.status != "evaluated"
        ):
            return None
        return tuple(i for i in positions if mapping.pair_status[i] == status)

    @property
    def gap_positions(self) -> tuple[int, ...] | None:
        """Supported subject positions mapped to a gap in every optimal alignment."""
        return self._positions_with_status("gap")

    @property
    def represented_groups(self) -> tuple[int, ...] | None:
        """Original group indices for identical pairs, in subject order."""
        positions = self._positions_with_status("identical")
        if positions is None:
            return None
        groups = self.placement.positions.reference_indices
        return tuple(groups[i] for i in positions)

    @property
    def represented_count(self) -> int | None:
        """Count represented identities independently of the displayed selection."""
        groups = self.represented_groups
        return None if groups is None else len(groups)


def _interval_fields(
    msm, subject, source, start, stop, *, max_alignments, max_alignment_cells
):
    """Shared evidence fields for a supplied domain or a functional hypothesis."""
    limits = {}
    if max_alignments is not None:
        limits["max_alignments"] = max_alignments
    if max_alignment_cells is not None:
        limits["max_alignment_cells"] = max_alignment_cells
    indices = tuple(range(start, stop))
    report = msm.topology.assess_sequence_alignment_region(
        "amino_acids_1:" + source.sequence,
        indices,
        "amino_acids_1:" + subject.sequence,
        **limits,
    )
    if report["schema"] != "molsysmt.sequence_alignment_region@1":
        raise ValueError("unexpected MolSysMT regional alignment report")
    if tuple(report["query_indices"]) != indices:
        raise ValueError("source interval changed during interval mapping")
    witnesses = tuple(
        DomainWitness(
            w["alignment_index"], tuple(w["reference_indices"]), tuple(w["pair_status"])
        )
        for w in report["witnesses"]
    )
    covered = None
    if report["status"] == "agreed":
        # Only the agreed map can contribute. Even the first witness of a
        # budget-limited search can look like an exact match.
        covered = tuple(
            target
            for target, status in zip(
                report["reference_indices"], report["pair_status"], strict=True
            )
            if status == "identical" and subject.sequence[target] in RESOLVED_SYMBOLS
        )
    return dict(
        status=report["status"],
        stop_reason=report["stop_reason"],
        examined_alignments=report["examined_alignments"],
        optimal_alignment_count=report["optimal_alignment_count"],
        max_alignments=report["max_alignments"],
        max_alignment_cells=report["max_alignment_cells"],
        witnesses=witnesses,
        covered_positions=covered,
    )
