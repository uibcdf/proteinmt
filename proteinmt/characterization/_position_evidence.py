"""Original residue axes and correspondence supplied by MolSysMT."""

from dataclasses import dataclass
from typing import Literal


@dataclass(frozen=True, slots=True)
class PositionEvidence:
    """Original MolSysMT axes and outcomes, in query order."""

    schema: Literal["molsysmt.invariant_sequence_pairs@1"]
    method: str
    status: Literal["evaluated", "unsupported", "unevaluated"]
    stop_reason: str
    query_indices: tuple[int, ...]
    selected_reference_indices: tuple[int, ...]
    reference_indices: tuple[int | None, ...]
    pair_status: tuple[
        Literal["identical", "substitution", "gap", "ambiguous", "unresolved"], ...
    ]

    def __post_init__(self):
        for axis in (self.query_indices, self.selected_reference_indices):
            if not axis or len(set(axis)) != len(axis) or min(axis) < 0:
                raise ValueError("invalid position axis")
        width = len(self.query_indices)
        if len(self.reference_indices) != width or len(self.pair_status) != width:
            raise ValueError("inconsistent position lengths")
        selected = set(self.selected_reference_indices)
        evaluated = self.status == "evaluated"
        for index, status in zip(self.reference_indices, self.pair_status, strict=True):
            if evaluated != (status != "unresolved"):
                raise ValueError("inconsistent position status")
            if status in ("identical", "substitution"):
                if index not in selected:
                    raise ValueError(
                        "repeated position or outside the selected reference"
                    )
                selected.remove(index)
            elif index is not None:
                raise ValueError("unexpected position for an uncertain pair")

    @property
    def exact_positions(self):
        if (
            self.status == "evaluated"
            and self.pair_status
            and all(s == "identical" for s in self.pair_status)
        ):
            return self.reference_indices
        return None

    @classmethod
    def from_report(cls, report):
        """Retain each query outcome and both original group axes."""
        if report["schema"] != "molsysmt.invariant_sequence_pairs@1":
            raise ValueError("unexpected MolSysMT position report")
        return cls(
            report["schema"],
            report["method"],
            report["status"],
            report["stop_reason"],
            tuple(report["query_indices"]),
            tuple(report["selected_reference_indices"]),
            tuple(report["reference_indices"]),
            tuple(report["pair_status"]),
        )
