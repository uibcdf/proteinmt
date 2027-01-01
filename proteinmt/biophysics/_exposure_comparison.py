"""Compare exposure on the shared residue support of two selected scopes."""

from dataclasses import dataclass
from math import fsum

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt.biophysics._exposure import (
    ExposureReading,
    ExposureReview,
    ExposureScope,
)


@dataclass(frozen=True, slots=True)
class ExposureChange:
    """Query minus reference, retaining both original readings and exclusions."""

    query: ExposureReading
    reference: ExposureReading
    delta_area: object | None
    delta_relative: float | None

    @property
    def relative_issues(self) -> tuple[str, ...]:
        """Explain why a paired exposure ratio is unavailable."""
        issues = tuple(
            f"{side}_{row.relative_issue}"
            for side, row in (("query", self.query), ("reference", self.reference))
            if row.relative_issue is not None
        )
        if self.query.residue.group_name != self.reference.residue.group_name:
            return (*issues, "different_group_name")
        return issues


@dataclass(frozen=True, slots=True)
class ExposureComparison:
    """Selected groups paired by loaded index or identical reference position."""

    review: ExposureReview
    query: ExposureScope
    reference: ExposureScope
    cross_copy: bool
    rows: tuple[ExposureChange, ...]
    unpaired_query: tuple[ExposureReading, ...]
    unpaired_reference: tuple[ExposureReading, ...]

    def for_group(self, group_index: int) -> ExposureChange | None:
        """Return None for an unpaired selected query group."""
        self.query.for_group(group_index)
        return next(
            (row for row in self.rows if row.query.group_index == group_index), None
        )

    @property
    def area_groups(self) -> tuple[int, ...]:
        return tuple(r.query.group_index for r in self.rows if r.delta_area is not None)

    @property
    def relative_groups(self) -> tuple[int, ...]:
        return tuple(
            r.query.group_index for r in self.rows if r.delta_relative is not None
        )

    @property
    def total_delta_area(self) -> object | None:
        """Signed total on area_groups alone. No pairs gives no total."""
        from proteinmt._providers import quantities

        if not self.area_groups:
            return None
        puw = quantities()
        total = fsum(
            puw.get_value(r.delta_area, to_unit="nm**2")
            for r in self.rows
            if r.delta_area is not None
        )
        return puw.quantity(total, "nm**2")

    @property
    def mean_delta_relative(self) -> float | None:
        """Mean of signed differences over relative_groups."""
        values = [r.delta_relative for r in self.rows if r.delta_relative is not None]
        return fsum(values) / len(values) if values else None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            pairs=len(self.rows),
            area=len(self.area_groups),
            relative=len(self.relative_groups),
            unpaired_query=len(self.unpaired_query),
            unpaired_reference=len(self.unpaired_reference),
        )


def _compare(review, query, reference, cross_copy):
    def key(row):
        return row.reference_position if cross_copy else row.group_index

    available = {key(r): r for r in reference.rows if key(r) is not None}
    rows, unpaired = [], []
    for row in query.rows:
        other = available.pop(key(row), None)
        if other is None:
            unpaired.append(row)
            continue
        delta = relative = None
        if row.area is not None and other.area is not None:
            delta = row.area - other.area
        # A pair at the same reference position can have different modified
        # residue names. Only compare ratios on the same reference scale.
        if (
            row.relative is not None
            and other.relative is not None
            and row.residue.group_name == other.residue.group_name
        ):
            relative = row.relative - other.relative
        rows.append(ExposureChange(row, other, delta, relative))
    unmatched = tuple(
        r for r in reference.rows if key(r) is None or key(r) in available
    )
    return ExposureComparison(
        review, query, reference, cross_copy, tuple(rows), tuple(unpaired), unmatched
    )


def compare_exposure(
    review: ExposureReview,
    *,
    structure_index: int,
    reference_structure_index: int,
    chain_index: int | None = None,
    reference_chain_index: int | None = None,
    return_recorda: bool = False,
) -> ExposureComparison | tuple[ExposureComparison, object]:
    """Compare two frames or two copies within one exposure review.

    Use both chain indices to restrict the pair. Different chains require
    an existing projection and identical matches to the same reference.
    Report individual differences and denominators on shared support.
    """
    from proteinmt.biophysics._exposure_arguments import exposure_pair

    with _operation(
        "biophysics.compare_exposure",
        "exposure_comparison",
        return_recorda,
        inputs=lambda: {
            "source": review.source if isinstance(review, ExposureReview) else None,
            "system_id": review.coordinates.system_id
            if isinstance(review, ExposureReview) and review.coordinates
            else None,
        },
        parameters={
            "structure_index": structure_index,
            "reference_structure_index": reference_structure_index,
            "chain_index": chain_index,
            "reference_chain_index": reference_chain_index,
            "order": "query_minus_reference",
            "area_unit": "nm**2",
        },
        omit=("review",),
    ) as run:
        pair = exposure_pair(
            review,
            structure_index,
            reference_structure_index,
            chain_index,
            reference_chain_index,
        )
        result = _compare(review, *pair)
        if run is not None and run.captures_outputs:
            run.output(
                "comparison",
                {
                    "axis": "reference_position"
                    if result.cross_copy
                    else "group_index",
                    "observed_only": review.observed_only,
                    "pairs": len(result.rows),
                    "unpaired_query": len(result.unpaired_query),
                    "unpaired_reference": len(result.unpaired_reference),
                    "areas": len(result.area_groups),
                    "relative": len(result.relative_groups),
                    "area_groups": result.area_groups
                    if len(result.area_groups) <= 128
                    else None,
                    "relative_groups": result.relative_groups
                    if len(result.relative_groups) <= 128
                    else None,
                },
                structured=True,
            )
    return result if run is None else run.result(result)
