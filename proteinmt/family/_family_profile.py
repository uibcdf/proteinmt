"""Descriptive column statistics for an already aligned protein family (F1)."""

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from numbers import Integral, Real
from types import MappingProxyType
from typing import Literal

from proteinmt._display import _summary
from proteinmt._sequence import _ALPHABET, _UNRESOLVED, RESOLVED_SYMBOLS

CountingUnit = Literal["occurrence", "sample"]


def _check_support_limits(min_observed, min_coverage):
    if (
        isinstance(min_observed, bool)
        or not isinstance(min_observed, Integral)
        or min_observed < 1
    ):
        raise ValueError("min_observed must be a positive integer")
    if (
        isinstance(min_coverage, bool)
        or not isinstance(min_coverage, Real)
        or not 0 <= min_coverage <= 1
    ):
        raise ValueError("min_coverage must be a fraction from zero to one")


@dataclass(frozen=True, slots=True)
class AlignedRow:
    """One occurrence in a supplied alignment. Identifiers are opaque."""

    occurrence_id: str
    aligned: str
    sample_id: str | None = None

    def __post_init__(self):
        if not isinstance(self.occurrence_id, str) or not self.occurrence_id.strip():
            raise ValueError("occurrence_id must be nonblank text")
        if self.sample_id is not None and not isinstance(self.sample_id, str):
            raise TypeError("sample_id must be text or None")
        if not isinstance(self.aligned, str) or not self.aligned:
            raise ValueError(f"{self.occurrence_id!r} needs a nonempty aligned string")
        for column, symbol in enumerate(self.aligned):
            if symbol not in _ALPHABET:
                raise ValueError(
                    f"{self.occurrence_id!r}, column {column}: expected A-Z or '-'"
                )


@dataclass(frozen=True, slots=True)
class Column:
    """Counts in the selected unit, with zero-based alignment and reference axes."""

    index: int
    reference_position: int | None
    counts: Mapping[str, int]
    gap_count: int
    unresolved_count: int
    observed: int
    requested: int
    most_frequent: tuple[str, ...]
    most_frequent_fraction: float | None

    @property
    def coverage(self) -> float:
        return self.observed / self.requested

    def _reference_frequency(self, symbol: str) -> float | None:
        if not self.observed or symbol not in RESOLVED_SYMBOLS:
            return None
        return self.counts[symbol] / self.observed


@dataclass(frozen=True, slots=True)
class SampleIssue:
    """Why the requested sample count cannot be established."""

    reason: Literal["missing_sample_id", "conflicting_rows"]
    sample_id: str | None
    occurrence_ids: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class ConservationProfile:
    """Keep the supplied rows and the ungrouped counts even if grouping fails."""

    reference: str
    count_by: CountingUnit
    rows: tuple[AlignedRow, ...]
    reference_columns: tuple[int, ...]
    occurrence_columns: tuple[Column, ...]
    columns: tuple[Column, ...] | None
    issues: tuple[SampleIssue, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.reference,
            count_by=self.count_by,
            occurrences=len(self.rows),
            columns=None if self.columns is None else len(self.columns),
            reference_positions=len(self.reference_columns),
            issues=len(self.issues),
        )

    @property
    def reference_row(self) -> AlignedRow:
        return next(row for row in self.rows if row.occurrence_id == self.reference)

    @property
    def reference_sequence(self) -> str:
        """The complete ungapped reference, including unresolved positions."""
        row = self.reference_row
        return "".join(row.aligned[i] for i in self.reference_columns)

    def source_positions(self, column_index: int) -> dict[str, int | None]:
        """Return the original zero-based position within each supplied row.

        Keys are occurrence IDs, even when the profile counts samples.
        A gap has no position. An unresolved letter still occupies one.
        """
        if isinstance(column_index, bool) or not isinstance(column_index, Integral):
            raise TypeError("expected an integer alignment column")
        if not 0 <= column_index < len(self.occurrence_columns):
            raise ValueError("column outside the alignment")
        column = int(column_index)
        return {
            row.occurrence_id: (
                None
                if row.aligned[column] == "-"
                else column - row.aligned.count("-", 0, column)
            )
            for row in self.rows
        }

    def ranked_columns(
        self,
        *,
        min_observed: int,
        min_coverage: float,
        by: Literal[
            "reference_frequency", "most_frequent_fraction"
        ] = "reference_frequency",
    ) -> tuple[Column, ...] | None:
        """Rank resolved reference positions within the supplied panel.

        Require explicit count and coverage floors. Sort by the requested
        fraction, then observed count, retaining column order for ties.
        Missing sample counts remain unavailable, even with occurrence counts.
        """
        if by not in ("reference_frequency", "most_frequent_fraction"):
            raise ValueError("choose reference_frequency or most_frequent_fraction")
        _check_support_limits(min_observed, min_coverage)
        if self.columns is None:
            return None
        frequencies = self.reference_frequencies
        eligible = [
            c
            for c in self.columns
            if frequencies[c.index] is not None
            and c.observed >= min_observed
            and c.coverage >= min_coverage
        ]

        def key(column):
            value = (
                frequencies[column.index]
                if by == "reference_frequency"
                else column.most_frequent_fraction
            )
            return -value, -column.observed

        return tuple(sorted(eligible, key=key))

    def _frequencies(self, columns):
        return tuple(
            col._reference_frequency(symbol)
            for col, symbol in zip(columns, self.reference_row.aligned, strict=True)
        )

    @property
    def reference_frequencies(self) -> tuple[float | None, ...] | None:
        """Fraction matching the reference on the original column axis."""
        return None if self.columns is None else self._frequencies(self.columns)

    @property
    def occurrence_reference_frequencies(self) -> tuple[float | None, ...]:
        """Keep the occurrence view available if sample grouping fails."""
        return self._frequencies(self.occurrence_columns)


def _column(index, reference_position, symbols):
    counts = Counter(symbols)
    requested = counts.total()
    gaps = counts.pop("-", 0)
    unresolved = sum(counts.pop(symbol, 0) for symbol in _UNRESOLVED)
    observed = requested - gaps - unresolved
    peak = max(counts.values(), default=0)
    ordered = dict(sorted(counts.items()))
    return Column(
        index=index,
        reference_position=reference_position,
        counts=MappingProxyType(ordered),
        gap_count=gaps,
        unresolved_count=unresolved,
        observed=observed,
        requested=requested,
        most_frequent=tuple(symbol for symbol, n in ordered.items() if n == peak),
        most_frequent_fraction=peak / observed if observed else None,
    )


def _columns(rows, reference_positions):
    aligned = (row.aligned for row in rows)
    return tuple(
        _column(i, reference_positions.get(i), symbols)
        for i, symbols in enumerate(zip(*aligned, strict=True))
    )


def _group_samples(rows):
    groups = defaultdict(list)
    issues = []
    for row in rows:
        if row.sample_id is None or not row.sample_id.strip():
            issues.append(SampleIssue("missing_sample_id", None, (row.occurrence_id,)))
        else:
            groups[row.sample_id].append(row)

    samples = []
    for sample_id, group in groups.items():
        first = group[0]
        if any(row.aligned != first.aligned for row in group):
            ids = tuple(row.occurrence_id for row in group)
            issues.append(SampleIssue("conflicting_rows", sample_id, ids))
        else:
            samples.append(first)
    return samples, tuple(issues)


def _reference_alignment(rows, reference):
    """Check the complete row axis before resolving a reference occurrence."""
    if not rows:
        raise ValueError("alignment must contain at least one row")
    by_id = {}
    for i, row in enumerate(rows):
        if not isinstance(row, AlignedRow):
            raise TypeError(f"alignment row {i} must be an AlignedRow")
        if row.occurrence_id in by_id:
            raise ValueError(f"duplicate occurrence_id {row.occurrence_id!r}")
        if len(row.aligned) != len(rows[0].aligned):
            raise ValueError(f"alignment width mismatch at {row.occurrence_id!r}")
        by_id[row.occurrence_id] = row
    if reference not in by_id:
        raise ValueError(f"unknown reference occurrence {reference!r}")

    return by_id[reference].aligned


def get_conservation_profile(
    alignment: Iterable[AlignedRow],
    *,
    reference: str,
    count_by: CountingUnit = "occurrence",
) -> ConservationProfile:
    """Describe each original column of a nonempty, rectangular alignment.

    Select the reference by occurrence ID. A dash denotes a gap. B, J, X and Z
    occupy positions but are unresolved. Only resolved symbols contribute to
    the most frequent fraction and reference frequency. The latter requires
    a resolved reference symbol. All requested units contribute to coverage.

    With count_by="sample", identical rows with the same sample ID vote once.
    Missing sample IDs or conflicting rows leave columns as None. Inspect
    issues and occurrence_columns to see why and recover the original counts.
    Malformed alignments and unknown references raise an error.
    """
    if count_by not in ("occurrence", "sample"):
        raise ValueError("count_by must be 'occurrence' or 'sample'")
    if not isinstance(reference, str) or not reference.strip():
        raise ValueError("reference must be a nonblank occurrence ID")

    rows = tuple(alignment)
    ref = _reference_alignment(rows, reference)
    projection = tuple(i for i, symbol in enumerate(ref) if symbol != "-")
    positions = {column: position for position, column in enumerate(projection)}
    per_row = _columns(rows, positions)
    selected = per_row
    issues = ()
    if count_by == "sample":
        samples, issues = _group_samples(rows)
        if issues:
            selected = None
        elif len(samples) < len(rows):
            selected = _columns(samples, positions)

    return ConservationProfile(
        reference=reference,
        count_by=count_by,
        rows=rows,
        reference_columns=projection,
        occurrence_columns=per_row,
        columns=selected,
        issues=issues,
    )
