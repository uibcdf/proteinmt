"""Read existing folding measurements alongside a complete form comparison."""

from collections.abc import Iterable
from dataclasses import dataclass

from proteinmt._display import _summary
from proteinmt._folding_evidence import FoldingDDG
from proteinmt.variant import ProteoformComparison, SequenceChange


@dataclass(frozen=True, slots=True)
class ProteoformDDGEntry:
    """One original record and its applicability at two different scopes."""

    record: FoldingDDG
    form_issues: tuple[str, ...]
    substitution_issues: tuple[str, ...]
    substitution: SequenceChange | None

    @property
    def uncertainty_issues(self) -> tuple[str, ...]:
        """Describe missing uncertainty information independently of the value."""
        if self.record.uncertainty is None:
            return ("missing_uncertainty",)
        if self.record.uncertainty_definition is None:
            return ("unknown_uncertainty_definition",)
        return ()


@dataclass(frozen=True, slots=True)
class ProteoformDDGReview:
    """Measurements for an ordered pair, retaining every supplied occurrence."""

    comparison: ProteoformComparison
    states: str | None
    conditions: str | None
    entries: tuple[ProteoformDDGEntry, ...]

    @property
    def form_measurements(self) -> tuple[FoldingDDG, ...]:
        """Whole-form measurements, including limits. Read form_value with form_relation."""
        return tuple(entry.record for entry in self.entries if not entry.form_issues)

    @property
    def substitution_measurements(self) -> tuple[FoldingDDG, ...]:
        """Measurements also supported at a single substitution, including limits."""
        return tuple(
            entry.record for entry in self.entries if not entry.substitution_issues
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.comparison.forms.reference.form_id,
            alternate=self.comparison.forms.alternate.form_id,
            records=len(self.entries),
            form_measurements=len(self.form_measurements),
            substitution_measurements=len(self.substitution_measurements),
        )


def _entry(comparison, record, states, conditions):
    forms = comparison.forms
    same_pair = record.forms == forms
    issues = []
    if not same_pair:
        reversed_pair = (
            record.forms.reference == forms.alternate
            and record.forms.alternate == forms.reference
        )
        issues.append("reversed_forms" if reversed_pair else "different_forms")
    if record.kind != "measurement":
        issues.append("expected_measurement")
    for name, requested in (("states", states), ("conditions", conditions)):
        actual = getattr(record, name)
        if actual is None:
            issues.append("unknown_" + name)
        elif requested is not None and actual != requested:
            issues.append("different_" + name)
    # A foreign record describes its own pair. Its sequence limitations
    # must never be reported as properties of the requested comparison.
    if not same_pair:
        excluded = tuple(issues)
        return ProteoformDDGEntry(record, excluded, excluded, None)
    issues.extend(record.form_issues)
    if not issues and (record.form_value is None or record.form_relation is None):
        issues.append("incomplete_record")
    form_issues = tuple(dict.fromkeys(issues))

    # An incomplete alignment limits localization only. Conversely, a single
    # surviving change in a partial map need not be the only difference.
    issues.extend(forms.sequence_only_issues)
    issues.extend(record.issues)
    issues.extend(comparison.issues)
    change = None
    if not issues:
        changes = comparison.changes
        if len(changes) != 1 or changes[0].kind != "substitution":
            issues.append("no_single_substitution")
        elif record.reference_position != changes[0].reference_span[0]:
            issues.append("different_position")
        elif record.value is None or record.relation is None:
            issues.append("incomplete_record")
        else:
            change = changes[0]
    return ProteoformDDGEntry(record, form_issues, tuple(dict.fromkeys(issues)), change)


def review_proteoform_ddg(
    comparison: ProteoformComparison,
    folding_ddg: FoldingDDG | Iterable[FoldingDDG],
    *,
    states: str | None = None,
    conditions: str | None = None,
) -> ProteoformDDGReview:
    """Check reported folding measurements against the same ordered forms.

    Supply the result of variant.compare_proteoforms and one or more records
    from review_folding_ddg, or the folding_ddg tuple of a FoldingReview.
    Optional states and conditions select exact study labels. Omitting them
    retains eligible measurements across contexts without pooling them.

    Inspect entries for excluded records, including saved predictions. A
    usable whole-form measurement can survive an unresolved sequence map.
    A substitution additionally needs a complete comparison supporting
    the same unique change. Each record keeps its own units, relation,
    reported uncertainty and definition. No new alignment or fit is run.
    """
    from proteinmt.biophysics._proteoform_arguments import proteoform_ddg_request

    records = proteoform_ddg_request(comparison, folding_ddg, states, conditions)
    return ProteoformDDGReview(
        comparison,
        states,
        conditions,
        tuple(_entry(comparison, row, states, conditions) for row in records),
    )
