"""Read existing folding measurements alongside a complete form comparison."""

from collections.abc import Iterable
from dataclasses import dataclass

from proteinmt._display import _summary
from proteinmt._folding_evidence import FoldingDDG
from proteinmt._measurements import _uncertainty_issues
from proteinmt._sequence import RESOLVED_SYMBOLS
from proteinmt.biophysics._folding_review import FoldingPosition, FoldingReview
from proteinmt.biophysics._positions import CopyPosition
from proteinmt.family import FamilyPosition, FamilySite
from proteinmt.variant import (
    FeaturePlacement,
    FormComparison,
    ProteoformComparison,
    SequenceChange,
)


@dataclass(frozen=True, slots=True)
class ProteoformDDGEntry:
    """One original record and its applicability at two different scopes."""

    record: FoldingDDG
    form_issues: tuple[str, ...]
    substitution_issues: tuple[str, ...]
    substitution: SequenceChange | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            source=self.record.source,
            reference=self.record.forms.reference.form_id,
            alternate=self.record.forms.alternate.form_id,
            kind=self.record.kind,
            form_issues=self.form_issues,
            substitution_issues=self.substitution_issues,
            uncertainty_issues=self.uncertainty_issues,
        )

    @property
    def uncertainty_issues(self) -> tuple[str, ...]:
        """Describe missing uncertainty information independently of the value."""
        return _uncertainty_issues(self.record)


@dataclass(frozen=True, slots=True)
class SubstitutionContext:
    """One measured substitution on the family axis and each loaded copy."""

    substitution: SequenceChange
    conservation: FamilyPosition | None
    placements: tuple[CopyPosition, ...]
    structure_comparison: FormComparison | None

    @property
    def selected_sites(self) -> tuple[FamilySite, ...]:
        """Selected, identically mapped reference residues in copy order."""
        return tuple(
            copy.site
            for copy in self.placements
            if copy.status == "identical" and copy.site is not None
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference_position=self.substitution.reference_span[0],
            column=self.conservation.column_index if self.conservation else None,
            copies=len(self.placements),
            selected_sites=len(self.selected_sites),
        )


@dataclass(frozen=True, slots=True)
class FeatureContext:
    """Reference context for one source interval, preserving missing positions."""

    placement: FeaturePlacement
    positions: tuple[FoldingPosition | None, ...]

    @property
    def selected_sites(self) -> tuple[FamilySite, ...]:
        """Identical selected copies in source-position order, even for alternatives."""
        return tuple(
            copy.site
            for point in self.positions
            if point is not None
            for copy in point.placements
            if copy.status == "identical" and copy.site is not None
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            source=self.placement.feature.source,
            interval=self.placement.interval,
            positions=len(self.positions),
            selected_sites=len(self.selected_sites),
            issues=self.placement.issues,
        )


def _feature_context(placement, loaded):
    if placement.interval is None:
        return FeatureContext(placement, ())
    if placement.feature.form == loaded.reference:
        # Source positions on the reference survive an unavailable alternate map.
        positions = tuple(loaded.for_position(i) for i in range(*placement.interval))
    else:
        positions = tuple(
            loaded.for_position(i)
            if i is not None
            and status == "identical"
            and loaded.reference.sequence[i] in RESOLVED_SYMBOLS
            else None
            for i, status in zip(
                placement.other_positions, placement.pair_status, strict=True
            )
        )
    return FeatureContext(placement, positions)


@dataclass(frozen=True, slots=True)
class ProteoformDDGReview:
    """Measurements for an ordered pair, retaining every supplied occurrence."""

    comparison: ProteoformComparison
    states: str | None
    conditions: str | None
    entries: tuple[ProteoformDDGEntry, ...]
    substitution_context: SubstitutionContext | None = None
    feature_contexts: tuple[FeatureContext, ...] = ()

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
            feature_contexts=len(self.feature_contexts),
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
    issues.extend(comparison.substitution_issues)
    issues.extend(record.issues)
    change = None
    if not issues:
        changes = comparison.changes
        if record.reference_position != changes[0].reference_span[0]:
            issues.append("different_position")
        elif record.value is None or record.relation is None:
            issues.append("incomplete_record")
        else:
            change = changes[0]
    return ProteoformDDGEntry(record, form_issues, tuple(dict.fromkeys(issues)), change)


def review_proteoform_ddg(
    comparison: ProteoformComparison,
    folding_ddg: FoldingDDG | Iterable[FoldingDDG] | FoldingReview,
    *,
    states: str | None = None,
    conditions: str | None = None,
) -> ProteoformDDGReview:
    """Check reported folding measurements against the same ordered forms.

    Supply the result of variant.compare_proteoforms and records from
    review_folding_ddg or a FoldingReview on the same reference form.
    With a FoldingReview, a supported measurement at a single substitution
    also exposes the original family column and structural placements in
    substitution_context. For an eligible whole-form measurement, feature_contexts
    traces each reported interval to the loaded reference. This is positional
    context only. Neither chemical occupancy nor energy is assigned to the
    structure. Pass only its folding_ddg tuple for records alone.
    Optional states and conditions select exact study labels. Omitting them
    retains eligible measurements across contexts without pooling them.

    Inspect entries for excluded records, including saved predictions. A
    usable whole-form measurement can survive an unresolved sequence map.
    A substitution additionally needs a complete comparison supporting
    the same unique change. Each record keeps its own units, relation,
    reported uncertainty and definition. No new alignment or fit is run.
    """
    from proteinmt.biophysics._proteoform_arguments import proteoform_ddg_request

    records, loaded = proteoform_ddg_request(
        comparison, folding_ddg, states, conditions
    )
    entries = tuple(_entry(comparison, row, states, conditions) for row in records)
    context = None
    if loaded is not None and any(entry.substitution is not None for entry in entries):
        # A single supported change is shared by all eligible measurements.
        (change,) = comparison.changes
        point = loaded.for_position(change.reference_span[0])
        context = SubstitutionContext(
            change, point.conservation, point.placements, point.structure_comparison
        )
    features = ()
    if loaded is not None and any(not entry.form_issues for entry in entries):
        features = tuple(
            _feature_context(placement, loaded)
            for placement in comparison.feature_placements
        )
    return ProteoformDDGReview(
        comparison, states, conditions, entries, context, features
    )
