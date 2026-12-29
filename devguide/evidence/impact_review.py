"""Which conclusions in the supplied study used a source under review?"""

from collections import defaultdict
from dataclasses import dataclass

from devguide.evidence.evidence_index import (
    EvidenceIndex,
    EvidenceUse,
    ResultId,
    SourceId,
    SourceKey,
    index_evidence,
)
from devguide.evidence.reagent_review import (
    MappedForms,
    PeptideReference,
    ReagentReview,
)
from devguide.evidence.revision_review import Review
from proteinmt.family import ConservationProfile
from proteinmt.variant import Contrast, FormComparison, Observation


@dataclass(frozen=True, slots=True)
class FindingImpact:
    """One study question, its prior limits and any uses of the named source."""

    result_id: ResultId
    conclusion: str
    occurrence: str | None
    triggers: tuple[EvidenceUse, ...]
    prior_limits: tuple[str, ...]

    @property
    def needs_review(self) -> bool:
        return bool(self.triggers)


@dataclass(frozen=True, slots=True)
class ImpactReport:
    """The scope of one declared change, independent of prior limitations."""

    source: SourceKey
    reason: str
    replacement: SourceKey | None
    findings: tuple[FindingImpact, ...]

    @property
    def needs_review(self) -> tuple[FindingImpact, ...]:
        return tuple(f for f in self.findings if f.needs_review)

    @property
    def unaffected(self) -> tuple[FindingImpact, ...]:
        """No dependency on this source. Earlier exclusions can still apply."""
        return tuple(f for f in self.findings if not f.needs_review)

    def for_result(self, result_id: ResultId) -> tuple[FindingImpact, ...]:
        findings = tuple(f for f in self.findings if f.result_id == result_id)
        if not findings:
            raise KeyError(result_id)
        return findings


def _position_limits(positions, missing):
    if positions is None:
        return (missing,)
    if positions.status != "evaluated":
        return (positions.stop_reason,)
    return tuple(dict.fromkeys(s for s in positions.pair_status if s != "identical"))


def _findings(entry, uses):
    """Route only the changed source's uses to the questions that considered them."""
    result = entry.result

    def finding(name, triggers, limits=(), *, occurrence=None):
        return FindingImpact(
            entry.identity, name, occurrence, tuple(triggers), tuple(limits)
        )

    forms = tuple(
        u for u in uses if isinstance(u.source, SourceId) and u.source.kind == "form"
    )
    if isinstance(result, FormComparison):
        yield finding("form_comparison", forms, result.unresolved)
    elif isinstance(result, MappedForms):
        yield finding("form_comparison", forms, result.comparison.unresolved)
        limits = _position_limits(result.positions, "missing_sequence")
        yield finding("exact_positions", forms, limits)
    elif isinstance(result, Observation):
        yield finding("reading", uses, result.issues)
    elif isinstance(result, Contrast):
        yield finding("form_comparison", forms, result.forms.unresolved)
        measurement_limits = []
        for role, observation in (
            ("reference", result.reference),
            ("alternate", result.alternate),
        ):
            side = tuple(u for u in uses if u.role == role)
            yield finding("reading", side, observation.issues, occurrence=role)
            measurement_limits.extend(f"{role}.{issue}" for issue in observation.issues)
        measurements = tuple(u for u in uses if u.role != "direction")
        yield finding("difference", measurements, measurement_limits)
        forecast_limits = [f"forecast.{issue}" for issue in result.forecast_issues]
        yield finding("agreement", uses, measurement_limits + forecast_limits)
    elif isinstance(result, ReagentReview):
        whole = tuple(u for u in uses if u.role == "whole_reagent")
        yield finding("whole_reading", whole, result.whole.issues)
        copies = {u.occurrence: u for u in uses if u.role == "placement"}
        for item, positions in result.placements:
            triggers = forms
            if item.occurrence in copies:
                triggers = (*forms, copies[item.occurrence])
            limits = _position_limits(positions, result.placement_issue)
            yield finding("placement", triggers, limits, occurrence=item.occurrence)
    elif isinstance(result, ConservationProfile):
        reference = tuple(u for u in uses if u.role == "reference")
        yield finding("reference_projection", reference)
        yield finding("occurrence_counts", uses)
        if result.count_by == "sample":
            limits = dict.fromkeys(issue.reason for issue in result.issues)
            yield finding("sample_counts", uses, limits)
    elif isinstance(result, Review):
        comparison_limits = []
        for row in result.findings:
            inputs = tuple(u for u in uses if u.occurrence == row.occurrence)
            limits = () if row.status == "unchanged" else (row.reason,)
            yield finding("map_check", inputs, limits, occurrence=row.occurrence)
            comparison_limits.extend(f"{row.occurrence}.{issue}" for issue in limits)
        if result.target == "C1":
            yield finding(
                "comparison", uses, comparison_limits, occurrence=result.target
            )
    else:
        raise TypeError("unsupported study result")


def review_source_change(
    index: EvidenceIndex,
    source: SourceKey,
    *,
    reason: str,
    replacement: SourceKey | None = None,
) -> ImpactReport:
    """Trace one exact source key through the supplied protein study.

    A correction can reopen an exclusion as well as a positive finding.
    Prior limitations stay visible on both sides of the review. A declared
    replacement must already be indexed under a distinct key of the same
    kind. Its data are never substituted into an earlier result.

    Result revision links describe history. Only the inputs actually
    considered in each revision determine its exposure to this change.
    """
    if not isinstance(index, EvidenceIndex):
        raise TypeError("expected an EvidenceIndex")
    if not isinstance(reason, str) or not reason.strip():
        raise ValueError("supply a reason for the review")
    if index_evidence(index.results.values()) != index:
        raise ValueError("inconsistent evidence index")
    keys = (source,) if replacement is None else (source, replacement)
    for key in keys:
        if not isinstance(key, (SourceId, PeptideReference)):
            raise TypeError("expected a source ID or peptide reference")
        if key not in index.sources:
            raise KeyError(key)
    if replacement is not None:
        if source == replacement:
            raise ValueError("a replacement needs a different source key")
        if type(index.sources[source]) is not type(index.sources[replacement]):
            raise ValueError("a replacement must have the same source kind")

    matches = defaultdict(list)
    for use in index.uses_of(source):
        matches[use.result_id].append(use)
    findings = tuple(
        finding
        for entry in index.results.values()
        for finding in _findings(entry, matches.get(entry.identity, ()))
    )
    return ImpactReport(source, reason, replacement, findings)
