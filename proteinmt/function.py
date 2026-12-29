"""Review the scope of a supplied functional claim on one protein form."""

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal, get_args

from proteinmt._display import _summary
from proteinmt._sequence import RESOLVED_SYMBOLS, _check_reference
from proteinmt.family import ChainPlacement, DomainWitness, FamilyEnvironment
from proteinmt.family._intervals import (
    _chain_placement,
    _ChainCoverage,
    _check_interval,
    _interval_fields,
)
from proteinmt.variant import FormComparison, ProteinForm, _require_text, compare_forms

__all__ = [
    "AnnotationMapping",
    "EvidenceReview",
    "FunctionalAssessment",
    "FunctionalCoverage",
    "FunctionalEvidence",
    "FunctionalHypothesis",
    "assess_functional_annotation",
]

_Outcome = Literal[
    "supports",
    "contradicts",
    "score_only",
    "below_cutoff",
    "outside_vocabulary",
    "unreported",
    "unavailable",
]
_Status = Literal["supported", "contradicted", "conflicting", "untested", "unresolved"]


@dataclass(frozen=True, slots=True)
class FunctionalHypothesis:
    """One claim on a complete source form or an explicit [start, stop) region.

    Use a release-qualified vocabulary and a context ID covering the relevant
    organism and conditions. Unknown release or context prevents comparison.
    """

    source: ProteinForm
    term_id: str
    vocabulary_release: str | None
    context: str | None
    interval: tuple[int, int] | None = None

    def __post_init__(self):
        _check_reference(self.source)
        _require_text("term_id", self.term_id)
        for field in ("vocabulary_release", "context"):
            if getattr(self, field) is not None:
                _require_text(field, getattr(self, field))
        if self.interval is not None:
            if not isinstance(self.interval, tuple) or len(self.interval) != 2:
                raise TypeError("expected an interval tuple (start, stop)")
            _check_interval(self.source, *self.interval)

    @property
    def bounds(self) -> tuple[int, int]:
        """Source positions used for coverage, including the whole-form case."""
        return (
            self.interval
            if self.interval is not None
            else (0, len(self.source.sequence))
        )


@dataclass(frozen=True, slots=True)
class FunctionalEvidence:
    """One original occurrence with its own claim, method and effective input.

    Keep the native score and reporting threshold as text. Only explicit
    support and contradiction supply a direction. Use the original evidence
    ID for a retrieved copy of the same record.
    """

    evidence_id: str
    hypothesis: FunctionalHypothesis
    method: str
    input_id: str | None
    outcome: _Outcome
    reported_score: str | None = None
    threshold: str | None = None

    def __post_init__(self):
        if not isinstance(self.hypothesis, FunctionalHypothesis):
            raise TypeError("expected a FunctionalHypothesis")
        _require_text("evidence_id", self.evidence_id)
        _require_text("method", self.method)
        for field in ("input_id", "reported_score", "threshold"):
            if getattr(self, field) is not None:
                _require_text(field, getattr(self, field))
        if self.outcome not in get_args(_Outcome):
            raise ValueError("unknown functional evidence outcome")
        if self.outcome == "score_only" and self.reported_score is None:
            raise ValueError("score_only requires the reported_score")


@dataclass(frozen=True, slots=True)
class EvidenceReview:
    """The original record and reasons it cannot address the requested claim."""

    evidence: FunctionalEvidence
    issues: tuple[str, ...]


def _review(hypothesis, evidence):
    observed = evidence.hypothesis
    issues = []
    for field in ("source", "term_id", "interval", "vocabulary_release", "context"):
        requested, supplied = getattr(hypothesis, field), getattr(observed, field)
        if field in ("vocabulary_release", "context") and (
            requested is None or supplied is None
        ):
            issues.append("unknown_" + field)
        elif requested != supplied:
            issues.append("different_" + field)
    if evidence.input_id is None:
        issues.append("unknown_input")
    return EvidenceReview(evidence, tuple(issues))


@dataclass(frozen=True, slots=True)
class AnnotationMapping:
    """MolSysMT evidence for mapping a claim between different protein forms."""

    status: Literal["agreed", "conflicting", "unevaluated"]
    stop_reason: str
    examined_alignments: int
    optimal_alignment_count: int | None
    max_alignments: int
    max_alignment_cells: int
    witnesses: tuple[DomainWitness, ...]
    covered_positions: tuple[int, ...] | None


@dataclass(frozen=True, slots=True)
class FunctionalCoverage(_ChainCoverage):
    """How much of a claim is represented on one chain of the selected form."""

    assessment: "FunctionalAssessment"
    placement: ChainPlacement

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            term=self.assessment.hypothesis.term_id,
            chain_index=self.placement.chain.chain_index,
            interval_length=self.interval_length,
            subject_count=self.subject_count,
            represented_count=self.represented_count,
        )

    @property
    def interval_length(self) -> int:
        """Number of positions on the original source axis."""
        start, stop = self.assessment.hypothesis.bounds
        return stop - start


@dataclass(frozen=True, slots=True)
class FunctionalAssessment:
    """Evidence for one original claim and its sequence coverage on a subject."""

    subject: ProteinForm
    hypothesis: FunctionalHypothesis
    rows: tuple[EvidenceReview, ...]
    form_comparison: FormComparison | None
    mapping: AnnotationMapping | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            term=self.hypothesis.term_id,
            subject=self.subject.form_id,
            source_status=self.source_status,
            subject_status=self.subject_status,
            interval_coverage=self.interval_coverage,
        )

    @property
    def source_status(self) -> _Status:
        """Summarize explicit directions on the exact original hypothesis."""
        directions = {row.evidence.outcome for row in self.rows if not row.issues}
        if "supports" in directions:
            return "conflicting" if "contradicts" in directions else "supported"
        if "contradicts" in directions:
            return "contradicted"
        if directions - {"outside_vocabulary"}:
            return "unresolved"
        # A known mismatch excludes that record. Missing metadata alone cannot
        # establish that the claim went untested.
        for row in self.rows:
            if row.issues and all(issue.startswith("unknown_") for issue in row.issues):
                return "unresolved"
        return "untested"

    @property
    def subject_status(self) -> _Status | None:
        """Only the same declared form can inherit the original evidence balance."""
        return self.source_status if self.subject == self.hypothesis.source else None

    @property
    def covered_positions(self) -> tuple[int, ...] | None:
        """Zero-based resolved identities on the subject, or unknown correspondence."""
        if self.mapping is not None:
            return self.mapping.covered_positions
        return tuple(
            i
            for i in range(*self.hypothesis.bounds)
            if self.subject.sequence[i] in RESOLVED_SYMBOLS
        )

    @property
    def interval_coverage(self) -> float | None:
        """Share of the source interval with resolved identities on the subject."""
        positions = self.covered_positions
        start, stop = self.hypothesis.bounds
        return None if positions is None else len(positions) / (stop - start)

    def for_chain(
        self, environment: FamilyEnvironment, chain_index: int
    ) -> FunctionalCoverage:
        """Inspect the complete chain map without adding evidence for the claim."""
        return FunctionalCoverage(
            self, _chain_placement(self.subject, environment, chain_index)
        )


def assess_functional_annotation(
    subject: ProteinForm,
    hypothesis: FunctionalHypothesis,
    evidence: Iterable[FunctionalEvidence] = (),
    *,
    max_alignments: int | None = None,
    max_alignment_cells: int | None = None,
) -> FunctionalAssessment:
    """Review one supplied claim and the scope of its evidence on a protein.

    Compare records on their original source, term, region, vocabulary
    release and context. Preserve incompatible records and unsigned outcomes.
    On the source form the supplied axis is authoritative. For a different
    form, MolSysMT aligns the full sequences and checks the requested region
    under its own scoring and search limits. Only resolved identities count
    toward coverage. Sequence agreement alone cannot transfer a claim.

    Reuse a family projection on the subject with the result's for_chain
    method to review representation in a loaded molecular system.
    """
    from proteinmt._interval_arguments import annotation_request

    records = annotation_request(subject, hypothesis, evidence)
    rows = tuple(_review(hypothesis, record) for record in records)
    source = hypothesis.source
    if subject == source:
        return FunctionalAssessment(subject, hypothesis, rows, None, None)

    from proteinmt._providers import molecular_tools

    mapping = AnnotationMapping(
        **_interval_fields(
            molecular_tools(),
            subject,
            source,
            *hypothesis.bounds,
            max_alignments=max_alignments,
            max_alignment_cells=max_alignment_cells,
        )
    )
    return FunctionalAssessment(
        subject, hypothesis, rows, compare_forms(source, subject), mapping
    )
