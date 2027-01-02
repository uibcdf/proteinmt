"""Review the scope of a supplied functional claim on one protein form."""

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from dataclasses import field as dataclass_field
from numbers import Integral
from types import MappingProxyType
from typing import Literal, get_args

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt._sequence import RESOLVED_SYMBOLS, _check_interval, _check_reference
from proteinmt.biophysics import (
    ProfileCoverage,
    ProfileProjection,
    ProfileSupport,
    ProteinCharacterization,
    ProteinPosition,
    ProteinResidue,
    ProteinScope,
)
from proteinmt.family import ChainPlacement, DomainWitness, FamilyEnvironment
from proteinmt.family._intervals import (
    _chain_placement,
    _ChainCoverage,
    _interval_fields,
)
from proteinmt.variant import FormComparison, ProteinForm, _require_text, compare_forms

__all__ = [
    "AnnotationMapping",
    "EvidenceReview",
    "FunctionalAssessment",
    "FunctionalClaim",
    "FunctionalContext",
    "FunctionalCoverage",
    "FunctionalEvidence",
    "FunctionalHypothesis",
    "FunctionalPosition",
    "FunctionalScope",
    "FunctionalSite",
    "assess_functional_annotation",
    "review_functional_context",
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


def _annotation_inputs(subject, hypothesis, evidence):
    inputs = {"subject": subject.form_id if isinstance(subject, ProteinForm) else None}
    if isinstance(hypothesis, FunctionalHypothesis):
        inputs.update(
            source=hypothesis.source.form_id,
            term=hypothesis.term_id,
            release=hypothesis.vocabulary_release,
            context=hypothesis.context,
        )
    if type(evidence) in (tuple, list) and len(evidence) <= 32:
        for index, row in enumerate(evidence):
            if isinstance(row, FunctionalEvidence):
                inputs[f"evidence_{index}"] = row.evidence_id
    else:
        inputs["evidence_ids_omitted"] = True
    return inputs


def assess_functional_annotation(
    subject: ProteinForm,
    hypothesis: FunctionalHypothesis,
    evidence: Iterable[FunctionalEvidence] = (),
    *,
    max_alignments: int | None = None,
    max_alignment_cells: int | None = None,
    return_recorda: bool = False,
) -> FunctionalAssessment | tuple[FunctionalAssessment, object]:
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
    with _operation(
        "function.assess_functional_annotation",
        "functional_annotation",
        return_recorda,
        inputs=lambda: _annotation_inputs(subject, hypothesis, evidence),
        parameters={
            "max_alignments": max_alignments,
            "max_alignment_cells": max_alignment_cells,
        },
        omit=("evidence",),
    ) as run:
        result = _assess(
            subject, hypothesis, evidence, max_alignments, max_alignment_cells
        )
        if run is not None and run.captures_outputs:
            mapping = result.mapping
            positions = result.covered_positions
            run.output(
                "annotation",
                {
                    "bounds": hypothesis.bounds,
                    "source_status": result.source_status,
                    "subject_status": result.subject_status,
                    "outcomes": dict(
                        Counter(row.evidence.outcome for row in result.rows)
                    ),
                    "issues": dict(
                        Counter(i for row in result.rows for i in row.issues)
                    ),
                    "mapping": mapping.status if mapping else "declared",
                    "provider": "molsysmt.topology.assess_sequence_alignment_region"
                    if mapping
                    else None,
                    "stop_reason": mapping.stop_reason if mapping else None,
                    "covered": len(positions) if positions is not None else None,
                },
                structured=True,
            )
    return result if run is None else run.result(result)


def _assess(subject, hypothesis, evidence, max_alignments, max_alignment_cells):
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


@dataclass(frozen=True, slots=True)
class FunctionalPosition:
    """Reference evidence shared by every identical copy at a position."""

    protein: ProteinPosition
    claims: tuple[FunctionalAssessment, ...]
    profiles: Mapping[str, ProfileSupport]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            position=self.protein.index,
            claims=len(self.claims),
            profiles=len(self.profiles),
            domains=len(self.protein.domains),
        )


@dataclass(frozen=True, slots=True)
class FunctionalSite:
    """A molecular observation with a reference position only for an identical pair."""

    residue: ProteinResidue
    position: FunctionalPosition | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            group=self.residue.group_index,
            position=self.position.protein.index if self.position else None,
            claims=len(self.position.claims) if self.position else None,
        )


@dataclass(frozen=True, slots=True)
class FunctionalScope:
    """Evidence for one frame, chain or structural run, including context groups."""

    protein: ProteinScope
    rows: tuple[FunctionalSite, ...]
    profiles: Mapping[str, ProfileProjection] = dataclass_field(repr=False)

    def for_group(self, group_index: int) -> FunctionalSite:
        residue = self.protein.for_group(group_index)
        return next(row for row in self.rows if row.residue is residue)

    def for_chain(self, chain_index: int) -> "FunctionalScope":
        scope = self.protein.for_chain(chain_index)
        return FunctionalScope(
            scope,
            tuple(
                r
                for r in self.rows
                if r.residue.exposure.residue.chain_index == chain_index
            ),
            self.profiles,
        )

    @property
    def selected(self) -> tuple[FunctionalSite, ...]:
        return tuple(row for row in self.rows if row.residue.exposure.selected)

    @property
    def claim_positions(self) -> dict[FunctionalHypothesis, tuple[int, ...]]:
        """Count each covered reference position once per hypothesis."""
        positions = defaultdict(dict)
        for row in self.rows:
            if row.position is not None:
                for claim in row.position.claims:
                    positions[claim.hypothesis][row.position.protein.index] = None
        return {key: tuple(indices) for key, indices in positions.items()}

    def profile_coverage(
        self, name: str, *, selected_only: bool = False
    ) -> ProfileCoverage:
        """Count profile support across distinct identical positions in this scope."""
        if type(selected_only) is not bool:
            raise TypeError("expected a bool for selected_only")
        rows = self.selected if selected_only else self.rows
        return _profile(self.profiles, name).coverage_for_positions(
            r.position.protein.index for r in rows if r.position is not None
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            structure=self.protein.exposure.structure_index,
            groups=len(self.rows),
            claims=len(self.claim_positions),
            unmapped=len(self.protein.unmapped_groups),
        )


def _profile(profiles, name):
    _require_text("profile ID", name)
    if name not in profiles:
        raise ValueError("unknown profile ID")
    return profiles[name]


@dataclass(frozen=True, slots=True)
class FunctionalClaim:
    """One original claim, its reference coverage and its molecular representations."""

    assessment: FunctionalAssessment
    positions: tuple[FunctionalPosition, ...] | None
    copies: tuple[FunctionalCoverage, ...]
    frames: tuple[FunctionalScope, ...]
    profiles: Mapping[str, ProfileProjection] = dataclass_field(repr=False)

    def for_chain(self, chain_index: int) -> FunctionalCoverage:
        if isinstance(chain_index, bool) or not isinstance(chain_index, Integral):
            raise TypeError("expected an integer chain index")
        for copy in self.copies:
            if copy.placement.chain.chain_index == chain_index:
                return copy
        raise ValueError("chain outside the projection")

    def for_structure(self, structure_index: int) -> FunctionalScope | None:
        """Selected support in the frame. Unknown correspondence yields None."""
        from proteinmt.characterization._region_series import _structure_offset

        indices = tuple(frame.protein.exposure.structure_index for frame in self.frames)
        frame = self.frames[_structure_offset(indices, structure_index)]
        return frame if self.positions is not None else None

    @property
    def domain_overlap(self) -> dict[str, tuple[int, ...]] | None:
        """Positions shared with each supported domain annotation."""
        if self.positions is None:
            return None
        overlap = defaultdict(list)
        for point in self.positions:
            for domain in point.protein.domains:
                overlap[domain.match.match_id].append(point.protein.index)
        return {name: tuple(indices) for name, indices in overlap.items()}

    def profile_coverage(
        self, name: str, *, chain_index: int | None = None
    ) -> ProfileCoverage | None:
        """Support on the subject or a complete represented copy before selection."""
        profile = _profile(self.profiles, name)
        copy = self.for_chain(chain_index) if chain_index is not None else None
        if self.positions is None:
            return None
        if copy is None:
            return profile.coverage_for_positions(
                p.protein.index for p in self.positions
            )
        if copy.represented_count is None:
            return None
        represented = next(c for c in profile.copies if c.placement is copy.placement)
        included = set(represented.coverage.positions)
        return profile.coverage_for_positions(
            p.protein.index for p in self.positions if p.protein.index in included
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            term=self.assessment.hypothesis.term_id,
            source_status=self.assessment.source_status,
            subject_status=self.assessment.subject_status,
            positions=len(self.positions) if self.positions is not None else None,
            represented=tuple(copy.represented_count for copy in self.copies),
        )


@dataclass(frozen=True, slots=True)
class FunctionalContext:
    """Functional assessments and saved profiles on a characterized protein."""

    protein: ProteinCharacterization
    assessments: tuple[FunctionalAssessment, ...]
    profiles: Mapping[str, ProfileProjection]
    positions: tuple[FunctionalPosition, ...]
    _evidence: Mapping[str, tuple[FunctionalAssessment, ...]] = dataclass_field(
        repr=False
    )

    @property
    def evidence_ids(self) -> tuple[str, ...]:
        """Unique originals in the order first encountered."""
        return tuple(self._evidence)

    def for_evidence(self, evidence_id: str) -> tuple[FunctionalAssessment, ...]:
        """Find every assessment referencing an original record, including exclusions."""
        _require_text("evidence_id", evidence_id)
        if evidence_id not in self._evidence:
            raise ValueError("unknown evidence ID")
        return self._evidence[evidence_id]

    def for_position(self, position: int) -> FunctionalPosition:
        return self.positions[self.protein.for_position(position).index]

    def _site(self, residue):
        point = (
            self.positions[residue.position.index]
            if residue.position is not None
            else None
        )
        return FunctionalSite(residue, point)

    def _scope(self, scope):
        return FunctionalScope(
            scope, tuple(self._site(r) for r in scope.rows), self.profiles
        )

    def for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> FunctionalSite:
        return self._site(
            self.protein.for_group(group_index, structure_index=structure_index)
        )

    def for_structure(self, structure_index: int) -> FunctionalScope:
        return self._scope(self.protein.for_structure(structure_index))

    def region_for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> FunctionalScope:
        return self._scope(
            self.protein.region_for_group(group_index, structure_index=structure_index)
        )

    def for_domain(
        self, match_id: str, *, structure_index: int
    ) -> FunctionalScope | None:
        """Read the selected groups of one supported domain in a specified frame."""
        domain = self.protein.for_domain(match_id)
        frame = domain.for_structure(structure_index)
        return self._scope(frame) if domain.positions is not None else None

    def for_claim(self, hypothesis: FunctionalHypothesis) -> FunctionalClaim:
        """Use the entire original hypothesis, including its release and context."""
        if not isinstance(hypothesis, FunctionalHypothesis):
            raise TypeError("expected a FunctionalHypothesis")
        assessment = next(
            (a for a in self.assessments if a.hypothesis == hypothesis), None
        )
        if assessment is None:
            raise ValueError("unknown functional hypothesis")
        covered = assessment.covered_positions
        points = None if covered is None else tuple(self.positions[i] for i in covered)
        copies = tuple(
            FunctionalCoverage(assessment, p)
            for p in self.protein.environment.placements
        )
        frames = tuple(
            self._scope(f) for f in self.protein._frames_for_positions(covered)
        )
        return FunctionalClaim(assessment, points, copies, frames, self.profiles)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            form=self.protein.form.form_id,
            claims=len(self.assessments),
            originals=len(self.evidence_ids),
            profiles=len(self.profiles),
        )


def _context(protein, assessments, profiles):
    claims = defaultdict(list)
    evidence = defaultdict(list)
    for assessment in assessments:
        for index in assessment.covered_positions or ():
            claims[index].append(assessment)
        for row in assessment.rows:
            evidence[row.evidence.evidence_id].append(assessment)
    positions = tuple(
        FunctionalPosition(
            point,
            tuple(claims[point.index]),
            MappingProxyType(
                {
                    key: profile.for_position(point.index)
                    for key, profile in profiles.items()
                }
            ),
        )
        for point in protein.positions
    )
    return FunctionalContext(
        protein,
        assessments,
        MappingProxyType(profiles),
        positions,
        MappingProxyType({key: tuple(items) for key, items in evidence.items()}),
    )


def review_functional_context(
    protein: ProteinCharacterization,
    assessments: Iterable[FunctionalAssessment],
    *,
    profiles: Mapping[str, ProfileProjection] | None = None,
    return_recorda: bool = False,
) -> FunctionalContext | tuple[FunctionalContext, object]:
    """Inspect supplied claims and profile support on the same characterized protein.

    Each original hypothesis keeps its own evidence balance. Shared positions
    indicate correspondence only. The operation uses existing assessments and
    projections and preserves excluded records and unresolved correspondence.
    """
    from proteinmt._functional_arguments import context_request

    with _operation(
        "function.review_functional_context",
        "functional_context",
        return_recorda,
        inputs=lambda: {
            "form": protein.form.form_id
            if isinstance(protein, ProteinCharacterization)
            else None
        },
        parameters={"reference_origin": 0},
        omit=("protein", "assessments", "profiles"),
    ) as run:
        assessments, profiles = context_request(protein, assessments, profiles)
        result = _context(protein, assessments, profiles)
        if run is not None and run.captures_outputs:
            run.output(
                "context",
                {
                    "claims": len(assessments),
                    "originals": len(result.evidence_ids),
                    "record_uses": sum(len(a.rows) for a in assessments),
                    "source_status": dict(
                        Counter(a.source_status for a in assessments)
                    ),
                    "subject_status": dict(
                        Counter(a.subject_status or "unassigned" for a in assessments)
                    ),
                    "unresolved_maps": sum(
                        a.covered_positions is None for a in assessments
                    ),
                    "positions": len(result.positions),
                    "covered": sum(bool(p.claims) for p in result.positions),
                    "overlap": sum(len(p.claims) > 1 for p in result.positions),
                    "profiles": len(profiles),
                    "copies": len(protein.environment.placements),
                    "structures": len(protein.frames),
                    "structure_indices": protein.exposure.structure.structure_indices
                    if len(protein.frames) <= 128
                    else None,
                },
                structured=True,
            )
    return result if run is None else run.result(result)
