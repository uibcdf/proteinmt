"""Interpret supplied domain intervals on a named protein form."""

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal

from proteinmt._display import _summary
from proteinmt._sequence import _check_position, _check_reference
from proteinmt.family._family_environment import ChainPlacement, FamilyEnvironment
from proteinmt.family._intervals import (
    DomainWitness,
    _chain_placement,
    _ChainCoverage,
    _check_interval,
    _check_projection,
    _interval_fields,
)
from proteinmt.variant import ProteinForm, _require_text


@dataclass(frozen=True, slots=True)
class DomainMatch:
    """One reported family interval [start, stop) on the complete supplied source.

    Both IDs belong to the caller. Include the family release in family_id.
    Set complete only when the source establishes domain completeness.
    """

    match_id: str
    family_id: str
    source: ProteinForm
    start: int
    stop: int
    complete: bool | None = None

    def __post_init__(self):
        _require_text("match_id", self.match_id)
        _require_text("family_id", self.family_id)
        _check_reference(self.source)
        _check_interval(self.source, self.start, self.stop)
        if self.complete is not None and not isinstance(self.complete, bool):
            raise TypeError("complete must be a boolean or None")


@dataclass(frozen=True, slots=True)
class DomainAssessment:
    """Regional agreement and witnesses for one supplied match."""

    match: DomainMatch
    status: Literal["agreed", "conflicting", "unevaluated"]
    stop_reason: str
    examined_alignments: int
    optimal_alignment_count: int | None
    max_alignments: int
    max_alignment_cells: int
    witnesses: tuple[DomainWitness, ...]
    covered_positions: tuple[int, ...] | None
    subject_length: int

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            match=self.match.match_id,
            status=self.status,
            scope=self.scope,
            witnesses=len(self.witnesses),
            interval_coverage=self.interval_coverage,
        )

    @property
    def interval_coverage(self) -> float | None:
        """Share of the supplied source interval with agreed, resolved identities."""
        if self.covered_positions is None:
            return None
        return len(self.covered_positions) / (self.match.stop - self.match.start)

    @property
    def scope(self) -> Literal["unresolved", "partial", "regional", "whole_form"]:
        """Extent of this single match. Multiple matches never establish one domain."""
        if not self.covered_positions:
            return "unresolved"
        if (
            len(self.covered_positions) < self.match.stop - self.match.start
            or self.match.complete is False
        ):
            return "partial"
        if self.match.complete and len(self.covered_positions) == self.subject_length:
            return "whole_form"
        return "regional"


@dataclass(frozen=True, slots=True)
class DomainCoverage(_ChainCoverage):
    """One source interval on a subject and one complete molecular chain map."""

    assessment: DomainAssessment
    placement: ChainPlacement

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            match=self.assessment.match.match_id,
            chain_index=self.placement.chain.chain_index,
            interval_length=self.interval_length,
            subject_count=self.subject_count,
            represented_count=self.represented_count,
        )

    @property
    def interval_length(self) -> int:
        """Number of source positions in the supplied interval."""
        match = self.assessment.match
        return match.stop - match.start


@dataclass(frozen=True, slots=True)
class DomainArchitecture:
    """All supplied matches in input order and their support on one form."""

    subject: ProteinForm
    assessments: tuple[DomainAssessment, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            subject=self.subject.form_id,
            matches=len(self.assessments),
            placed=len(self.ordered),
            coverage=self.coverage,
        )

    @property
    def ordered(self) -> tuple[DomainAssessment, ...]:
        """Supported intervals in order of first covered position, retaining ties."""
        placed = (a for a in self.assessments if a.covered_positions)
        return tuple(sorted(placed, key=lambda a: a.covered_positions[0]))

    @property
    def coverage(self) -> float | None:
        """Fraction of the form covered by agreed identities, counting overlaps once."""
        evaluated = [a for a in self.assessments if a.covered_positions is not None]
        if not evaluated:
            return None
        return len({p for a in evaluated for p in a.covered_positions}) / len(
            self.subject.sequence
        )

    def for_family(self, family_id: str) -> "DomainArchitecture":
        """Restrict the evidence to one supplied family definition without remapping."""
        _require_text("family_id", family_id)
        return DomainArchitecture(
            self.subject,
            tuple(a for a in self.assessments if a.match.family_id == family_id),
        )

    def for_position(self, position: int) -> tuple[DomainAssessment, ...]:
        """Return every supported match at a zero-based subject position."""
        _check_position(position, self.subject.sequence)
        return tuple(a for a in self.ordered if position in a.covered_positions)

    def for_chain(
        self, environment: FamilyEnvironment, chain_index: int
    ) -> tuple[DomainCoverage, ...]:
        """Review each supplied interval on one chain included in the projection.

        Use the full correspondence for the original MolSysMT chain index.
        Retain input order, including unsupported matches. A missing chain
        map or an unresolved interval gives an unknown represented count.
        """
        placement = _chain_placement(self.subject, environment, chain_index)
        return tuple(DomainCoverage(a, placement) for a in self.assessments)

    def for_group(
        self, environment: FamilyEnvironment, group_index: int
    ) -> tuple[DomainAssessment, ...] | None:
        """Reuse a projection onto this form. None means no identical position."""
        _check_projection(self.subject, environment)
        site = environment.for_group(group_index)
        if site.status != "identical":
            return None
        return self.for_position(site.reference_position)


def assess_domain_architecture(
    subject: ProteinForm,
    matches: Iterable[DomainMatch],
    *,
    max_alignments: int | None = None,
    max_alignment_cells: int | None = None,
) -> DomainArchitecture:
    """Review supplied domain matches on one form with an exact sequence.

    MolSysMT aligns the complete source and subject under its default
    scoring and tests agreement over the requested source interval. Limits
    apply per match and default to the provider's budgets. Conflicting or
    unfinished searches retain witnesses but supply no coverage. An empty
    input yields no assessments and unknown coverage. Family labels and
    domain completeness come from the caller.
    """
    from proteinmt._interval_arguments import domain_request

    matches = domain_request(subject, matches)
    if not matches:
        return DomainArchitecture(subject, ())

    from proteinmt._providers import molecular_tools

    msm = molecular_tools()
    assessments = tuple(
        DomainAssessment(
            match=match,
            subject_length=len(subject.sequence),
            **_interval_fields(
                msm,
                subject,
                match.source,
                match.start,
                match.stop,
                max_alignments=max_alignments,
                max_alignment_cells=max_alignment_cells,
            ),
        )
        for match in matches
    )
    return DomainArchitecture(subject, assessments)
