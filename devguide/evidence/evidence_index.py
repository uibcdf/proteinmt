"""Trace inputs across the offline ProteinMT examples without flattening their results."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from graphlib import CycleError, TopologicalSorter
from types import MappingProxyType
from typing import Literal, get_args

from devguide.evidence.reagent_review import (
    MappedForms,
    PeptideReference,
    ReagentReview,
)
from devguide.evidence.revision_review import MapRevision, PublishedScore, Review
from proteinmt.family import AlignedRow, ConservationProfile
from proteinmt.variant import (
    Contrast,
    Forecast,
    FormComparison,
    Observation,
    ProteinForm,
    Reading,
)

Result = (
    ConservationProfile
    | Contrast
    | FormComparison
    | MappedForms
    | Observation
    | ReagentReview
    | Review
)


def _identifier(name, value):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be nonblank text")


@dataclass(frozen=True, slots=True)
class ResultId:
    """A result occurrence within a run, independent of display labels and order."""

    run_id: str
    occurrence_id: str

    def __post_init__(self):
        _identifier("run_id", self.run_id)
        _identifier("occurrence_id", self.occurrence_id)


@dataclass(frozen=True, slots=True)
class StudyResult:
    """The native result and its identity. Local input IDs default to the run scope."""

    identity: ResultId
    result: Result
    source_scope: str | None = None
    revises: ResultId | None = None

    def __post_init__(self):
        if not isinstance(self.identity, ResultId):
            raise TypeError("identity must be a ResultId")
        if self.revises is not None and not isinstance(self.revises, ResultId):
            raise TypeError("revises must be a ResultId or None")
        if self.source_scope is not None:
            _identifier("source_scope", self.source_scope)


SourceKind = Literal[
    "form", "reading", "forecast", "aligned_row", "prediction", "map_revision"
]


@dataclass(frozen=True, slots=True)
class SourceId:
    """An exact source occurrence within a declared scope and kind."""

    scope: str
    kind: SourceKind
    identifier: str

    def __post_init__(self):
        _identifier("scope", self.scope)
        if self.kind not in get_args(SourceKind):
            raise ValueError("unknown source kind")
        _identifier("identifier", self.identifier)


SourceKey = SourceId | PeptideReference
Source = (
    ProteinForm
    | Reading
    | Forecast
    | AlignedRow
    | PublishedScore
    | MapRevision
    | PeptideReference
)


@dataclass(frozen=True, slots=True)
class EvidenceUse:
    """One input considered by a result, including incompatible or partial evidence."""

    result_id: ResultId
    source: SourceKey
    role: str
    occurrence: str | None = None


@dataclass(frozen=True, slots=True)
class EvidenceIndex:
    """A read-only view in supplied order. Scientific outcomes stay on each result."""

    results: Mapping[ResultId, StudyResult]
    sources: Mapping[SourceKey, Source]
    uses: tuple[EvidenceUse, ...]

    def uses_of(self, source: SourceKey) -> tuple[EvidenceUse, ...]:
        """Return every use, including multiple placements in one result."""
        if source not in self.sources:
            raise KeyError(source)
        return tuple(use for use in self.uses if use.source == source)

    def sources_for(self, result_id: ResultId) -> tuple[SourceKey, ...]:
        """Return distinct source keys in order of first use within this result."""
        if result_id not in self.results:
            raise KeyError(result_id)
        return tuple(
            dict.fromkeys(u.source for u in self.uses if u.result_id == result_id)
        )


def _observation_inputs(scope, observation, role):
    form = observation.form
    yield SourceId(scope, "form", form.form_id), form, role, None
    reading = observation.reading
    if reading is not None:
        yield SourceId(scope, "reading", reading.source), reading, role, None


def _inputs(entry):
    result = entry.result
    scope = entry.source_scope or entry.identity.run_id
    if isinstance(result, MappedForms):
        result = result.comparison
    if isinstance(result, FormComparison):
        for role, form in (
            ("reference", result.reference),
            ("alternate", result.alternate),
        ):
            yield SourceId(scope, "form", form.form_id), form, role, None
    elif isinstance(result, Observation):
        yield from _observation_inputs(scope, result, "observed_form")
    elif isinstance(result, Contrast):
        yield from _observation_inputs(scope, result.reference, "reference")
        yield from _observation_inputs(scope, result.alternate, "alternate")
        forecast = result.forecast
        if forecast is not None:
            yield (
                SourceId(scope, "forecast", forecast.source),
                forecast,
                "direction",
                None,
            )
    elif isinstance(result, ReagentReview):
        yield from _observation_inputs(scope, result.whole, "whole_reagent")
        for placement, _ in result.placements:
            yield result.peptide, result.peptide, "placement", placement.occurrence
    elif isinstance(result, ConservationProfile):
        for row in result.rows:
            role = "reference" if row.occurrence_id == result.reference else "member"
            yield SourceId(scope, "aligned_row", row.occurrence_id), row, role, None
    elif isinstance(result, Review):
        for finding in result.findings:
            score = finding.prediction
            if score is None:
                continue
            occurrence = finding.occurrence
            key = SourceId(result.study_sha256, "prediction", occurrence)
            yield key, score, "prediction", occurrence
            if score.ordered_map_sha256 is not None and result.revision is not None:
                revision = result.revision
                key = SourceId(
                    result.study_sha256, "map_revision", revision.revision_id
                )
                yield key, revision, "position_map", occurrence
    else:
        raise TypeError(f"unsupported study result {type(result).__name__}")


def index_evidence(entries: Iterable[StudyResult]) -> EvidenceIndex:
    """Bind results and their inputs, rejecting conflicting source and revision IDs.

    The input is a closed set of local results, in any order. References to
    PeptideMT remain external. No provider calls, file reads or inference occur.
    """
    results, sources, uses = {}, {}, []
    for entry in entries:
        if not isinstance(entry, StudyResult):
            raise TypeError("expected a StudyResult")
        key = entry.identity
        if key in results:
            raise ValueError(f"duplicate result {key}")
        results[key] = entry
        for ref, payload, role, occurrence in _inputs(entry):
            if ref in sources and sources[ref] != payload:
                raise ValueError(f"conflicting evidence for {ref}")
            sources.setdefault(ref, payload)
            uses.append(EvidenceUse(key, ref, role, occurrence))

    revisions = TopologicalSorter()
    for key, entry in results.items():
        parent = entry.revises
        if parent is not None:
            if parent not in results:
                raise ValueError(f"{key} revises missing result {parent}")
            if type(results[parent].result) is not type(entry.result):
                raise ValueError(f"{key} revises a different kind of result")
            revisions.add(key, parent)
    try:
        revisions.prepare()
    except CycleError as exc:
        raise ValueError("cyclic result revisions") from exc
    return EvidenceIndex(
        MappingProxyType(results), MappingProxyType(sources), tuple(uses)
    )
