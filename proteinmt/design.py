"""Assess a supplied proposal against individual, explicitly stated requirements."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from math import isfinite
from typing import Literal

from proteinmt._display import _summary
from proteinmt._sequence import _check_interval, _check_reference_sequence
from proteinmt.variant import (
    Contrast,
    Observation,
    ProteinForm,
    ProteoformComparison,
    Readout,
    SequenceChange,
    _require_text,
    compare_forms,
)

__all__ = [
    "DesignAssessment",
    "DesignBrief",
    "DesignCandidate",
    "DesignRequirement",
    "RequirementAssessment",
    "RequirementCheck",
    "assess_design",
]

_Evidence = ProteoformComparison | Contrast | Observation
_Direction = Literal["increase", "decrease", "unchanged"]
_Criterion = Literal["within_region", "at_least", "at_most"] | _Direction
_Status = Literal["satisfied", "violated", "unevaluated", "conflicting", "inapplicable"]


@dataclass(frozen=True, slots=True)
class DesignRequirement:
    """A parent interval, a measured direction or a dimensionless absolute limit."""

    requirement_id: str
    criterion: _Criterion
    readout: Readout | None = None
    threshold: float | None = None
    region: tuple[int, int] | None = None
    exclusion_reason: str | None = None

    def __post_init__(self):
        _require_text("requirement_id", self.requirement_id)
        if self.exclusion_reason is not None:
            _require_text("exclusion_reason", self.exclusion_reason)
        if self.criterion == "within_region":
            if not isinstance(self.region, tuple) or len(self.region) != 2:
                raise ValueError("supply a (start, stop) parent region")
            if self.readout is not None or self.threshold is not None:
                raise ValueError("a region requirement has no readout or threshold")
            return
        if self.criterion not in (
            "increase",
            "decrease",
            "unchanged",
            "at_least",
            "at_most",
        ):
            raise ValueError("unknown design criterion")
        if self.region is not None or not isinstance(self.readout, Readout):
            raise ValueError("supply a Readout and no region for a measurement")
        if self.criterion in ("at_least", "at_most"):
            if type(self.threshold) not in (int, float) or not isfinite(self.threshold):
                raise ValueError("expected a finite dimensionless threshold")
        elif self.threshold is not None:
            raise ValueError("a direction has no threshold")

    @property
    def _evidence_type(self):
        if self.criterion == "within_region":
            return ProteoformComparison
        return Observation if self.threshold is not None else Contrast


@dataclass(frozen=True, slots=True)
class DesignBrief:
    """The versioned scientific question. None explicitly denotes no parent."""

    brief_id: str
    purpose: str
    parent: ProteinForm | None
    requirements: tuple[DesignRequirement, ...]

    def __post_init__(self):
        _require_text("brief_id", self.brief_id)
        _require_text("purpose", self.purpose)
        if self.parent is not None and not isinstance(self.parent, ProteinForm):
            raise TypeError("expected a parent ProteinForm or None")
        rules = tuple(self.requirements)
        if not all(isinstance(r, DesignRequirement) for r in rules):
            raise TypeError("expected DesignRequirement records")
        if not rules or len({r.requirement_id for r in rules}) != len(rules):
            raise ValueError("supply requirements with distinct identifiers")
        for rule in rules:
            if rule._evidence_type is not Observation and self.parent is None:
                raise ValueError("relative requirements need a parent")
            if rule.region is not None:
                if self.parent.sequence is None:
                    raise ValueError("a region needs the parent sequence")
                _check_reference_sequence(self.parent.sequence)
                _check_interval(self.parent, *rule.region)
        object.__setattr__(self, "requirements", rules)


@dataclass(frozen=True, slots=True)
class DesignCandidate:
    """One supplied occurrence. The generation history may be unknown."""

    candidate_id: str
    form: ProteinForm
    parent: ProteinForm | None
    origin: str | None = None

    def __post_init__(self):
        _require_text("candidate_id", self.candidate_id)
        if not isinstance(self.form, ProteinForm):
            raise TypeError("expected a candidate ProteinForm")
        if self.parent is not None:
            compare_forms(self.parent, self.form)
        if self.origin is not None:
            _require_text("origin", self.origin)


@dataclass(frozen=True, slots=True)
class RequirementCheck:
    """One source result and its interpretation under the requested criterion."""

    evidence: _Evidence
    status: _Status
    issues: tuple[str, ...] = ()
    outside_changes: tuple[SequenceChange, ...] = ()


@dataclass(frozen=True, slots=True)
class RequirementAssessment:
    """Retain disagreements and unavailable observations in input order."""

    requirement: DesignRequirement
    status: _Status
    checks: tuple[RequirementCheck, ...]
    issues: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class DesignAssessment:
    """One review of a fixed candidate under a particular brief revision."""

    candidate: DesignCandidate
    brief: DesignBrief
    requirements: tuple[RequirementAssessment, ...]

    def for_requirement(self, requirement_id: str) -> RequirementAssessment:
        """Look up one finding by the brief's exact identifier."""
        for item in self.requirements:
            if item.requirement.requirement_id == requirement_id:
                return item
        raise KeyError(requirement_id)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            candidate=self.candidate.candidate_id,
            brief=self.brief.brief_id,
            statuses=tuple(r.status for r in self.requirements),
        )


def _region_check(rule, comparison):
    start, stop = rule.region
    issues = list(comparison.issues)
    for reason in comparison.forms.sequence_only_issues:
        if reason != "same_sequence" and reason not in issues:
            issues.append(reason)
    outside = []
    for change in comparison.changes:
        left, right = change.reference_span
        if left < start or right > stop:
            outside.append(change)
        elif left == right and left in (start, stop):
            # Neither adjacent region has exclusive ownership of its boundary.
            issues.append("insertion_at_boundary")
    if outside:
        return RequirementCheck(comparison, "violated", tuple(issues), tuple(outside))
    return RequirementCheck(
        comparison, "unevaluated" if issues else "satisfied", tuple(issues)
    )


def _check(rule, candidate, item):
    if rule.exclusion_reason is not None:
        return RequirementCheck(item, "inapplicable")
    if isinstance(item, Observation):
        if item.form != candidate.form:
            return RequirementCheck(item, "unevaluated", ("different_form",))
        issues = (*rule.readout.issues_with(item.readout), *item.issues)
        if issues:
            return RequirementCheck(item, "unevaluated", tuple(dict.fromkeys(issues)))
        met = (
            item.value >= rule.threshold
            if rule.criterion == "at_least"
            else item.value <= rule.threshold
        )
    else:
        if (item.forms.reference, item.forms.alternate) != (
            candidate.parent,
            candidate.form,
        ):
            return RequirementCheck(item, "unevaluated", ("different_forms",))
        if isinstance(item, ProteoformComparison):
            return _region_check(rule, item)
        issues = list(rule.readout.issues_with(item.reference.readout))
        for side, reading in (
            ("reference", item.reference),
            ("alternate", item.alternate),
        ):
            issues.extend(f"{side}_{reason}" for reason in reading.issues)
        if issues:
            return RequirementCheck(item, "unevaluated", tuple(issues))
        direction = (
            "unchanged"
            if item.difference == 0
            else ("increase" if item.difference > 0 else "decrease")
        )
        met = direction == rule.criterion
    return RequirementCheck(item, "satisfied" if met else "violated")


def _assess(rule, candidate, records):
    checks = tuple(_check(rule, candidate, item) for item in records)
    if rule.exclusion_reason is not None:
        return RequirementAssessment(
            rule, "inapplicable", checks, (rule.exclusion_reason,)
        )
    if not checks:
        return RequirementAssessment(rule, "unevaluated", (), ("missing_evidence",))
    directions = {check.status for check in checks} - {"unevaluated"}
    if len(directions) == 2:
        status = "conflicting"
    else:
        status = next(iter(directions), "unevaluated")
    return RequirementAssessment(rule, status, checks)


def assess_design(
    candidate: DesignCandidate,
    *,
    brief: DesignBrief,
    evidence: Mapping[str, _Evidence | Iterable[_Evidence]] | None = None,
) -> DesignAssessment:
    """Review a supplied proposal without generating candidates or predictions.

    Each requirement ID accepts a proteoform comparison for a parent region,
    a measured contrast for a direction, or a measured observation for an
    absolute threshold. Multiple records may be supplied. Only comparable
    observations decide a measured requirement. Keep all other records,
    including any earlier forecast, on the individual checks.
    """
    from proteinmt._design_arguments import design_request

    records = design_request(candidate, brief, evidence)
    return DesignAssessment(
        candidate,
        brief,
        tuple(
            _assess(rule, candidate, records.get(rule.requirement_id, ()))
            for rule in brief.requirements
        ),
    )
