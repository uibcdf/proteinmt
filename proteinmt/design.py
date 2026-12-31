"""Assess a supplied proposal against individual, explicitly stated requirements."""

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, fields
from math import isfinite
from typing import Literal

from proteinmt._display import _summary
from proteinmt._peptide_product import (
    PeptidePlacement,
    PeptideProductReview,
    PeptideReference,
    review_peptide_product,
)
from proteinmt._recording import _operation
from proteinmt._sequence import _check_interval, _check_reference_sequence
from proteinmt.biophysics import AssayConditions, PropertyComparison
from proteinmt.biophysics._properties import _UNITS, _conditions, _equal_condition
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
    "DesignAttempt",
    "DesignBrief",
    "DesignCandidate",
    "DesignRequirement",
    "PeptidePlacement",
    "PeptideProductReview",
    "PeptideReference",
    "review_peptide_product",
    "PropertyRequirement",
    "RequirementAssessment",
    "RequirementCheck",
    "assess_design",
]

_Evidence = ProteoformComparison | Contrast | Observation | PropertyComparison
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


@dataclass(frozen=True, slots=True, kw_only=True)
class PropertyRequirement:
    """A limit on a measured candidate-minus-parent difference with physical units."""

    requirement_id: str
    criterion: Literal["at_least", "at_most"]
    endpoint: str
    assay: str
    definition: str
    conditions: AssayConditions
    threshold: object
    exclusion_reason: str | None = None

    def __post_init__(self):
        for name in ("requirement_id", "assay", "definition"):
            _require_text(name, getattr(self, name))
        if self.exclusion_reason is not None:
            _require_text("exclusion_reason", self.exclusion_reason)
        if self.criterion not in ("at_least", "at_most") or self.endpoint not in _UNITS:
            raise ValueError("expected a property endpoint and a one-sided criterion")
        if not isinstance(self.conditions, AssayConditions):
            raise TypeError("expected AssayConditions")
        if self.threshold is None or isinstance(self.threshold, (int, float)):
            raise ValueError("a property threshold requires explicit units")

    @property
    def _evidence_type(self):
        return PropertyComparison


@dataclass(frozen=True, slots=True)
class DesignBrief:
    """The versioned scientific question. None explicitly denotes no parent."""

    brief_id: str
    purpose: str
    parent: ProteinForm | None
    requirements: tuple[DesignRequirement | PropertyRequirement, ...]

    def __post_init__(self):
        _require_text("brief_id", self.brief_id)
        _require_text("purpose", self.purpose)
        if self.parent is not None and not isinstance(self.parent, ProteinForm):
            raise TypeError("expected a parent ProteinForm or None")
        rules = tuple(self.requirements)
        if not all(
            isinstance(r, (DesignRequirement, PropertyRequirement)) for r in rules
        ):
            raise TypeError("expected DesignRequirement records")
        if not rules or len({r.requirement_id for r in rules}) != len(rules):
            raise ValueError("supply requirements with distinct identifiers")
        for rule in rules:
            if rule._evidence_type is not Observation and self.parent is None:
                raise ValueError("relative requirements need a parent")
            if isinstance(rule, DesignRequirement) and rule.region is not None:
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


@dataclass(frozen=True, slots=True, kw_only=True)
class DesignAttempt:
    """An archived attempt under one brief and plan, including unsuccessful work."""

    attempt_id: str
    brief_id: str
    plan_id: str
    source: str
    outcome: Literal["candidate", "failed", "interrupted", "no_candidate"]
    candidate_id: str | None = None
    reason: str | None = None

    def __post_init__(self):
        for name in ("attempt_id", "brief_id", "plan_id", "source"):
            _require_text(name, getattr(self, name))
        if self.outcome not in ("candidate", "failed", "interrupted", "no_candidate"):
            raise ValueError("unknown attempt outcome")
        if (self.outcome == "candidate") != (self.candidate_id is not None):
            raise ValueError("only a candidate outcome requires a candidate ID")
        for name in ("candidate_id", "reason"):
            if getattr(self, name) is not None:
                _require_text(name, getattr(self, name))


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

    requirement: DesignRequirement | PropertyRequirement
    status: _Status
    checks: tuple[RequirementCheck, ...]
    issues: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class DesignAssessment:
    """One review of a fixed candidate under a particular brief revision."""

    candidate: DesignCandidate
    brief: DesignBrief
    requirements: tuple[RequirementAssessment, ...]
    attempts: tuple[DesignAttempt, ...] = ()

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
            attempts=len(self.attempts),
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


def _property_check(rule, item):
    from proteinmt._measurements import _scalar_quantity
    from proteinmt._providers import quantities

    puw = quantities()
    unit = _UNITS[rule.endpoint]
    if unit == "K":
        raw = puw.ensure_quantity(rule.threshold, standardized=False)
        if not puw.check(raw, unit="K"):
            raise ValueError("use K for a temperature difference")
    threshold = _scalar_quantity(rule.threshold, unit, "property threshold")
    issues = list(item.issues)
    if item.order != "alternate_minus_reference":
        issues.append("different_order")
    if not issues:
        reading = item.reference_reading
        for name in ("endpoint", "assay", "definition"):
            if getattr(rule, name) != getattr(reading, name):
                issues.append("different_" + name)
        requested = _conditions(puw, rule, "requirement", issues)
        observed = _conditions(puw, reading, "reference", issues)
        for name, value in requested.items():
            if value is not None and not _equal_condition(
                puw, name, value, observed[name]
            ):
                issues.append("different_" + name)
    if issues:
        return RequirementCheck(item, "unevaluated", tuple(issues))
    value = puw.get_value(item.difference, to_unit=unit)
    target = puw.get_value(threshold, to_unit=unit)
    if rule.criterion == "at_least":
        if value >= target and item.relation in ("=", ">", ">="):
            return RequirementCheck(item, "satisfied")
        if (value < target and item.relation in ("=", "<", "<=")) or (
            value == target and item.relation == "<"
        ):
            return RequirementCheck(item, "violated")
    else:
        if value <= target and item.relation in ("=", "<", "<="):
            return RequirementCheck(item, "satisfied")
        if (value > target and item.relation in ("=", ">", ">=")) or (
            value == target and item.relation == ">"
        ):
            return RequirementCheck(item, "violated")
    return RequirementCheck(item, "unevaluated", ("inconclusive_bound",))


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
        if isinstance(item, PropertyComparison):
            return _property_check(rule, item)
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


def _design_inputs(candidate, brief, attempts):
    data = {
        "brief": brief.brief_id if isinstance(brief, DesignBrief) else None,
        "candidate": candidate.candidate_id
        if isinstance(candidate, DesignCandidate)
        else None,
    }
    # Keep the input policy in control of all identifiers. Do not exhaust an iterator.
    if type(attempts) in (tuple, list) and len(attempts) <= 32:
        data.update(
            {
                f"attempt_{i}": a.attempt_id
                for i, a in enumerate(attempts)
                if isinstance(a, DesignAttempt)
            }
        )
    else:
        data["attempt_ids_omitted"] = True
    if isinstance(brief, DesignBrief) and len(brief.requirements) <= 16:
        data.update(
            {
                f"requirement_{i}": r.requirement_id
                for i, r in enumerate(brief.requirements)
            }
        )
    else:
        data["requirement_ids_omitted"] = True
    return data


def _criteria(brief):
    """Use bounded scalar parameters. Recorda omits opaque quantity objects."""
    data = {"decision": "per_requirement"}
    if not isinstance(brief, DesignBrief):
        return data
    for i, rule in enumerate(brief.requirements):
        details = {
            "criterion": rule.criterion,
            "threshold": rule.threshold,
            "exclusion": rule.exclusion_reason,
        }
        if isinstance(rule, PropertyRequirement):
            details.update(
                endpoint=rule.endpoint,
                assay=rule.assay,
                definition=rule.definition,
                comparison_unit=_UNITS[rule.endpoint],
            )
            details.update(
                {
                    f.name: getattr(rule.conditions, f.name)
                    for f in fields(AssayConditions)
                }
            )
        elif rule.region is not None:
            details.update(start=rule.region[0], stop=rule.region[1])
        else:
            details.update(
                {f.name: getattr(rule.readout, f.name) for f in fields(Readout)}
            )
        if len(data) + len(details) > 64:
            return {"decision": "per_requirement", "criteria_omitted": True}
        data.update({f"rule_{i}_{name}": value for name, value in details.items()})
    return data


def assess_design(
    candidate: DesignCandidate,
    *,
    brief: DesignBrief,
    evidence: Mapping[str, _Evidence | Iterable[_Evidence]] | None = None,
    attempts: Iterable[DesignAttempt] = (),
    return_recorda: bool = False,
) -> DesignAssessment | tuple[DesignAssessment, object]:
    """Review a supplied proposal without generating candidates or predictions.

    Supply a proteoform comparison for a parent region, a measured contrast
    for a direction, an observation for an absolute threshold or a property
    comparison for a physical difference. Each requirement can have several
    records. Retain the complete attempt history for this brief, including
    attempts without a proposal. Only comparable observations decide a
    measured requirement. With return_recorda=True, also return the
    operation record. It summarizes dispositions and attempt counts.
    """
    with _operation(
        "design.assess_design",
        "design_assessment",
        return_recorda,
        inputs=lambda: _design_inputs(candidate, brief, attempts),
        parameters=_criteria(brief),
        omit=("evidence", "attempts"),
    ) as run:
        result = _assess_candidate(candidate, brief, evidence, attempts)
        if run is not None and run.captures_outputs:
            run.output(
                "assessment",
                {
                    "requirements": len(result.requirements),
                    "statuses": dict(Counter(r.status for r in result.requirements)),
                    "checks": sum(len(r.checks) for r in result.requirements),
                    "orders": dict(
                        Counter(
                            c.evidence.order
                            for r in result.requirements
                            for c in r.checks
                            if isinstance(c.evidence, PropertyComparison)
                        )
                    ),
                    "by_requirement": [
                        {
                            "status": r.status,
                            "checks": len(r.checks),
                            "issues": dict(
                                Counter(
                                    i
                                    for record in (r, *r.checks)
                                    for i in record.issues
                                )
                            ),
                        }
                        for r in result.requirements
                    ]
                    if len(result.requirements) <= 16
                    else None,
                    "attempt_outcomes": dict(
                        Counter(a.outcome for a in result.attempts)
                    ),
                    "assessed_candidate_attempts": sum(
                        a.candidate_id == candidate.candidate_id
                        for a in result.attempts
                    ),
                    "issues": dict(
                        Counter(
                            issue
                            for r in result.requirements
                            for entry in (r, *r.checks)
                            for issue in entry.issues
                        )
                    ),
                },
                structured=True,
            )
    return result if run is None else run.result(result)


def _assess_candidate(candidate, brief, evidence, attempts):
    from proteinmt._design_arguments import design_request

    records = design_request(candidate, brief, evidence)
    attempts = tuple(attempts)
    if not all(isinstance(a, DesignAttempt) for a in attempts):
        raise TypeError("expected DesignAttempt records")
    if any(a.brief_id != brief.brief_id for a in attempts):
        raise ValueError("attempt belongs to a different brief")
    if len({a.attempt_id for a in attempts}) != len(attempts):
        raise ValueError("duplicate attempt ID")
    return DesignAssessment(
        candidate,
        brief,
        tuple(
            _assess(rule, candidate, records.get(rule.requirement_id, ()))
            for rule in brief.requirements
        ),
        attempts,
    )
