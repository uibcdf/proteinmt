"""Compare supplied protein forms and review readings on one dimensionless scale."""

from dataclasses import dataclass, field
from datetime import date
from math import isfinite
from typing import Literal

from proteinmt._display import _summary
from proteinmt._sequence import RESOLVED_SYMBOLS
from proteinmt.characterization import PositionEvidence

__all__ = [
    "Contrast",
    "Forecast",
    "FormComparison",
    "Observation",
    "ProteinForm",
    "ProteoformComparison",
    "Reading",
    "Readout",
    "SequenceChange",
    "compare_forms",
    "compare_proteoforms",
    "review_contrast",
    "review_observation",
]

_FORM_FIELDS = ("sequence", "background", "processing", "chemical_state")
_CONTEXT_FIELDS = ("assay", "endpoint", "conditions", "scale")


def _require_text(name, value):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be nonblank text")


@dataclass(frozen=True, slots=True)
class ProteinForm:
    """A versioned form ID, exact supplied letters and independently stated facts."""

    form_id: str
    sequence: str | None
    background: str | None
    processing: str | None
    chemical_state: str | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            form_id=self.form_id,
            length=None if self.sequence is None else len(self.sequence),
            background=self.background,
            processing=self.processing,
            chemical_state=self.chemical_state,
        )

    def __post_init__(self):
        _require_text("form_id", self.form_id)
        for name in _FORM_FIELDS:
            if getattr(self, name) is not None:
                _require_text(name, getattr(self, name))


@dataclass(frozen=True, slots=True)
class FormComparison:
    reference: ProteinForm
    alternate: ProteinForm
    differences: tuple[str, ...]
    unresolved: tuple[str, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.reference.form_id,
            alternate=self.alternate.form_id,
            differences=self.differences,
            unresolved=self.unresolved,
        )

    @property
    def sequence_only_issues(self) -> tuple[str, ...]:
        """Why sequence cannot be called the only declared difference.

        An empty tuple concerns the four supplied fields alone. It establishes
        neither a single changed site nor a cause for a measured difference.
        """
        issues = []
        if "sequence" not in self.differences and "sequence" not in self.unresolved:
            issues.append("same_sequence")
        issues.extend("different_" + k for k in self.differences if k != "sequence")
        issues.extend("unknown_" + k for k in self.unresolved)
        return tuple(issues)


def compare_forms(reference: ProteinForm, alternate: ProteinForm) -> FormComparison:
    """Compare declared facts only. An unknown on either side stays unresolved."""
    if not isinstance(reference, ProteinForm) or not isinstance(alternate, ProteinForm):
        raise TypeError("reference and alternate must be ProteinForm records")
    if reference.form_id == alternate.form_id:
        raise ValueError("supply distinct reference and alternate form IDs")
    differences, unresolved = [], []
    for name in _FORM_FIELDS:
        left, right = getattr(reference, name), getattr(alternate, name)
        if left is None or right is None:
            unresolved.append(name)
        elif left != right:
            differences.append(name)
    return FormComparison(reference, alternate, tuple(differences), tuple(unresolved))


@dataclass(frozen=True, slots=True)
class SequenceChange:
    """One supported difference with zero-based half-open spans on both forms."""

    kind: Literal["substitution", "deletion", "insertion"]
    reference_span: tuple[int, int]
    alternate_span: tuple[int, int]
    reference_letters: str
    alternate_letters: str


def _check_map(mapping, source, target):
    if mapping.query_indices != tuple(range(len(source))) or (
        mapping.selected_reference_indices != tuple(range(len(target)))
    ):
        raise ValueError("MolSysMT changed a complete proteoform axis")
    previous = -1
    for i, (j, status) in enumerate(
        zip(mapping.reference_indices, mapping.pair_status, strict=True)
    ):
        if j is None:
            if status not in ("gap", "ambiguous", "unresolved"):
                raise ValueError("unexpected MolSysMT correspondence status")
            continue
        expected = "identical" if source[i] == target[j] else "substitution"
        if j <= previous or status != expected:
            raise ValueError("inconsistent MolSysMT proteoform correspondence")
        previous = j


def _changes(reference, alternate, forward, reverse):
    """Interpret consecutive invariant pairs. Never choose among alternative maps."""
    left = right = 0
    for i, j in enumerate((*forward.reference_indices, len(alternate))):
        if j is None:
            continue
        # A one-sided interval between invariant pairs has an exact boundary
        # on the opposite form. Two nonempty intervals may contain a repeat.
        if left < i and right == j:
            if any(s != "gap" for s in forward.pair_status[left:i]):
                raise ValueError("inconsistent deletion interval in MolSysMT maps")
            letters = reference[left:i]
            if set(letters) <= RESOLVED_SYMBOLS:
                yield SequenceChange("deletion", (left, i), (j, j), letters, "")
        elif right < j and left == i:
            if any(s != "gap" for s in reverse.pair_status[right:j]):
                raise ValueError("inconsistent insertion interval in MolSysMT maps")
            letters = alternate[right:j]
            if set(letters) <= RESOLVED_SYMBOLS:
                yield SequenceChange("insertion", (i, i), (right, j), "", letters)
        elif left < i and right < j and "ambiguous" not in forward.pair_status[left:i]:
            raise ValueError("unexplained unpaired interval in MolSysMT maps")
        if i < len(reference) and forward.pair_status[i] == "substitution":
            if reference[i] in RESOLVED_SYMBOLS and alternate[j] in RESOLVED_SYMBOLS:
                yield SequenceChange(
                    "substitution", (i, i + 1), (j, j + 1), reference[i], alternate[j]
                )
        left, right = i + 1, j + 1


@dataclass(frozen=True, slots=True)
class ProteoformComparison:
    """Declared context, reciprocal MolSysMT maps and supported sequence changes."""

    forms: FormComparison
    reference_to_alternate: PositionEvidence | None
    alternate_to_reference: PositionEvidence | None
    max_alignment_cells: int | None
    changes: tuple[SequenceChange, ...] = field(init=False)
    issues: tuple[str, ...] = field(init=False)

    def __post_init__(self):
        if self.forms != compare_forms(self.forms.reference, self.forms.alternate):
            raise ValueError("inconsistent form comparison")
        ref, alt = self.forms.reference.sequence, self.forms.alternate.sequence
        forward, reverse = self.reference_to_alternate, self.alternate_to_reference
        issues = []
        changes = ()
        if ref is None or alt is None:
            if forward is not None or reverse is not None:
                raise ValueError("cannot map an unknown sequence")
            issues.append("unknown_sequence")
        else:
            if forward is None or reverse is None:
                raise ValueError("expected two complete MolSysMT maps")
            _check_map(forward, ref, alt)
            _check_map(reverse, alt, ref)
            if (forward.method, forward.status, forward.stop_reason) != (
                reverse.method,
                reverse.status,
                reverse.stop_reason,
            ):
                raise ValueError("inconsistent MolSysMT evaluation status")
            if forward.status != "evaluated":
                issues.append(forward.stop_reason)
            else:
                for first, other in ((forward, reverse), (reverse, forward)):
                    for i, j in enumerate(first.reference_indices):
                        if j is not None and other.reference_indices[j] != i:
                            raise ValueError("MolSysMT maps are not reciprocal")
                if (
                    "ambiguous" in forward.pair_status
                    or "ambiguous" in reverse.pair_status
                ):
                    issues.append("ambiguous_correspondence")
                if set(ref + alt).difference(RESOLVED_SYMBOLS):
                    issues.append("unresolved_sequence")
                changes = tuple(_changes(ref, alt, forward, reverse))
        object.__setattr__(self, "issues", tuple(issues))
        object.__setattr__(self, "changes", changes)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.forms.reference.form_id,
            alternate=self.forms.alternate.form_id,
            changes=len(self.changes),
            issues=self.issues,
        )


def compare_proteoforms(
    reference: ProteinForm,
    alternate: ProteinForm,
    *,
    max_alignment_cells: int | None = None,
) -> ProteoformComparison:
    """Describe supported differences between two complete supplied sequences.

    MolSysMT evaluates all optimal global alignments with its default
    scoring profile and penalized ends. Each map retains the original
    sequence positions. An insertion has an empty reference span and a
    deletion an empty alternate span. Inspect issues before treating the
    changes as exhaustive. Processing and chemistry stay on forms.
    """
    from proteinmt._variant_arguments import proteoform_request

    forms, budget = proteoform_request(reference, alternate, max_alignment_cells)
    if reference.sequence is None or alternate.sequence is None:
        return ProteoformComparison(forms, None, None, budget)

    from proteinmt._providers import molecular_tools

    msm = molecular_tools()
    options = {} if budget is None else {"max_alignment_cells": budget}

    def mapping(source, target):
        report = msm.topology.get_invariant_sequence_pairs(
            "amino_acids_1:" + source.sequence,
            "amino_acids_1:" + target.sequence,
            scoring_profile="default",
            end_gap_policy="penalized",
            **options,
        )
        scoring = report["scoring"] or {}
        if report["status"] == "evaluated" and (
            scoring.get("mode") != "global"
            or scoring.get("scoring_profile") != "default"
            or scoring.get("end_gap_policy") != "penalized"
        ):
            raise ValueError("unexpected MolSysMT alignment policy")
        return PositionEvidence.from_report(report), report["max_alignment_cells"]

    forward, limit = mapping(reference, alternate)
    reverse, second_limit = mapping(alternate, reference)
    if limit != second_limit or (budget is not None and limit != budget):
        raise ValueError("MolSysMT changed the alignment cell budget")
    return ProteoformComparison(forms, forward, reverse, limit)


@dataclass(frozen=True, slots=True)
class Readout:
    """Exact study identifiers. A missing field cannot establish compatibility."""

    assay: str | None
    endpoint: str | None
    conditions: str | None
    scale: str | None

    def __post_init__(self):
        for name in _CONTEXT_FIELDS:
            if getattr(self, name) is not None:
                _require_text(name, getattr(self, name))

    def issues_with(self, other):
        for name in _CONTEXT_FIELDS:
            expected, supplied = getattr(self, name), getattr(other, name)
            if expected is None or supplied is None:
                yield "unknown_" + name
            elif expected != supplied:
                yield "different_" + name


@dataclass(frozen=True, slots=True)
class Reading:
    source: str
    form_id: str
    readout: Readout
    value: float | None
    available_on: date | None

    def __post_init__(self):
        _require_text("source", self.source)
        _require_text("form_id", self.form_id)
        if not isinstance(self.readout, Readout):
            raise TypeError("expected a Readout")
        if self.value is not None and (
            type(self.value) not in (float, int) or not isfinite(self.value)
        ):
            raise ValueError("value must be a finite dimensionless number or None")
        if self.available_on is not None and type(self.available_on) is not date:
            raise TypeError("available_on must be a date or None")


@dataclass(frozen=True, slots=True)
class Forecast:
    """An archived direction for the alternate relative to the reference."""

    source: str
    method_revision: str
    reference_id: str
    alternate_id: str
    readout: Readout
    direction: Literal["increase", "decrease", "unchanged"]
    issued_on: date | None

    def __post_init__(self):
        for name in ("source", "method_revision", "reference_id", "alternate_id"):
            _require_text(name, getattr(self, name))
        if not isinstance(self.readout, Readout):
            raise TypeError("expected a Readout")
        if self.direction not in ("increase", "decrease", "unchanged"):
            raise ValueError("unknown forecast direction")
        if self.issued_on is not None and type(self.issued_on) is not date:
            raise TypeError("issued_on must be a date or None")


@dataclass(frozen=True, slots=True)
class Observation:
    form: ProteinForm
    readout: Readout
    reading: Reading | None
    issues: tuple[str, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            form=self.form.form_id,
            endpoint=self.readout.endpoint,
            value=self.value,
            issues=self.issues,
        )

    @property
    def value(self):
        return None if self.issues else self.reading.value


def review_observation(
    form: ProteinForm, readout: Readout, reading: Reading | None
) -> Observation:
    """Only a reading on the requested complete form can supply its value."""
    if not isinstance(form, ProteinForm) or not isinstance(readout, Readout):
        raise TypeError("expected a ProteinForm and a Readout")
    if reading is None:
        return Observation(form, readout, None, ("missing_reading",))
    if not isinstance(reading, Reading):
        raise TypeError("expected a Reading or None")
    issues = list(readout.issues_with(reading.readout))
    if reading.form_id != form.form_id:
        issues.append("different_form")
    if reading.value is None:
        issues.append("missing_value")
    return Observation(form, readout, reading, tuple(issues))


@dataclass(frozen=True, slots=True)
class Contrast:
    forms: FormComparison
    reference: Observation
    alternate: Observation
    difference: float | None
    forecast: Forecast | None
    forecast_issues: tuple[str, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.forms.reference.form_id,
            alternate=self.forms.alternate.form_id,
            endpoint=self.reference.readout.endpoint,
            difference=self.difference,
            reference_issues=self.reference.issues,
            alternate_issues=self.alternate.issues,
            agreement=self.agreement,
            forecast_issues=self.forecast_issues,
        )

    @property
    def agreement(self) -> bool | None:
        """Compare directions only for an earlier forecast on the same question."""
        if self.difference is None or self.forecast_issues:
            return None
        if self.difference == 0:
            return self.forecast.direction == "unchanged"
        return self.forecast.direction == (
            "increase" if self.difference > 0 else "decrease"
        )


def review_contrast(
    reference: ProteinForm,
    alternate: ProteinForm,
    *,
    readout: Readout,
    reference_reading: Reading | None,
    alternate_reading: Reading | None,
    forecast: Forecast | None = None,
) -> Contrast:
    """Subtract matched readings, then independently check a saved direction.

    The contrast describes complete forms. Neither causation, statistical
    significance nor predictive performance follows from this comparison.
    """
    forms = compare_forms(reference, alternate)
    left = review_observation(reference, readout, reference_reading)
    right = review_observation(alternate, readout, alternate_reading)
    delta = None
    if left.value is not None and right.value is not None:
        delta = right.value - left.value
        if not isfinite(delta):
            raise ValueError("nonfinite difference")

    issues = []
    if forecast is None:
        issues.append("missing_forecast")
    elif not isinstance(forecast, Forecast):
        raise TypeError("expected a Forecast or None")
    else:
        issues.extend(readout.issues_with(forecast.readout))
        if (forecast.reference_id, forecast.alternate_id) != (
            reference.form_id,
            alternate.form_id,
        ):
            issues.append("different_form_pair")
        if right.value is not None:
            if forecast.issued_on is None or alternate_reading.available_on is None:
                issues.append("unknown_chronology")
            elif forecast.issued_on >= alternate_reading.available_on:
                issues.append("forecast_not_earlier")
    return Contrast(forms, left, right, delta, forecast, tuple(issues))
