"""Review supplied protein forms and readings on one dimensionless scale."""

from dataclasses import dataclass
from datetime import date
from math import isfinite
from typing import Literal

__all__ = [
    "Contrast",
    "Forecast",
    "FormComparison",
    "Observation",
    "ProteinForm",
    "Reading",
    "Readout",
    "compare_forms",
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
