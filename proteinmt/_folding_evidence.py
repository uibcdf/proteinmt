"""Review folding observations on declared forms and individual substitutions."""

from dataclasses import dataclass
from math import isfinite
from numbers import Real

from proteinmt._display import _summary
from proteinmt._measurements import _REVERSE_RELATION, _scalar_quantity
from proteinmt._sequence import RESOLVED_SYMBOLS
from proteinmt.variant import (
    Contrast,
    FormComparison,
    ProteinForm,
    Reading,
    Readout,
    compare_forms,
    review_contrast,
)


def _substitution(forms):
    """Check for one resolved substitution and any other declared differences."""
    issues = list(forms.sequence_only_issues)
    position = None
    a, b = forms.reference.sequence, forms.alternate.sequence
    if a is not None and b is not None:
        if any(symbol not in RESOLVED_SYMBOLS for symbol in a + b):
            issues.append("unresolved_sequence")
        elif len(a) != len(b):
            issues.append("different_length")
        else:
            changed = [i for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y]
            if len(changed) == 1:
                position = changed[0]
            elif changed:
                issues.append("multiple_substitutions")
    return position, issues


@dataclass(frozen=True, slots=True)
class FoldedFractionChange:
    """The original form contrast and limits on interpreting it at one position."""

    contrast: Contrast
    reference_position: int | None
    issues: tuple[str, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.forms.reference.form_id,
            alternate=self.forms.alternate.form_id,
            reference_position=self.reference_position,
            delta=self.delta,
            issues=self.issues,
        )

    @property
    def forms(self) -> FormComparison:
        return self.contrast.forms

    @property
    def delta(self) -> float | None:
        """Alternate minus reference folded fraction on the same assay scale."""
        return None if self.issues else self.contrast.difference

    def crosses_below(self, minimum_fraction: float) -> bool | None:
        """Does this observation cross a study-supplied folded-fraction floor?"""
        if (
            isinstance(minimum_fraction, bool)
            or not isinstance(minimum_fraction, Real)
            or not 0 <= minimum_fraction <= 1
        ):
            raise ValueError("minimum_fraction must be between zero and one")
        if self.delta is None:
            return None
        return (
            self.contrast.alternate.value
            < minimum_fraction
            <= self.contrast.reference.value
        )


def review_folded_fraction(
    reference: ProteinForm,
    alternate: ProteinForm,
    *,
    readout: Readout,
    reference_reading: Reading | None,
    alternate_reading: Reading | None,
) -> FoldedFractionChange:
    """Review an existing pair of measurements under a single study definition.

    A resolved site requires two complete, equally long, ungapped sequences
    with one declared substitution. The difference also requires compatible
    background, processing, chemical state, assay, conditions and readings.
    Retain the original observations even when no site comparison is possible.
    """
    contrast = review_contrast(
        reference,
        alternate,
        readout=readout,
        reference_reading=reference_reading,
        alternate_reading=alternate_reading,
    )
    position, issues = _substitution(contrast.forms)
    if (readout.endpoint, readout.scale) != ("folded_fraction", "fraction"):
        issues.append("not_folded_fraction")
    for side, observation in (
        ("reference", contrast.reference),
        ("alternate", contrast.alternate),
    ):
        issues.extend(f"{side}_{reason}" for reason in observation.issues)
        if observation.value is not None and not 0 <= observation.value <= 1:
            issues.append(f"{side}_fraction_out_of_range")
    return FoldedFractionChange(contrast, position, tuple(issues))


@dataclass(frozen=True, slots=True)
class FoldingDDG:
    """One reported difference at whole-form and single-substitution scope.

    Read form_value with form_relation for the two documented forms.
    The stricter value and relation additionally require one resolved
    substitution with matching background, processing and chemical state.
    Both views use folding, alternate minus reference, in kJ/mol.
    """

    forms: FormComparison
    reference_position: int | None
    source: str
    kind: str
    states: str | None
    conditions: str | None
    process: str | None
    order: str | None
    reported_value: object | None
    reported_relation: str
    value: object | None
    relation: str | None
    issues: tuple[str, ...]
    reported_uncertainty: object | None = None
    uncertainty: object | None = None
    uncertainty_definition: str | None = None
    form_value: object | None = None
    form_relation: str | None = None
    form_issues: tuple[str, ...] = ()

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.forms.reference.form_id,
            alternate=self.forms.alternate.form_id,
            kind=self.kind,
            form_relation=self.form_relation,
            form_value=self.form_value,
            form_issues=self.form_issues,
            reference_position=self.reference_position,
            relation=self.relation,
            value=self.value,
            issues=self.issues,
            uncertainty=self.uncertainty,
            uncertainty_definition=self.uncertainty_definition,
        )

    def comparison_issues(self, other: "FoldingDDG") -> tuple[str, ...]:
        """Identify barriers to comparing two single-substitution reports."""
        return self._comparison_issues(other, whole_forms=False)

    def form_comparison_issues(self, other: "FoldingDDG") -> tuple[str, ...]:
        """Check two whole-form point reports for the same ordered pair."""
        return self._comparison_issues(other, whole_forms=True)

    def compare_prediction(
        self, prediction: "FoldingDDG"
    ) -> "FoldingPredictionComparison":
        """Compare a saved prediction to this measured single substitution.

        Require the same ordered forms, states and conditions. Report errors
        in kJ/mol for folding, alternate minus reference. A bound or missing
        context leaves the errors unavailable. The comparison does not
        establish independence or combine the two reported uncertainties.
        """
        issues = self._comparison_issues(prediction, whole_forms=False, forecast=True)
        signed = baseline = None
        if not issues:
            from proteinmt._providers import quantities

            puw = quantities()
            observed = float(puw.get_value(self.value, to_unit="kJ/mol"))
            estimated = float(puw.get_value(prediction.value, to_unit="kJ/mol"))
            error = estimated - observed
            if not isfinite(error):
                raise ValueError("nonfinite folding prediction error")
            signed = puw.quantity(error, "kJ/mol")
            baseline = puw.quantity(abs(observed), "kJ/mol")
        return FoldingPredictionComparison(self, prediction, issues, signed, baseline)

    def _comparison_issues(self, other, *, whole_forms, forecast=False):
        if not isinstance(other, FoldingDDG):
            raise TypeError("expected a reviewed FoldingDDG")
        issues = []
        for side, record in (("first", self), ("second", other)):
            reasons = record.form_issues if whole_forms else record.issues
            issues.extend(f"{side}_{item}" for item in reasons)
            if (
                forecast
                and not reasons
                and (
                    record.reference_position is None
                    or record.value is None
                    or record.relation is None
                )
            ):
                issues.append(f"{side}_incomplete_record")
        if self.forms != other.forms:
            issues.append("different_forms")
        for field in ("states", "conditions"):
            a, b = getattr(self, field), getattr(other, field)
            if a is not None and b is not None and a != b:
                issues.append(f"different_{field}")
        if forecast:
            if self.kind != "measurement":
                issues.append("expected_measurement")
            if other.kind != "prediction":
                issues.append("expected_prediction")
            if self.reference_position != other.reference_position:
                issues.append("different_position")
        elif self.kind != other.kind:
            issues.append("different_kind")
        if any(
            r.reported_relation != "=" or (forecast and r.relation not in (None, "="))
            for r in (self, other)
        ):
            issues.append("bounded_value")
        return tuple(issues)


@dataclass(frozen=True, slots=True)
class FoldingPredictionComparison:
    """A retrospective error and the absolute error for a zero-change estimate."""

    measurement: FoldingDDG
    prediction: FoldingDDG
    issues: tuple[str, ...]
    signed_error: object | None
    zero_change_error: object | None

    @property
    def absolute_error(self) -> object | None:
        """Magnitude of the prediction error, including an exact zero."""
        return None if self.signed_error is None else abs(self.signed_error)


def _molar_energy(value):
    return _scalar_quantity(value, "kJ/mol", "molar free energy")


def review_folding_ddg(
    reference: ProteinForm,
    alternate: ProteinForm,
    *,
    source: str,
    kind: str,
    states: str | None,
    conditions: str | None,
    process: str | None,
    order: str | None,
    value,
    relation: str = "=",
    uncertainty=None,
    uncertainty_definition: str | None = None,
) -> FoldingDDG:
    """Normalize a supplied molar free-energy difference, including a bound.

    The caller identifies the original states, conditions and report. A
    positive normalized value means less favorable folding of the alternate.
    A difference between two fully described forms may be available even
    when the forms have identical sequences and distinct chemical states.
    A bound remains a bound. This operation never estimates an energy.
    """
    forms = compare_forms(reference, alternate)
    position, site_issues = _substitution(forms)
    form_issues = [f"unknown_{field}" for field in forms.unresolved]
    if "unresolved_sequence" in site_issues:
        form_issues.append("unresolved_sequence")
    if not forms.differences and not form_issues:
        form_issues.append("indistinguishable_forms")
    issues = []
    if not isinstance(source, str) or not source.strip():
        raise ValueError("source must identify the measurement or prediction")
    if kind not in ("measurement", "prediction"):
        raise ValueError("kind must be measurement or prediction")
    if process not in ("folding", "unfolding", None):
        raise ValueError("process must be folding, unfolding or unknown")
    if order not in ("alternate_minus_reference", "reference_minus_alternate", None):
        raise ValueError("specify the subtraction order or supply None")
    if relation not in _REVERSE_RELATION:
        raise ValueError("unsupported energy relation")
    for field, supplied in (
        ("states", states),
        ("conditions", conditions),
        ("process", process),
        ("order", order),
    ):
        if supplied is None:
            issues.append(f"unknown_{field}")
        elif not isinstance(supplied, str) or not supplied.strip():
            raise ValueError(f"{field} must be nonblank text or None")

    normalized = bound = magnitude = None
    if uncertainty is not None:
        from proteinmt._providers import quantities

        puw = quantities()
        magnitude = _molar_energy(uncertainty)
        if puw.get_value(magnitude, to_unit="kJ/mol") < 0:
            raise ValueError("uncertainty must be nonnegative")
    if uncertainty_definition is not None and (
        not isinstance(uncertainty_definition, str)
        or not uncertainty_definition.strip()
    ):
        raise ValueError("uncertainty_definition must be nonblank text or None")
    if value is None:
        issues.append("missing_value")
    else:
        quantity = _molar_energy(value)
        if not issues and not form_issues:
            reverse = (process == "unfolding") != (order == "reference_minus_alternate")
            normalized = -quantity if reverse else quantity
            bound = _REVERSE_RELATION[relation] if reverse else relation

    return FoldingDDG(
        forms=forms,
        reference_position=position,
        source=source,
        kind=kind,
        states=states,
        conditions=conditions,
        process=process,
        order=order,
        reported_value=value,
        reported_relation=relation,
        value=None if site_issues else normalized,
        relation=None if site_issues else bound,
        issues=tuple(site_issues + issues),
        reported_uncertainty=uncertainty,
        uncertainty=magnitude,
        uncertainty_definition=uncertainty_definition,
        form_value=normalized,
        form_relation=bound,
        form_issues=tuple(form_issues + issues),
    )
