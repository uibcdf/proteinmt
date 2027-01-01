"""Compare two reported scalar properties under explicit experimental conditions."""

from dataclasses import dataclass, fields
from math import hypot, isfinite, sqrt
from numbers import Real
from typing import Literal

from proteinmt._display import _summary
from proteinmt._measurements import _REVERSE_RELATION, _scalar_quantity
from proteinmt._recording import _operation
from proteinmt.variant import FormComparison, ProteinForm, _require_text

_Endpoint = Literal["molar_energy", "transition_temperature", "molar_solubility"]
_Order = Literal["alternate_minus_reference", "reference_minus_alternate"]
_Relation = Literal["=", "<", "<=", ">", ">="]
_UNITS = {
    "molar_energy": "kJ/mol",
    "transition_temperature": "K",
    "molar_solubility": "mol/L",
}
_CONDITION_UNITS = {
    "temperature": "K",
    "ionic_strength": "mol/L",
    "concentration": "mol/L",
    "observation_time": "s",
}


@dataclass(frozen=True, slots=True, kw_only=True)
class AssayConditions:
    """Conditions of one measurement. None is unknown, 'not_applicable' is explicit.

    Use absolute temperatures, numeric pH, molar ionic strength and protein
    concentration, elapsed time, and study labels for buffer and cofactors.
    The assay identifier must cover any remaining protocol details.
    """

    temperature: object | None = None
    ph: float | Literal["not_applicable"] | None = None
    buffer: str | None = None
    ionic_strength: object | None = None
    concentration: object | None = None
    cofactors: str | None = None
    observation_time: object | None = None

    def __post_init__(self):
        for key in ("buffer", "cofactors"):
            if getattr(self, key) is not None:
                _require_text(key, getattr(self, key))
        if (
            self.ph is not None
            and not _inapplicable(self.ph)
            and (
                isinstance(self.ph, bool)
                or not isinstance(self.ph, Real)
                or not isfinite(self.ph)
            )
        ):
            raise ValueError("ph must be a finite number, 'not_applicable' or None")


def _inapplicable(value):
    return isinstance(value, str) and value == "not_applicable"


@dataclass(frozen=True, slots=True, kw_only=True)
class PropertyReading:
    """One measured value or limit, preserving its original units and source.

    The definition identifies the measured states and their order, transition
    criterion or solubility definition. Use a distinct source ID per reading.
    """

    source: str
    form: ProteinForm
    assay: str | None
    endpoint: _Endpoint
    definition: str | None
    conditions: AssayConditions
    value: object | None
    relation: _Relation = "="
    uncertainty: object | None = None
    uncertainty_definition: str | None = None

    def __post_init__(self):
        _require_text("source", self.source)
        if not isinstance(self.form, ProteinForm):
            raise TypeError("expected a ProteinForm for the measured form")
        if not isinstance(self.conditions, AssayConditions):
            raise TypeError("expected AssayConditions")
        if self.endpoint not in _UNITS:
            raise ValueError("unsupported property endpoint")
        if self.relation not in _REVERSE_RELATION:
            raise ValueError("unsupported property relation")
        for name in ("assay", "definition", "uncertainty_definition"):
            if getattr(self, name) is not None:
                _require_text(name, getattr(self, name))
        if self.value is None and self.uncertainty is not None:
            raise ValueError("uncertainty requires a reported value")


@dataclass(frozen=True, slots=True)
class PropertyComparison:
    """A signed difference or one-sided limit, with the original readings."""

    forms: FormComparison
    reference_reading: PropertyReading | None
    alternate_reading: PropertyReading | None
    order: _Order
    difference: object | None
    relation: _Relation | None
    issues: tuple[str, ...]
    correlation: float | None
    uncertainty: object | None
    uncertainty_issues: tuple[str, ...]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            order=self.order,
            relation=self.relation,
            difference=self.difference,
            issues=self.issues,
            uncertainty=self.uncertainty,
            uncertainty_issues=self.uncertainty_issues,
        )


def _physical(puw, value, unit, name, *, uncertainty=False):
    if unit == "K":
        # Absolute temperatures and intervals share dimensions. Check the
        # source unit before an affine conversion can erase that distinction.
        value = puw.ensure_quantity(value, standardized=False)
        if not puw.check(value, unit="K") and (
            uncertainty or not puw.check(value, unit="degC")
        ):
            raise ValueError(
                "use K for temperature intervals and K or degC for absolute temperatures"
            )
    result = _scalar_quantity(value, unit, name)
    amount = puw.get_value(result, to_unit=unit)
    if (uncertainty or unit != "kJ/mol") and amount < 0:
        raise ValueError(f"{name} must be nonnegative")
    return result


def _conditions(puw, reading, side, issues):
    prefix = f"{side}_" if side else ""
    checked = {}
    for field in fields(AssayConditions):
        key = field.name
        value = getattr(reading.conditions, key)
        if value is None:
            issues.append(f"{prefix}unknown_{key}")
        elif key in _CONDITION_UNITS and not _inapplicable(value):
            value = _physical(puw, value, _CONDITION_UNITS[key], key)
        checked[key] = value
    return checked


def _equal_condition(puw, key, left, right):
    if _inapplicable(left) or _inapplicable(right):
        return _inapplicable(left) and _inapplicable(right)
    if key in _CONDITION_UNITS:
        return puw.are_close(left, right, rtol=1e-12, atol=0)
    return left == right


def _difference_relation(alternate, reference):
    """Combine an alternate limit with the sign-reversed reference limit."""
    negative = _REVERSE_RELATION[reference]
    if alternate == "=":
        return negative
    if negative == "=":
        return alternate
    if alternate[0] != negative[0]:
        return None
    # A strict endpoint on either side makes the resulting bound strict.
    return alternate if alternate == negative else alternate[0]


def _read(puw, reading, form, side, issues):
    """Validate each supplied measurement even when its counterpart is missing."""
    prefix = f"{side}_" if side else ""
    if reading is None:
        issues.append(f"{prefix}missing_reading")
        return None, None, {}
    if reading.form != form:
        issues.append(f"{prefix}different_form")
    for name in ("assay", "definition"):
        if getattr(reading, name) is None:
            issues.append(f"{prefix}unknown_{name}")
    conditions = _conditions(puw, reading, side, issues)
    unit = _UNITS[reading.endpoint]
    value = uncertainty = None
    if reading.value is None:
        issues.append(f"{prefix}missing_value")
    else:
        quantity = _physical(puw, reading.value, unit, reading.endpoint)
        value = float(puw.get_value(quantity, to_unit=unit))
    if reading.uncertainty is not None:
        magnitude = _physical(
            puw, reading.uncertainty, unit, "uncertainty", uncertainty=True
        )
        uncertainty = float(puw.get_value(magnitude, to_unit=unit))
    return value, uncertainty, conditions


def _pair_issues(puw, first, second, left, right):
    if first.source == second.source:
        yield "repeated_source"
    for name in ("endpoint", "assay", "definition"):
        a, b = getattr(first, name), getattr(second, name)
        if a is not None and b is not None and a != b:
            yield "different_" + name
    for key, a in left.items():
        b = right[key]
        if a is not None and b is not None and not _equal_condition(puw, key, a, b):
            yield "different_" + key


def _combined_uncertainty(puw, first, second, a, b, correlation, unit):
    issues = []
    for side, reading in (("reference", first), ("alternate", second)):
        if reading.uncertainty is None:
            issues.append(f"{side}_missing_uncertainty")
        elif reading.uncertainty_definition != "standard_uncertainty":
            issues.append(f"{side}_not_standard_uncertainty")
    if correlation is None:
        issues.append("unknown_correlation")
    if issues:
        return None, tuple(issues)
    # Equivalent to sqrt(a**2 + b**2 - 2*r*a*b) without cancellation
    # of the squared terms near perfect positive correlation.
    r = float(correlation)
    magnitude = hypot(a - r * b, sqrt((1 - r) * (1 + r)) * b)
    if not isfinite(magnitude):
        raise ValueError("nonfinite combined uncertainty")
    return puw.quantity(magnitude, unit), ()


def compare_properties(
    reference: ProteinForm,
    alternate: ProteinForm,
    *,
    reference_reading: PropertyReading | None,
    alternate_reading: PropertyReading | None,
    order: _Order = "alternate_minus_reference",
    correlation: float | None = None,
    return_recorda: bool = False,
) -> PropertyComparison | tuple[PropertyComparison, object]:
    """Compare independently supplied measurements on two declared forms.

    Check each measured form against its requested form. Assay, endpoint,
    state definition and all applicable conditions must match. The difference
    uses kJ/mol, K or mol/L according to the endpoint. Always read relation
    with difference. Limits facing the same way give no difference bound.

    Only two point values with declared standard uncertainties and an explicit
    correlation support uncertainty propagation. No independence assumption
    or interpretation of the biological effect follows from the subtraction.
    """
    first, second = reference_reading, alternate_reading
    with _operation(
        "biophysics.compare_properties",
        "property_comparison",
        return_recorda,
        inputs=lambda: {
            "reference": reference.form_id
            if isinstance(reference, ProteinForm)
            else None,
            "alternate": alternate.form_id
            if isinstance(alternate, ProteinForm)
            else None,
            "reference_source": first.source
            if isinstance(first, PropertyReading)
            else None,
            "alternate_source": second.source
            if isinstance(second, PropertyReading)
            else None,
        },
        parameters={"order": order, "correlation": correlation},
        omit=("reference_reading", "alternate_reading"),
    ) as run:
        result = _compare(reference, alternate, first, second, order, correlation)
        if run is not None and run.captures_outputs:
            unit = _UNITS[first.endpoint] if result.difference is not None else None
            run.output(
                "comparison",
                {
                    "provider": "pyunitwizard",
                    "reference_endpoint": first.endpoint if first else None,
                    "alternate_endpoint": second.endpoint if second else None,
                    "relation": result.relation,
                    "unit": unit,
                    "issues": result.issues,
                    "uncertainty_issues": result.uncertainty_issues,
                    "uncertainty_propagated": result.uncertainty is not None,
                },
                structured=True,
            )
    return result if run is None else run.result(result)


def _compare(reference, alternate, first, second, order, correlation):
    from proteinmt.biophysics._property_arguments import property_request

    forms = property_request(reference, alternate, first, second, order, correlation)

    from proteinmt._providers import quantities

    puw = quantities()
    issues = []
    a, ua, left = _read(puw, first, reference, "reference", issues)
    b, ub, right = _read(puw, second, alternate, "alternate", issues)
    if first is not None and second is not None:
        issues.extend(_pair_issues(puw, first, second, left, right))

    relation = difference = uncertainty = None
    uncertainty_issues = ("no_difference",)
    if not issues:
        relation = _difference_relation(second.relation, first.relation)
        if relation is None:
            issues.append("unbounded_difference")
        else:
            delta = b - a
            if not isfinite(delta):
                raise ValueError("nonfinite property difference")
            if order == "reference_minus_alternate":
                delta = -delta
                relation = _REVERSE_RELATION[relation]
            unit = _UNITS[first.endpoint]
            difference = puw.quantity(delta, unit)
            if relation == "=":
                uncertainty, uncertainty_issues = _combined_uncertainty(
                    puw, first, second, ua, ub, correlation, unit
                )
            else:
                uncertainty_issues = ("bounded_difference",)
    return PropertyComparison(
        forms,
        first,
        second,
        order,
        difference,
        relation,
        tuple(issues),
        correlation,
        uncertainty,
        uncertainty_issues,
    )
