"""Compare supplied protein forms and review readings on one dimensionless scale."""

from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass, field
from datetime import date
from math import isfinite
from typing import Literal

from proteinmt._display import _summary
from proteinmt._measurements import _uncertainty_issues
from proteinmt._recording import _operation, _source_inputs
from proteinmt._sequence import RESOLVED_SYMBOLS, _check_interval, _check_reference
from proteinmt.characterization import PositionEvidence

__all__ = [
    "Contrast",
    "FeaturePlacement",
    "Forecast",
    "ForecastReview",
    "FormComparison",
    "Observation",
    "ProteinForm",
    "ProteoformComparison",
    "ProteoformFeature",
    "Reading",
    "Readout",
    "SequenceChange",
    "VariantEffect",
    "VariantEffects",
    "VariantObservation",
    "assess_variant_effects",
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


@dataclass(frozen=True, slots=True)
class ProteoformFeature:
    """An independent source assertion on one exact form.

    Each zero-based half-open interval is an alternative localization of
    the same event. An empty tuple means an unlocalized report. Occupancy
    is the reported fraction for the event, never a probability per site.
    """

    form: ProteinForm
    source: str
    kind: Literal["isoform", "processing", "modification"]
    label: str
    intervals: tuple[tuple[int, int], ...] = ()
    occupancy: float | None = None

    def __post_init__(self):
        if not isinstance(self.form, ProteinForm):
            raise TypeError("expected a ProteinForm for each feature")
        _require_text("source", self.source)
        _require_text("label", self.label)
        if self.kind not in ("isoform", "processing", "modification"):
            raise ValueError("unknown proteoform feature kind")
        intervals = tuple((start, stop) for start, stop in self.intervals)
        if intervals:
            _check_reference(self.form)
            for start, stop in intervals:
                _check_interval(self.form, start, stop)
            if len(set(intervals)) != len(intervals):
                raise ValueError("expected distinct localization alternatives")
        object.__setattr__(self, "intervals", intervals)
        if self.occupancy is not None and (
            self.kind != "modification"
            or type(self.occupancy) not in (int, float)
            or not 0 <= self.occupancy <= 1
        ):
            raise ValueError("occupancy must be a modification fraction in [0, 1]")


@dataclass(frozen=True, slots=True)
class FeaturePlacement:
    """Correspondence on the other sequence without transferring the assertion."""

    feature: ProteoformFeature
    interval: tuple[int, int] | None
    other_form: ProteinForm
    other_positions: tuple[int | None, ...]
    pair_status: tuple[str, ...]
    issues: tuple[str, ...]


def _check_features(forms, features):
    for feature in features:
        if not isinstance(feature, ProteoformFeature):
            raise TypeError("expected ProteoformFeature records")
        if feature.form not in (forms.reference, forms.alternate):
            raise ValueError("feature must describe one of the exact compared forms")


def _place_features(comparison):
    forms = comparison.forms
    for feature in comparison.features:
        if feature.form == forms.reference:
            mapping, other = comparison.reference_to_alternate, forms.alternate
        else:
            mapping, other = comparison.alternate_to_reference, forms.reference
        if not feature.intervals:
            yield FeaturePlacement(feature, None, other, (), (), ("unlocalized",))
        for interval in feature.intervals:
            start, stop = interval
            issues = []
            if len(feature.intervals) > 1:
                issues.append("alternative_localization")
            if mapping is None or mapping.status != "evaluated":
                issues.append(
                    "unknown_sequence" if mapping is None else mapping.stop_reason
                )
                positions = (None,) * (stop - start)
                status = ("unresolved",) * (stop - start)
            else:
                positions = mapping.reference_indices[start:stop]
                status = mapping.pair_status[start:stop]
                issues.extend(dict.fromkeys(s for s in status if s != "identical"))
                if set(feature.form.sequence[start:stop]).difference(
                    RESOLVED_SYMBOLS
                ) or any(
                    j is not None and other.sequence[j] not in RESOLVED_SYMBOLS
                    for j in positions
                ):
                    issues.append("unresolved_sequence")
                if any(
                    a is not None and b is not None and b != a + 1
                    for a, b in zip(positions, positions[1:])
                ):
                    issues.append("discontinuous")
            yield FeaturePlacement(
                feature, interval, other, positions, status, tuple(issues)
            )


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
    features: tuple[ProteoformFeature, ...] = field(default=(), kw_only=True)
    feature_placements: tuple[FeaturePlacement, ...] = field(init=False)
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
        object.__setattr__(self, "features", tuple(self.features))
        _check_features(self.forms, self.features)
        object.__setattr__(self, "feature_placements", tuple(_place_features(self)))

    @property
    def substitution_issues(self) -> tuple[str, ...]:
        """Limits on a single substitution within the four declared form fields."""
        issues = [*self.forms.sequence_only_issues, *self.issues]
        if not issues and (
            len(self.changes) != 1 or self.changes[0].kind != "substitution"
        ):
            issues.append("no_single_substitution")
        return tuple(dict.fromkeys(issues))

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.forms.reference.form_id,
            alternate=self.forms.alternate.form_id,
            changes=len(self.changes),
            features=len(self.features),
            issues=self.issues,
        )


def compare_proteoforms(
    reference: ProteinForm,
    alternate: ProteinForm,
    *,
    features: Iterable[ProteoformFeature] = (),
    max_alignment_cells: int | None = None,
    return_recorda: bool = False,
) -> ProteoformComparison | tuple[ProteoformComparison, object]:
    """Describe supported differences between two complete supplied sequences.

    MolSysMT evaluates all optimal global alignments with its default
    scoring profile and penalized ends. Each map retains the original
    sequence positions. An insertion has an empty reference span and a
    deletion an empty alternate span. Inspect issues before treating the
    changes as exhaustive. Each independent feature stays on its stated
    form. Alternative locations, missing intervals and gaps stay explicit.
    Request a Recorda view to retain the scope and mapping decisions.
    """
    from proteinmt._variant_arguments import proteoform_request

    with _operation(
        "variant.compare_proteoforms",
        "proteoform_comparison",
        return_recorda,
        inputs=lambda: {
            "reference": reference.form_id
            if isinstance(reference, ProteinForm)
            else None,
            "alternate": alternate.form_id
            if isinstance(alternate, ProteinForm)
            else None,
            **_source_inputs(("feature", features, ProteoformFeature)),
        },
        parameters={"max_alignment_cells": max_alignment_cells},
    ) as run:
        forms, budget, evidence = proteoform_request(
            reference, alternate, max_alignment_cells, features
        )
        result = _compare_sequences(forms, budget, evidence)
        if run is not None and run.captures_outputs:
            mapping = result.reference_to_alternate
            run.output(
                "comparison",
                {
                    "method": mapping.method if mapping else None,
                    "max_alignment_cells": result.max_alignment_cells,
                    "lengths": [
                        len(f.sequence) if f.sequence else None
                        for f in (reference, alternate)
                    ],
                    "issues": result.issues,
                    "differences": forms.differences,
                    "unresolved": forms.unresolved,
                    "changes": dict(Counter(c.kind for c in result.changes)),
                    "features": len(evidence),
                    "placement_issues": dict(
                        Counter(i for p in result.feature_placements for i in p.issues)
                    ),
                },
                structured=True,
            )
    return result if run is None else run.result(result)


def _compare_sequences(forms, budget, features):
    reference, alternate = forms.reference, forms.alternate
    if reference.sequence is None or alternate.sequence is None:
        return ProteoformComparison(forms, None, None, budget, features=features)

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
    return ProteoformComparison(forms, forward, reverse, limit, features=features)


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


@dataclass(frozen=True, slots=True)
class VariantObservation:
    """An explicitly paired occurrence on a dimensionless scale.

    Uncertainty belongs to the reported difference. A missing definition
    stays unknown. No error model is assumed for the individual readings.
    """

    reference_reading: Reading | None
    alternate_reading: Reading | None
    forecast: Forecast | None = None
    uncertainty: float | None = None
    uncertainty_definition: str | None = None

    def __post_init__(self):
        for reading in (self.reference_reading, self.alternate_reading):
            if reading is not None and not isinstance(reading, Reading):
                raise TypeError("expected a Reading or None")
        if self.forecast is not None and not isinstance(self.forecast, Forecast):
            raise TypeError("expected a Forecast or None")
        if self.uncertainty is not None and (
            type(self.uncertainty) not in (int, float)
            or not isfinite(self.uncertainty)
            or self.uncertainty < 0
        ):
            raise ValueError("expected a finite nonnegative uncertainty")
        if self.uncertainty_definition is not None:
            _require_text("uncertainty_definition", self.uncertainty_definition)
            if self.uncertainty is None:
                raise ValueError("supply the uncertainty for its definition")


@dataclass(frozen=True, slots=True)
class VariantEffect:
    """One occurrence, preserving raw evidence even when pairing fails."""

    observation: VariantObservation
    contrast: Contrast
    comparison: ProteoformComparison | None

    @property
    def difference(self) -> float | None:
        """Alternate minus reference for the two complete forms."""
        return self.contrast.difference

    @property
    def uncertainty(self) -> float | None:
        """The supplied paired uncertainty only when the contrast is usable."""
        return self.observation.uncertainty if self.difference is not None else None

    @property
    def uncertainty_issues(self) -> tuple[str, ...]:
        """Describe the reported error term independently of pairing eligibility."""
        return _uncertainty_issues(self.observation)

    @property
    def substitution_issues(self) -> tuple[str, ...]:
        """Why a measured contrast lacks single-substitution context."""
        issues = []
        if self.difference is None:
            issues.append("unavailable_contrast")
        if self.comparison is None:
            issues.extend(self.contrast.forms.sequence_only_issues)
            issues.append("missing_sequence_comparison")
        else:
            issues.extend(self.comparison.substitution_issues)
        return tuple(issues)

    @property
    def substitution(self) -> SequenceChange | None:
        """A unique mapped difference in declared context, without causal attribution."""
        return None if self.substitution_issues else self.comparison.changes[0]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            alternate=self.contrast.forms.alternate.form_id,
            difference=self.difference,
            uncertainty=self.uncertainty,
            uncertainty_issues=self.uncertainty_issues,
            agreement=self.contrast.agreement,
            substitution_issues=self.substitution_issues,
        )


@dataclass(frozen=True, slots=True)
class ForecastReview:
    """One saved method revision reviewed on the original observation axis."""

    method_revision: str
    rows: tuple[VariantEffect, ...]
    issues: tuple[tuple[str, ...], ...]

    @property
    def agreement(self) -> tuple[bool | None, ...]:
        """Keep disagreements distinct from excluded or missing forecasts."""
        return tuple(
            None if issues else row.contrast.agreement
            for row, issues in zip(self.rows, self.issues, strict=True)
        )

    @property
    def comparable_indices(self) -> tuple[int, ...]:
        return tuple(i for i, value in enumerate(self.agreement) if value is not None)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            method_revision=self.method_revision,
            occurrences=len(self.rows),
            comparable=len(self.comparable_indices),
        )


@dataclass(frozen=True, slots=True)
class VariantEffects:
    """Ordered, unpooled occurrences for one reference and requested readout."""

    reference: ProteinForm
    readout: Readout
    rows: tuple[VariantEffect, ...]

    @property
    def observed(self) -> tuple[VariantEffect, ...]:
        """Keep all usable paired differences, including zero and replicates."""
        return tuple(row for row in self.rows if row.difference is not None)

    def for_form(self, form_id: str) -> tuple[VariantEffect, ...]:
        """Select every occurrence of this alternate form in request order."""
        _require_text("form_id", form_id)
        return tuple(
            row for row in self.rows if row.contrast.forms.alternate.form_id == form_id
        )

    def review_forecasts(self, method_revision: str) -> ForecastReview:
        """Audit earlier directions for one exact method, retaining every occurrence.

        The full set of issues distinguishes absent forecasts, other method
        revisions, unmatched readings and unavailable chronology. Repeated
        readings remain paired. No forecast is generated or pooled.
        """
        _require_text("method_revision", method_revision)
        issues = []
        for row in self.rows:
            pair = row.contrast
            reasons = list(pair.forecast_issues)
            if (
                pair.forecast is not None
                and pair.forecast.method_revision != method_revision
            ):
                reasons.append("different_method_revision")
            reasons.extend(f"reference_{issue}" for issue in pair.reference.issues)
            reasons.extend(f"alternate_{issue}" for issue in pair.alternate.issues)
            issues.append(tuple(reasons))
        return ForecastReview(method_revision, self.rows, tuple(issues))

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.reference.form_id,
            endpoint=self.readout.endpoint,
            occurrences=len(self.rows),
            observed=len(self.observed),
            comparable_forecasts=sum(
                row.contrast.agreement is not None for row in self.rows
            ),
        )


def assess_variant_effects(
    reference: ProteinForm,
    variants: Iterable[ProteinForm | ProteoformComparison],
    *,
    readout: Readout,
    observations: Iterable[VariantObservation],
    return_recorda: bool = False,
) -> VariantEffects | tuple[VariantEffects, object]:
    """Review matched readings and archived directions in request order.

    Supply one VariantObservation per alternate form or prior comparison.
    Repeat the alternate for replicates. Use None for a missing reading.
    Each contrast independently checks the exact form IDs, assay, endpoint,
    conditions and scale. A prior comparison on this reference can locate
    a single substitution. No alignment, prediction, ranking or causal
    inference is performed here. Use review_folding_ddg for physical energies.
    """
    from proteinmt._variant_arguments import variant_request

    with _operation(
        "variant.assess_variant_effects",
        "variant_effects",
        return_recorda,
        inputs=lambda: {
            "reference": reference.form_id
            if isinstance(reference, ProteinForm)
            else None,
            **_paired_inputs(variants, observations),
        },
        parameters={
            key: getattr(readout, key) if isinstance(readout, Readout) else None
            for key in _CONTEXT_FIELDS
        },
        omit=("observations",),
    ) as run:
        pairs = variant_request(reference, variants, readout, observations)
        rows = []
        for alternate, comparison, observed in pairs:
            contrast = review_contrast(
                reference,
                alternate,
                readout=readout,
                reference_reading=observed.reference_reading,
                alternate_reading=observed.alternate_reading,
                forecast=observed.forecast,
            )
            rows.append(VariantEffect(observed, contrast, comparison))
        result = VariantEffects(reference, readout, tuple(rows))
        if run is not None and run.captures_outputs:
            _record_effects(run, result)
    return result if run is None else run.result(result)


def _paired_inputs(variants, observations):
    # Five fields per occurrence leave space for the reference and omissions
    # within Recorda's limit of 64 input fields.
    if (
        type(variants) not in (tuple, list)
        or type(observations) not in (tuple, list)
        or len(variants) != len(observations)
        or len(variants) > 12
    ):
        return {"sources_omitted": True}
    fields = {}
    for i, (variant, pair) in enumerate(zip(variants, observations, strict=True)):
        if isinstance(variant, ProteoformComparison):
            variant = variant.forms.alternate
        if isinstance(variant, ProteinForm) and isinstance(pair, VariantObservation):
            fields[f"alternate_{i}"] = variant.form_id
            if pair.reference_reading:
                fields[f"reference_source_{i}"] = pair.reference_reading.source
            if pair.alternate_reading:
                fields[f"alternate_source_{i}"] = pair.alternate_reading.source
            if pair.forecast:
                fields[f"forecast_source_{i}"] = pair.forecast.source
                fields[f"forecast_revision_{i}"] = pair.forecast.method_revision
    return fields


def _record_effects(run, result):
    rows = result.rows
    contrasts = [row.contrast for row in rows]
    run.output(
        "effects",
        {
            "occurrences": len(rows),
            "observed": len(result.observed),
            "paired_uncertainties": sum(row.uncertainty is not None for row in rows),
            "uncertainty_issues": dict(
                Counter(i for row in rows for i in row.uncertainty_issues)
            ),
            "comparable_forecasts": sum(c.agreement is not None for c in contrasts),
            "disagreements": sum(c.agreement is False for c in contrasts),
            "reference_issues": dict(
                Counter(i for c in contrasts for i in c.reference.issues)
            ),
            "alternate_issues": dict(
                Counter(i for c in contrasts for i in c.alternate.issues)
            ),
            "forecast_issues": dict(
                Counter(i for c in contrasts for i in c.forecast_issues)
            ),
            "substitution_issues": dict(
                Counter(i for row in rows for i in row.substitution_issues)
            ),
        },
        structured=True,
    )
