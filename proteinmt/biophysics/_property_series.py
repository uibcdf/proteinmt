"""Keep whole-protein measurements, specimen identity and explicit pairings separate."""

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field, fields
from types import MappingProxyType

from proteinmt._display import _summary
from proteinmt._measurements import _uncertainty_issues
from proteinmt._recording import _operation, _source_inputs
from proteinmt.biophysics._exposure import ExposureReview
from proteinmt.biophysics._properties import (
    _UNITS,
    AssayConditions,
    PropertyComparison,
    PropertyReading,
    _Endpoint,
    _Order,
    _pair_issues,
    _read,
    compare_properties,
)
from proteinmt.variant import FormComparison, ProteinForm, _require_text


@dataclass(frozen=True, slots=True)
class PropertyObservation:
    """One source reading in common units, preserving its limit and original definition."""

    reading: PropertyReading
    value: object | None
    uncertainty: object | None
    conditions: AssayConditions
    issues: tuple[str, ...]
    uncertainty_issues: tuple[str, ...]

    @property
    def source(self) -> str:
        return self.reading.source

    @property
    def relation(self) -> str | None:
        return self.reading.relation if self.value is not None else None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            source=self.source,
            endpoint=self.reading.endpoint,
            relation=self.relation,
            value=self.value,
            issues=self.issues,
            uncertainty_issues=self.uncertainty_issues,
        )


def _conditions(row):
    return {f.name: getattr(row.conditions, f.name) for f in fields(AssayConditions)}


@dataclass(frozen=True, slots=True)
class PropertySeries:
    """An ordered inventory for one declared experimental form."""

    form: ProteinForm
    rows: tuple[PropertyObservation, ...]
    exposure: ExposureReview | None
    structure_form: ProteinForm | None
    structure_comparison: FormComparison | None
    _by_source: Mapping[str, PropertyObservation] = field(repr=False)

    def for_source(self, source: str) -> PropertyObservation:
        _require_text("source", source)
        if source not in self._by_source:
            raise ValueError("unknown property source")
        return self._by_source[source]

    def for_endpoint(self, endpoint: _Endpoint) -> tuple[PropertyObservation, ...]:
        if endpoint not in _UNITS:
            raise ValueError("unsupported property endpoint")
        return tuple(row for row in self.rows if row.reading.endpoint == endpoint)

    @property
    def counts(self) -> dict[str, int]:
        """Count reported points, limits and absent values before compatibility checks."""
        return dict(
            Counter(
                "missing"
                if r.value is None
                else "point"
                if r.relation == "="
                else "limit"
                for r in self.rows
            )
        )

    def compatible_sources(
        self, source: str, other: "PropertySeries"
    ) -> tuple[str, ...]:
        """Find matching assay definitions and conditions, without pairing replicates."""
        if not isinstance(other, PropertySeries):
            raise TypeError("expected another property series")
        row = self.for_source(source)
        if row.issues:
            return ()
        from proteinmt._providers import quantities

        puw = quantities()
        left = _conditions(row)
        return tuple(
            r.source
            for r in other.rows
            if not r.issues
            and not any(_pair_issues(puw, row.reading, r.reading, left, _conditions(r)))
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            form=self.form.form_id,
            counts=self.counts,
            incomplete=sum(bool(r.issues) for r in self.rows),
            structure=self.structure_form.form_id if self.structure_form else None,
        )


def _observation(puw, form, reading):
    issues = []
    value, uncertainty, conditions = _read(puw, reading, form, "", issues)
    unit = _UNITS[reading.endpoint]
    return PropertyObservation(
        reading,
        None if value is None else puw.quantity(value, unit),
        None if uncertainty is None else puw.quantity(uncertainty, unit),
        AssayConditions(**conditions),
        tuple(issues),
        _uncertainty_issues(reading),
    )


def review_property_series(
    form: ProteinForm,
    readings: Iterable[PropertyReading],
    *,
    exposure: ExposureReview | None = None,
    structure_form: ProteinForm | None = None,
    return_recorda: bool = False,
) -> PropertySeries | tuple[PropertySeries, object]:
    """Inspect measurements of one protein with optional molecular context.

    Normalize physical values and conditions through PyUnitWizard. Retain
    incomplete observations. The declared structural and measured forms
    must share the projection's sequence. No whole-protein reading is
    assigned to an individual residue or replicated over structural copies.
    """
    from proteinmt._providers import quantities
    from proteinmt.biophysics._property_arguments import series_request

    with _operation(
        "biophysics.review_property_series",
        "property_series",
        return_recorda,
        inputs=lambda: {
            "form": form.form_id if isinstance(form, ProteinForm) else None,
            "structure_form": structure_form.form_id
            if isinstance(structure_form, ProteinForm)
            else None,
            **_source_inputs(("reading", readings, PropertyReading)),
        },
        parameters={"scope": "whole_form"},
        omit=("exposure",),
    ) as run:
        readings, comparison = series_request(form, readings, exposure, structure_form)
        puw = quantities() if readings else None
        rows = tuple(_observation(puw, form, r) for r in readings)
        result = PropertySeries(
            form,
            rows,
            exposure,
            structure_form,
            comparison,
            MappingProxyType({r.source: r for r in rows}),
        )
        if run is not None and run.captures_outputs:
            run.output(
                "series",
                {
                    "provider": "pyunitwizard" if rows else None,
                    "endpoints": dict(Counter(r.reading.endpoint for r in rows)),
                    "counts": result.counts,
                    "issues": dict(Counter(i for r in rows for i in r.issues)),
                    "uncertainty_issues": dict(
                        Counter(i for r in rows for i in r.uncertainty_issues)
                    ),
                    "structures": len(exposure.frames)
                    if exposure is not None
                    else None,
                    "form_differences": comparison.differences if comparison else None,
                    "form_unresolved": comparison.unresolved if comparison else None,
                },
                structured=True,
            )
    return result if run is None else run.result(result)


@dataclass(frozen=True, slots=True)
class PropertyPair:
    """One directed source pair and an optional correlation between measurement errors."""

    reference_source: str
    alternate_source: str
    correlation: float | None = None

    def __post_init__(self):
        _require_text("reference source", self.reference_source)
        _require_text("alternate source", self.alternate_source)


@dataclass(frozen=True, slots=True)
class PropertySeriesComparison:
    """One native comparison per requested pair, without pooling across assays."""

    reference: PropertySeries
    alternate: PropertySeries
    forms: FormComparison
    order: _Order
    rows: tuple[PropertyComparison, ...]
    unpaired_reference: tuple[str, ...]
    unpaired_alternate: tuple[str, ...]
    reused_reference: tuple[str, ...]
    reused_alternate: tuple[str, ...]

    @property
    def counts(self) -> dict[str, int]:
        return dict(
            Counter(
                "withheld"
                if r.difference is None
                else "point"
                if r.relation == "="
                else "limit"
                for r in self.rows
            )
        )

    def for_pair(
        self, reference_source: str, alternate_source: str
    ) -> PropertyComparison | None:
        """Return None for two known sources that were never paired."""
        self.reference.for_source(reference_source)
        self.alternate.for_source(alternate_source)
        return next(
            (
                r
                for r in self.rows
                if r.reference_reading.source == reference_source
                and r.alternate_reading.source == alternate_source
            ),
            None,
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            counts=self.counts,
            unpaired=len(self.unpaired_reference) + len(self.unpaired_alternate),
            reused=len(self.reused_reference) + len(self.reused_alternate),
        )


def _usage(series, used):
    counts = Counter(used)
    return (
        tuple(r.source for r in series.rows if not counts[r.source]),
        tuple(r.source for r in series.rows if counts[r.source] > 1),
    )


def compare_property_series(
    reference: PropertySeries,
    alternate: PropertySeries,
    *,
    pairs: Iterable[PropertyPair],
    order: _Order = "alternate_minus_reference",
    return_recorda: bool = False,
) -> PropertySeriesComparison | tuple[PropertySeriesComparison, object]:
    """Compare only explicitly paired sources and disclose all reuse and exclusions.

    Match by source ID in each input series. Each pair follows the same
    physical and uncertainty checks as compare_properties. Repeated use of
    one observation does not supply independent evidence.
    """
    from proteinmt.biophysics._property_arguments import series_pair_request

    with _operation(
        "biophysics.compare_property_series",
        "property_series_comparison",
        return_recorda,
        inputs=lambda: {
            "reference": reference.form.form_id
            if isinstance(reference, PropertySeries)
            else None,
            "alternate": alternate.form.form_id
            if isinstance(alternate, PropertySeries)
            else None,
        },
        parameters={"order": order, "pairing": "explicit"},
        omit=("reference_series", "alternate_series"),
    ) as run:
        forms, requests = series_pair_request(reference, alternate, pairs, order)
        rows = tuple(
            compare_properties(
                reference.form,
                alternate.form,
                reference_reading=a.reading,
                alternate_reading=b.reading,
                correlation=correlation,
                order=order,
            )
            for a, b, correlation in requests
        )
        left, reused_left = _usage(reference, (a.source for a, _, _ in requests))
        right, reused_right = _usage(alternate, (b.source for _, b, _ in requests))
        result = PropertySeriesComparison(
            reference,
            alternate,
            forms,
            order,
            rows,
            left,
            right,
            reused_left,
            reused_right,
        )
        if run is not None and run.captures_outputs:
            run.output(
                "comparisons",
                {
                    "pairs": len(rows),
                    "counts": result.counts,
                    "unpaired_reference": len(left),
                    "unpaired_alternate": len(right),
                    "reused_reference": len(reused_left),
                    "reused_alternate": len(reused_right),
                    "propagated": sum(r.uncertainty is not None for r in rows),
                    "issues": dict(Counter(i for r in rows for i in r.issues)),
                },
                structured=True,
            )
    return result if run is None else run.result(result)
