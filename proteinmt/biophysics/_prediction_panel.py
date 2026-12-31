"""Compare archived folding ΔΔG reports with identical observation support."""

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from statistics import fmean

from proteinmt._display import _summary
from proteinmt._folding_evidence import FoldingDDG, FoldingPredictionComparison
from proteinmt._recording import _operation


@dataclass(frozen=True, slots=True)
class FoldingErrors:
    """Retrospective occurrence-weighted errors in kJ/mol on the given rows."""

    indices: tuple[int, ...]
    bias: object | None
    mean_absolute_error: object | None
    zero_change_mae: object | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            occurrences=len(self.indices),
            bias=self.bias,
            mean_absolute_error=self.mean_absolute_error,
            zero_change_mae=self.zero_change_mae,
        )


@dataclass(frozen=True, slots=True)
class FoldingMethodReview:
    """One named series, including absent predictions and pair-specific exclusions."""

    method_revision: str
    comparisons: tuple[FoldingPredictionComparison | None, ...]
    available: FoldingErrors
    shared: FoldingErrors

    @property
    def issues(self) -> tuple[tuple[str, ...], ...]:
        return tuple(
            item.issues if item is not None else ("missing_prediction",)
            for item in self.comparisons
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            method=self.method_revision,
            available=len(self.available.indices),
            shared=len(self.shared.indices),
            total=len(self.comparisons),
        )


@dataclass(frozen=True, slots=True)
class FoldingPredictionPanel:
    """The original measurement axis and all supplied prediction series."""

    measurements: tuple[FoldingDDG, ...]
    methods: tuple[FoldingMethodReview, ...]
    shared_indices: tuple[int, ...]

    def for_method(self, method_revision: str) -> FoldingMethodReview:
        for method in self.methods:
            if method.method_revision == method_revision:
                return method
        raise KeyError(method_revision)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            measurements=len(self.measurements),
            methods=len(self.methods),
            shared=len(self.shared_indices),
        )


def _errors(comparisons, indices):
    if not indices:
        return FoldingErrors((), None, None, None)
    from proteinmt._providers import quantities

    puw = quantities()

    def value(quantity):
        return float(puw.get_value(quantity, to_unit="kJ/mol"))

    differences = tuple(value(comparisons[i].signed_error) for i in indices)
    return FoldingErrors(
        indices,
        puw.quantity(fmean(differences), "kJ/mol"),
        puw.quantity(fmean(map(abs, differences)), "kJ/mol"),
        puw.quantity(
            fmean(value(comparisons[i].zero_change_error) for i in indices), "kJ/mol"
        ),
    )


def _panel_inputs(measurements, predictions):
    # Bound flattened source fields and never consume one-shot inputs for capture.
    if type(measurements) not in (list, tuple) or type(predictions) is not dict:
        return {"sources_omitted": True}
    n, m = len(measurements), len(predictions)
    if n + (n + 1) * m > 60 or any(
        type(items) not in (list, tuple) or len(items) != n
        for items in predictions.values()
    ):
        return {"sources_omitted": True}
    fields = {
        f"observed_{i}": r.source
        for i, r in enumerate(measurements)
        if isinstance(r, FoldingDDG)
    }
    for j, (name, items) in enumerate(predictions.items()):
        fields[f"method_{j}"] = name
        fields.update(
            {
                f"estimate_{j}_{i}": r.source
                for i, r in enumerate(items)
                if isinstance(r, FoldingDDG)
            }
        )
    return fields


def compare_folding_predictions(
    measurements: Iterable[FoldingDDG],
    predictions: Mapping[str, Iterable[FoldingDDG | None]],
    *,
    return_recorda: bool = False,
) -> FoldingPredictionPanel | tuple[FoldingPredictionPanel, object]:
    """Audit saved predictions on available and common measurement occurrences.

    Each method revision supplies one reviewed prediction or None per
    measurement in the same order. Preserve repeated measurements explicitly.
    Each comparison uses FoldingDDG.compare_prediction. Bias is prediction
    minus measurement. Shared errors use only the intersection of usable rows.
    This descriptive summary neither fits a model nor establishes independence.
    """
    from proteinmt.biophysics._proteoform_arguments import prediction_request

    with _operation(
        "biophysics.compare_folding_predictions",
        "folding_prediction_panel",
        return_recorda,
        inputs=lambda: _panel_inputs(measurements, predictions),
        parameters={
            "unit": "kJ/mol",
            "order": "prediction_minus_measurement",
            "weight": "occurrence",
        },
    ) as run:
        records, columns = prediction_request(measurements, predictions)
        prepared = []
        shared = set(range(len(records)))
        for name, estimates in columns:
            comparisons = tuple(
                None if estimate is None else record.compare_prediction(estimate)
                for record, estimate in zip(records, estimates, strict=True)
            )
            available = tuple(
                i for i, c in enumerate(comparisons) if c is not None and not c.issues
            )
            shared.intersection_update(available)
            prepared.append((name, comparisons, _errors(comparisons, available)))
        indices = tuple(sorted(shared))
        methods = tuple(
            FoldingMethodReview(
                name,
                comparisons,
                available,
                available
                if indices == available.indices
                else _errors(comparisons, indices),
            )
            for name, comparisons, available in prepared
        )
        result = FoldingPredictionPanel(records, methods, indices)
        if run is not None and run.captures_outputs:
            run.output(
                "panel",
                {
                    "measurements": len(records),
                    "methods": len(methods),
                    "available": [len(m.available.indices) for m in methods]
                    if len(methods) <= 32
                    else None,
                    "shared": len(indices),
                    "shared_indices": indices if len(indices) <= 128 else None,
                    "exclusions": dict(
                        Counter(
                            issue
                            for m in methods
                            for reasons in m.issues
                            for issue in reasons
                        )
                    ),
                },
                structured=True,
            )
    return result if run is None else run.result(result)
