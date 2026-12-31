"""Summarize paired within-protein comparisons under explicit sampling choices."""

from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from math import fsum
from statistics import fmean

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt.biophysics._profile_comparison import ProfileComparison
from proteinmt.family._partition import FamilyPartition, _repeated_sequences


@dataclass(frozen=True, slots=True)
class ProfileUnit:
    """Contributing protein IDs, mean AUROCs and sensitivity to omitting this unit."""

    proteins: tuple[str, ...]
    baseline_auroc: float
    other_auroc: float
    without_difference: float | None

    @property
    def difference(self) -> float:
        return self.other_auroc - self.baseline_auroc


@dataclass(frozen=True, slots=True)
class ProfileMean:
    """Equal weight per contributing unit, with an explicit denominator."""

    units: tuple[ProfileUnit, ...]

    @property
    def proteins(self) -> int:
        return sum(len(unit.proteins) for unit in self.units)

    @property
    def baseline_auroc(self) -> float | None:
        return fmean(unit.baseline_auroc for unit in self.units) if self.units else None

    @property
    def other_auroc(self) -> float | None:
        return fmean(unit.other_auroc for unit in self.units) if self.units else None

    @property
    def difference(self) -> float | None:
        return fmean(unit.difference for unit in self.units) if self.units else None

    @property
    def omission_range(self) -> tuple[float, float] | None:
        if len(self.units) < 2:
            return None
        values = [unit.without_difference for unit in self.units]
        return min(values), max(values)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            units=len(self.units),
            proteins=self.proteins,
            difference=self.difference,
            omission_range=self.omission_range,
        )


@dataclass(frozen=True, slots=True)
class ProfilePanel:
    """Original comparisons, label coverage, protein means and optional block means."""

    baseline: str
    other: str
    comparisons: tuple[ProfileComparison, ...]
    partition: FamilyPartition | None
    by_protein: ProfileMean
    by_annotated_protein: ProfileMean | None
    by_family: ProfileMean | None

    def for_protein(self, form_id: str) -> ProfileComparison:
        for comparison in self.comparisons:
            if comparison.reference.reference.form_id == form_id:
                return comparison
        raise KeyError(form_id)

    @property
    def repeated_sequences(self) -> tuple[tuple[str, ...], ...]:
        """Literal sequence repeats among evaluation forms, without merging assays."""
        return _repeated_sequences(
            {
                c.reference.reference.form_id: c.reference.reference.sequence
                for c in self.comparisons
            }
        )

    @property
    def excluded(self) -> tuple[str, ...]:
        """Proteins with no paired AUROC. Inspect the source rows for method issues."""
        return tuple(
            c.reference.reference.form_id for c in self.comparisons if c.shared_issues
        )

    @property
    def shared_positions(self) -> int:
        """Labelled and scored positions, including proteins with one label class."""
        return sum(len(c.shared_positions) for c in self.comparisons)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            proteins=len(self.comparisons),
            paired=self.by_protein.proteins,
            baseline=self.baseline,
            other=self.other,
            difference=self.by_protein.difference,
            family_blocks=None if self.by_family is None else len(self.by_family.units),
            repeated_sequences=len(self.repeated_sequences),
        )


def _mean(blocks, pairs):
    # Membership is fixed before exclusions. An unscored protein can link families.
    means = []
    for block in blocks:
        ids = tuple(k for k in block if k in pairs)
        if ids:
            means.append(
                (ids, fmean(pairs[k][0] for k in ids), fmean(pairs[k][1] for k in ids))
            )
    total = fsum(b - a for _, a, b in means)
    return ProfileMean(
        tuple(
            ProfileUnit(
                ids,
                a,
                b,
                (total - (b - a)) / (len(means) - 1) if len(means) > 1 else None,
            )
            for ids, a, b in means
        )
    )


def compare_profile_panel(
    comparisons: Iterable[ProfileComparison],
    *,
    baseline: str,
    partition: FamilyPartition | None = None,
    return_recorda: bool = False,
) -> ProfilePanel | tuple[ProfilePanel, object]:
    """Compare two archived methods across a common set of labelled proteins.

    Identify the baseline by its exact method revision. Average paired
    within-protein AUROCs, optionally giving equal weight to each connected
    family block. Retain missing and single-class results. Omitting a unit
    changes the summary alone. No predictor is run or retrained.
    """
    from proteinmt.biophysics._profile_arguments import panel_request

    def inputs():
        facts = {
            "baseline": baseline if isinstance(baseline, str) else None,
            "family_source": partition.source
            if isinstance(partition, FamilyPartition)
            else None,
        }
        if (
            type(comparisons) in (tuple, list)
            and comparisons
            and isinstance(comparisons[0], ProfileComparison)
        ):
            first = comparisons[0]
            if len(first.rows) == 2:
                facts["method_0"], facts["method_1"] = (
                    row.review.profile.method for row in first.rows
                )
        else:
            facts["methods_omitted"] = True
        if type(comparisons) in (tuple, list) and len(comparisons) <= 16:
            for i, c in enumerate(comparisons):
                if isinstance(c, ProfileComparison):
                    facts[f"source_{i}"] = c.reference.source
                    facts[f"form_{i}"] = c.reference.reference.form_id
        else:
            facts["sources_omitted"] = True
        return facts

    with _operation(
        "biophysics.compare_profile_panel",
        "profile_panel",
        return_recorda,
        inputs=inputs,
        parameters={
            "statistic": "paired_within_protein_auroc",
            "family_weighting": partition is not None,
        },
    ) as run:
        comparisons, other = panel_request(comparisons, baseline, partition)
        pairs = {}
        for comparison in comparisons:
            if comparison.shared_issues:
                continue
            values = {r.review.profile.method: r.shared_auroc for r in comparison.rows}
            pairs[comparison.reference.reference.form_id] = (
                values[baseline],
                values[other],
            )
        by_protein = _mean(((k,) for k in sorted(pairs)), pairs)
        by_annotated = by_family = None
        if partition is not None:
            by_annotated = _mean(
                ((k,) for k in sorted(pairs) if partition.annotations[k]), pairs
            )
            by_family = _mean(partition.blocks, pairs)
        result = ProfilePanel(
            baseline, other, comparisons, partition, by_protein, by_annotated, by_family
        )
        if run is not None and run.captures_outputs:
            run.output(
                "panel",
                {
                    "endpoint": comparisons[0].reference.endpoint,
                    "higher_is_positive": comparisons[0].higher_is_positive,
                    "proteins": len(comparisons),
                    "shared_positions": result.shared_positions,
                    "repeated_sequences": len(result.repeated_sequences),
                    "paired": by_protein.proteins,
                    "difference": by_protein.difference,
                    "omission_range": by_protein.omission_range,
                    "exclusions": dict(
                        Counter(issue for c in comparisons for issue in c.shared_issues)
                    ),
                    "annotated": None
                    if by_annotated is None
                    else by_annotated.proteins,
                    "blocks": None if by_family is None else len(by_family.units),
                    "family_difference": None
                    if by_family is None
                    else by_family.difference,
                    "partition_issues": None if partition is None else partition.issues,
                },
                structured=True,
            )
    return result if run is None else run.result(result)
