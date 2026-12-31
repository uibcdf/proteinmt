"""Inspect the effect of a changed annotation while holding all scores fixed."""

from dataclasses import dataclass

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt.biophysics._profile_comparison import (
    PositionLabels,
    ProfileComparison,
    compare_position_profiles,
)


@dataclass(frozen=True, slots=True)
class LabelRevision:
    """Label changes on the complete axis and their effect on shared support."""

    before: ProfileComparison
    after: ProfileComparison
    added: tuple[int, ...]
    withdrawn: tuple[int, ...]
    reclassified: tuple[int, ...]
    gained: tuple[int, ...]
    lost: tuple[int, ...]

    @property
    def retained(self) -> tuple[int, ...]:
        """Shared positions in both comparisons, including any relabelled positions."""
        lost = set(self.lost)
        return tuple(i for i in self.before.shared_positions if i not in lost)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            added=len(self.added),
            withdrawn=len(self.withdrawn),
            reclassified=len(self.reclassified),
            gained=len(self.gained),
            lost=len(self.lost),
        )


def review_label_revision(
    comparison: ProfileComparison,
    reference: PositionLabels,
    *,
    return_recorda: bool = False,
) -> LabelRevision | tuple[LabelRevision, object]:
    """Reassess the original scores against revised binary labels on the same form.

    Require the same endpoint and conditions. Preserve both versions even
    when a withdrawal makes a previously defined statistic unavailable.
    """
    from proteinmt.biophysics._profile_arguments import revision_request

    with _operation(
        "biophysics.review_label_revision",
        "label_revision",
        return_recorda,
        inputs=lambda: {
            "before": comparison.reference.source
            if isinstance(comparison, ProfileComparison)
            else None,
            "after": reference.source
            if isinstance(reference, PositionLabels)
            else None,
        },
        parameters={"fixed_scores": True},
    ) as run:
        original = revision_request(comparison, reference)
        revised = compare_position_profiles(
            reference,
            tuple(row.review.profile for row in comparison.rows),
            higher_is_positive=comparison.higher_is_positive,
        )
        added, withdrawn, reclassified = [], [], []
        for i, (old, new) in enumerate(
            zip(original.labels, reference.labels, strict=True)
        ):
            if old == new:
                continue
            if old is None:
                added.append(i)
            elif new is None:
                withdrawn.append(i)
            else:
                reclassified.append(i)
        before, after = set(comparison.shared_positions), set(revised.shared_positions)
        result = LabelRevision(
            comparison,
            revised,
            tuple(added),
            tuple(withdrawn),
            tuple(reclassified),
            tuple(sorted(after - before)),
            tuple(sorted(before - after)),
        )
        if run is not None and run.captures_outputs:
            run.output(
                "revision",
                {
                    "positions": len(original.labels),
                    "shared_before": len(before),
                    "shared_after": len(after),
                    "added": len(added),
                    "withdrawn": len(withdrawn),
                    "reclassified": len(reclassified),
                    "gained": len(result.gained),
                    "lost": len(result.lost),
                    "issues_before": comparison.shared_issues,
                    "issues_after": revised.shared_issues,
                },
                structured=True,
            )
    return result if run is None else run.result(result)
