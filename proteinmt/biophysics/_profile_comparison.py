"""Compare saved per-residue scores against one labelled sequence."""

from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from numbers import Integral

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt._sequence import _check_reference
from proteinmt.biophysics._position_profile import (
    PositionProfile,
    ProfileReview,
    _axis,
    review_position_profile,
)
from proteinmt.variant import ProteinForm, _require_text


@dataclass(frozen=True, slots=True, kw_only=True)
class PositionLabels:
    """Binary reference on the complete original sequence. None means unlabelled."""

    reference: ProteinForm
    source: str
    endpoint: str
    labels: tuple[int | None, ...]
    conditions: str | None = None

    def __post_init__(self):
        _check_reference(self.reference)
        for field in ("source", "endpoint"):
            _require_text(field, getattr(self, field))
        if self.conditions is not None:
            _require_text("conditions", self.conditions)
        labels = _axis("labels", self.labels, len(self.reference.sequence))
        if any(
            x is not None
            and (isinstance(x, bool) or not isinstance(x, Integral) or x not in (0, 1))
            for x in labels
        ):
            raise ValueError("labels must be 0, 1 or None")
        object.__setattr__(
            self, "labels", tuple(None if x is None else int(x) for x in labels)
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.reference.form_id,
            endpoint=self.endpoint,
            positions=len(self.labels),
            unlabelled=self.labels.count(None),
        )


@dataclass(frozen=True, slots=True)
class ProfileEvaluation:
    """One retained method occurrence with individual and shared support."""

    review: ProfileReview
    issues: tuple[str, ...]
    positions: tuple[int, ...]
    auroc: float | None
    shared_auroc: float | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            method=self.review.profile.method,
            positions=len(self.positions),
            issues=self.issues,
            auroc=self.auroc,
            shared_auroc=self.shared_auroc,
        )


@dataclass(frozen=True, slots=True)
class ProfileComparison:
    """A single protein's labelled positions and the intersection of score masks."""

    reference: PositionLabels
    higher_is_positive: bool
    rows: tuple[ProfileEvaluation, ...]
    shared_positions: tuple[int, ...]

    @property
    def shared_positives(self) -> int:
        return sum(self.reference.labels[i] for i in self.shared_positions)

    @property
    def shared_issues(self) -> tuple[str, ...]:
        if not self.shared_positions:
            return ("no_shared_labels",)
        if self.shared_positives in (0, len(self.shared_positions)):
            return ("single_class",)
        return ()

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.reference.reference.form_id,
            profiles=len(self.rows),
            shared=len(self.shared_positions),
            positives=self.shared_positives,
            issues=self.shared_issues,
        )


def _auc(positives, negatives):
    """Count concordant pairs on the deposited score grid, giving ties half credit."""
    if not positives or not negatives:
        return None
    lower = twice_wins = 0
    for score in sorted(positives.keys() | negatives.keys()):
        twice_wins += positives[score] * (2 * lower + negatives[score])
        lower += negatives[score]
    return twice_wins / (2 * positives.total() * negatives.total())


def _score(labels, review, positions, higher_is_positive):
    counts = (Counter(), Counter())
    for i in positions:
        counts[labels[i]][review.rows[i].value] += 1
    return _auc(counts[1], counts[0]) if higher_is_positive else _auc(*counts)


def _individual(reference, profile, direction):
    review = review_position_profile(reference.reference.sequence, profile)
    issues = []
    if profile.endpoint != reference.endpoint:
        issues.append("different_endpoint")
    if reference.conditions is not None and profile.conditions != reference.conditions:
        issues.append(
            "unknown_conditions"
            if profile.conditions is None
            else "different_conditions"
        )
    if review.mismatch_positions:
        issues.append("different_sequence")
    positions = ()
    if not issues:
        positions = tuple(
            i
            for i, row in enumerate(review.rows)
            if row.value is not None and reference.labels[i] is not None
        )
        if not positions:
            issues.append("no_labelled_scores")
    auc = _score(reference.labels, review, positions, direction)
    if not issues and auc is None:
        issues.append("single_class")
    return review, tuple(issues), positions, auc


def compare_position_profiles(
    reference: PositionLabels,
    profiles: Iterable[PositionProfile],
    *,
    higher_is_positive: bool,
    return_recorda: bool = False,
) -> ProfileComparison | tuple[ProfileComparison, object]:
    """Compare archived scores against binary labels on one complete protein.

    Use the same declared score direction for every occurrence. Check
    individual coverage first. Shared AUROCs use only labelled positions
    scored by every eligible input, and are unavailable if any input is
    incompatible. A tied positive and negative contribute half a win.
    The result makes no inference about training overlap or independence.
    """
    from proteinmt.biophysics._profile_arguments import comparison_request

    with _operation(
        "biophysics.compare_position_profiles",
        "position_comparison",
        return_recorda,
        inputs=lambda: {
            "source": reference.source
            if isinstance(reference, PositionLabels)
            else None,
            "form": reference.reference.form_id
            if isinstance(reference, PositionLabels)
            else None,
            **(
                {
                    f"method_{i}": p.method
                    for i, p in enumerate(profiles)
                    if isinstance(p, PositionProfile)
                }
                if type(profiles) in (list, tuple) and len(profiles) <= 32
                else {"methods_omitted": True}
            ),
        },
        parameters={
            "endpoint": reference.endpoint
            if isinstance(reference, PositionLabels)
            else None,
            "conditions": reference.conditions
            if isinstance(reference, PositionLabels)
            else None,
            "higher_is_positive": higher_is_positive,
        },
    ) as run:
        profiles = comparison_request(reference, profiles, higher_is_positive)
        prepared = tuple(
            _individual(reference, p, higher_is_positive) for p in profiles
        )
        shared = set(prepared[0][2])
        for _, _, positions, _ in prepared[1:]:
            shared.intersection_update(positions)
        common = tuple(sorted(shared))
        rows = tuple(
            ProfileEvaluation(
                review,
                issues,
                positions,
                auc,
                _score(reference.labels, review, common, higher_is_positive),
            )
            for review, issues, positions, auc in prepared
        )
        result = ProfileComparison(reference, higher_is_positive, rows, common)
        if run is not None and run.captures_outputs:
            run.output(
                "comparison",
                {
                    "positions": len(reference.labels),
                    "unlabelled": reference.labels.count(None),
                    "profiles": len(rows),
                    "available": [len(row.positions) for row in rows]
                    if len(rows) <= 32
                    else None,
                    "auroc": [row.auroc for row in rows] if len(rows) <= 32 else None,
                    "shared": len(common),
                    "shared_positions": common if len(common) <= 128 else None,
                    "shared_positives": result.shared_positives,
                    "shared_issues": result.shared_issues,
                    "issues": dict(Counter(i for row in rows for i in row.issues)),
                    "shared_auroc": [row.shared_auroc for row in rows]
                    if len(rows) <= 32
                    else None,
                },
                structured=True,
            )
    return result if run is None else run.result(result)
