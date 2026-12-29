"""Sensitivity of descriptive family frequencies to sampling and alignment (F3)."""

from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction
from numbers import Integral
from types import MappingProxyType

from proteinmt._display import _summary
from proteinmt.family._family_profile import (
    RESOLVED_SYMBOLS,
    Column,
    ConservationProfile,
    _check_support_limits,
)


@dataclass(frozen=True, slots=True)
class PositionEstimate:
    """Original counts and the mass assigned to each resolved letter."""

    column_index: int
    column: Column | None
    reference_symbol: str
    symbol_weights: Mapping[str, Fraction] | None
    total_weight: int | None
    observed_strata: int | None
    issues: tuple[str, ...]

    @property
    def observed_weight(self):
        if self.symbol_weights is None:
            return None
        return sum(self.symbol_weights.values(), Fraction())

    @property
    def coverage(self):
        if self.total_weight is None:
            return None
        return self.observed_weight / self.total_weight

    @property
    def distribution(self):
        weight = self.observed_weight
        if not weight:
            return None
        return {symbol: mass / weight for symbol, mass in self.symbol_weights.items()}

    @property
    def reference_frequency(self):
        if self.reference_symbol not in RESOLVED_SYMBOLS or not self.observed_weight:
            return None
        return self.symbol_weights[self.reference_symbol] / self.observed_weight

    @property
    def most_frequent(self):
        if self.symbol_weights is None:
            return None
        peak = max(self.symbol_weights.values(), default=None)
        return tuple(sorted(k for k, v in self.symbol_weights.items() if v == peak))

    @property
    def most_frequent_fraction(self):
        if not self.symbol_weights:
            return None
        return max(self.symbol_weights.values()) / self.observed_weight


@dataclass(frozen=True, slots=True)
class PositionChange:
    """Two views of the same ungapped reference position."""

    reference_position: int
    before: PositionEstimate
    after: PositionEstimate

    @property
    def status(self):
        if self.before.issues or self.after.issues:
            return "incomparable"
        if (
            self.before.distribution != self.after.distribution
            or self.before.coverage != self.after.coverage
        ):
            return "changed"
        return "unchanged"

    @property
    def delta_reference_frequency(self):
        """After minus before. Keep equal estimates distinct from missing ones."""
        if self.before.issues or self.after.issues:
            return None
        return self.after.reference_frequency - self.before.reference_frequency


@dataclass(frozen=True, slots=True)
class SamplingWeights:
    """The supplied stratum of each sample and its fixed share of one vote."""

    strata: Mapping[str, str]
    weights: Mapping[str, Fraction]
    n_strata: int


@dataclass(frozen=True, slots=True)
class ConservationComparison:
    """Both source tables and comparisons in ungapped reference order."""

    before: ConservationProfile
    after: ConservationProfile
    positions: tuple[PositionChange, ...]
    min_observed: int
    min_coverage: float
    sampling: SamplingWeights | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            reference=self.before.reference,
            positions=len(self.positions),
            min_observed=self.min_observed,
            min_coverage=self.min_coverage,
            reweighted=self.sampling is not None,
        )

    def for_position(self, position: int) -> PositionChange:
        if isinstance(position, bool) or not isinstance(position, Integral):
            raise TypeError("expected an integer reference position")
        if not 0 <= position < len(self.positions):
            raise ValueError("position outside the reference sequence")
        return self.positions[position]

    def for_group(self, environment, group_index: int) -> PositionChange | None:
        """Reuse an existing projection without adding votes for molecular copies."""
        if (
            environment.family is not self.before
            and environment.family is not self.after
        ):
            raise ValueError("projection must use one of the compared profiles")
        site = environment.for_group(group_index)
        if site.status != "identical" or site.family_position is None:
            return None
        return self.for_position(site.family_position)

    def changed_occurrences(self, position: int) -> tuple[str, ...]:
        """Recover added, removed or realigned source rows, independently of weights."""
        pair = self.for_position(position)
        left = self.before.source_positions(pair.before.column_index)
        right = self.after.source_positions(pair.after.column_index)
        changed = left.keys() ^ right.keys()
        changed.update(k for k in left.keys() & right.keys() if left[k] != right[k])
        return tuple(sorted(changed))


def _estimates(profile, min_observed, min_coverage, sampling=None):
    # Sample counting already checked agreement of every occurrence in a sample.
    if sampling is not None:
        sequences = {r.sample_id: r.aligned for r in profile.rows}
    for index, symbol in zip(
        profile.reference_columns, profile.reference_sequence, strict=True
    ):
        issues = []
        if symbol not in RESOLVED_SYMBOLS:
            issues.append("unresolved_reference")
        if profile.columns is None:
            issues.append("sample_counts_unavailable")
            yield PositionEstimate(index, None, symbol, None, None, None, tuple(issues))
            continue

        column = profile.columns[index]
        if sampling is None:
            counts = {k: Fraction(v) for k, v in column.counts.items()}
            total = column.requested
            represented = None
        else:
            counts = Counter()
            represented_strata = set()
            for sample, sequence in sequences.items():
                letter = sequence[index]
                if letter in RESOLVED_SYMBOLS:
                    counts[letter] += sampling.weights[sample]
                    represented_strata.add(sampling.strata[sample])
            total = sampling.n_strata
            represented = len(represented_strata)

        if column.observed < min_observed:
            issues.append("insufficient_observations")
        # Use the same numerical boundary as the unweighted F1 ranking.
        if float(sum(counts.values(), Fraction()) / total) < min_coverage:
            issues.append("insufficient_coverage")
        yield PositionEstimate(
            index,
            column,
            symbol,
            MappingProxyType(counts),
            total,
            represented,
            tuple(issues),
        )


def _compare(before, after, min_observed, min_coverage, sampling=None):
    _check_support_limits(min_observed, min_coverage)
    first = _estimates(before, min_observed, min_coverage)
    second = _estimates(after, min_observed, min_coverage, sampling)
    positions = tuple(
        PositionChange(i, a, b)
        for i, (a, b) in enumerate(zip(first, second, strict=True))
    )
    return ConservationComparison(
        before, after, positions, min_observed, min_coverage, sampling
    )


def compare_conservation_profiles(
    before: ConservationProfile,
    after: ConservationProfile,
    *,
    min_observed: int,
    min_coverage: float,
) -> ConservationComparison:
    """Compare panels, counting rules or alignments with stable source IDs.

    Shared occurrences must represent the same sample and ungapped sequence.
    Compare one change at a time to interpret its effect. Numeric column
    offsets and source row order never determine correspondence.
    """
    if not all(isinstance(p, ConservationProfile) for p in (before, after)):
        raise TypeError("supply two conservation profiles")
    if before.reference != after.reference:
        raise ValueError("profiles must share the same reference occurrence")
    original = {r.occurrence_id: r for r in before.rows}
    by_sample = {}
    if before.count_by == after.count_by == "sample" and not (
        before.issues or after.issues
    ):
        by_sample = {r.sample_id: r for r in before.rows}
    for row in after.rows:
        previous = original.get(row.occurrence_id)
        if previous is not None and (
            previous.sample_id != row.sample_id
            or previous.aligned.replace("-", "") != row.aligned.replace("-", "")
        ):
            raise ValueError(f"changed identity of occurrence {row.occurrence_id!r}")
        sample = by_sample.get(row.sample_id)
        if sample is not None and sample.aligned.replace(
            "-", ""
        ) != row.aligned.replace("-", ""):
            raise ValueError(f"changed identity of sample {row.sample_id!r}")
    return _compare(before, after, min_observed, min_coverage)


def review_family_sampling(
    profile: ConservationProfile,
    *,
    strata: Mapping[str, str],
    min_observed: int,
    min_coverage: float,
) -> ConservationComparison:
    """Compare equal samples with equal total weight per declared stratum.

    Provide one stratum ID per validated sample ID. Each sample retains
    its share across the alignment. Gaps and unresolved symbols withhold
    their weight from observations but remain in the coverage denominator.
    """
    if not isinstance(profile, ConservationProfile) or profile.count_by != "sample":
        raise ValueError("use a profile counted by sample")
    if profile.columns is None:
        raise ValueError("resolve sample identities before assigning strata")
    samples = {row.sample_id for row in profile.rows}
    if not isinstance(strata, Mapping) or set(strata) != samples:
        raise ValueError("supply a stratum for exactly the sample IDs in the profile")
    labels = dict(strata)
    if any(not isinstance(s, str) or not s.strip() for s in labels.values()):
        raise ValueError("stratum IDs must be nonblank text")
    sizes = Counter(labels.values())
    weights = {key: Fraction(1, sizes[label]) for key, label in labels.items()}
    sampling = SamplingWeights(
        MappingProxyType(labels), MappingProxyType(weights), len(sizes)
    )
    return _compare(profile, profile, min_observed, min_coverage, sampling)
