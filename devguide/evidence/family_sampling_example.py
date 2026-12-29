"""Show when rebalancing a synthetic family changes the most frequent letter."""

from proteinmt.family import (
    AlignedRow,
    get_conservation_profile,
    review_family_sampling,
)


def example_panel():
    """Three declared strata, five samples, six occurrences and one insertion."""
    rows = (
        AlignedRow("r0", "AC-GT", "s0"),
        AlignedRow("r1", "AC-GA", "s1"),
        AlignedRow("r2", "AC-GS", "s2"),
        AlignedRow("r3", "ASDGT", "s3"),
        AlignedRow("r4", "AS-G-", "s4"),
        AlignedRow("copy", "AC-GT", "s0"),
    )
    strata = {"s0": "A", "s1": "A", "s2": "A", "s3": "B", "s4": "C"}
    return get_conservation_profile(rows, reference="r0", count_by="sample"), strata


def main():
    profile, strata = example_panel()
    comparison = review_family_sampling(
        profile, strata=strata, min_observed=3, min_coverage=0.75
    )
    print("Synthetic alignment with 6 rows, 5 samples and 3 sampling strata")
    print("Equal samples → equal strata, minimum 3 observations and 75% coverage")
    print("Position  Column  Reference frequency  Coverage    Majority   Result")
    for pair in comparison.positions:
        a, b = pair.before, pair.after
        frequency = f"{a.reference_frequency} → {b.reference_frequency}"
        coverage = f"{a.coverage} → {b.coverage}"
        modes = f"{','.join(a.most_frequent)} → {','.join(b.most_frequent)}"
        print(
            f"{pair.reference_position:8d}  {a.column_index:6d}  {frequency:<21}"
            f"{coverage:<12}{modes:<11}{pair.status}"
        )
        if b.issues:
            print("  After weighting", ", ".join(b.issues))


if __name__ == "__main__":
    main()
