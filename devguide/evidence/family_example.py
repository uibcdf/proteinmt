"""Run the five-column family example from the root of the checkout."""

from proteinmt.family import AlignedRow, get_conservation_profile


def main():
    rows = (
        AlignedRow("r0", "AC-G-", "s0"),
        AlignedRow("r1", "A-DG-", "s1"),
        AlignedRow("r2", "ASD--", "s2"),
    )
    profile = get_conservation_profile(rows, reference="r0")
    print("Column  Reference  Observed  Most frequent  Fraction")
    for col in profile.columns:
        position = (
            "-" if col.reference_position is None else str(col.reference_position)
        )
        coverage = f"{col.observed}/{col.requested}"
        modes = ", ".join(col.most_frequent) or "-"
        fraction = col.most_frequent_fraction
        value = "undefined" if fraction is None else f"{fraction:g}"
        print(f"{col.index:>6}  {position:>9}  {coverage:>8}  {modes:>13}  {value:>9}")

    print("\nColumn 1 after repeating r0 as another occurrence of sample s0")
    repeated = (*rows, AlignedRow("copy", rows[0].aligned, rows[0].sample_id))
    result = get_conservation_profile(repeated, reference="r0", count_by="sample")
    for unit, columns in (
        ("occurrence", result.occurrence_columns),
        ("sample", result.columns),
    ):
        col = columns[1]
        print(
            f"Per {unit}  {col.observed}/{col.requested} observed  {dict(col.counts)}"
        )

    print("\nColumn 1 after repeating r2 as another occurrence of sample s2")
    repeated = (*rows, AlignedRow("copy", rows[2].aligned, rows[2].sample_id))
    print(
        "Unit        Reference  Coverage  Most frequent fraction  Reference frequency"
    )
    for unit in ("occurrence", "sample"):
        for ref in ("r0", "r2"):
            result = get_conservation_profile(repeated, reference=ref, count_by=unit)
            col = result.columns[1]
            coverage = f"{col.observed}/{col.requested}"
            print(
                f"{unit:<12}{ref} ({result.reference_row.aligned[1]})  {coverage:>9}"
                f"  {col.most_frequent_fraction:>22.3f}  {result.reference_frequencies[1]:>19.3f}"
            )


if __name__ == "__main__":
    main()
