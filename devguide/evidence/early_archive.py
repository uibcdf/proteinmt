"""Reopen the published Benchmark30 labels and two fixed score files."""

import csv
from pathlib import Path

import proteinmt as pmt
from devguide.evidence.region_example import verified_path

PINS = {
    "Benchmark30.fasta": "2e198a194f7d1e3f9de63549d27917493936c9e1bdff0e4619e06b174e18d665",
    "efoldmine_predictions.csv": "dafb0043c113bb3cca0623dc02bc1d528841e5eeb7697d37c4e552dd83fe2c0d",
    "esm2_t30_predictions.csv": "97b487774e5c4e89267b3f163aee3133bcd7b48a48ff28ca9b7496984f1b7b33",
}


def _read(path, method, sequences):
    labels, scores = {}, {}
    with open(path, encoding="ascii", newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["ID"]
            if key in labels or key not in sequences:
                raise ValueError("unexpected or duplicate protein")
            sequence = sequences[key]
            states = "".join(
                row["True_label"].removeprefix("[").removesuffix("]").split()
            )
            if int(row["Length"]) != len(sequence) or len(states) != len(sequence):
                raise ValueError("incorrect axis length")
            if set(states) != {"0", "1"}:
                raise ValueError("expected both deposited label classes")
            values = tuple(
                float(v) for v in row["Prediction_score"].strip("[]").split(",")
            )
            if not all(0 <= value <= 1 for value in values):
                raise ValueError("expected deposited scores in [0, 1]")
            profile = pmt.biophysics.PositionProfile(
                label=key,
                method=method,
                endpoint="Benchmark30 early folding annotation",
                scale="higher scores indicate early folding",
                effective_sequence=row["Sequence"],
                values=values,
            )
            labels[key] = sequence, states
            scores[key] = profile
    if labels.keys() != sequences.keys():
        raise ValueError("incomplete benchmark")
    return labels, scores


def panel(directory):
    """Keep the author's binary labels distinct from measured exchange rates."""
    from Bio import SeqIO

    files = {
        name: verified_path(Path(directory) / name, digest)
        for name, digest in PINS.items()
    }
    sequences = {
        key: str(record.seq)
        for key, record in SeqIO.to_dict(
            SeqIO.parse(files["Benchmark30.fasta"], "fasta")
        ).items()
    }
    labels, baseline = _read(files["efoldmine_predictions.csv"], "EFoldMine", sequences)
    other, scores = _read(files["esm2_t30_predictions.csv"], "LMEFold", sequences)
    if labels != other:
        raise ValueError("disagreement between the two deposited label sets")
    comparisons = []
    for key, (sequence, states) in labels.items():
        reference = pmt.biophysics.PositionLabels(
            reference=pmt.variant.ProteinForm(key, sequence, None, None, None),
            source="Benchmark30 True_label",
            endpoint="Benchmark30 early folding annotation",
            labels=tuple(map(int, states)),
        )
        result = pmt.biophysics.compare_position_profiles(
            reference,
            (baseline[key], scores[key]),
            higher_is_positive=True,
        )
        if result.shared_issues or len(result.shared_positions) != len(sequence):
            raise ValueError(f"unexpected score or label coverage on {key!r}")
        comparisons.append(result)
    return pmt.biophysics.compare_profile_panel(comparisons, baseline="EFoldMine")


def replay(directory):
    """Reproduce the archived summary using the public comparison."""
    results = panel(directory)
    means = results.by_protein
    low, high = means.omission_range
    return {
        "proteins": means.proteins,
        "positions": results.shared_positions,
        "early_labels": sum(c.shared_positives for c in results.comparisons),
        "efoldmine_mean_auc": round(means.baseline_auroc, 6),
        "lmefold_mean_auc": round(means.other_auroc, 6),
        "higher_lmefold": sum(unit.difference > 0 for unit in means.units),
        "higher_efoldmine": sum(unit.difference < 0 for unit in means.units),
        "ties": sum(unit.difference == 0 for unit in means.units),
        "omit_one_mean_difference_range": (round(low, 6), round(high, 6)),
    }
