"""Reopen the published Benchmark30 labels and two fixed score files."""

import csv
from pathlib import Path
from statistics import fmean

from devguide.evidence.disorder_panel import target_ranks
from devguide.evidence.region_example import verified_path
from proteinmt.biophysics import PositionProfile, review_position_profile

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
            profile = PositionProfile(
                label=key,
                method=method,
                endpoint="Benchmark30 early folding annotation",
                scale="higher scores indicate early folding",
                effective_sequence=row["Sequence"],
                values=values,
            )
            review = review_position_profile(sequence, profile)
            if review.mismatch_positions or review.values is None:
                raise ValueError("different sequence")
            labels[key] = sequence, states
            scores[key] = review.values
    if labels.keys() != sequences.keys():
        raise ValueError("incomplete benchmark")
    return labels, scores


def replay(directory):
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
    _, _, first = target_ranks(labels, baseline)
    _, _, second = target_ranks(labels, scores)
    return {
        "proteins": len(labels),
        "positions": sum(map(len, sequences.values())),
        "early_labels": sum(states.count("1") for _, states in labels.values()),
        "efoldmine_mean_auc": round(fmean(first.values()), 6),
        "lmefold_mean_auc": round(fmean(second.values()), 6),
        "higher_lmefold": sum(second[k] > first[k] for k in first),
        "higher_efoldmine": sum(first[k] > second[k] for k in first),
        "ties": sum(first[k] == second[k] for k in first),
    }
