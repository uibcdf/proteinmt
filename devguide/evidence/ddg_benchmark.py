"""Recheck published DDGun and DDGun3D values on two fixed label releases."""

import argparse
import csv
import json
import math
import random
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, replace
from pathlib import Path
from statistics import correlation, fmean, median, quantiles

from devguide.evidence.region_example import verified_path

ORIGINAL = "def876c7515278aa05ba29b33edaad10417aa91cfdcab68d1bebfb09f2cd2eee"
REVISION = "050ccca2631a848ed427d7ba5304d921a29142b50bd06970ebede51d2c44f456"
METHODS = ("DDGun", "DDGun3D")
UNIT = "kcal/mol"
REPLICATES = 5000
SEED = 20261229


@dataclass(frozen=True)
class _Row:
    """One archive entry, in folding kcal/mol on both source axes."""

    pdb: str
    observed: float
    direct: tuple[float | None, ...]
    inverse: tuple[float | None, ...]
    source_context: tuple[str, str, str] = ("", "", "")


def _folding(value):
    """The two archive schemas specify unfolding, alternate minus reference."""
    energy = float(value)
    if not math.isfinite(energy):
        raise ValueError("nonfinite archive energy")
    return -energy


def _estimates(row, direction):
    cells = (row[f"{method}_{direction}"] for method in METHODS)
    return tuple(None if value == "" else _folding(value) for value in cells)


def _original(rows):
    cases = {}
    for row in rows:
        pdb, protein, change = row["PDB_wild"], row["Protein"], row["PDB_Mut"]
        if (
            len(pdb) != 4
            or len(protein) != 5
            or protein[:4] != pdb
            or not re.fullmatch(r"[A-Z][0-9]+[A-Z]", change)
        ):
            raise ValueError("invalid archive position")
        # S461 MUT_D inserts the chain before the deposited residue number.
        key = pdb, change[0] + protein[-1] + change[1:]
        if key in cases:
            raise ValueError("duplicate original key")
        observed = _folding(row["DDG_checked_dir"])
        if (
            row["Mut_PDB"] != change[-1] + change[1:-1] + change[0]
            or _folding(row["DDG_checked_inv"]) != -observed
        ):
            raise ValueError("inconsistent inverse label")
        cases[key] = _Row(
            pdb,
            observed,
            _estimates(row, "dir"),
            _estimates(row, "inv"),
            (row["DOI"], row["TEMP"], row["pH"]),
        )
    return cases


def _retained(cases, rows):
    revised = {}
    for row in rows:
        key = row["PDB"], row["MUT_D"]
        if key in revised or key not in cases:
            raise ValueError("duplicate or unpaired revised key")
        revised[key] = replace(cases[key], observed=_folding(row["ddG_D"]))
    return [cases[key] for key in revised], list(revised.values())


def _mean(values):
    return round(fmean(values), 6) if values else None


def _errors(rows, index):
    usable = [row for row in rows if row.direct[index] is not None]
    errors = [row.direct[index] - row.observed for row in usable]
    return {
        "count": len(usable),
        "unit": UNIT,
        "mae": _mean([abs(e) for e in errors]),
        "signed_bias": _mean(errors),
        "zero_mae": _mean([abs(row.observed) for row in usable]),
    }


def _reversal(rows, index):
    sums = [
        r.direct[index] + r.inverse[index]
        for r in rows
        if r.direct[index] is not None and r.inverse[index] is not None
    ]
    return {
        "pairs": len(sums),
        "inverse_only": sum(
            r.direct[index] is None and r.inverse[index] is not None for r in rows
        ),
        "unit": UNIT,
        "mean_absolute_sum": _mean([abs(s) for s in sums]),
        "mean_half_sum": _mean([s / 2 for s in sums]),
    }


def _paired(groups):
    """Each resampled occurrence contributes all its paired absolute errors."""
    blocks = []
    for pdb in sorted(groups):
        values = [
            abs(r.direct[1] - r.observed) - abs(r.direct[0] - r.observed)
            for r in groups[pdb]
        ]
        blocks.append((math.fsum(values), len(values)))
    interval = None
    if len(blocks) > 1:
        rng = random.Random(SEED)
        draws = []
        for _ in range(REPLICATES):
            sample = rng.choices(blocks, k=len(blocks))
            totals, counts = zip(*sample)
            draws.append(math.fsum(totals) / sum(counts))
        cuts = quantiles(draws, n=40, method="inclusive")
        interval = [round(cuts[0], 6), round(cuts[-1], 6)]
    return {
        "unit": UNIT,
        "by_row": round(math.fsum(s for s, _ in blocks) / sum(n for _, n in blocks), 6)
        if blocks
        else None,
        "by_entry": _mean([total / count for total, count in blocks]),
        "by_row_interval_95": interval,
    }


def _ranks(groups):
    scores = {name: [] for name in METHODS}
    short = constant = 0
    for rows in groups.values():
        if len(rows) < 3:
            short += 1
            continue
        observed = [r.observed for r in rows]
        columns = list(zip(*(r.direct for r in rows), strict=True))
        if any(len(set(col)) < 2 for col in [observed, *columns]):
            constant += 1
            continue
        if sys.version_info < (3, 12):
            raise RuntimeError("The optional rank replay needs Python 3.12 or later")
        for name, column in zip(METHODS, columns, strict=True):
            scores[name].append(correlation(observed, column, method="ranked"))
    return {
        "fewer_than_three": short,
        "constant": constant,
        "usable": len(groups) - short - constant,
        "median_spearman": {
            name: round(median(v), 6) if v else None for name, v in scores.items()
        },
    }


def _summary(rows):
    shared = [row for row in rows if None not in row.direct]
    groups = defaultdict(list)
    for row in shared:
        groups[row.pdb].append(row)

    def errors(subset):
        return {name: _errors(subset, i) for i, name in enumerate(METHODS)}

    return {
        "requested": len(rows),
        "entries": len({r.pdb for r in rows}),
        "available": errors(rows),
        "reversal": {name: _reversal(rows, i) for i, name in enumerate(METHODS)},
        "common": errors(shared),
        "common_entries": len(groups),
        "largest_five_rows": sum(sorted(map(len, groups.values()), reverse=True)[:5]),
        "missing_original_context_rows": sum("" in r.source_context for r in shared),
        "multiple_original_contexts_entries": sum(
            len({r.source_context for r in group}) > 1 for group in groups.values()
        ),
        "at_most_half_kcal_mol": errors([r for r in shared if abs(r.observed) <= 0.5]),
        "above_half_kcal_mol": errors([r for r in shared if abs(r.observed) > 0.5]),
        "paired_mae_3d_minus_sequence": _paired(groups),
        "within_entry": _ranks(groups),
    }


def replay(original, revision):
    """Recalculate aggregate statistics only from the two pinned local CSVs."""
    with open(
        verified_path(original, ORIGINAL), encoding="utf-8", newline=""
    ) as source:
        cases = _original(csv.DictReader(source))
    with open(
        verified_path(revision, REVISION), encoding="utf-8-sig", newline=""
    ) as source:
        retained, revised = _retained(cases, csv.DictReader(source))
    changes = [
        (a.observed, b.observed)
        for a, b in zip(retained, revised, strict=True)
        if a.observed != b.observed
    ]
    return {
        "s669_sha256": ORIGINAL,
        "s461_sha256": REVISION,
        "resampling": {"unit": "PDB entry", "replicates": REPLICATES, "seed": SEED},
        "changed": len(changes),
        "opposite_sign": sum(a * b < 0 for a, b in changes),
        "original": _summary(list(cases.values())),
        "retained": _summary(retained),
        "revised": _summary(revised),
    }


def saved_results():
    """Load the aggregate record without opening either source dataset."""
    data = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf-8"))
    if (data["s669_sha256"], data["s461_sha256"]) != (ORIGINAL, REVISION):
        raise ValueError("different study inputs")
    for name in ("original", "retained", "revised"):
        panel = data[name]
        fields = [panel["paired_mae_3d_minus_sequence"]]
        for subset in (
            "available",
            "common",
            "reversal",
            "at_most_half_kcal_mol",
            "above_half_kcal_mol",
        ):
            fields.extend(panel[subset][m] for m in METHODS)
        if any(item["unit"] != UNIT for item in fields):
            raise ValueError("different energy unit in saved comparison")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", nargs=2, metavar=("S669", "S461"))
    inputs = parser.parse_args().inputs
    result = saved_results()
    if inputs:
        if replay(*inputs) != result:
            raise ValueError("archive replay differs from the saved comparison")
        print("Verified both archives and reproduced all aggregates")
    else:
        print("Saved aggregate comparison, no replay")
    for panel in ("original", "retained", "revised"):
        data = result[panel]
        print(panel, data["requested"], "requested rows")
        for name, error in data["common"].items():
            print(name, error["count"], "shared rows, MAE", error["mae"], error["unit"])
        print("Paired MAE difference", data["paired_mae_3d_minus_sequence"])


if __name__ == "__main__":
    main()
