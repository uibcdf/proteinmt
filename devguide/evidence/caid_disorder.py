"""Replay two deposited CAID3 submissions on the same Disorder-PDB positions."""

import argparse
import json
from collections import Counter
from math import sqrt
from pathlib import Path
from statistics import mean, stdev
from string import ascii_uppercase
from zipfile import ZipFile

from devguide.evidence.region_example import verified_path
from proteinmt.biophysics import PositionProfile, review_position_profile

METHODS = ("Metapredict-v3", "AIUPred")
REFERENCE_SHA256 = "b65848395557c751a818dc38049c89d95534c05fbe6f14651e9f5bfd2bb60469"
ARCHIVE_SHA256 = "188868f53646d8395ef46d8d5e022c400e4234b21d38cfcf3ee91d719f19d84a"


def _blocks(text):
    """Read the single-token identifiers used in these three CAID files."""
    seen = set()
    if not text.startswith(">"):
        raise ValueError("expected a CAID header")
    for block in text[1:].split("\n>"):
        identifier, *rows = block.splitlines()
        if (
            not identifier
            or len(identifier.split()) != 1
            or identifier.strip() != identifier
        ):
            raise ValueError("expected one CAID identifier")
        if identifier in seen:
            raise ValueError(f"duplicate target {identifier}")
        seen.add(identifier)
        yield identifier, rows


def _reference(text):
    targets = {}
    for identifier, rows in _blocks(text):
        sequence, labels = rows
        if not sequence or set(sequence).difference(ascii_uppercase):
            raise ValueError(f"{identifier} has an invalid reference sequence")
        if len(labels) != len(sequence) or set(labels).difference("01-"):
            raise ValueError(f"{identifier} has an invalid reference mask")
        targets[identifier] = sequence, labels
    return targets


def _profiles(text, method, targets):
    """A present, incompatible target has no applicable scores. Keep its key."""
    profiles = {}
    for identifier, rows in _blocks(text):
        if identifier not in targets:
            raise ValueError(f"unexpected target {identifier}")
        sequence, _ = targets[identifier]
        if len(rows) != len(sequence):
            raise ValueError(f"{identifier} has an incomplete or extended prediction")
        letters, values, states = [], [], []
        for expected, row in enumerate(rows, 1):
            index, symbol, score, state = row.split()
            if index != str(expected) or len(symbol) != 1:
                raise ValueError(f"{identifier} has an invalid position")
            value = float(score)
            if not 0 <= value <= 1 or state not in ("0", "1"):
                raise ValueError(f"{identifier} has an invalid score or state")
            letters.append(symbol)
            values.append(value)
            states.append(state)
        profile = PositionProfile(
            method=f"CAID3 {method}",
            endpoint="intrinsic disorder",
            scale="0 to 1, higher scores indicate greater predicted disorder",
            effective_sequence="".join(letters),
            values=tuple(values),
            label=identifier,
        )
        reviewed = review_position_profile(sequence, profile)
        profiles[identifier] = (
            None if reviewed.mismatch_positions else (reviewed.values, "".join(states))
        )
    return profiles


def _auc(positives, negatives):
    """Count concordant pairs on the deposited score grid, giving ties half credit."""
    if not positives or not negatives:
        return None
    lower = twice_wins = 0
    for score in sorted(positives.keys() | negatives.keys()):
        twice_wins += positives[score] * (2 * lower + negatives[score])
        lower += negatives[score]
    return twice_wins / (2 * positives.total() * negatives.total())


def _reported(value):
    """Round only final statistics for a stable cross-platform comparison."""
    return None if value is None else round(value, 12)


def _evaluate(profiles, targets, shared):
    positives, negatives, calls = Counter(), Counter(), Counter()
    within = []
    for identifier in shared:
        _, labels = targets[identifier]
        scores, states = profiles[identifier]
        pos, neg = Counter(), Counter()
        for label, score, state in zip(labels, scores, states, strict=True):
            if label == "-":
                continue
            calls[label, state] += 1
            counts = pos if label == "1" else neg
            counts[score] += 1
        positives.update(pos)
        negatives.update(neg)
        if (auc := _auc(pos, neg)) is not None:
            within.append(auc)

    usable = [key for key, result in profiles.items() if result is not None]
    result = {
        "reported_targets": len(profiles),
        "absent_targets": len(targets) - len(profiles),
        "incompatible_targets": len(profiles) - len(usable),
        "usable_labelled_positions": sum(
            len(targets[key][1]) - targets[key][1].count("-") for key in usable
        ),
        "pooled_auc": _reported(_auc(positives, negatives)),
        "mean_target_auc": _reported(mean(within)) if within else None,
        "true_positives": calls["1", "1"],
        "false_positives": calls["0", "1"],
        "true_negatives": calls["0", "0"],
        "false_negatives": calls["1", "0"],
    }
    return result, within


def _counts(labels):
    counts = Counter("".join(labels))
    return {
        "targets": len(labels),
        "positions": counts.total(),
        "masked": counts["-"],
        "positives": counts["1"],
        "negatives": counts["0"],
    }


def compare(reference, metapredict, aiupred):
    """Compare complete CAID3 score and state records supplied as text.

    The reference fixes the denominator. Missing whole targets reduce coverage.
    This study requires a full ordered row set and both fields for every
    reported target. It never derives a state from a rounded score.
    """
    targets = _reference(reference)
    submissions = {
        method: _profiles(text, method, targets)
        for method, text in zip(METHODS, (metapredict, aiupred), strict=True)
    }
    shared = [
        key
        for key in targets
        if all(profiles.get(key) is not None for profiles in submissions.values())
    ]
    support = _counts([targets[key][1] for key in shared])
    results = {}
    per_target = {}
    for method, profiles in submissions.items():
        results[method], per_target[method] = _evaluate(profiles, targets, shared)
    first, second = METHODS
    differences = [
        a - b for a, b in zip(per_target[first], per_target[second], strict=True)
    ]
    support["two_class_targets"] = len(differences)
    return {
        "reference": _counts([labels for _, labels in targets.values()]),
        "shared": support,
        "constant_auc": 0.5 if support["positives"] and support["negatives"] else None,
        "methods": results,
        "paired_target_auc": {
            "difference": f"{first} minus {second}",
            "higher": {
                first: sum(d > 0 for d in differences),
                second: sum(d < 0 for d in differences),
            },
            "equal": differences.count(0),
            "mean_difference": _reported(mean(differences)) if differences else None,
            "standard_error": (
                _reported(stdev(differences) / sqrt(len(differences)))
                if len(differences) > 1
                else None
            ),
        },
    }


def replay(reference, archive):
    """Check the original local files before reading just the two selected entries."""
    source = Path(verified_path(reference, REFERENCE_SHA256))
    with ZipFile(verified_path(archive, ARCHIVE_SHA256)) as predictions:
        comparison = compare(
            source.read_text(encoding="ascii"),
            *(
                predictions.read(f"predictions/merged/{name}.caid").decode("ascii")
                for name in METHODS
            ),
        )
    return {
        "study": "CAID3 Disorder-PDB",
        "reference_sha256": REFERENCE_SHA256,
        "archive_sha256": ARCHIVE_SHA256,
        **comparison,
    }


def saved_results():
    """Read the small, aggregate-only result from the checkout."""
    return json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", nargs=2, metavar=("REFERENCE", "ARCHIVE"))
    inputs = parser.parse_args().inputs
    result = saved_results()
    if inputs:
        if replay(*inputs) != result:
            raise ValueError("CAID3 replay differs from the saved comparison")
        print("Verified local CAID3 replay")
    else:
        print("Saved CAID3 comparison, no replay")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
