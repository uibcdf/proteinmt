"""Sensitivity checks on fixed public archives with a separate Pfam crosswalk."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import fmean
from zipfile import ZipFile

import proteinmt as pmt
from devguide.evidence import caid_disorder as caid
from devguide.evidence import ddg_benchmark as ddg
from devguide.evidence.disorder_panel import eligible_targets, target_ranks
from devguide.evidence.region_example import verified_path

ROOT = Path(__file__).parent
CROSSWALKS = {
    "caid": "22fe457e215ec45abb7328e9ea2eee1968ae44a64b31a59ffae13c336bee7a63",
    "s461": "aacfc2f74f6cbd0656974a79c755db8e4615c93ea358a163348f202002798156",
}


def assignments(panel, targets):
    """Keep every identifier, including unresolved accessions and empty annotations."""
    path = verified_path(ROOT / f"{panel}_pfam.tsv", CROSSWALKS[panel])
    with open(path, encoding="ascii", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    mapping = {
        row["target"]: frozenset()
        if row["pfam"] == "-"
        else frozenset(row["pfam"].split(";"))
        for row in rows
    }
    if len(mapping) != len(rows) or mapping.keys() != set(targets):
        raise ValueError("different or duplicated crosswalk targets")
    return mapping


def groups(mapping):
    """Preserve the original study interface for the two pinned crosswalks."""
    return pmt.family.review_family_partition(
        mapping, source="frozen Pfam crosswalk"
    ).blocks


def split_issues(mapping, development, evaluation):
    """Report incomplete labels and overlap on the declared inventory only."""
    partition = pmt.family.review_family_partition(
        mapping,
        source="supplied crosswalk",
        development=development,
        evaluation=evaluation,
    )
    return {
        "unassigned": list(partition.unassigned),
        "shared_groups": list(partition.shared_blocks),
    }


def disorder_panel(reference, archive):
    """Read both original score vectors on the same canonical-input cohort."""
    path = Path(verified_path(reference, caid.REFERENCE_SHA256))
    targets = caid._reference(path.read_text(encoding="ascii"))
    mapping = assignments("caid", targets)
    eligible = eligible_targets(targets)
    partition = pmt.family.review_family_partition(
        {k: mapping[k] for k in eligible},
        source="caid_pfam.tsv sha256 " + CROSSWALKS["caid"],
        sequences={k: seq for k, (seq, _) in eligible.items()},
    )
    methods = []
    with ZipFile(verified_path(archive, caid.ARCHIVE_SHA256)) as predictions:
        for method in caid.METHODS:
            text = predictions.read(f"predictions/merged/{method}.caid").decode("ascii")
            methods.append(
                {
                    k: profile
                    for k, profile, _ in caid._profile_records(text, method, targets)
                }
            )
    comparisons = []
    for key, (sequence, mask) in eligible.items():
        labels = pmt.biophysics.PositionLabels(
            reference=pmt.variant.ProteinForm(key, sequence, None, None, None),
            endpoint="intrinsic disorder",
            source="CAID3 Disorder-PDB",
            labels=tuple(None if x == "-" else int(x) for x in mask),
        )
        comparisons.append(
            pmt.biophysics.compare_position_profiles(
                labels,
                [m[key] for m in methods],
                higher_is_positive=True,
            )
        )
    return pmt.biophysics.compare_profile_panel(
        comparisons, baseline="CAID3 AIUPred", partition=partition
    )


def _mean(values):
    return round(fmean(values), 6) if values else None


def _disorder_metrics(eligible, scores, assigned, blocks):
    if scores.keys() != eligible.keys():
        raise ValueError("different coverage of eligible targets")
    _, _, aucs = target_ranks(eligible, scores)
    per_target = {key: aucs[key] for key in assigned if key in aucs}
    values = [
        fmean(per_target[k] for k in block if k in per_target)
        for block in blocks
        if any(k in per_target for k in block)
    ]
    return {
        "eligible_two_class": len(aucs),
        "eligible_mean_auc": _mean(aucs.values()),
        "assigned_two_class": len(per_target),
        "scored_groups": len(values),
        "assigned_mean_auc": _mean(per_target.values()),
        "group_mean_auc": _mean(values),
    }


def disorder(reference, archive, *, installed_profiles=None):
    """Balance the archive by connected groups, retaining only two-class targets."""
    path = Path(verified_path(reference, caid.REFERENCE_SHA256))
    targets = caid._reference(path.read_text(encoding="ascii"))
    mapping = assignments("caid", targets)
    eligible = eligible_targets(targets)
    assigned = {k: mapping[k] for k in eligible if mapping[k]}
    blocks = groups(assigned)
    metrics = {}
    with ZipFile(verified_path(archive, caid.ARCHIVE_SHA256)) as predictions:
        for method in caid.METHODS:
            text = predictions.read(f"predictions/merged/{method}.caid").decode("ascii")
            profiles = caid._profiles(text, method, targets)
            scores = {
                k: profiles[k][0] for k in eligible if profiles.get(k) is not None
            }
            metrics[method] = _disorder_metrics(eligible, scores, assigned, blocks)
            if installed_profiles is not None and method == "Metapredict-v3":
                current = _disorder_metrics(
                    eligible, installed_profiles, assigned, blocks
                )
                differences = [
                    abs(x - y)
                    for key in eligible
                    for x, y in zip(installed_profiles[key], scores[key], strict=True)
                ]
                metrics["installed"] = dict(
                    current,
                    all_positions=len(differences),
                    mean_absolute_difference=round(fmean(differences), 9),
                    maximum_absolute_difference=round(max(differences), 9),
                )
    return {
        "eligible": len(eligible),
        "unassigned": len(eligible) - len(assigned),
        "groups": len(blocks),
        "largest_group": max(map(len, blocks)),
        "methods": metrics,
    }


def stability(original, revision):
    """Give each PDB equal weight within its group on the paired direct records."""
    with open(
        verified_path(original, ddg.ORIGINAL), encoding="utf-8", newline=""
    ) as stream:
        cases = ddg._original(csv.DictReader(stream))
    with open(
        verified_path(revision, ddg.REVISION), encoding="utf-8-sig", newline=""
    ) as stream:
        _, revised = ddg._retained(cases, csv.DictReader(stream))
    mapping = assignments("s461", {row.pdb for row in revised})
    blocks = groups(mapping)
    errors = defaultdict(list)
    for row in revised:
        if mapping[row.pdb] and all(value is not None for value in row.direct):
            errors[row.pdb].append(
                tuple(abs(value - row.observed) for value in row.direct)
            )
    methods = {}
    for index, method in enumerate(ddg.METHODS):
        means = {key: fmean(row[index] for row in rows) for key, rows in errors.items()}
        values = [
            fmean(means[k] for k in block if k in means)
            for block in blocks
            if any(k in means for k in block)
        ]
        methods[method] = {
            "pdb_mean_mae": _mean(means.values()),
            "group_mean_mae": _mean(values),
        }
    return {
        "unassigned": sorted(k for k in mapping if not mapping[k]),
        "groups": len(blocks),
        "paired_groups": sum(any(key in errors for key in block) for block in blocks),
        "paired_entries": len(errors),
        "paired_rows": sum(map(len, errors.values())),
        "methods": methods,
    }
