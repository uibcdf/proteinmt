"""Read CAID3 reference coverage and check V3 only when explicitly requested."""

from collections import Counter
from pathlib import Path
from statistics import fmean

from devguide.evidence import caid_disorder as caid
from devguide.evidence import metapredict_check as local
from devguide.evidence.region_example import verified_path

# The direct V3 input alphabet is narrower than ProteinMT's resolved letters.
V3_INPUT = frozenset("ACDEFGHIKLMNPQRSTVWY")


def eligible_targets(targets):
    """Use complete canonical inputs. Retain all positions on an eligible input."""
    return {
        key: (sequence, labels)
        for key, (sequence, labels) in targets.items()
        if set(sequence) <= V3_INPUT
    }


def target_ranks(targets, profiles):
    """Retain target identity through the binary reference mask and pooled ranks."""
    positives, negatives = Counter(), Counter()
    aucs = {}
    for key, values in profiles.items():
        if key not in targets:
            raise ValueError("unexpected target")
        sequence, labels = targets[key]
        if len(values) != len(sequence):
            raise ValueError("incomplete profile")
        pos, neg = Counter(), Counter()
        for label, value in zip(labels, values, strict=True):
            if value is None or not 0 <= value <= 1:
                raise ValueError("expected a complete score vector in [0, 1]")
            if label == "1":
                pos[value] += 1
            elif label == "0":
                neg[value] += 1
        positives.update(pos)
        negatives.update(neg)
        auc = caid._auc(pos, neg)
        if auc is not None:
            aucs[key] = auc
    return positives, negatives, aucs


def rank_summary(targets, profiles):
    """Report coverage first and use only positions with binary reference labels."""
    positives, negatives, aucs = target_ranks(targets, profiles)
    return {
        "targets": len(profiles),
        "labelled_positions": positives.total() + negatives.total(),
        "two_class_targets": len(aucs),
        "pooled_auc": caid._reported(caid._auc(positives, negatives)),
        "mean_target_auc": caid._reported(fmean(aucs.values())) if aucs else None,
    }


def installed_summary(eligible, *, source_files=None):
    """Use a fresh interpreter and the same verified V3 checkpoint as lesson 14."""
    if eligible != eligible_targets(eligible):
        raise ValueError("unsupported V3 inputs")
    provider, checkpoint, opened, blocked, _ = local._guarded_provider()
    profiles = {}
    for key, (sequence, _) in eligible.items():
        output = provider.predict_disorder(sequence, **local.OPTIONS)
        if output.shape != (len(sequence),) or output.dtype.str != "<f4":
            raise ValueError("unexpected score shape or precision")
        profiles[key] = local._review(sequence, sequence, output.tolist()).values
    if not opened or set(opened) != {checkpoint}:
        raise RuntimeError("could not verify the actual checkpoint read")
    if set(blocked).difference({"IPv6 socket", "fc-list"}):
        raise RuntimeError("unexpected network or process operation")
    summary = rank_summary(eligible, profiles)
    if source_files is not None:
        from devguide.evidence.family_archives import disorder

        summary["family_comparison"] = disorder(
            *source_files, installed_profiles=profiles
        )
    return summary


def replay(reference, archive, *, installed=False):
    if installed:
        local._provider_files()
    file = Path(verified_path(reference, caid.REFERENCE_SHA256))
    targets = caid._reference(file.read_text(encoding="ascii"))
    eligible = eligible_targets(targets)
    published = caid.replay(reference, archive)
    if published != caid.saved_results():
        raise ValueError("archive replay differs from the saved comparison")
    if published["shared"] != {
        **caid._counts([labels for _, labels in eligible.values()]),
        "two_class_targets": sum(
            "1" in labels and "0" in labels for _, labels in eligible.values()
        ),
    }:
        raise ValueError("different reference coverage")
    result = {
        "excluded": sorted(targets.keys() - eligible.keys()),
        "reference": published["reference"],
        "eligible": published["shared"],
        "archived": {
            method: {k: values[k] for k in ("pooled_auc", "mean_target_auc")}
            for method, values in published["methods"].items()
        },
        "installed": None,
    }
    if installed:
        result["installed"] = installed_summary(
            eligible, source_files=(reference, archive)
        )
    return result
