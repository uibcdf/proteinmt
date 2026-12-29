"""Review a position map against the two frozen function predictions (E2)."""

import hashlib
import json
import re
from collections.abc import Mapping
from dataclasses import asdict, dataclass, field
from typing import Literal

from devguide.evidence.study import SOURCE_SHA256, check_inputs, sample

# Each review may retain only one row of the pinned fixture. Check that
# row independently even when observations.json is unavailable on readback.
_PREDICTION_SHA256 = {
    "example-1": "67a9a0b409d5b927c674bee33f00c6ccabcda18f9704c01bab2a56695f9e1137",
    "example-2": "ab9dc76878d64a24ad82bc14c640a60ee8d6adf0737261c4b998a885cfb0a0ca",
}


@dataclass(frozen=True, slots=True)
class MapRevision:
    """A named successor to the original map, declared separately from its bytes."""

    revision_id: str
    parent_sha256: str
    sha256: str

    def __post_init__(self):
        name = self.revision_id
        if not isinstance(name, str) or name.strip() in ("", "original"):
            raise ValueError("revision_id must name a new map revision")
        for attribute in ("parent_sha256", "sha256"):
            value = getattr(self, attribute)
            if not isinstance(value, str) or not re.fullmatch("[a-f0-9]{64}", value):
                raise ValueError(f"{attribute} must be a lowercase SHA-256 digest")


@dataclass(frozen=True, slots=True)
class PublishedScore:
    """Original observation and input references, independent of later map checks."""

    occurrence: str
    subject: str
    sequence_sha256: str
    input_length: int
    route: str
    term: str
    reported_score: str
    checkpoint: str | None
    model_coverage: str | None
    ordered_map_sha256: str | None
    contact_archive_sha256: str | None
    structure_sha256: str | None

    def __post_init__(self):
        row = json.dumps(asdict(self), sort_keys=True, separators=(",", ":"))
        if hashlib.sha256(row.encode("ascii")).hexdigest() != _PREDICTION_SHA256.get(
            self.occurrence
        ):
            raise ValueError("prediction does not match the pinned study row")


@dataclass(frozen=True, slots=True)
class Finding:
    """Impact on one original occurrence, restricted to this map check."""

    occurrence: str
    route: str
    term: str
    prediction: PublishedScore | None
    status: Literal["unchanged", "needs_review", "unresolved"]
    reason: str

    def __post_init__(self):
        score = self.prediction
        if score is not None and (score.occurrence, score.route, score.term) != (
            self.occurrence,
            self.route,
            self.term,
        ):
            raise ValueError("prediction does not match finding")

    @property
    def reported_score(self):
        return self.prediction.reported_score if self.prediction else None


@dataclass(frozen=True, slots=True)
class Review:
    """A single occurrence or the original comparison C1 with its two inputs."""

    target: str
    revision: MapRevision | None
    findings: tuple[Finding, ...]
    study_sha256: str = field(default=SOURCE_SHA256, init=False)

    def __post_init__(self):
        if self.target == "C1":
            expected = tuple(_PREDICTION_SHA256)
        elif self.target in _PREDICTION_SHA256:
            expected = (self.target,)
        else:
            raise ValueError("unknown review target")
        if tuple(f.occurrence for f in self.findings) != expected:
            raise ValueError("findings do not match the review target")
        # A stored finding records whether a map was available at review time.
        # Checking its consistency does not establish present access to the map.
        for f in self.findings:
            if f.prediction is None:
                outcome = ("unresolved", "missing_occurrence")
            else:
                outcome = _map_outcome(
                    f.prediction.ordered_map_sha256,
                    self.revision,
                    available=f.reason != "missing_map",
                )
            if (f.status, f.reason) != outcome:
                raise ValueError("inconsistent map finding")

    @property
    def question(self) -> str:
        return "evidence_for_same_term" if self.target == "C1" else "map_dependency"

    def _affected(self, status):
        affected = tuple(f.occurrence for f in self.findings if f.status == status)
        if affected and self.target == "C1":
            return (*affected, "C1")
        return affected

    @property
    def needs_review(self) -> tuple[str, ...]:
        return self._affected("needs_review")

    @property
    def unresolved(self) -> tuple[str, ...]:
        return self._affected("unresolved")


def _map_outcome(original, revision, *, available):
    if original is None:
        return "unchanged", "no_map_dependency"
    if revision is not None and revision.parent_sha256 != original:
        raise ValueError("map revision refers to a different parent")
    if not available:
        return "unresolved", "missing_map"
    if revision is not None and revision.sha256 != original:
        return "needs_review", "changed_map"
    return "unchanged", "same_map"


def review_map_revision(
    records: Mapping[str, Mapping[str, object]],
    *,
    target: str = "C1",
    map_bytes: bytes | None = None,
    revision: MapRevision | None = None,
) -> Review:
    """Check the original records and assess reuse for the supplied map only.

    Select one occurrence or C1, the comparison of the two printed terms.
    A missing record stays unresolved even when the reference names it.
    The optional revision declares a new map. Without it, supplied bytes
    must match the original. This check cannot establish map correctness,
    model coverage, calibration or predictive accuracy.
    """
    predictions = sample()["predictions"]
    if target != "C1":
        predictions = [p for p in predictions if p["occurrence"] == target]
        if not predictions:
            raise ValueError(f"unknown review target {target!r}")
    if not isinstance(records, Mapping):
        raise TypeError("records must be keyed by occurrence")
    if revision is not None and not isinstance(revision, MapRevision):
        raise TypeError("revision must be a MapRevision or None")
    if map_bytes is not None and not isinstance(map_bytes, bytes):
        raise TypeError("map_bytes must be bytes or None")
    findings = []
    for row in predictions:
        key = row["occurrence"]
        prediction = None
        if key in records:
            check_inputs(key, records[key], row)
            prediction = PublishedScore(**row)
        original = row["ordered_map_sha256"]
        status, reason = _map_outcome(
            original, revision, available=map_bytes is not None
        )
        if original is not None and map_bytes is not None:
            expected = original if revision is None else revision.sha256
            if hashlib.sha256(map_bytes).hexdigest() != expected:
                raise ValueError("map bytes disagree with the declared digest")
        if prediction is None:
            status, reason = "unresolved", "missing_occurrence"
        findings.append(
            Finding(key, row["route"], row["term"], prediction, status, reason)
        )
    return Review(target, revision, tuple(findings))


def example_revision():
    """Return the pinned swap and its bytes for the hypothetical revision."""
    data = sample()
    structural = next(p for p in data["predictions"] if p["route"] == "contacts")
    order = list(range(structural["input_length"]))
    order[0], order[6] = order[6], order[0]
    payload = json.dumps(list(enumerate(order)), separators=(",", ":")).encode("ascii")
    revision = MapRevision(
        "swap-0-6",
        structural["ordered_map_sha256"],
        data["swapped_map_sha256"],
    )
    return revision, payload


def main():
    records = {row["occurrence"]: row for row in sample()["predictions"]}
    revision, payload = example_revision()
    report = review_map_revision(records, map_bytes=payload, revision=revision)
    print(f"Map revision {revision.revision_id} (illustrative)")
    print(report.target, report.question)
    for f in report.findings:
        print(f.occurrence, f.route, f.term, f.reported_score, f.status, f.reason)
    print("Review required for", ", ".join(report.needs_review))
    print("Model coverage, checkpoint and calibration remain unknown.")


if __name__ == "__main__":
    main()
