"""Inspect detached PeptideMT evidence and supplied MolSysMT correspondences."""

import re
from dataclasses import dataclass
from typing import Literal, NamedTuple

from proteinmt.characterization import PositionEvidence
from proteinmt.variant import (
    FormComparison,
    Observation,
    compare_forms,
    review_observation,
)


@dataclass(frozen=True, slots=True)
class PeptideReference:
    """An output in one canonical PeptideMT snapshot, including a rowless status."""

    assessment_sha256: str
    snapshot_id: str
    run_id: str
    token: str
    output_key: str
    row_index: int | None

    def __post_init__(self):
        if not re.fullmatch("[a-f0-9]{64}", self.assessment_sha256):
            raise ValueError("invalid peptide assessment digest")
        if not all(
            s.strip()
            for s in (self.snapshot_id, self.run_id, self.token, self.output_key)
        ):
            raise ValueError("incomplete peptide reference")
        # A boolean and an integer compare equal as dictionary keys in Python.
        if self.row_index is not None and (
            type(self.row_index) is not int or self.row_index < 0
        ):
            raise ValueError("expected a nonnegative provider row or None")


def reopen_peptide(saved, reference):
    """Resolve a detached reference through PeptideMT, retaining its native findings."""
    import peptidemt as pm

    review = pm.review_assessments(pm.AssessmentSet.from_json(saved))
    if review["assessment_sha256"] != reference.assessment_sha256:
        raise ValueError("different peptide assessment digest")
    if review["snapshot_id"] != reference.snapshot_id:
        raise ValueError("different peptide snapshot_id")
    run = review["runs"].get(reference.run_id)
    if run is None:
        raise ValueError("unknown peptide run_id")
    matches = [c for c in review["candidates"] if c["token"] == reference.token]
    if len(matches) != 1:
        raise ValueError("expected one peptide input token")
    candidate = matches[0]
    received = candidate["runs"][reference.run_id]
    key = reference.output_key
    if key not in {output["key"] for output in run["outputs"]}:
        raise ValueError("unknown peptide output_key")
    outputs = [item for item in received["outputs"] if item["output_key"] == key]
    status = received["field_status"].get(key)
    if reference.row_index is None:
        if outputs or status is None:
            raise ValueError("expected a declared status without a provider row")
        output = None
    else:
        rows = [item for item in outputs if item["row_index"] == reference.row_index]
        if len(rows) != 1:
            raise ValueError("unknown peptide provider row")
        output = rows[0]
    return {
        "run": run,
        "candidate": candidate,
        "view": received["view"],
        "output": output,
        "status": status,
    }


@dataclass(frozen=True, slots=True)
class Placement:
    """One requested segment occurrence, with an optional group selection."""

    occurrence: str
    label: str
    selection: tuple[int, ...] | None

    def __post_init__(self):
        if not isinstance(self.occurrence, str) or not self.occurrence.strip():
            raise ValueError("placement requires a nonblank occurrence ID")
        if self.selection is not None and (
            not isinstance(self.selection, tuple) or not self.selection
        ):
            raise ValueError("supply a nonempty tuple of group indices or None")


def _positions(query, reference, selection=None):
    import molsysmt as msm

    report = msm.topology.get_invariant_sequence_pairs(
        query,
        reference,
        reference_selection="all" if selection is None else list(selection),
    )
    return PositionEvidence.from_report(report)


class MappedForms(NamedTuple):
    """Keep the compared forms attached to the two axes, including an absent map."""

    comparison: FormComparison
    positions: PositionEvidence | None


def review_form_positions(reference, alternate) -> MappedForms:
    """Locate reference positions on the alternate's supplied sequence axis."""
    comparison = compare_forms(reference, alternate)
    if reference.sequence is None or alternate.sequence is None:
        return MappedForms(comparison, None)
    return MappedForms(comparison, _positions(reference.sequence, alternate.sequence))


@dataclass(frozen=True, slots=True)
class ReagentReview:
    """All placements refer to one isolated result, separate from the whole reagent."""

    peptide: PeptideReference
    placements: tuple[tuple[Placement, PositionEvidence | None], ...]
    placement_issue: (
        Literal["missing_evaluated_sequence", "missing_reagent_sequence"] | None
    )
    whole: Observation

    def __post_init__(self):
        _check_placements(item for item, _ in self.placements)
        if self.placement_issue != "missing_evaluated_sequence" and (
            (self.whole.form.sequence is None)
            != (self.placement_issue == "missing_reagent_sequence")
        ):
            raise ValueError("inconsistent reagent sequence availability")
        for _, evidence in self.placements:
            if (evidence is None) != (self.placement_issue is not None):
                raise ValueError("inconsistent placement evidence")


def _check_placements(placements):
    ids = [item.occurrence for item in placements]
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("supply distinct nonblank placement occurrence IDs")


def review_reagent(form, placements, *, saved, peptide, readout, reading=None):
    """Review two kinds of evidence independently for a supplied protein reagent."""
    placements = tuple(placements)
    _check_placements(placements)
    isolated = reopen_peptide(saved, peptide)
    view = isolated["view"]
    issue = None
    if not view or not view.get("sequence"):
        issue = "missing_evaluated_sequence"
    elif form.sequence is None:
        issue = "missing_reagent_sequence"
    mapped = []
    for item in placements:
        evidence = None
        if issue is None:
            evidence = _positions(view["sequence"], form.sequence, item.selection)
        mapped.append((item, evidence))
    whole = review_observation(form, readout, reading)
    return ReagentReview(peptide, tuple(mapped), issue, whole)
