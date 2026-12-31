"""Place one detached PeptideMT result on a product supplied by the user."""

import re
from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from numbers import Integral
from typing import Literal

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt._sequence import _check_reference_sequence
from proteinmt.characterization import PositionEvidence
from proteinmt.variant import (
    Observation,
    ProteinForm,
    Reading,
    Readout,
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
        if not isinstance(self.assessment_sha256, str) or not re.fullmatch(
            "[a-f0-9]{64}", self.assessment_sha256
        ):
            raise ValueError("invalid peptide assessment digest")
        if not all(
            isinstance(s, str) and s.strip()
            for s in (self.snapshot_id, self.run_id, self.token, self.output_key)
        ):
            raise ValueError("incomplete peptide reference")
        # A boolean and an integer compare equal as dictionary keys in Python.
        if self.row_index is not None and (
            type(self.row_index) is not int or self.row_index < 0
        ):
            raise ValueError("expected a nonnegative provider row or None")

    def resolve(self, review: Mapping) -> dict:
        """Locate this output in a trusted peptidemt.review_assessments result.

        Use a fresh review of the original snapshot. The digest belongs to
        PeptideMT. This lookup does not authenticate an edited dictionary.
        """
        if not isinstance(review, Mapping):
            raise TypeError("expected a PeptideMT review")
        try:
            return self._resolve(review)
        except (KeyError, TypeError, AttributeError) as error:
            raise ValueError("incomplete PeptideMT review") from error

    def _resolve(self, review):
        reference = self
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
            rows = [
                item
                for item in outputs
                if type(item["row_index"]) is int
                and item["row_index"] == reference.row_index
            ]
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
class PeptidePlacement:
    """One occurrence, optionally restricted to positions on the product sequence."""

    occurrence: str
    label: str
    selection: tuple[int, ...] | None

    def __post_init__(self):
        if not isinstance(self.occurrence, str) or not self.occurrence.strip():
            raise ValueError("placement requires a nonblank occurrence ID")
        if not isinstance(self.label, str):
            raise TypeError("expected a display label")
        if self.selection is not None:
            if not isinstance(self.selection, tuple) or not self.selection:
                raise ValueError("supply a nonempty tuple of product positions or None")
            if any(
                isinstance(i, bool) or not isinstance(i, Integral) or i < 0
                for i in self.selection
            ):
                raise ValueError("expected nonnegative product positions")
            if any(i >= j for i, j in zip(self.selection, self.selection[1:])):
                raise ValueError("expected increasing product positions")


def _check_placements(placements):
    ids = []
    for item in placements:
        if not isinstance(item, PeptidePlacement):
            raise TypeError("expected PeptidePlacement records")
        ids.append(item.occurrence)
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("supply distinct nonblank placement occurrence IDs")


@dataclass(frozen=True, slots=True)
class PeptideProductReview:
    """All placements refer to one isolated result, separate from the whole reagent."""

    peptide: PeptideReference
    placements: tuple[tuple[PeptidePlacement, PositionEvidence | None], ...]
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

    def for_occurrence(self, occurrence: str) -> PositionEvidence | None:
        """Read the MolSysMT correspondence for one requested occurrence."""
        for placement, mapping in self.placements:
            if placement.occurrence == occurrence:
                return mapping
        raise KeyError(occurrence)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            product=self.whole.form.form_id,
            placements=len(self.placements),
            placement_issue=self.placement_issue,
            whole_issues=self.whole.issues,
        )


def _placement_map(sequence, product, placement):
    from proteinmt._providers import molecular_tools

    selection = placement.selection
    report = molecular_tools().topology.get_invariant_sequence_pairs(
        "amino_acids_1:" + sequence,
        "amino_acids_1:" + product,
        reference_selection="all" if selection is None else list(selection),
    )
    result = PositionEvidence.from_report(report)
    axis = tuple(range(len(product))) if selection is None else selection
    if (
        result.query_indices != tuple(range(len(sequence)))
        or result.selected_reference_indices != axis
    ):
        raise ValueError("different MolSysMT placement axes")
    return result


def review_peptide_product(
    product: ProteinForm,
    placements: Iterable[PeptidePlacement],
    *,
    assessment: Mapping,
    peptide: PeptideReference,
    readout: Readout,
    reading: Reading | None = None,
    return_recorda: bool = False,
) -> PeptideProductReview | tuple[PeptideProductReview, object]:
    """Link one reviewed peptide result to a separate whole-protein observation.

    Pass a fresh peptidemt.review_assessments result and its detached
    reference. Each requested occurrence restricts the alignment to
    zero-based positions on the product sequence, or uses the full axis.
    MolSysMT supplies the correspondence. A match concerns letters alone.
    Only the separate reading on the complete product can supply its value.
    """
    from proteinmt._design_arguments import product_request

    with _operation(
        "design.review_peptide_product",
        "peptide_product",
        return_recorda,
        inputs=lambda: {
            "product": product.form_id if isinstance(product, ProteinForm) else None,
            "assessment_sha256": peptide.assessment_sha256
            if isinstance(peptide, PeptideReference)
            else None,
            "snapshot": peptide.snapshot_id
            if isinstance(peptide, PeptideReference)
            else None,
            "run": peptide.run_id if isinstance(peptide, PeptideReference) else None,
            "output_key": peptide.output_key
            if isinstance(peptide, PeptideReference)
            else None,
            "row": peptide.row_index if isinstance(peptide, PeptideReference) else None,
            "reading_source": reading.source if isinstance(reading, Reading) else None,
            **(
                {
                    f"occurrence_{i}": item.occurrence
                    for i, item in enumerate(placements)
                    if isinstance(item, PeptidePlacement)
                }
                if type(placements) in (tuple, list) and len(placements) <= 32
                else {"occurrences_omitted": True}
            ),
        },
        parameters={
            key: getattr(readout, key) if isinstance(readout, Readout) else None
            for key in ("endpoint", "assay", "conditions", "scale")
        },
        omit=("assessment", "sequence"),
    ) as run:
        placements, received = product_request(product, placements, assessment, peptide)
        whole = review_observation(product, readout, reading)
        view = received["view"]
        if view is not None and not isinstance(view, Mapping):
            raise ValueError("invalid evaluated peptide view")
        sequence = view.get("sequence") if view else None
        issue = None
        if sequence is None:
            issue = "missing_evaluated_sequence"
        elif product.sequence is None:
            issue = "missing_reagent_sequence"
        else:
            _check_reference_sequence(sequence)
        mapped = tuple(
            (item, None if issue else _placement_map(sequence, product.sequence, item))
            for item in placements
        )
        result = PeptideProductReview(peptide, mapped, issue, whole)
        if run is not None and run.captures_outputs:
            run.output(
                "product",
                {
                    "requested": len(mapped),
                    "placement_issue": issue,
                    "evaluated_length": len(sequence) if issue is None else None,
                    "methods": dict(Counter(m.method for _, m in mapped if m)),
                    "placement_status": dict(Counter(m.status for _, m in mapped if m)),
                    "pair_status": dict(
                        Counter(s for _, m in mapped if m for s in m.pair_status)
                    ),
                    "exact_matches": sum(
                        m is not None and m.exact_positions is not None
                        for _, m in mapped
                    ),
                    "whole_issues": whole.issues,
                },
                structured=True,
            )
    return result if run is None else run.result(result)
