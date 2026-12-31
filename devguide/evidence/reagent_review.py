"""Reopen validation fixtures through the public peptide and product readers."""

from typing import NamedTuple

from proteinmt.characterization import PositionEvidence
from proteinmt.design import (
    PeptidePlacement as Placement,
)
from proteinmt.design import (
    PeptideProductReview as ReagentReview,
)
from proteinmt.design import (
    PeptideReference,
    review_peptide_product,
)
from proteinmt.variant import FormComparison, compare_forms

__all__ = [
    "PeptideReference",
    "Placement",
    "ReagentReview",
    "MappedForms",
    "reopen_peptide",
    "review_form_positions",
    "review_reagent",
]


def _review(saved):
    import peptidemt as pm

    return pm.review_assessments(pm.AssessmentSet.from_json(saved))


def reopen_peptide(saved, reference):
    return reference.resolve(_review(saved))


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


def review_reagent(form, placements, *, saved, peptide, readout, reading=None):
    """Read a saved PeptideMT assessment and pass the owner review to ProteinMT."""
    return review_peptide_product(
        form,
        placements,
        assessment=_review(saved),
        peptide=peptide,
        readout=readout,
        reading=reading,
    )
