"""An offline receiving exercise with the PeptideMT and MolSysMT public APIs."""

from dataclasses import replace
from pathlib import Path

from devguide.evidence.form_example import ALTERNATE, REFERENCE, SIGNAL
from devguide.evidence.reagent_review import (
    PeptideReference,
    Placement,
    PositionEvidence,
    ReagentReview,
    reopen_peptide,
    review_form_positions,
    review_reagent,
)
from proteinmt.variant import ProteinForm, Reading

__all__ = [
    "COPIES",
    "PEPTIDE",
    "REAGENT",
    "SIGNAL",
    "SNAPSHOT",
    "WHOLE",
    "PeptideReference",
    "Placement",
    "PositionEvidence",
    "ReagentReview",
    "reopen_peptide",
    "review_form_positions",
    "review_reagent",
]

SNAPSHOT = Path(__file__).with_name("peptide_snapshot.json")


PEPTIDE = PeptideReference(
    "529abffc8946fa2e40c8e2e26acbecc704fd2b7c9dc92fa1847980b9c914e535",
    "peptide-1",
    "saved",
    "input-0",
    "signal",
    0,
)


REAGENT = ProteinForm("reagent.1", "AAAAAA", "study", "intact", "state-1")
COPIES = (
    Placement("copy-1", "first", (0, 1, 2)),
    Placement("copy-2", "second", (3, 4, 5)),
)
WHOLE = Reading("reagent-reading", REAGENT.form_id, SIGNAL, 7, None)


def main():
    print("Illustrative form and reagent records")
    comparison, positions = review_form_positions(REFERENCE, ALTERNATE)
    print("Form differences", comparison.differences)
    print("Reference positions on the alternate", positions.reference_indices)
    saved = SNAPSHOT.read_bytes()
    review = review_reagent(
        REAGENT, COPIES, saved=saved, peptide=PEPTIDE, readout=SIGNAL, reading=WHOLE
    )
    isolated = reopen_peptide(saved, review.peptide)
    print("Isolated peptide", review.peptide.token, isolated["output"]["value"])
    other = replace(PEPTIDE, token="input-1", row_index=None)
    print("Second input", other.token, reopen_peptide(saved, other)["status"]["status"])
    for item, evidence in review.placements:
        print(
            item.occurrence, evidence.exact_positions, "links to", review.peptide.token
        )
    print("Whole reagent", review.whole.value)
    missing = review_reagent(
        REAGENT, COPIES, saved=saved, peptide=PEPTIDE, readout=SIGNAL
    )
    print("Without the whole-reagent reading", missing.whole.issues)


if __name__ == "__main__":
    main()
