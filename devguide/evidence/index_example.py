"""Revisit a measurement and trace which reviews considered each source."""

from devguide.evidence.evidence_index import (
    ResultId,
    SourceId,
    StudyResult,
    index_evidence,
)
from devguide.evidence.form_example import (
    ALTERNATE,
    ARCHIVE,
    BASELINE,
    LATER,
    REFERENCE,
    SIGNAL,
)
from proteinmt.variant import review_contrast


def example_index():
    """Two reviews of the same study, before and after the second reading."""
    entries = []
    previous = None
    for run, reading in (("before", None), ("after", LATER)):
        review = review_contrast(
            REFERENCE,
            ALTERNATE,
            readout=SIGNAL,
            reference_reading=BASELINE,
            alternate_reading=reading,
            forecast=ARCHIVE,
        )
        key = ResultId(run, "P-X")
        entries.append(
            StudyResult(key, review, source_scope="study-1", revises=previous)
        )
        previous = key
    return index_evidence(entries)


def main():
    index = example_index()
    print("Illustrative review of two forms")
    for key, entry in index.results.items():
        value = entry.result.difference
        change = "unknown" if value is None else f"{value:+g}"
        print(f"{key.run_id:>7}  {key.occurrence_id}  observed difference {change}")
    print("Source             Kind        Used in")
    for source in index.sources:
        runs = ", ".join(use.result_id.run_id for use in index.uses_of(source))
        print(f"{source.identifier:<19}{source.kind:<12}{runs}")
    later = SourceId("study-1", "reading", LATER.source)
    print("Alternate reading", index.sources[later].value)


if __name__ == "__main__":
    main()
