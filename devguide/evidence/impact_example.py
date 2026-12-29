"""Trace a correction without changing either of the earlier reviews."""

from dataclasses import replace

from devguide.evidence.evidence_index import ResultId, SourceId, index_evidence
from devguide.evidence.form_example import LATER
from devguide.evidence.impact_review import review_source_change
from devguide.evidence.index_example import example_index
from proteinmt.variant import review_contrast

CORRECTED = replace(LATER, source="record-X.2", value=9)
ORIGINAL_KEY = SourceId("study-1", "reading", LATER.source)
CORRECTED_KEY = SourceId("study-1", "reading", CORRECTED.source)


def corrected_index():
    """Append a new comparison with a separately identified reading."""
    prior = example_index()
    parent = prior.results[ResultId("after", "P-X")]
    previous = parent.result
    updated = review_contrast(
        previous.forms.reference,
        previous.forms.alternate,
        readout=previous.reference.readout,
        reference_reading=previous.reference.reading,
        alternate_reading=CORRECTED,
        forecast=previous.forecast,
    )
    entry = replace(
        parent,
        identity=ResultId("corrected", "P-X"),
        revises=parent.identity,
        result=updated,
    )
    return index_evidence([*prior.results.values(), entry])


def main():
    index = corrected_index()
    report = review_source_change(
        index,
        ORIGINAL_KEY,
        reason="The study supplied a corrected reading for X.",
        replacement=CORRECTED_KEY,
    )
    print(report.reason)
    print("Review       Reading X  X minus P  Forecast agreement")
    for key, entry in index.results.items():
        result = entry.result
        value = result.alternate.value
        reading = "unknown" if value is None else f"{value:g}"
        delta = result.difference
        change = "unknown" if delta is None else f"{delta:+g}"
        agreement = {True: "yes", False: "no", None: "unknown"}[result.agreement]
        print(f"{key.run_id:<13}{reading:<11}{change:<11}{agreement}")
    print(f"Revisit findings that used {report.source.identifier}")
    for finding in report.needs_review:
        key = finding.result_id
        name = finding.conclusion
        if finding.occurrence:
            name = f"{finding.occurrence} {name}"
        print(f"  {key.run_id} / {key.occurrence_id}  {name}")


if __name__ == "__main__":
    main()
