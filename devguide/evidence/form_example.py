"""Two disclosures of the illustrative dimensionless readings in the study."""

from dataclasses import replace
from datetime import date

from proteinmt.variant import (
    Forecast,
    ProteinForm,
    Reading,
    Readout,
    compare_forms,
    review_contrast,
)

REFERENCE = ProteinForm("P.1", "ACDG", "background-A", "intact", "state-1")
ALTERNATE = ProteinForm("X.1", "ADG", "background-A", "intact", "state-1")
SIGNAL = Readout("assay-1", "reporter signal", "initial", "study index v1")
BASELINE = Reading("record-P", "P.1", SIGNAL, 10, date(2026, 1, 1))
LATER = Reading("record-X", "X.1", SIGNAL, 12, date(2026, 1, 3))
ARCHIVE = Forecast(
    "saved-X", "illustration-v1", "P.1", "X.1", SIGNAL, "decrease", date(2026, 1, 2)
)


def main():
    forms = compare_forms(REFERENCE, ALTERNATE)
    print("Declared differences before any readings  ", ", ".join(forms.differences))
    print("Illustrative readings on a dimensionless index (alternate minus reference)")
    print(
        f"{'Review':<18}{'Reference':>10}{'Alternate':>11}  {'Difference':<22}{'Forecast':<11}Agreement"
    )
    agreement = {None: "undetermined", False: "disagrees", True: "agrees"}
    for label, reading in (
        ("Withheld", None),
        ("Disclosed", LATER),
        ("Different assay", replace(LATER, readout=replace(SIGNAL, assay="assay-2"))),
        (
            "Other conditions",
            replace(LATER, readout=replace(SIGNAL, conditions="later")),
        ),
    ):
        result = review_contrast(
            REFERENCE,
            ALTERNATE,
            readout=SIGNAL,
            reference_reading=BASELINE,
            alternate_reading=reading,
            forecast=ARCHIVE,
        )
        delta = result.difference
        observed = (
            f"{delta:+g}" if delta is not None else ", ".join(result.alternate.issues)
        )
        supplied = "-" if reading is None else str(reading.value)
        print(
            f"{label:<18}{BASELINE.value:>10}{supplied:>11}  {observed:<22}"
            f"{result.forecast.direction:<11}{agreement[result.agreement]}"
        )
    processed = replace(ALTERNATE, form_id="processed-X.1", processing="mature")
    other = review_contrast(
        REFERENCE,
        processed,
        readout=SIGNAL,
        reference_reading=BASELINE,
        alternate_reading=replace(
            LATER, source="processed-X", form_id=processed.form_id
        ),
    )
    print(
        f"Another form ({processed.form_id}) gives {other.difference:+g} on the same scale."
    )
    print(
        "Limits on a sequence-only comparison  ",
        ", ".join(other.forms.sequence_only_issues),
    )
    print("Whole-form contrast only. Causal attribution remains unresolved.")


if __name__ == "__main__":
    main()
