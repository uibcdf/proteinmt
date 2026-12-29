# 20. Which requirements can we assess?

[Course index](README.md) · [Design API](../api.md#design) · [Review questions](../../devguide/protein_design.md#reviewing-an-enzyme-brief)

A study has filed two proposals under the same brief. Review each
against three requirements independently. What can you decide before
the readings arrive? Use the [molecular checkout](README.md#setup).
The records here are artificial and both scales are dimensionless.

## State the question before opening the readings

```python
from dataclasses import replace

import proteinmt as pmt
from devguide.evidence.form_example import (
    ALTERNATE,
    ARCHIVE,
    BASELINE,
    LATER,
    REFERENCE,
    SIGNAL,
)

d, v = pmt.design, pmt.variant
keep = v.Readout("check-2", "retained", "later", "binary")
brief = d.DesignBrief(
    "brief.1",
    "Check the region, signal and a separate retention record",
    REFERENCE,
    (
        d.DesignRequirement("region", "within_region", region=(1, 2)),
        d.DesignRequirement("signal", "increase", SIGNAL),
        d.DesignRequirement("retention", "at_least", keep, threshold=1),
    ),
)
x = d.DesignCandidate("x", ALTERNATE, REFERENCE)


def measured(form, reading, forecast=None):
    return v.review_contrast(
        REFERENCE,
        form,
        readout=SIGNAL,
        reference_reading=BASELINE,
        alternate_reading=reading,
        forecast=forecast,
    )


def statuses(review):
    return tuple(row.status for row in review.requirements)
```

## Open the archive, then the measurement

From [lesson 19](19_proteoforms.md) we know the deletion falls within
the parent's `[1, 2)` interval. A saved forecast anticipated a decrease.
The study has yet to disclose the reading for X.

```python
scope = v.compare_proteoforms(REFERENCE, x.form)
pending = measured(x.form, None, ARCHIVE)
first = pmt.design.assess_design(
    x, brief=brief, evidence={"region": scope, "signal": pending}
)
assert statuses(first) == ("satisfied", "unevaluated", "unevaluated")
assert first.for_requirement("signal").checks[0].evidence.forecast is ARCHIVE
assert first.for_requirement("retention").issues == ("missing_evidence",)

observed = measured(x.form, LATER, ARCHIVE)
second = pmt.design.assess_design(
    x, brief=brief, evidence={"region": scope, "signal": observed}
)
assert observed.difference == 2 and observed.agreement is False
assert statuses(second) == ("satisfied", "satisfied", "unevaluated")
assert first.for_requirement("signal").status == "unevaluated"
```

The increase from 10 to 12 meets the signal requirement and disagrees
with the archive. A separate reading is needed for retention.

```python
def retention(form):
    record = v.Reading("check-" + form.form_id, form.form_id, keep, 1, None)
    return v.review_observation(form, keep, record)


complete = pmt.design.assess_design(
    x,
    brief=brief,
    evidence={"region": scope, "signal": observed, "retention": retention(x.form)},
)
assert statuses(complete) == ("satisfied",) * 3
```

## Locate the evidence behind a violation

The second file reports a value of 13 and a positive retention record.
Inspect each row before interpreting these measurements.

```python
y = d.DesignCandidate(
    "y", replace(REFERENCE, form_id="Y.1", sequence="ATDF"), REFERENCE
)
signal_y = measured(y.form, v.Reading("record-Y", "Y.1", SIGNAL, 13, None))
review = pmt.design.assess_design(
    y,
    brief=brief,
    evidence={
        "region": v.compare_proteoforms(REFERENCE, y.form),
        "signal": signal_y,
        "retention": retention(y.form),
    },
)
assert statuses(review) == ("violated", "satisfied", "satisfied")
(outside,) = review.for_requirement("region").checks[0].outside_changes
assert outside.reference_span == (3, 4)
assert review.for_requirement("signal").checks[0].evidence.difference == 3
```

The change at parent position 3 falls outside the interval. We can still
report the whole-form difference. These data cannot assign the increase
to either of the two changes.
