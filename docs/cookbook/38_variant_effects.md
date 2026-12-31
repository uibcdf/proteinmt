# 38. Which variant differences were observed?

[Course index](README.md) · [Batch API](../api.md#review-a-series-of-variants)

Use this invented panel to check a point estimate, its paired uncertainty
and a prediction made before the alternate reading became available.
This lesson uses the core package. All readings are dimensionless.
For measurements with physical units see [lesson 21](21_proteoform_ddg.md).

## Name the readout and the paired occurrences

```python
from dataclasses import replace
from datetime import date

import proteinmt as pmt

v = pmt.variant
ref = v.ProteinForm("ref", "ACDE", "panel", "intact", "state A")
a = replace(ref, form_id="A", sequence="ACDF")
b = replace(ref, form_id="B", sequence="ACDF", chemical_state="state B")
question = v.Readout("study 1", "signal ratio", "buffer 1", "relative")
day = date(2025, 2, 1)
baseline = v.Reading("row 1", "ref", question, 10, day)
reading = v.Reading("row 2", "A", question, 12, day)
prior = v.Forecast(
    "archive 1", "method 1", "ref", "A", question, "decrease", date(2025, 1, 1)
)
first = v.VariantObservation(baseline, reading, prior, 0.4, "paired standard error")
second = v.VariantObservation(baseline, v.Reading("row 3", "B", question, 10, day))
different = replace(question, conditions="buffer 2")
replicate = v.VariantObservation(baseline, v.Reading("row 4", "A", different, 8, day))
missing = v.VariantObservation(None, reading, prior)
report = pmt.variant.assess_variant_effects(
    ref,
    [a, b, a, a],
    readout=question,
    observations=[first, second, replicate, missing],
)
```

Two forms have the same letters. Which other field differs? Identify
the two usable comparisons and decide which forecast disagrees.

```python
one, two, three, four = report.rows
assert report.observed == (one, two)
assert report.for_form("A") == (one, three, four)
assert one.difference == 2 and one.uncertainty == 0.4
assert one.uncertainty_issues == () and two.uncertainty_issues == (
    "missing_uncertainty",
)
assert one.observation.uncertainty_definition == "paired standard error"
assert one.contrast.agreement is False
assert two.difference == 0 and two.contrast.agreement is None
assert "different_chemical_state" in two.substitution_issues
assert three.contrast.alternate.issues == ("different_conditions",)
assert three.observation.alternate_reading.value == 8
assert four.contrast.reference.issues == ("missing_reading",)
assert four.difference is four.contrast.agreement is None
assert four.contrast.forecast is prior
```

The zero is a usable difference. The missing comparator has no
difference. The other buffer remains visible as a separate observation.
Repeating row 2 above illustrates the effect of withholding the comparator.
It provides no independent replication.

## Check chronology independently

```python
late = replace(prior, issued_on=day)
repeat = pmt.variant.assess_variant_effects(
    ref, [a], readout=question, observations=[replace(first, forecast=late)]
)
(row,) = repeat.rows
assert row.difference == 2
assert row.contrast.forecast_issues == ("forecast_not_earlier",)
assert row.contrast.agreement is None
assert one.substitution_issues == ("missing_sequence_comparison",)
```

Inspect a single revision on the original occurrence axis. Missing
forecasts and incompatible observations can coexist in one row.

```python
audit = report.review_forecasts("method 1")
assert audit.comparable_indices == (0,)
assert audit.agreement == (False, None, None, None)
assert audit.issues[3] == ("reference_missing_reading",)
assert report.review_forecasts("method 2").comparable_indices == ()
assert repeat.review_forecasts("method 1").issues == (("forecast_not_earlier",),)
```

The sign check uses point estimates. Neither a significance test nor
predictive performance follows. With a precomputed
[sequence comparison](37_feature_sites.md), pass the comparison in
place of the corresponding alternate. Inspect `row.substitution` for
the mapped sequence difference and keep the complete forms as the
subjects of the experiment.

Next, [inspect evidence on a loaded group](39_folding_group.md).
