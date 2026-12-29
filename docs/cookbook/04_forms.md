# 4. Read a difference between two protein forms

[Course index](README.md) · [Next lesson](05_folding.md)

**Question.** What can two readings establish if the preparation or
measurement conditions change? These examples use **invented data**.

## Hold the endpoint fixed

```python
from dataclasses import replace

import proteinmt as pmt

v = pmt.variant
reference = v.ProteinForm("P", "ACG", "control", "intact", "state A")
other = v.ProteinForm("X", "ASG", "control", "intact", "state A")
endpoint = v.Readout("assay-1", "reporter signal", "initial", "study index")
baseline = v.Reading("r1", "P", endpoint, 10, None)
second = v.Reading("r2", "X", endpoint, 12, None)


def compare(reading):
    return pmt.variant.review_contrast(
        reference,
        other,
        readout=endpoint,
        reference_reading=baseline,
        alternate_reading=reading,
    )


assert compare(None).difference is None
assert compare(second).difference == 2
changed = replace(second, readout=replace(endpoint, conditions="later"))
assert pmt.variant.review_observation(other, endpoint, changed).value is None
assert compare(changed).difference is None
processed = pmt.variant.compare_forms(reference, replace(other, processing="mature"))
assert processed.sequence_only_issues == ("different_processing",)
print(compare(changed).alternate.issues)
```

The value 12 stays in the source reading when conditions change.
Only the matched pair supports a difference of +2 on this scale.
In the processed form, the sequence and preparation both differ.
Inspect `sequence_only_issues` before attributing a difference to one site.

## Read a folded fraction on its own scale

```python
fraction = v.Readout("assay-2", "folded_fraction", "initial", "fraction")
change = pmt.biophysics.review_folded_fraction(
    reference,
    other,
    readout=fraction,
    reference_reading=v.Reading("f1", "P", fraction, 0.75, None),
    alternate_reading=v.Reading("f2", "X", fraction, 0.5, None),
)
assert change.delta == -0.25
assert change.crosses_below(0.6) and not change.crosses_below(0.5)
```

The decrease is 25 percentage points. The alternate reaches 0.5
exactly. A strict crossing below 0.5 would require a smaller value.
The next example uses a separately reported energy.

## Interpret an inequality in a reported ΔΔG

This part uses PyUnitWizard. The input is a reported unfolding change
for the alternate minus the reference. The target convention uses
folding free energy for the same subtraction order.

```python
import pyunitwizard as puw

energy = pmt.biophysics.review_folding_ddg(
    reference,
    other,
    source="synthetic.bound",
    kind="measurement",
    states="folded and unfolded in the example",
    conditions="setting A",
    process="unfolding",
    order="alternate_minus_reference",
    value="-1 kcal/mol",
    relation="<",
)
assert energy.reference_position == 1
assert (energy.reported_relation, energy.reported_value) == ("<", "-1 kcal/mol")
assert energy.relation == ">"
assert puw.get_value(energy.value, to_unit="kJ/mol") == 4.184
```

The normalized result is **greater than 4.184 kJ/mol**. Losing the
inequality would turn a bound into a point estimate. The calculation
only changes units and convention. It supplies no prediction.

**Try it.** Set `process=None` and inspect `issues`. The reported value
survives, and the normalized value is unavailable. Then run the
[archived forecast](../../devguide/evidence/form_review.md#compare-two-readings-with-an-archived-forecast)
to see how revealing a measurement changes agreement with an earlier
forecast.

```bash
python -m devguide.evidence.form_example
```
