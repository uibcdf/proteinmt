# 12. Can I subtract these two measurements?

[Course index](README.md) · [Biophysics API](../api.md#compare-two-measurements)

Two tables report 10 kJ/mol and 12,000 J/mol. Before subtracting them,
check which forms were measured, how the study defined the quantity
and whether the measurement conditions agree. Then check what changes
if the second number is an upper limit.

Use ProteinMT with PyUnitWizard from the [test environment](README.md#setup).
All records and values in this exercise are synthetic. The example
requires no structure, model or remote data.

## Declare the question and the observations separately

Use different identifiers for the two forms and two observations.
Here the assay identifier covers the protocol, and both reports
define the same order for the two measured states.

```python
from dataclasses import replace
from math import isclose

import proteinmt as pmt
import pyunitwizard as puw

bio = pmt.biophysics
ref = pmt.variant.ProteinForm("ref.1", "ACD", "study", "intact", "state")
alt = replace(ref, form_id="alt.1", sequence="ACDE")
conditions = bio.AssayConditions(
    temperature="298.15 K",
    ph=7,
    buffer="buffer A",
    ionic_strength="100 mM",
    concentration="2 mM",
    cofactors="not_applicable",
    observation_time="1 min",
)
first = bio.PropertyReading(
    source="table-1.row-1",
    form=ref,
    assay="protocol.1",
    endpoint="molar_energy",
    definition="state B minus state A",
    conditions=conditions,
    value="10 kJ/mol",
    uncertainty="300 J/mol",
    uncertainty_definition="standard_uncertainty",
)
second = replace(
    first,
    source="table-2.row-1",
    form=alt,
    conditions=replace(
        conditions,
        temperature=puw.quantity(25, "degC"),
        ionic_strength="0.1 mol/L",
        observation_time="60 s",
    ),
    value="12000 J/mol",
    uncertainty="0.4 kJ/mol",
)
```

The subtraction between states defines the property. The subtraction
between forms defines the comparison. They are independent choices.

## Read a signed result

```python
def compare(reading, **options):
    return pmt.biophysics.compare_properties(
        ref, alt, reference_reading=first, alternate_reading=reading, **options
    )


def energy(quantity):
    return puw.get_value(quantity, to_unit="kJ/mol")


result = compare(second)
assert result.issues == () and result.relation == "="
assert energy(result.difference) == 2
assert result.alternate_reading.value == "12000 J/mol"
reverse = compare(second, order="reference_minus_alternate")
assert energy(reverse.difference) == -2
```

Temperature, ionic strength and elapsed time agree after conversion.
The default order is alternate minus reference. The sign describes
this particular measurement on the two complete forms. It cannot
identify a cause for the difference.

## Change one condition at a time

```python
warmer = replace(second, conditions=replace(second.conditions, temperature="300 K"))
blocked = compare(warmer)
assert blocked.issues == ("different_temperature",)
assert blocked.difference is None
assert blocked.alternate_reading is warmer

unknown = replace(second, conditions=replace(second.conditions, cofactors=None))
assert compare(unknown).issues == ("alternate_unknown_cofactors",)
assert compare(replace(second, definition="state A minus state B")).issues == (
    "different_definition",
)
assert compare(replace(second, form=ref)).issues == ("alternate_different_form",)
assert compare(None).issues == ("alternate_missing_reading",)
```

`None` leaves a field unknown. Use `"not_applicable"` only when the
study explicitly excludes that condition from the question. A reported
absence of cofactors can instead have its own study label.

## Respect a reporting limit

```python
upper = replace(second, relation="<", uncertainty=None, uncertainty_definition=None)
bound = compare(upper)
assert bound.relation == "<" and energy(bound.difference) == 2
reversed_bound = compare(upper, order="reference_minus_alternate")
assert reversed_bound.relation == ">" and energy(reversed_bound.difference) == -2
assert bound.uncertainty is None
```

| Reference in kJ/mol | Alternate in kJ/mol | Alternate minus reference |
| ---: | ---: | ---: |
| 10 | 12 | +2 kJ/mol |
| 10 | < 12 | < 2 kJ/mol |
| 10 | ≤ 12 | ≤ 2 kJ/mol |
| < 10 | < 12 | No finite bound follows |

In the last row, the reference can lie arbitrarily far below 10.
Subtracting the two printed limits would hide this uncertainty.

## Decide what the uncertainty means

The reported standard uncertainties are 0.3 and 0.4 kJ/mol. If the
correlation of the two errors is unknown, keep the point contrast
and inspect the two reported uncertainties separately.

```python
assert result.uncertainty is None
assert result.uncertainty_issues == ("unknown_correlation",)
uncorrelated = compare(second, correlation=0)
assert isclose(energy(uncorrelated.uncertainty), 0.5)
correlated = compare(second, correlation=0.5)
assert isclose(energy(correlated.uncertainty) ** 2, 0.13)
assert energy(correlated.difference) == energy(result.difference)
```

The two correlations are teaching assumptions. Use an estimate justified
by the experiment before reporting a combined uncertainty.

**Exercise.** Change both readings to upper limits. Inspect `issues`
and verify that `relation` and `difference` are both `None`. Restore
the point values and change only the label of the assay on the second
reading. The comparison should now identify `different_assay`.
