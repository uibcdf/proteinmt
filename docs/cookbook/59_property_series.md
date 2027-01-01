# 59. Can several assay tables be compared?

[Course index](README.md) · [Next lesson](60_property_context.md)

These synthetic tables report a soluble concentration in more than one
unit. The second table also includes a limit and a measurement under
different conditions. Retain all three entries.

```python
from dataclasses import replace
from math import isclose

import proteinmt as pmt
import pyunitwizard as puw

b = pmt.biophysics
first = pmt.variant.ProteinForm("first", "ACD", "example", "intact", "state A")
second = replace(first, form_id="second", chemical_state="state B")
conditions = b.AssayConditions(
    temperature="298.15 K",
    ph=7,
    buffer="study buffer",
    ionic_strength="100 mM",
    concentration="not_applicable",
    cofactors="not_applicable",
    observation_time="1 min",
)
reading = b.PropertyReading(
    source="table A.1",
    form=first,
    assay="illustrative protocol",
    endpoint="molar_solubility",
    definition="dissolved protein at equilibrium",
    conditions=conditions,
    value="0.4 mM",
    uncertainty="0.03 mM",
    uncertainty_definition="standard_uncertainty",
)
point = replace(
    reading,
    form=second,
    source="table B.1",
    value="0.0006 mol/L",
    uncertainty="0.04 mM",
    conditions=replace(conditions, observation_time="60 s"),
)
limit = replace(point, source="table B.2", relation="<", uncertainty=None)
different = replace(point, source="table B.3", conditions=replace(conditions, ph=6))
left = pmt.biophysics.review_property_series(first, [reading])
right = pmt.biophysics.review_property_series(second, [point, limit, different])
assert right.counts == {"point": 2, "limit": 1}
assert left.compatible_sources("table A.1", right) == ("table B.1", "table B.2")
assert left.for_source("table A.1").reading.value == "0.4 mM"
```

## Name each comparison

Suppose the study supplied a zero correlation for the two point
measurements. Try the limit and the pH mismatch as separate checks.

```python
pairs = [
    b.PropertyPair("table A.1", "table B.1", correlation=0),
    b.PropertyPair("table A.1", "table B.2"),
    b.PropertyPair("table A.1", "table B.3"),
]
report = pmt.biophysics.compare_property_series(left, right, pairs=pairs)
assert report.counts == {"point": 1, "limit": 1, "withheld": 1}
assert report.reused_reference == ("table A.1",)
value, bound, rejected = report.rows
assert isclose(puw.get_value(value.difference, to_unit="mM"), 0.2)
assert isclose(puw.get_value(value.uncertainty, to_unit="mM"), 0.05)
assert bound.relation == "<" and bound.uncertainty is None
assert rejected.issues == ("different_ph",)
```

The first two comparisons reuse one measurement. The second supports
an upper bound. The third has no supported difference. Remove the last
pair and inspect `unpaired_alternate` to distinguish omission from a
failed condition check.
