# 60. Does this assay describe the protein in my structure?

[Course index](README.md) · [Source notes](../../devguide/evidence/myoglobin_contrasts.md#what-was-transcribed)

The original myoglobin table reports a WT transition midpoint of
82.2 °C. Retain the documented ligand and pH. Leave any condition
absent from our excerpt unspecified. The numbering assumption from
[lesson 23](23_myoglobin_contrasts.md) remains optional.

```python
from math import isclose

import proteinmt as pmt
import pyunitwizard as puw
from devguide.evidence.myoglobin_contrasts import thermal_records
from devguide.evidence import myoglobin_family as mb

b = pmt.biophysics
measured = thermal_records()[0].forms.reference
midpoint = b.PropertyReading(
    source="Pinker 1993 Table 1 WT midpoint",
    form=measured,
    assay="Pinker 1993 thermal measurement",
    endpoint="transition_temperature",
    definition="thermal transition midpoint",
    value=puw.quantity(82.2, "degC"),
    conditions=b.AssayConditions(ph=9.6, cofactors="heme with cyanide ligand"),
)
table = pmt.biophysics.review_property_series(measured, [midpoint])
(row,) = table.for_endpoint("transition_temperature")
assert isclose(puw.get_value(row.value, to_unit="K"), 355.35)
assert measured.sequence is None and "unknown_buffer" in row.issues
```

## Inspect the structural context separately

Use the measured apo protection records and the oxy structure from
[lesson 55](55_protection_context.md). The protection experiment
supplies no thermal midpoint in this excerpt.

```python
folding = b.assess_folding_evidence(
    mb.load_1mbo(),
    mb.APO_FORM,
    structure_form=mb.OXY_FORM,
    protection=mb.pulse_observations(),
    selection=[9, 65, 142],
)
exposure = pmt.biophysics.review_exposure(folding.environment)
context = pmt.biophysics.review_property_series(
    mb.APO_FORM, [], exposure=exposure, structure_form=mb.OXY_FORM
)
assert context.structure_comparison.differences == ("chemical_state",)
assert context.structure_comparison.unresolved == ("processing",)
assert len(context.exposure.region_for_group(65).rows) == 18 and context.rows == ()
try:
    b.review_property_series(
        measured, [midpoint], exposure=exposure, structure_form=mb.OXY_FORM
    )
except ValueError as error:
    assert "sequence" in str(error)
else:
    raise AssertionError("The measured sequence is unknown")
```

The whole-protein value remains in its original table. Neither the
oxy coordinates nor the apo protection experiment establish that a
cyanide-bound thermal sample shared the sequence, processing and
chemical state of the loaded molecular system.
