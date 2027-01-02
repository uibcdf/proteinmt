# 64. Which positions carry experimental evidence?

[Course index](README.md) · [Source notes](../../devguide/evidence/myoglobin_family.md)

Connect the protection records from [lesson 24](24_folding_regions.md)
to the family and structural context. Use an empty whole-protein
inventory because the supplied excerpt contains amide measurements.

```python
import proteinmt as pmt
from devguide.evidence import myoglobin_family as mb

b = pmt.biophysics
folding = b.assess_folding_evidence(
    mb.load_1mbo(),
    mb.APO_FORM,
    structure_form=mb.OXY_FORM,
    family=mb.myoglobin_profile(),
    family_start=mb.FAMILY_START,
    protection=mb.pulse_observations(),
    selection=[9, 65, 142],
)
exposure = b.review_exposure(folding.environment)
assays = b.review_property_series(
    mb.APO_FORM, [], structure_form=mb.OXY_FORM, exposure=exposure
)
report = pmt.biophysics.characterize_protein(
    folding.environment, form=mb.APO_FORM, folding=folding, properties=assays
)
assert report.exposure is exposure and report.properties.rows == ()
assert report.properties.structure_comparison.differences == ("chemical_state",)
valine = report.for_group(65).position
assert valine.conservation.column_index == 276
assert valine.conservation.reference_frequency == 22 / 124
assert len(valine.folding.protection) == 1
assert report.for_position(66).folding.protection == ()
helix = report.region_for_group(65)
assert len(helix.family_positions) == 18 and len(helix.selected) == 1
assert [p.index for p in helix.positions if p.folding.protection] == [65]
assert report.for_group(9).position.conservation.issues == ("outside_family_interval",)
assert len(report.for_group(9).position.folding.protection) == 1
```

Val66 lies inside the alignment. All 18 positions in its helix have
family frequencies. Only Val66 has a protection record in this excerpt.
The group at index 9 retains its measurement even outside the aligned
fragment. Inspect the form comparison before interpreting the exposure
of the oxygenated structure alongside the apo observations.
