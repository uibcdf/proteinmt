# 58. Does the comparison survive a coordinate provenance check?

[Course index](README.md) · [Next lesson](59_property_series.md)

In [lesson 54](54_coordinate_history.md) we checked five source
records. Compare solvent exposure between copies A and B of 1TCD.
Start by admitting every area that passes the chemical coverage checks.

```python
import proteinmt as pmt
from devguide.evidence import coordinate_history as study

system, sequence, family, _ = study.original()
projection = study.project(system, sequence, family, [254, 5, 248, 0, 249, 5])
history = pmt.family.review_coordinate_evidence(
    projection, system_id=study.SYSTEM_ID, records=study.witnesses()
)


def compare(review):
    return pmt.biophysics.compare_exposure(
        review,
        structure_index=0,
        reference_structure_index=0,
        chain_index=0,
        reference_chain_index=1,
    )


original = compare(pmt.biophysics.review_exposure(projection))
assert original.area_groups == (5, 0)
assert original.for_group(5).reference.group_index == 254
assert original.for_group(5).query.reference_position == 6
assert [row.group_index for row in original.unpaired_reference] == [248]
```

The first reference position is a gap in A. The group in B therefore
has no partner. The other two pairs have measured areas on both sides.

```python
observed = pmt.biophysics.review_exposure(history, observed_only=True)
limited = compare(observed)
assert limited.area_groups == (5,)
assert limited.for_group(0).reference.area_issue == "unknown_coordinates"
assert limited.for_group(0).reference.residue.sasa is not None
assert limited.for_group(0).delta_area is None
assert observed.region_for_group(5).coverage == 1 / 5
assert observed.region_for_group(5).total_area is None
print(limited.for_group(5).query.coordinates.records[0].source)
```

This selection rule applies to the five supplied records. A missing
source for group 249 excludes a comparison even though that group has
a measured area. A Cα entry alone cannot verify every atom. Filtering
does not remove any occluding atoms from the original calculation.
