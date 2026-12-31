# 42. Where was the modification reported?

[Course index](README.md) · [Source checks](../../devguide/evidence/combined_studies.md#three-pin-ww-specimens) · [API](../api.md#folding-measurements-for-a-proteoform-pair)

Use the [Price et al. measurements](https://doi.org/10.1021/ja106896t)
and the [2KCF ensemble](https://www.rcsb.org/structure/2KCF).
These specimens have the same letters. Count the chemical descriptions
after a round trip through PeptideMT.

```python
import proteinmt as pmt
import pyunitwizard as puw
from devguide.evidence import ww_series

specimens, receipt = ww_series.peptide_inputs()
assert len({item.proposal.sequence for item in specimens.inputs}) == 1
assert len({item.proposal.chemistry["reported"] for item in specimens.inputs}) == 3
assert not receipt["runs"]
pair26, pair30 = ww_series.comparisons()
loaded = ww_series.report()
a = pmt.biophysics.review_proteoform_ddg(pair26, loaded)
b = pmt.biophysics.review_proteoform_ddg(pair30, loaded)
assert a.entries[0].form_issues == ("missing_value",)
assert a.form_measurements == a.feature_contexts == ()
(record,) = b.form_measurements
assert round(puw.get_value(record.form_value, to_unit="kcal/mol"), 2) == -0.12
assert not b.substitution_measurements
```

Use the positions of the supported pair. The source starts at label 6.
The reference axis starts at zero. MolSysMT also counts the two extra
groups at the beginning of 2KCF.

```python
(context,) = b.feature_contexts
(point,) = context.positions
(site,) = context.selected_sites
assert point.reference_position == 24
assert (site.group_index, site.column_index) == (26, 34)
assert point.conservation.reference_frequency == 37 / 405
assert loaded.for_position(20).conservation.reference_frequency == 272 / 405
assert loaded.for_position(28).conservation.column is None
assert loaded.for_position(28).placements[0].status == "substitution"
```

The alignment covers an exact prefix ending before a sequence mismatch.
The observed energy concerns two whole preparations. The feature is
localized by the study. This projection supplies no evidence for a
glycan in the coordinates or a local energy contribution. Compare the
different endpoint in [the kinetic Φ study](26_phi_conservation.md).
