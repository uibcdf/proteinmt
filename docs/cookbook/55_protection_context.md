# 55. How far does a protection measurement reach?

[Course index](README.md) · [Myoglobin study](../../devguide/evidence/myoglobin_family.md)

Return to [lesson 24](24_folding_regions.md) with one question about
provenance. Where does the amide probe at Val66 lie, and what evidence
have we supplied for coordinates at the other residues in the same helix?

```python
import proteinmt as pmt
from devguide.evidence import myoglobin_family as mb

review = pmt.biophysics.assess_folding_evidence(
    mb.load_1mbo(),
    mb.APO_FORM,
    structure_form=mb.OXY_FORM,
    family=mb.myoglobin_profile(),
    family_start=mb.FAMILY_START,
    protection=mb.pulse_observations(),
    selection=[9, 65, 142],
)
probe = next(r for r in review.protection if r.first == 65)
assert probe.last == 65 and review.structure_comparison.differences == (
    "chemical_state",
)
revision = "1MBO checkout PDB / frame 0"
source = pmt.family.CoordinateRecord(
    system_id=revision,
    source="1MBO ATOM 534 CA VAL A 66",
    structure_index=0,
    chain_index=0,
    reference_position=65,
    group_index=65,
    origin="observed",
)
history = pmt.family.review_coordinate_evidence(
    review.environment, system_id=revision, records=[source]
)
(interval,) = review.coordinates_for_protection(probe, history)
assert interval.counts == {"observed": 1} and interval.rows[0].group_index == 65
helix = history.region_for_group(65)
assert helix.counts == {"observed": 1, "unknown": 17}
assert helix.selected_counts == interval.counts
print(probe.exchange.source_label, helix.region.groups)
```

The pulse measurement belongs to apomyoglobin. The coordinate entry is
from oxygenated myoglobin. A Cα entry establishes a location in the
coordinate file. The amide measurement retains its original specimen,
delay and resolution. Extending its value to the other 17 residues would
give a misleading picture of the experiment.

For an interval spanning several positions the same call returns all
positions from `first` through `last` in each mapped copy, even if
only one residue in that interval was selected.
