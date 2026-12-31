# 25. How much of a folding region was examined?

[Course index](README.md) · [Coverage API](../api.md#coverage-of-a-folding-region) · [Myoglobin sources](../../devguide/evidence/myoglobin_family.md)

How much of a helix has a family column? Which groups have an individual
experimental result? What changes if the selection omits the measured
residue? Use the [molecular checkout](README.md#setup) and the inputs
from [lesson 24](24_folding_regions.md).

## Inspect the helix containing Val66

Load 1MBO and the myoglobin panel once. The three profiles concern
apomyoglobin. The structural model contains heme and oxygen. Use the
original group indices on that model throughout.

```python
import proteinmt as pmt
from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)
from devguide.evidence.myoglobin_family import FAMILY_START, myoglobin_profile

system = load_1mbo()
panel = myoglobin_profile()
profiles = pulse_observations()
review = pmt.biophysics.assess_folding_evidence(
    system,
    APO_FORM,
    structure_form=OXY_FORM,
    family=panel,
    family_start=FAMILY_START,
    protection=profiles,
)
helix = review.region_for_group(65)
coverage = helix.coverage
assert coverage.extent == 18
assert coverage.selected_groups == coverage.identical_groups == tuple(range(58, 76))
assert coverage.family_groups == coverage.counted_groups == coverage.identical_groups
assert coverage.individual_groups == (65,) and coverage.interval_groups == ()
assert helix.family is panel
coverage
```

In IPython the last line shows counts. Inspect the group tuples to
recover the original positions. The one measured amide has a reported
class W. Read its conditions and the denominator of its family column.

```python
(probe,) = helix.protection
assert probe is profiles[2] and probe.resolution == "atom"
assert (probe.exchange.source_label, probe.result) == ("V66", "W")
assert helix.groups_for(probe) == coverage.individual_groups
site = review.environment.for_group(65)
assert (site.column_index, site.column.observed, site.column.requested) == (
    276,
    124,
    125,
)
assert site.reference_frequency == 22 / 124
print(probe.assay, probe.conditions)
```

The denominator for structural coverage is 18 groups. The denominator
for the reference frequency at Val66 is 124 resolved samples.

## Exclude the probe from the selection

Retain the same structure, panel and observations. Anchor the new
query at the first group of the same helix.

```python
selection = [g for g in helix.region.groups if g != 65]
clipped = pmt.biophysics.assess_folding_evidence(
    system,
    APO_FORM,
    structure_form=OXY_FORM,
    family=panel,
    family_start=FAMILY_START,
    protection=profiles,
    selection=selection,
)
rest = clipped.region_for_group(58)
assert rest.region.groups == helix.region.groups
assert rest.coverage.extent == 18
assert len(rest.coverage.selected_groups) == len(rest.coverage.counted_groups) == 17
assert rest.coverage.individual_groups == ()
assert clipped.regions_for_record(probe, structure_index=0) == ()
position = clipped.for_position(65)
assert position.protection[0] is probe
assert position.placements[0].site is None
assert position.conservation.column is site.column
```

The source position still has the profile and the same column.
The new regional view has 17 selected groups and zero individual
observations. The missing group is visible in the full extent.

## Keep the column when counting fails

Use a teaching fragment with one aligned letter and no sample ID.
Its placement on the full reference is explicit.

```python
fragment = pmt.family.get_conservation_profile(
    [pmt.family.AlignedRow("example", "-V")],
    reference="example",
    count_by="sample",
)
partial = pmt.biophysics.assess_folding_evidence(
    system,
    APO_FORM,
    structure_form=OXY_FORM,
    selection=[65, 66],
    family=fragment,
    family_start=65,
    protection=[probe],
)
view = partial.region_for_group(65)
assert view.coverage.family_groups == (65,)
assert view.coverage.counted_groups is None
assert view.coverage.individual_groups == (65,)
assert partial.for_group(65).conservation.issues == ("sample_counts_unavailable",)
assert partial.for_group(66).conservation.issues == ("outside_family_interval",)
```

The first position has a column but no sample counts. The next position
lies outside the fragment. Inspect the original profile for the reason
that counts are unavailable.

## Follow an interval and a point observation together

Use the synthetic two-copy control. Each copy has one selected position
with individual observations. The interval covers different groups on
the two copies.

```python
from devguide.evidence.folding_example import (
    illustrative_inputs,
    illustrative_sampling,
    load_copies,
)

ref, interval, phi, energy = illustrative_inputs()
copies = pmt.biophysics.assess_folding_evidence(
    load_copies(),
    ref,
    molecule_type="peptide",
    selection=[5, 15, 5, 16, 6, 4, 14],
    family=illustrative_sampling().before,
    protection=[interval],
    phi=[phi],
    folding_ddg=[energy],
)
first, second = copies.regions_for_record(interval, structure_index=0)
assert first.coverage.interval_groups == (4, 5, 6)
assert first.coverage.individual_groups == (5,)
assert second.coverage.selected_groups == (14, 15, 16)
assert second.coverage.identical_groups == (14, 15)
assert second.coverage.interval_groups == (14, 15)
assert second.coverage.individual_groups == (15,)
assert second.sites[-1].status == "unpaired_group"
assert first.protection[0] is second.protection[0] is interval
assert first.groups_for(phi) == first.groups_for(energy) == (5,)
assert phi.alternate != energy.forms.alternate
```

Group 5 occurs in both coverage tuples. Two individual records concern
that group, each with its own comparator. The interval stays one source
observation even when the second copy supplies only a partial match.
Use `groups_for` to report the overlap for a particular assay.

[Next, compare reported folding Φ and conservation](26_phi_conservation.md).
