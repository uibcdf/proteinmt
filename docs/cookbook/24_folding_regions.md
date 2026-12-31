# 24. Which regions have experimental folding evidence?

[Course index](README.md) · [Regional API](../api.md#find-the-observations-in-a-region) · [Sources and coverage](../../devguide/evidence/myoglobin_family.md)

Start with a loaded protein and ask which structural regions contain
positions examined in a folding experiment. Then start from one
observation and recover every region it reaches. Run the cells in the
[molecular checkout](README.md#setup).

## Inspect the whole myoglobin chain

Use the three early amide protection profiles from
[Uzawa et al., Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2544544/).
The experiment used apomyoglobin. The 1MBO structure contains heme and
oxygen. Keep that distinction visible while exploring the chain.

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
profiles = pulse_observations()
panel = myoglobin_profile()
review = pmt.biophysics.assess_folding_evidence(
    system,
    APO_FORM,
    structure_form=OXY_FORM,
    protection=profiles,
    family=panel,
    family_start=FAMILY_START,
)
regions = review.regions_for_structure(0)
helices = [view for view in regions if view.region.assignment == "H"]
assert len(regions) == 17 and len(helices) == 8
assert sum(len(view.sites) for view in regions) == 153
assert sum(bool(view.protection) for view in helices) == 3
assert review.structure_comparison.differences == ("chemical_state",)
```

The eight runs assigned H come from the simplified structural
assignment of this model. For each helix, print the original group
limits, the number of selected residues covered by the alignment and
the source labels in the supplied excerpt.

```python
for view in helices:
    groups = view.region.groups
    covered = sum(site.column is not None for site in view.sites)
    labels = [row.exchange.source_label for row in view.protection]
    print(groups[0], groups[-1], covered, len(view.sites), labels)

assert sum(site.column is not None for view in regions for site in view.sites) == 117
assert sum(len(view.protection) for view in regions) == len(profiles)
```

Five helices have no observation in this excerpt. Inspect their family
coverage before interpreting the empty lists. The family panel describes
sequence variation across samples. The protection profiles describe
specific amides at the sampled delays.

## Follow one observation back to the structure

The source labels use residue numbers. MolSysMT group indices start
at zero. Check the count of aligned positions across each helix and
the column at the actual probe.

```python
for row in profiles:
    (view,) = review.regions_for_record(row, structure_index=0)
    (group,) = view.groups_for(row)
    site = review.environment.for_group(group)
    assert site in view.sites
    print(row.exchange.source_label, row.result, group, site.column_index)

val = profiles[2]
(helix,) = review.regions_for_record(val, structure_index=0)
assert helix.region.groups == tuple(range(58, 76))
assert helix.groups_for(val) == (65,)
assert all(site.column is not None for site in helix.sites)
site = review.environment.for_group(65)
assert (site.group_id, site.column_index, val.result) == ("66", 276, "W")
assert site.reference_frequency == 22 / 124
assert site.environment.sasa is not None
```

All 18 residues have a family column. The weak protection class W
belongs to the Val66 amide alone. The two other probes, V10 and A143,
fall outside the family interval even though their helices overlap it.
The [thermal comparison](23_myoglobin_contrasts.md) uses a different
experimental form.

## Change the selection and the model

Use the four native exchange readings from [lesson 5](05_folding.md)
on two models of TC5b. The selection repeats group 5 and omits the
measured group 6. The request also repeats model index 2.

```python
from devguide.evidence.series_example import load_pdb_models
from devguide.evidence.tc5b_exchange import tc5b_observations

rows = tc5b_observations()
native = pmt.biophysics.assess_folding_evidence(
    load_pdb_models(get_missing_bonds=True),
    rows[0].reference,
    protection=rows,
    molecule_type="peptide",
    structure_indices=[2, 0, 2],
    selection=[10, 5, 5],
)
for index, start in ((2, 2), (0, 1)):
    views = native.regions_for_structure(index)
    assert len(views) == 2
    (first,) = native.regions_for_record(rows[0], structure_index=index)
    assert first.region.groups == tuple(range(start, 8))
    assert first.region.overlap == (5,)
    assert first.protection == rows[:3]
    assert native.regions_for_record(rows[3], structure_index=index) == ()
    assert 6 in first.region.groups
assert native.protection == rows
```

Both models include group 6 in the full helix. Its observation remains
in the review and falls outside the selected overlap. The three visible
readings concern one proton under different conditions.

## Trace one interval across two copies

Return to the synthetic [two-copy control](22_folding_context.md).
Inspect the overlap between an early protection interval, a reported
Φ and a folding ΔΔG. These are teaching records.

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
left, right = copies.regions_for_record(interval, structure_index=0)
assert left.groups_for(interval) == (4, 5, 6)
assert right.groups_for(interval) == (14, 15)
assert right.sites[-1].status == "unpaired_group"
assert left.protection[0] is right.protection[0] is interval
assert interval.resolution == "interval"
for view in (left, right):
    assert view.groups_for(phi) == view.groups_for(energy)
    assert view.phi[0].alternate != view.folding_ddg[0].forms.alternate
    assert view.sites[1].column is left.sites[1].column
```

The same interval reaches two copies. The repeated letter leaves one
ambiguous placement. The kinetic and equilibrium records refer to
different experimental pairs at the same reference position. Report
the original interval, the two placements and the separate contrasts
when describing the evidence for this region.

[Next, inspect the coverage of each region](25_regional_coverage.md).
