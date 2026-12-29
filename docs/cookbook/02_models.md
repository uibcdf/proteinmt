# 2. Separate a persistent contact from a persistent helix

[Course index](README.md) · [Next lesson](03_family.md)

**Question.** Does keeping the same secondary structure imply the same
neighbors? Use the Trp-Cage models from MolSysMT. The provider classifies
this miniprotein as a peptide, so select that class explicitly.

## Compare the same group in two NMR models

```python
import molsysmt as msm

import proteinmt as pmt

files = msm.systems["Trp-Cage"]
models = msm.convert(files["1l2y.pdb"], get_missing_bonds=True)
pair = pmt.characterization.compare_residue_environments(
    models,
    models,
    molecule_type="peptide",
    structure_index=2,
    reference_structure_index=1,
    selection=[4],
    contact_threshold="4 angstroms",
    with_distances=True,
)
row = pair.for_group(4)
assert row.query.group_id == "5"
assert pair.regions.for_group(4).status == "same"
assert row.counts == {"retained": 7, "lost": 1}
(lost,) = (contact for contact in row.contacts if contact.status == "lost")
assert lost.reference_group_index == 15
assert lost.reference_distance < pair.contact_threshold < lost.query_distance
print(lost.reference_distance, lost.query_distance, row.delta_sasa)
```

The cutoff falls between the two minimum distances. MolSysMT measures
them between groups 4 and 15, Gln5 and Arg16. ProteinMT describes which
contacts differ between models and what happens to solvent-accessible
surface area. Reversing the order turns this loss into a gain. Neither
direction establishes a time sequence for the NMR models.

## Count the supporting structures

```python
series = pmt.characterization.get_residue_environment(
    msm.convert(files["1l2y.h5msm"]),
    molecule_type="peptide",
    structure_indices="all",
    selection=[4],
    contact_threshold="4 angstroms",
)
site = series.for_group(4)
first = series.frames[0].for_group(4)
assert first is site.observations[0].row
assert first.region is series.frames[0].frame.for_group(4).region
assert site.regions.counts == {"H": 38}
assert len(site.regions.extents) == 5
assert len(site.neighborhoods) == 3
partner = site.for_neighbor(1)
assert partner.fraction == 1
assert len(partner.same_region_indices) == 10
assert len(partner.outside_region_indices) == 28
print(site.sasa.mean, site.sasa.std)
```

Use `first.sasa` for one model and `site.sasa.mean` for the series.
Both lookups use the original group index 4, even though the selected
row occupies output slot 0 and the deposited residue number is 5.
Group 1 contacts group 4 in all 38 models. They share a region in only
ten. These counts describe the supplied sample. Any claim about
equilibrium populations would need a separate analysis.

## Inspect the region around one residue

```python
frame = series.for_structure(2)
local = frame.region_for_group(4)
assert local.anchor is frame.for_group(4)
assert local.region.overlap == (4,)
assert tuple(row.group_index for row in local.rows) == local.region.groups
assert local.rows is series.region_for_group(4, structure_index=2).rows
assert local.region is series.regions.for_structure(2).for_group(4).region
for residue in local.rows:
    print(residue.group_index, residue.group_name, residue.sasa, residue.sasa_issue)
```

The profile includes the full supported region in chain order. Only
group 4 was requested. Check `local.region.bounded` and the two boundary
records before treating the extent as complete. `for_structure(2)`
always looks up the loaded index, even if the request reordered the frames.

**Try it.** Use `structure_indices=[2, 0, 2]`. The three frames stay in
order, while `series.for_group(4).requested` counts two distinct structures.
For a trajectory, follow the [villin HP35 exercise](../../devguide/protein_characterization.md#residue-environment-series-controls).
For a water or a residue with missing atoms, check
[area coverage](../../devguide/protein_characterization.md#accessibility-controls)
before interpreting a numerical zero.

## Follow the same residue into an alignment

Use a synthetic alignment to separate numbering from conservation.
The second row has one extra letter. The reference has a gap before
its third residue.

```python
sequence = msm.convert(models, to_form="string:amino_acids_1")
panel = pmt.family.get_conservation_profile(
    [
        pmt.family.AlignedRow("ref", sequence[:2] + "-" + sequence[2:]),
        pmt.family.AlignedRow("example", sequence[:2] + "A" + sequence[2:]),
    ],
    reference="ref",
)
projection = pmt.family.project_family_environment(
    models, panel, selection=[4], molecule_type="peptide", structure_indices=[2, 1]
)
mapped = projection.for_group(4)
assert mapped.reference_position == 4 and mapped.column_index == 5
assert mapped.column is panel.columns[5]
assert mapped.column.observed == 2
```

Both models point to the same alignment column. The two observations
come from the two rows of the panel. The [next lesson](03_family.md)
asks what should count as an independent sample.

```bash
python -m devguide.evidence.environment_example
python -m devguide.evidence.series_example
```
