# 63. Which residues stay in the region when the selection moves?

[Course index](README.md) · [Next lesson](64_assay_context.md)

Use the Trp-Cage selection from [lesson 52](52_frame_changes.md).
MolSysMT supplies the sequence and evaluates the selection in each
structure. Start with an existing projection and a declared form.

```python
import molsysmt as msm
import proteinmt as pmt
from devguide.evidence.series_example import load_pdb_models

models = load_pdb_models(get_missing_bonds=True)
sequence = msm.convert(models, to_form="string:amino_acids_1")
form = pmt.variant.ProteinForm("Trp-Cage", sequence, None, None, None)
env = pmt.family.project_family_environment(
    models,
    None,
    reference_sequence=sequence,
    molecule_type="peptide",
    selection="group_index != 0 within 0.4 nm of group_index == 0",
    structure_indices=[1, 0, 2, 0],
)
report = pmt.biophysics.characterize_protein(env, form=form)
assert [f.exposure.structure_index for f in report.frames] == [1, 0, 2]
point = report.for_position(4)
assert report.for_group(4, structure_index=0).position is point
assert all(r.group_index != 4 for r in report.for_structure(1).rows)
region = report.region_for_group(4, structure_index=0)
assert tuple(p.index for p in region.positions) == tuple(range(1, 8))
assert len(region.selected) < len(region.rows)
assert not region.unmapped_groups
assert all(r.position.conservation is None for r in region.rows)
print([r.group_index for r in region.selected], region.exposure.total_area)
```

The complete run includes seven positions at structure 0. Its selected
overlap is smaller. Group 4 falls outside the selection at structure 1.
The full reference remains available even without a family panel.
