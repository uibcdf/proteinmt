# 48. Which part of a region was selected in each frame?

[Course index](README.md) · [Original ensemble](02_models.md) · [API](../api.md#put-profiles-on-a-loaded-protein)

Use a constant teaching profile on Trp-Cage to isolate the effect of
structural boundaries. Withhold the score at position 1. Request the
second model twice and keep the deposited structure IDs separate from
loaded indices.

```python
import molsysmt as msm
import proteinmt as pmt
from devguide.evidence.series_example import load_pdb_models

system = load_pdb_models(get_missing_bonds=True)
sequence = msm.convert(system, to_form="string:amino_acids_1")
saved = pmt.biophysics.PositionProfile(
    method="constant v1",
    endpoint="coverage exercise",
    scale="index",
    effective_sequence=sequence,
    values=(0, None) + (0,) * 18,
)
source = pmt.biophysics.review_position_profile(sequence, saved)
environment = pmt.family.project_family_environment(
    system,
    None,
    reference_sequence=sequence,
    molecule_type="peptide",
    selection=[4, 1, 4],
    structure_indices=[1, 0, 1],
)
view = pmt.biophysics.project_position_profiles(environment, source)
assert view.structure_indices == (1, 0)
assert [r.site.group_index for r in view.for_structure(0)] == [4, 1, 4]
second, first = view.regions_for_group(4)
assert second.environment.structure_id == "2"
assert second.coverage.positions == tuple(range(2, 8))
assert first.coverage.positions == tuple(range(1, 8))
assert first.coverage.scored == second.coverage.scored == (6,)
assert first.selected_coverage.positions == (1, 4)
assert second.selected_coverage.positions == (4,)
```

The two regions have different lengths and the same number of scored
positions. Now change only the selection rule and requested frames.
Use MolSysMT's selection language to follow a moving neighborhood.

```python
moving = pmt.family.project_family_environment(
    system,
    None,
    reference_sequence=sequence,
    molecule_type="peptide",
    selection="group_index != 0 within 0.4 nm of group_index == 0",
    structure_indices=[1, 0, 2, 0],
)
track = pmt.biophysics.project_position_profiles(moving, source)
assert track.structure_indices == (1, 0, 2)
absent, present, again = track.regions_for_group(4)
assert absent is again is None
assert present.environment.structure_index == 0
assert present.coverage.scored == (6,)
```

Only one of three distinct frames selected group 4. A missing entry in
this series describes the selection. If an anchor is selected but lacks
a structural assignment, inspect its `environment.issue`. Neither case
invalidates the original sequence score.
