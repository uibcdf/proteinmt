# 67. Which positions survive a moving selection?

[Course index](README.md) · [Study](../../devguide/evidence/functional_context.md)

Start with the Trp-Cage models from [lesson 63](63_moving_context.md).
The interval and binary labels are invented for checking coverage.
A single saved score series was supplied for the complete sequence.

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
protein = pmt.biophysics.characterize_protein(env, form=form)
claim = pmt.function.FunctionalHypothesis(form, "exercise", "v1", "A", (4, 5))
assessment = pmt.function.assess_functional_annotation(form, claim)
labels = pmt.biophysics.PositionLabels(
    reference=form, source="exercise", endpoint="control", labels=(0, 1) * 10
)
scores = pmt.biophysics.PositionProfile(
    method="control",
    endpoint="control",
    scale="index",
    effective_sequence=sequence,
    values=(0, None) + (0,) * 18,
)
comparison = pmt.biophysics.compare_position_profiles(
    labels, [scores], higher_is_positive=True
)
profile = pmt.biophysics.project_position_profiles(env, comparison)
context = pmt.function.review_functional_context(
    protein, [assessment], profiles={"control": profile}
)
view = context.for_claim(claim)
assert [len(view.for_structure(i).rows) for i in (1, 0, 2)] == [0, 1, 0]
assert view.for_structure(0).for_group(4).position is context.for_position(4)
assert view.profile_coverage("control").shared_positions == (4,)
region = context.region_for_group(4, structure_index=0)
assert region.profile_coverage("control").shared_positions == tuple(range(2, 8))
assert region.profile_coverage("control").shared_positives == 3
```

Only structure 0 includes group 4. The run contains six positions with
both a label and a score. The original claim covers just one position.
The repeated request for structure 0 adds no observation.
