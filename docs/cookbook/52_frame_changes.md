# 52. Did the residue change class or did the boundary move?

[Course index](README.md) · [Next lesson](53_deposit_numbers.md)

Reuse the two NMR models of Trp-Cage from [lesson 2](02_models.md).
Request the first model in the list twice. Ask about individual residues
in the chemical state to which MolSysMT assigned those structures.

```python
import proteinmt as pmt
from devguide.evidence.series_example import load_pdb_models

models = load_pdb_models(get_missing_bonds=True)


def inspect(selection):
    series = pmt.characterization.get_residue_environment(
        models,
        molecule_type="peptide",
        selection=selection,
        structure_indices=[1, 0, 1],
    )
    return pmt.characterization.summarize_structure(series)


summary = inspect([4, 1, 4])
assert len(summary.series.frames) == 3 and summary.structure_indices == (1, 0)
state = summary.for_state(0)
assert state.repeated_support == (4, 1)
assert state.class_changes == (1,)
assert state.repeated_bounds == state.extent_changes == (4,)
print(summary.for_group(4, chemical_state_index=0).extents)
```

Group 1 has different supported classes. At group 4 both models support
the same class and give different limits for the run containing it. One
open end would prevent this particular comparison of extents.

## Move the selection with the structure

```python
moving = inspect("group_index != 0 within 0.4 nm of group_index == 0")
state = moving.for_state(0)
assert state.selection_changes == (4,)
assert state.class_changes == (1,)
assert state.extent_changes == (2, 3)
assert 4 not in state.repeated_support
for frame in moving.frames:
    print(frame.report.frame.structure_index, frame.residues.groups)
```

Group 4 enters the moving selection in only one model. Its change of
extent can only be checked with the fixed selection here. These are
comparisons between models. They give no transition rate or time order.
