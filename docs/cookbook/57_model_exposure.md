# 57. Which models contributed to this exposure range?

[Course index](README.md) · [Next lesson](58_copy_exposure.md)

Compare the models in [lesson 2](02_models.md). Use Gln5's reference
area from the [same table](../../devguide/evidence/phi_exposure.md) and
retain the original model indices, including a repeated request.

```python
from math import isclose

import proteinmt as pmt
import pyunitwizard as puw
from devguide.evidence.series_example import load_pdb_models

models = load_pdb_models(get_missing_bonds=True)


def review(indices, selection):
    env = pmt.characterization.get_residue_environment(
        models, structure_indices=indices, selection=selection, molecule_type="peptide"
    )
    return pmt.biophysics.review_exposure(
        env,
        reference_areas={"GLN": "225 angstrom**2"},
        source="Tien et al. (2013), Table 1, theoretical ASA, GLN",
    )


exposure = review([2, 1, 2], [4, 1, 4])
profile = exposure.for_group(4)
assert profile.relative_indices == (2, 1)
low, high = profile.relative_range
assert isclose(low, 0.402507, abs_tol=1e-5)
assert isclose(high, 0.646038, abs_tol=1e-5)
pair = pmt.biophysics.compare_exposure(
    exposure, structure_index=2, reference_structure_index=1
)
assert pair.relative_groups == (4,) and pair.area_groups == (4, 1)
delta = pair.for_group(4)
assert isclose(puw.get_value(delta.delta_area, to_unit="nm**2"), -0.54794, abs_tol=1e-5)
assert delta.delta_relative == low - high
assert delta.query.residue.region.groups == delta.reference.residue.region.groups
```

The helix boundaries agree. The exposure at the selected glutamine
differs. The area comparison uses both residues. With the supplied
scale only glutamine contributes to the mean relative change.

## Change the selection with the model

```python
moving = review([1, 0, 1], "group_index != 0 within 0.4 nm of group_index == 0")
track = moving.for_group(4)
assert track.for_structure(1) is None and track.relative_indices == (0,)
changed = pmt.biophysics.compare_exposure(
    moving, structure_index=0, reference_structure_index=1
)
assert changed.for_group(4) is None
assert 4 in [row.group_index for row in changed.unpaired_query]
```

A missing selection has no area difference. The profile keeps the
observed frame. For a larger example, [lesson 27](27_relative_exposure.md)
uses this API on all 20 Pin1 WW models.
