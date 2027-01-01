# 56. How exposed is this part of the protein?

[Course index](README.md) · [Next lesson](57_model_exposure.md) · [Study](../../devguide/evidence/biophysical_review.md)

Return to the 181L selection from [lesson 51](51_structure_summary.md).
Use the original system for occlusion. MolSysMT has already measured
solvent-accessible area in the residue environment. We can now ask
about the selected residues and the complete run without loading the
system again.

```python
from math import isclose

import proteinmt as pmt
import pyunitwizard as puw
from devguide.evidence.region_example import load_181l

env = pmt.characterization.get_residue_environment(
    load_181l(), selection=[9, 4, 9, 301]
)
absolute = pmt.biophysics.review_exposure(env)
selected = absolute.for_structure(0).for_chain(0)
assert absolute.structure.frames[0].excluded_groups == (301,)
assert [r.group_index for r in selected.measured] == [9, 4]
assert puw.get_value(selected.for_group(9).area, to_unit="nm**2") == 0
assert selected.mean_relative is None
helix = absolute.region_for_group(4)
assert len(helix.rows) == 9 and len(helix.selected) == 2
assert isclose(
    puw.get_value(selected.total_area, to_unit="nm**2"), 0.34993, abs_tol=1e-5
)
assert isclose(puw.get_value(helix.total_area, to_unit="nm**2"), 1.74821, abs_tol=1e-5)
```

The water contributes to the molecular context. The selected total
counts the two amino acids once each. Read `coverage` before reporting
a total. A single missing area leaves the total undefined.

## Choose a scale explicitly

Use two entries of the [reference table from lesson 27](../../devguide/evidence/phi_exposure.md).
The keys are loaded group names. Units are required.

```python
relative = pmt.biophysics.review_exposure(
    env,
    reference_areas={"ASP": "193 angstrom**2", "GLU": "223 angstrom**2"},
    source="Tien et al. (2013), Table 1, theoretical ASA, ASP and GLU",
)
scope = relative.for_structure(0)
assert scope.relative_groups == (9, 4)
assert scope.for_group(9).relative == 0
assert isclose(scope.for_group(4).relative, 0.156918, abs_tol=1e-5)
assert isclose(scope.mean_relative, 0.078459, abs_tol=1e-5)
run = relative.region_for_group(9)
assert len(run.relative_groups) < len(run.measured) == 9
assert any(row.relative_issue == "missing_reference_area" for row in run.rows)
```

A missing entry in the scale affects the relative value alone. Each
ratio describes this coordinate set relative to a named reference area.
Values above one remain visible for inspection.
