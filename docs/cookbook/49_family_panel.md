# 49. Does one family dominate the comparison?

[Course index](README.md) · [Family inventory](../api.md#check-a-family-partition) · [Panel](../api.md#compare-proteins-and-families)

Start with invented annotations. A and C share no direct identifier,
but B connects them. D has no family annotation. The matching letters
in D and E give a second reason to examine the proposed split.

```python
import proteinmt as pmt

mapping = {"A": ["x"], "B": ["x", "y"], "C": ["y"], "D": [], "E": ["z"]}
letters = {"A": "AC", "B": "AD", "C": "AE", "D": "AF", "E": "AF"}
split = pmt.family.review_family_partition(
    mapping,
    source="teaching release 1",
    sequences=letters,
    development=["A", "D"],
    evaluation=["B", "C", "E"],
)
assert split.shared_blocks == (("A", "B", "C"),)
assert split.shared_sequences == (("D", "E"),)
assert split.unassigned == ("D",)
```

Now set aside that hypothetical split. Suppose only the five evaluation
forms are known. Keep B in the annotation inventory even though its
reference has only one label class. The two invented methods order the
pair differently on E and tie each other on D.

```python
from dataclasses import replace

panel_map = pmt.family.review_family_partition(
    mapping, source="teaching release 1", sequences=letters
)
assert panel_map.shared_blocks is None
assert "unknown_development" in panel_map.issues


def read_pair(name):
    sequence = letters[name]
    form = pmt.variant.ProteinForm(name, sequence, None, None, None)
    labels = pmt.biophysics.PositionLabels(
        reference=form,
        source="exercise",
        endpoint="mark",
        labels=(1, 1) if name == "B" else (1, 0),
    )
    baseline = pmt.biophysics.PositionProfile(
        method="base v1",
        endpoint="mark",
        scale="index",
        effective_sequence=sequence,
        values=(1, 0) if name == "E" else (0, 1),
    )
    other = replace(
        baseline, method="other v1", values=(0, 1) if name in "DE" else (1, 0)
    )
    return pmt.biophysics.compare_position_profiles(
        labels, [other, baseline], higher_is_positive=True
    )


pairs = [read_pair(name) for name in letters]
panel = pmt.biophysics.compare_profile_panel(
    pairs, baseline="base v1", partition=panel_map
)
assert panel.excluded == ("B",)
assert panel.for_protein("B").shared_issues == ("single_class",)
assert panel.repeated_sequences == (("D", "E"),)
assert panel.by_protein.difference == 0.25
assert panel.by_annotated_protein.difference == 1 / 3
assert panel.by_family.difference == 0
```

The difference is the other method's AUROC minus the baseline's.
Removing D changes the population. Giving each connected block one
vote changes its weighting. A and C still belong to the same block
through B. Inspect how much each block affects the result.

```python
first, second = panel.by_family.units
assert first.proteins == ("A", "C") and first.without_difference == -1
assert second.proteins == ("E",) and second.without_difference == 1
assert panel.by_family.omission_range == (-1, 1)
```

These omissions leave the saved scores and family assignments fixed.
They measure sensitivity of a summary. They cannot reconstruct training,
establish a held-out evaluation or validate transfer to another family.
