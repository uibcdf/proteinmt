# 40. Which positions support the comparison?

[Course index](README.md) · [API](../api.md#compare-labelled-profiles) · [Reference panel](34_early_archive.md)

A high score in the middle of a masked interval can change the apparent
result if it enters the denominator. Use this invented example to count
the comparisons before calculating a statistic.

```python
from dataclasses import replace
import proteinmt as pmt

b = pmt.biophysics
form = pmt.variant.ProteinForm("teaching", "ACDEF", None, None, None)
labels = b.PositionLabels(
    reference=form,
    source="exercise",
    endpoint="early label",
    labels=(1, 0, None, 1, 0),
    conditions="pulse A",
)
full = b.PositionProfile(
    method="saved A v1",
    endpoint=labels.endpoint,
    scale="index, higher for positives",
    effective_sequence=form.sequence,
    values=(1, 1, 400, 3, 2),
    conditions="pulse A",
)
partial = replace(
    full,
    method="saved B v1",
    effective_sequence="ACDF",
    source_positions=(0, 1, 2, 4),
    values=(0, 1, 3, None),
)
panel = pmt.biophysics.compare_position_profiles(
    labels, [full, partial], higher_is_positive=True
)
a, b_row = panel.rows
assert a.positions == (0, 1, 3, 4)
assert panel.shared_positions == (0, 1) and panel.shared_positives == 1
assert (a.auroc, a.shared_auroc, b_row.shared_auroc) == (0.625, 0.5, 0.0)
```

For A, two positive–negative pairs are ordered correctly and one
is tied. The fourth pair is reversed. Only the tie remains on the
common positions. Check that removing the value 400 has no effect.

```python
changed = replace(partial, conditions="pulse B")
check = pmt.biophysics.compare_position_profiles(
    labels, (full, changed), higher_is_positive=True
)
assert check.rows[0].auroc == a.auroc
assert check.rows[1].issues == ("different_conditions",)
assert check.shared_issues == ("no_shared_labels",)
assert all(row.shared_auroc is None for row in check.rows)
```

[Lesson 34](34_early_archive.md) uses the same function on the deposited
Benchmark30 vectors. [Lesson 28](28_disorder_panel.md) also reports a
pooled disorder statistic. Pooling positions can give long proteins
more influence. Keep the label definition, training population and
family overlap visible when interpreting either comparison.
