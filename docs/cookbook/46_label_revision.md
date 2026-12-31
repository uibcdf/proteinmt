# 46. What changed when a label was withdrawn?

[Course index](README.md) · [Profile support](../api.md#review-a-label-correction)

A laboratory corrects a set of binary annotations. Which comparisons
actually lose evidence? Before recomputing, check which scores were
eligible in the original interval. All values here are illustrative.

```python
from dataclasses import replace
import proteinmt as pmt

b = pmt.biophysics
form = pmt.variant.ProteinForm("exercise", "ACDE", None, None, None)
labels = b.PositionLabels(
    reference=form, source="sheet 1", endpoint="reported mark", labels=(1, 0, None, 1)
)
first = b.PositionProfile(
    method="A v1",
    endpoint=labels.endpoint,
    scale="index",
    effective_sequence=form.sequence,
    values=(0, 1, 4, 3),
)
second = replace(first, method="B v1", values=(1, 0, 4, None))
before = pmt.biophysics.compare_position_profiles(
    labels, [first, second], higher_is_positive=True
)
assert before.for_position(0).scores[0].value == 0
assert before.for_position(2).eligible == (False, False)
assert before.for_position(3).eligible == (True, False)
interval = before.for_interval(1, 4)
assert (interval.scored, interval.labelled, interval.shared_positions) == (
    (3, 2),
    2,
    (1,),
)
```

Position 2 has two scores but lacked a label. Withdraw positions 1 and
3, add a label at 2 and correct the class at 0. How many shared
positions remain unchanged in **both** membership and class?

```python
corrected = replace(labels, source="sheet 2", labels=(0, None, 1, None))
change = pmt.biophysics.review_label_revision(before, corrected)
assert change.withdrawn == (1, 3) and change.lost == (1,)
assert change.added == change.gained == (2,)
assert change.retained == change.reclassified == (0,)
assert [row.shared_auroc for row in before.rows] == [0, 1]
assert [row.shared_auroc for row in change.after.rows] == [1, 1]
assert change.after.rows[0].review.profile is first
```

The answer is zero. Position 0 still contributes but has changed
class. The difference in AUROC arose entirely from the reference.
The original and corrected comparisons each use a single pair.
Check what happens when the remaining labels all have one class.

```python
last = pmt.biophysics.review_label_revision(
    change.after, replace(corrected, source="sheet 3", labels=(0, None, None, None))
)
assert last.after.shared_issues == ("single_class",)
assert all(row.shared_auroc is None for row in last.after.rows)
```

Keep the original sheet and both corrections. A different specimen or
assay needs a separate comparison. A label correction cannot establish
which reading was scientifically accurate.
