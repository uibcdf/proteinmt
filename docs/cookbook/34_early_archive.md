# 34. Which evidence tests an early folding prediction?

[Course index](README.md) · [Study and inputs](../../devguide/evidence/follow_up.md#early-folding)

First distinguish the binary labels in Benchmark30 from a protection
factor measured in the native state. The authors of the
[comparison](https://doi.org/10.3390/ijms27198914) report both.
Only the first answers the question of ranking the supplied early labels.

```python
from devguide.evidence import early_archive
from devguide.evidence.disorder_panel import target_ranks

# A teaching control with a tie and one unlabelled position.
targets = {"control": ("ACDE", "10-1")}
_, _, ranks = target_ranks(targets, {"control": (0.5, 0.5, 1.0, 0.9)})
assert ranks == {"control": 0.75}
```

One positive ties the negative and one ranks above it. The unlabelled
position contributes no comparison. The real reader requires the
complete binary labels deposited for each protein and verifies the
sequence of each score vector with ProteinMT.

With all three pinned files in the working directory, run this block.

```text
result = early_archive.replay(".")
assert (result["proteins"], result["positions"], result["early_labels"]) == (30, 3398, 482)
print(result)
assert result["omit_one_mean_difference_range"] == (0.020986, 0.031551)
```

The two means round to 0.805 and 0.831 in the order EFoldMine and
LMEFold. The latter ranks higher on 20 proteins. Inspect the remaining
ten before interpreting the mean. Benchmark30 is the training
population used for the published cross-validation. The external
protection data answer a different question. For a new test of early
folding, require independent experimental labels, the corresponding
time and assay definitions, and a development inventory for each model.

The [public comparison](40_common_positions.md) checks the full
shared axis on each protein. Omitting one protein at a time from the
mean of the paired differences gives the range above. This sensitivity
check changes the weighting of saved results. It fits no model and
supplies no independent test set.
