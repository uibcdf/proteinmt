# 36. Do the differences in a historical enzyme table agree?

[Course index](README.md) · [Inputs](../../devguide/evidence/follow_up.md#historical-enzyme-table) · [Two-case review](30_enzyme_review.md)

Before interpreting the assay, check each displayed temperature
difference against the reference specified in the table footnote.
Use decimal quantities for the printed arithmetic. Keep absent
measurements distinct from a reported zero.

```python
from decimal import Decimal
from devguide.evidence.tim_table import Record, check_differences

reference = Record("reference", "reported", Decimal("59.1"))
repeat = Record("repeat", "reported", Decimal("59.1"), Decimal("0.0"))
absent = Record("absent", "ND")
assert check_differences((reference, repeat, absent)) == {}
assert repeat.difference == 0 and absent.difference is None
```

With the pinned XML in the working directory, run this block.

```text
from collections import Counter
from devguide.evidence.tim_table import read_table

rows = read_table("tim.xml")
assert Counter(row.status for row in rows) == {"reported": 24, "DNE": 6, "ND": 5}
assert check_differences(rows) == {"algoTIM": Decimal("-0.1")}
```

The reference midpoint is 59.1 °C. The algoTIM row gives 67.2 °C and
a difference of +8.2 K. The two printed midpoints give +8.1 K.
Retain both results. Rounding could account for the discrepancy.
The unrounded values would be needed to decide.

Check the printed precision explicitly. Allow half the last reported
place on either side of each value. Include ties at both ends.

```python
from devguide.evidence.tim_table import compatible_range

reported = Record("algoTIM", "reported", Decimal("67.2"), Decimal("8.2"))
assert compatible_range(reference, reported) == (Decimal("8.15"), Decimal("8.20"))
```

The overlap permits a rounding explanation. It cannot identify the
original unrounded difference or estimate experimental uncertainty.

In the same row the displayed central activity equals that of the
reference. The accompanying uncertainties differ. A comparison of
central values alone cannot establish equivalence. Keep the two study
controls distinct, including the reconstituted reference. Return to
lesson 30 to see the effects of missing sequence and assay fields.
