# 54. Which coordinates have a source?

[Course index](README.md) · [Next lesson](55_protection_context.md)

Read the original PDB in the [1TCD study](../../devguide/evidence/coordinate_history.py).
The five checked records include a missing residue in REMARK 465 and four
Cα entries in ATOM. Each claim applies to one residue of one copy in the
loaded revision. The document does not establish that every atom was measured.

```python
from dataclasses import replace

import proteinmt as pmt
from devguide.evidence import coordinate_history as study

system, sequence, family, _ = study.original()
env = study.project(system, sequence, family, [254, 5, 248, 0, 249, 5])
empty = pmt.family.review_coordinate_evidence(env, system_id=study.SYSTEM_ID)
assert [r.origin for r in empty.for_position(0)] == ["unknown", "unknown"]
records = study.witnesses()
checked = pmt.family.review_coordinate_evidence(
    env, system_id=study.SYSTEM_ID, records=records
)
assert [r.origin for r in checked.for_position(0)] == ["unavailable", "observed"]
assert checked.for_chain(0).counts == {"unavailable": 1, "observed": 2, "unknown": 246}
region = checked.region_for_group(5)
assert region.region.groups == (4, 5, 6, 7, 8)
assert region.counts == {"observed": 1, "unknown": 4}
assert region.selected_counts == {"observed": 1} and not region.unmapped_groups
```

Only group 5 in this run has an explicit entry in the supplied excerpt.
The other four carry no claim. Inspect `records` on a position to see
the exact source text.

## Correct a hypothetical conflicting annotation

Introduce a **fictional** assertion of reconstruction at A9. It tests
how to withdraw a mistaken annotation without changing coordinates.
There is no evidence for such a reconstruction in this exercise.

```python
mistake = replace(records[2], source="teaching example", origin="reconstructed")
draft = pmt.family.review_coordinate_evidence(
    env, system_id=study.SYSTEM_ID, records=(*records, mistake)
)
correction = pmt.family.compare_coordinate_evidence(draft, checked)
(change,) = correction.origin_changes
assert change.before.group_index == 5 and change.before.origin == "conflicting"
assert len(change.before.records) == 2
assert change.after.origin == "observed"
assert draft.for_group(254).origin == checked.for_group(254).origin == "observed"
```

The correction affects one copy. If the coordinate file itself changes,
create a fresh projection and identify the new system revision.
