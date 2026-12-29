# 6. Revisit a conclusion after a correction

[Course index](README.md) · [API reference](../api.md)

**Question.** Which conclusions should a scientist revisit when only
one input changes? This lesson uses the study files in the checkout.
Praxis reads benchmark records, PeptideMT interprets peptide results
and ProteinMT compares the supplied forms. The study index and
snapshots are local teaching tools.

## Recognize a change of evidence

The [source study](../../devguide/evidence/README.md#what-happened)
has two archived predictions for one protein and one term. A hypothetical
revision changes the order of two positions in the contact map. Predict
which findings you would reopen before running the example.

```bash
python -m devguide.evidence.revision_review
```

The contact-based result and the comparison need review. The sequence
result has no recorded dependency on this map. Both scores remain in
the original record. The missing checkpoint and model coverage prevent
an independent accuracy claim.

**Extension with Praxis.** [Repeat the offline reader](../../devguide/evidence/README.md#repeat-the-offline-reader).
Reverse the four input records. Compare by occurrence ID. Two catalogue
entries with the same sequence have different endpoint labels. Examine
why averaging their readings would be unjustified.

## Follow one corrected reading

```python
from devguide.evidence.evidence_index import ResultId
from devguide.evidence.impact_example import (
    CORRECTED_KEY,
    ORIGINAL_KEY,
    corrected_index,
)
from devguide.evidence.impact_review import review_source_change

history = corrected_index()
review = review_source_change(
    history,
    ORIGINAL_KEY,
    replacement=CORRECTED_KEY,
    reason="The archived reading was corrected.",
)
affected = {finding.result_id for finding in review.needs_review}
assert affected == {ResultId("after", "P-X")}
for run, expected in (("before", None), ("after", 2), ("corrected", -1)):
    result = history.results[ResultId(run, "P-X")].result
    assert result.difference == expected
    print(run, result.difference, result.agreement)
```

The original comparison changed from unknown to +2 when the second
reading arrived. Its correction gives −1 and changes agreement with
the archived forecast. Keep each historical result with its inputs.
Try the [snapshot reader](../../devguide/evidence/snapshot.md) in a
different directory. The result should be recoverable offline.

```bash
python -m devguide.evidence.index_example
python -m devguide.evidence.snapshot_example
python -m devguide.evidence.impact_example
```

## Account for a peptide twice in one reagent

**Exercise with PeptideMT.** A saved peptide assessment contributes to
two placements. A separate reading concerns the complete reagent.
Predict what remains when you remove the whole-reagent reading.

```bash
python -m devguide.evidence.reagent_example
```

There is still one isolated peptide observation with value zero.
The two placements refer to the same observation. A second peptide
input with identical letters has no reported value. The reagent
result becomes unknown. Inspect the [placement and readback checks](../../devguide/evidence/form_review.md#locate-positions-and-reopen-peptide-evidence).
