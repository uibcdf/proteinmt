# Which conclusions depend on a corrected source?

A study corrects the reading for form X from 12 to 9. The reference
reading for P was 10. An earlier forecast said the signal would decrease.
Which conclusions should a colleague revisit?

Run the [example](impact_example.py) from the checkout. It uses only the
Python standard library and illustrative dimensionless readings.

```bash
python -m devguide.evidence.impact_example
```

| Review | Reading for X | X minus P | Agrees with the forecast | Effect of reviewing the original reading |
| --- | --- | --- | --- | --- |
| `before` | Missing | Unknown | Unknown | No use of that reading. The question is still open. |
| `after` | 12 | +2 | No | Revisit the reading for X, the difference and the agreement. |
| `corrected` | 9 | −1 | Yes | Uses a separate reading. The earlier review remains available. |

The form comparison and the reading for P survive this correction.
If the forecast date came into question instead, all three reviews
would need another look at agreement. Their measured differences would
stay as recorded.

## Inspect a change in Python

The [example](impact_example.py) runs [`review_contrast`](form_review.md)
to create the third result. The [source review](impact_review.py) then
traces the original reading through the supplied [index](evidence_index.md).
The same operation works on a [reopened snapshot](snapshot.md).

```python
from devguide.evidence.evidence_index import ResultId, SourceId
from devguide.evidence.impact_example import corrected_index
from devguide.evidence.impact_review import review_source_change

index = corrected_index()
original = SourceId("study-1", "reading", "record-X")
replacement = SourceId("study-1", "reading", "record-X.2")
report = review_source_change(
    index,
    original,
    reason="The study corrected the reading for X.",
    replacement=replacement,
)

later = ResultId("after", "P-X")
assert [(f.result_id, f.conclusion) for f in report.needs_review] == [
    (later, "reading"),
    (later, "difference"),
    (later, "agreement"),
]
for finding in report.needs_review:
    assert finding.triggers == index.uses_of(original)
    assert finding.triggers[0].role == "alternate"

first = report.for_result(ResultId("before", "P-X"))
difference = next(f for f in first if f.conclusion == "difference")
assert difference in report.unaffected
assert difference.prior_limits == ("alternate.missing_reading",)
```

Supply the exact source key and a reason. An optional replacement must
have a different key of the same kind in this index. The caller declares
the relationship. A shared label or a `revises` link alone cannot establish
that two records describe the same sample. Unknown keys raise `KeyError`.

## Interpret the report

Each finding names a result, a question and, when needed, a side of
the contrast, placement or original occurrence. The report follows
the order of the supplied results. Two independent facts matter.

- `triggers` lists every use of the named source relevant to that
  question. A rejected reading can reopen its exclusion. One reading
  can trigger three findings and still count as a single observation.
- `prior_limits` preserves reasons such as a missing reading, ambiguous
  placement or earlier map change. These can occur in both `needs_review`
  and `unaffected`. An unaffected finding has no dependency on this
  particular source. Its original limitations still apply.

| Study result | Scope of the question |
| --- | --- |
| Form comparison and mapped forms | Both forms support the comparison. The mapped result also records whether exact positions could be established. |
| Observation | The stated form and the supplied reading determine whether the value applies. |
| Contrast | Each reading has its own form. Both sides support the difference. Agreement also depends on the forecast. |
| Reagent review | A PeptideMT reference concerns each placement separately. The whole reading depends on the reagent form and its own measurement. The form also matters to placement. |
| Family profile | Every row contributes to the count review. Only the reference row defines the reference projection. Sample grouping can remain unresolved. |
| Map review | A named revision concerns the structural map checks that used it and any supplied comparison using those checks. The sequence-only check stays separate. |

The unit of change is a whole source record. The report neither edits
prior values nor infers that a particular field changed. To check map
bytes, use the [map revision exercise](README.md#review-a-map-revision).
The report is a local view. It leaves provider verification, discovery
of project decisions and retention of the review reason to their owners.
The snapshot holds the underlying results. To reproduce a review, also
retain the source key, reason and any replacement key.

## Reproduction

**27 December 2026 · Linux · Python 3.14.10.** The [scope checks](test_impact_review.py)
exercise shared and rejected readings, corrected results, incomplete
records, reordered reviews, scoped IDs, family rows and map revisions.
Run them with pytest and Pytest Receptor.

```bash
python -m pytest --receptor=llm devguide/evidence/test_impact_review.py
```

The [provider tests](test_reagent_example.py) distinguish two placements
of one isolated result from a whole-reagent observation. The
[relocation test](test_snapshot.py) traces each source after moving a
snapshot, with the [offline guards](offline_guard.py) active. The local
run used Pytest Receptor 1.2.2 with the development checkouts of
[MolSysMT](https://git.uibcdf.org/MolI/molsysmt/src/commit/ac4b932ba124ccda1225516b3b27395968c401da/molsysmt/topology/get_invariant_sequence_pairs.py)
and [PeptideMT](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/src/peptidemt/design_round.py).

```bash
python -m pytest --receptor=llm devguide/evidence/test_reagent_example.py devguide/evidence/test_snapshot.py
```

A separate check on a mixed study of seven result kinds produced matching
reports for 16 sources and 22 findings per source on Python 3.14.10 and 3.12.12.
These are software checks on the study examples. Independent scientific
review and a provider export remain open.
