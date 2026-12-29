# Which results used this evidence?

Run the [example](index_example.py) from the checkout. It uses only the
standard library. The readings and earlier forecast are illustrative.

```bash
python -m devguide.evidence.index_example
```

Two reviews ask the same question. The second can report a difference
of +2 after a new reading arrives. The first remains unresolved.

| Source | First review | Later review |
| --- | --- | --- |
| Reference and alternate forms | P.1 and X.1 | P.1 and X.1 |
| Reference reading | 10 | 10 |
| Archived direction | Decrease | Decrease |
| Alternate reading | Missing | 12 |

## Follow the references

```python
from devguide.evidence.evidence_index import ResultId, SourceId
from devguide.evidence.index_example import example_index

index = example_index()
first = ResultId("before", "P-X")
later = ResultId("after", "P-X")
reading = SourceId("study-1", "reading", "record-X")

assert index.results[later].revises == first
assert index.results[first].result.difference is None
assert index.results[later].result.difference == 2
assert index.results[later].result.agreement is False
assert index.sources[reading].value == 12
assert reading not in index.sources_for(first)
assert [use.result_id for use in index.uses_of(reading)] == [later]
```

The [index](evidence_index.py) retains each native result. `sources_for`
returns distinct references in first-use order. `uses_of` returns each use
with its role and, where applicable, its occurrence. Both lookups raise
`KeyError` for an unknown key. Inspect the native result for the actual
conclusion. A review can consider a reading and reject it because it
belongs to a different assay.

To see which questions within those results depend on a source, follow
the [correction example](impact_review.md). A change to a forecast can
affect agreement while leaving the observed difference intact.

## Combine results

```python
from devguide.evidence.evidence_index import ResultId, StudyResult, index_evidence
from devguide.evidence.form_example import BASELINE, REFERENCE, SIGNAL
from proteinmt.variant import review_observation
from devguide.evidence.index_example import example_index

prior = example_index()
observation = review_observation(REFERENCE, SIGNAL, BASELINE)
extra = StudyResult(ResultId("audit", "baseline"), observation, source_scope="study-1")
combined = index_evidence([extra, *prior.results.values()])
assert len(combined.results) == 3
assert combined.sources == prior.sources
```

- Give each result a unique pair of run and occurrence IDs. The same
  occurrence ID may be used in another run. Labels and row numbers never
  identify a result.
- Local source IDs are scoped to the run by default. Use the same explicit
  `source_scope` across runs only for a shared set of stable form, reading,
  forecast and alignment row IDs. Within a scope, reusing a source ID of
  the same kind with conflicting data fails. A new source revision needs
  its own ID or scope.
- Use `revises` to name an earlier result of the same kind. Supply the
  entire revision chain in any order. Duplicate result IDs, dangling
  references and cycles fail. Input order controls display order.
- A missing record contributes no source. A supplied record with a missing
  value still has an identity. The earlier review retains its own evidence.

## What stays specific to each study

| Study | Identity preserved | What remains on the result |
| --- | --- | --- |
| [Forms and readings](form_review.md) | Versioned form, reading and forecast references | Measurement compatibility, chronological limits, original values and agreement |
| [Family profile](family_profile.md) | Each aligned row, including repeated samples | Reference axis, grouping rule, coverage and counts |
| [Map revision](README.md#review-a-map-revision) | Pinned study digest plus prediction occurrence or map revision ID | Original score and input references, affected comparisons and missing records |
| [Peptide in a reagent](form_review.md#locate-positions-and-reopen-peptide-evidence) | One complete `PeptideReference` for a saved output, with separate uses at each placement | MolSysMT positions and uncertainty, plus the independent whole-reagent reading |

**27 December 2026 · Linux · Python 3.14.10.** The [index tests](test_evidence_index.py)
exercise reordering, revisions, conflicts, missing evidence and offline
operation. The [receiving test](test_reagent_example.py) recovers one
PeptideMT reference across two placements and two reviews, with a
whole-reagent reading in only one review.

The index accepts the outputs of the checkout exercises in memory. It
does not authenticate caller-supplied IDs, verify arbitrary external
files or discover results beyond the supplied collection. Use the owning
readers to verify inputs before indexing. The [local snapshot](snapshot.md)
preserves this closed collection across processes. General interchange,
Recorda capture and independent scientific qualification remain open.
