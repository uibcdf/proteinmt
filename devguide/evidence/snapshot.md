# Save and reopen a local evidence study

Which review had access to the second reading? Save the [two reviews](evidence_index.md),
move the directory and ask the question again. Run the [example](snapshot_example.py)
from the checkout with the Python standard library.

```bash
python -m devguide.evidence.snapshot_example
```

The first review still reports an unknown difference. The later review
reports +2 on the illustrative dimensionless scale. Only the later review
used `record-X`. Opening the two together never fills in the earlier result
with information acquired later.

## Save an index

Pass a new file name in an existing directory to [`save_evidence`](snapshot.py).
Keep the returned SHA-256 separately, for example in the study log. Use
that trusted value when reopening the file. Computing a new digest from a
file you just received would miss any intervening change.

```python
from pathlib import Path
from tempfile import TemporaryDirectory

from devguide.evidence.evidence_index import ResultId, SourceId
from devguide.evidence.index_example import example_index
from devguide.evidence.snapshot import load_evidence, save_evidence

with TemporaryDirectory() as folder:
    path = Path(folder) / "reviews.json"
    digest = save_evidence(example_index(), path)
    restored = load_evidence(path, expected_sha256=digest)

later = restored.results[ResultId("after", "P-X")]
first = restored.results[later.revises]
reading = SourceId("study-1", "reading", "record-X")
assert first.result.difference is None
assert later.result.difference == 2 and later.result.agreement is False
assert [use.result_id for use in restored.uses_of(reading)] == [later.identity]
```

The example removes its temporary directory. For a lasting copy, choose a
directory you control and retain the file and its digest. An existing file
is never replaced. The writer checks the result before creating the final
name and requires local hard link support. The JSON can contain sequences,
measurements and identifiers in plain text.

## What the reader checks

The checkout exercise uses `proteinmt.evidence-study@1`. One UTF-8 JSON
file of at most 8 MiB contains the schema and an ordered list of results.
Each entry has an identity, source scope, optional predecessor, kind and
native result data. The [index](evidence_index.py) rebuilds sources and
their uses, checking duplicate identities, conflicting inputs, missing
predecessors, changes of result kind and cycles. A predecessor may occur
later in the file.

| Result | What can be checked from the saved data |
| --- | --- |
| Family profile | Recount the supplied alignment with the declared reference and counting unit, including unresolved sample groups. |
| Form comparison | Compare the supplied forms again and check differences and unknown fields. |
| Observation | Check whether the reading belongs to that form and readout. |
| Contrast | Check both observations, the difference and the timing and scope of an archived direction. |
| Mapped forms | Check the form comparison, availability, axis lengths and nullable positions of the MolSysMT result. |
| Reagent review | Check the whole-reagent observation, placement IDs and position records. Keep one PeptideMT reference across repeated uses. |
| Map review | Check each retained prediction against its [pinned row](revision_review.py) and the stored finding against its declared revision and recorded availability. |

The reader rejects a symbolic link at the file name, a changed byte digest,
unknown schemas or fields, duplicate JSON keys, invalid types and nonfinite
values. A digest only ties the bytes to a trusted copy. It cannot identify
the author or certify the measurements.

No lookup follows a reference in a result. The file omits the original map
bytes and the PeptideMT assessment. To check those inputs again, supply them
to the [map review](README.md#review-a-map-revision) or the
[PeptideMT reader](form_review.md#locate-positions-and-reopen-peptide-evidence).
MolSysMT remains responsible for establishing molecular correspondence.
This exercise covers the checkout records only. Provider exports, physical
quantities, external artifact resolution and schema migration remain open.

## Reproduction

**27 December 2026 · Linux.** The [tests](test_snapshot.py) use Python
3.14.10, Pytest Receptor 1.2.2, [MolSysMT](https://git.uibcdf.org/MolI/molsysmt/src/commit/f0cf3458813980601ab4a5ac329d96cab732dc81/molsysmt/topology/get_invariant_sequence_pairs.py)
and [PeptideMT](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/src/peptidemt/design_round.py).
Run them from the checkout with the two providers available.

```bash
python -m pytest --receptor=llm devguide/evidence/test_snapshot.py
```

The providers produce the position and reagent records. A new Python
process opens all seven kinds from a relocated directory without site
packages. The [guards](offline_guard.py) block Python networking and
selected model imports. An audit hook rejects additional file opens
during readback. A separate check on Python 3.12.12 reopened a mixed
file written on 3.14.10 and reproduced its bytes on saving. The
[Praxis exercise](README.md#repeat-the-offline-reader) also compares both
reopened prediction rows to the original report. These checks cover
local persistence and leave scientific qualification open.
