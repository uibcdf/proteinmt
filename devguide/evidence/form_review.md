# Which form did the experiment measure?

These offline examples use invented readings, short strings and a saved
PeptideMT control. They exercise evidence handling. They carry no
experimental result or estimate of predictive accuracy.

## Compare two readings with an archived forecast

Run the [first example](form_example.py) from the checkout with only the
Python standard library.

```bash
python -m devguide.evidence.form_example
```

The reference reading is 10. The saved forecast describes a decrease
for the alternate relative to the reference. The [review](../../proteinmt/variant.py)
checks each reading against the requested form and measurement context.

| Alternate reading | Observed difference | Comparison with the earlier forecast |
| --- | --- | --- |
| Withheld | Unknown | Undetermined |
| 12 in the same assay | +2 | Disagrees |
| 12 in a different assay | Unknown | Undetermined |
| 12 under different conditions | Unknown | Undetermined |

```python
from dataclasses import replace
from devguide.evidence.form_example import (
    ALTERNATE,
    ARCHIVE,
    BASELINE,
    LATER,
    REFERENCE,
    SIGNAL,
)
from proteinmt.variant import compare_forms, review_contrast

observed = review_contrast(
    REFERENCE,
    ALTERNATE,
    readout=SIGNAL,
    reference_reading=BASELINE,
    alternate_reading=LATER,
    forecast=ARCHIVE,
)
assert observed.difference == 2 and observed.agreement is False
assert observed.forecast.direction == "decrease"
assert observed.forms.differences == ("sequence",)
assert observed.forms.sequence_only_issues == ()

other = replace(REFERENCE, form_id="P.2", processing="mature", chemical_state=None)
comparison = compare_forms(REFERENCE, other)
assert comparison.differences == ("processing",)
assert comparison.unresolved == ("chemical_state",)
assert comparison.sequence_only_issues == (
    "same_sequence",
    "different_processing",
    "unknown_chemical_state",
)
```

- Use a distinct, stable ID for each form revision. The caller establishes
  the link between that ID and the sample. Exact supplied letters, construct
  background, processing and chemical state are separate facts. Use `None`
  for missing information. Identical letters alone cannot transfer a reading.
- The two readings must match the requested assay, endpoint, conditions
  and named dimensionless scale. A zero is a reading. Missing or incompatible
  values leave the difference undefined. Inspect `reference.issues` and
  `alternate.issues` and recover each original from `reading`.
- The difference is alternate minus reference. It describes the two whole
  forms. A background change remains visible alongside a sequence change.
  Attribution to one site, significance and uncertainty require other evidence.
- A forecast retains its own source, method revision and direction.
  `agreement` requires the ordered form pair, the same readout and an issue
  date strictly before the alternate reading became available. Inspect
  `forecast_issues` for limitations. A date establishes order only. The
  study cannot determine what data a method used during development.

## Locate positions and reopen peptide evidence

The [second example](reagent_example.py) uses the public development APIs
of MolSysMT and PeptideMT. Both must be importable in the active environment.

```bash
python -m devguide.evidence.reagent_example
```

First, `review_form_positions` submits the study reference as the MolSysMT
query and the alternate as the destination. On the two supplied strings
MolSysMT maps positions 0, 1, 2, 3 to `(0, None, 1, 2)`. The gap is in
this sequence comparison. Missing coordinates alone cannot establish a
deletion. For deposited constructs use the [Sabueso and MolSysMT routes](../integration_with_molsyssuite.md#existing-routes-to-check-before-implementing).

Then the example reopens [one saved assessment](peptide_snapshot.json).
PeptideMT supplies its canonical identity, candidate views, declared
output meaning, field statuses, values and receiving issues. The first
token has a native `"0"` and an interpreted zero. The second has identical
letters and an abstention without a provider row.

```python
from dataclasses import replace
from devguide.evidence.reagent_example import (
    COPIES,
    PEPTIDE,
    REAGENT,
    SIGNAL,
    SNAPSHOT,
    WHOLE,
    reopen_peptide,
    review_reagent,
)

saved = SNAPSHOT.read_bytes()
review = review_reagent(
    REAGENT,
    COPIES,
    saved=saved,
    peptide=PEPTIDE,
    readout=SIGNAL,
    reading=WHOLE,
)
assert [m.exact_positions for _, m in review.placements] == [(0, 1, 2), (3, 4, 5)]
assert review.whole.value == 7
assert reopen_peptide(saved, review.peptide)["output"]["value"] == 0

without = review_reagent(REAGENT, COPIES, saved=saved, peptide=PEPTIDE, readout=SIGNAL)
assert without.whole.value is None
assert without.placements == review.placements
other = replace(PEPTIDE, token="input-1", row_index=None)
assert reopen_peptide(saved, other)["status"]["status"] == "abstained"
```

The two placements come from supplied selections. MolSysMT checks each
against the evaluated peptide view. With no selection the repeated letters
give an ambiguous placement. Inspect `pair_status` for each position.
The study preserves the requested occurrences and makes no inference
about copy number, molecular equivalence or activity. Both placements
point to the same peptide assessment. Only the separate whole-reagent
reading can establish its value.

## Reproduction

**26 December 2026 · Linux · Python 3.14.10.** Run the [form tests](test_form_review.py)
and the [receiving tests](test_reagent_example.py) from the checkout.
The latter also run the example in another process with Python socket
operations and selected model imports blocked by the [study guards](offline_guard.py).

```bash
python -m pytest --receptor=llm devguide/evidence/test_form_review.py devguide/evidence/test_reagent_example.py
```

The development checks used Pytest Receptor 1.2.2,
[MolSysMT](https://git.uibcdf.org/MolI/molsysmt/src/commit/4519a89f445d1e0a8774ef5dd3fc161707b003b6/molsysmt/topology/get_invariant_sequence_pairs.py)
and [PeptideMT](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/src/peptidemt/design_round.py#L212).
PeptideMT wrote the synthetic snapshot via `AssessmentSet.to_json`.
The fixture file includes a trailing newline. Its byte SHA-256 is
`0b995eaaff74c4b89dec46bc57e0aadfa671b6f35c929cc10124bde546fca7da`.
The reference in the example uses PeptideMT's canonical assessment digest,
which survives a change to JSON whitespace.

The examples exercise local source integrations only. No physical quantity,
new prediction, protein modification or production reader is involved.
Review physical measurements with PyUnitWizard and public argument and
diagnostic boundaries with ArgDigest and SMonitor when those routes exist.

**Follow-up · 27 December 2026.** In the [first example](form_example.py),
compare the supplied forms before disclosing either reading. Sequence
is the only difference in the declared fields. In a second comparison
the alternate `processed-X.1` has its own reading of 12 and a different
processing state. The whole-form difference is still +2. The field
`forms.sequence_only_issues` now contains `different_processing`.
Changing only the assay conditions withholds the difference and preserves
both form descriptions.

The [form checks](test_form_review.py) distinguish equal letters from
missing sequence information. They also retain every additional
difference and unknown field. Even when the issue list is empty, the
study cannot attribute the measured difference to a particular site.
