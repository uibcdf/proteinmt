# 44. Can one ion identify which copy gave the signal?

[Course index](README.md) · [Product API](../api.md#peptide-evidence-in-a-product) · [Input register](../../devguide/evidence/combined_studies.md#tdtomato)

Use a protein with a repeated segment. [Chughtai et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4162311/)
report one MALDI assignment at m/z 2225.01. [Shaner et al.](https://doi.org/10.1038/nbt1037)
report a fluorescence quantum yield of 0.69 for tdTomato. These are
distinct studies. The ion cannot substitute for a fluorescence measurement.

## Rehearse the handoff on the local fixture

```python
import os
from dataclasses import replace
from pathlib import Path
import peptidemt as pm
import proteinmt as pmt
from devguide.evidence import fluorescence as f, reagent_example as exercise

owner = pm.review_assessments(
    pm.AssessmentSet.from_json(exercise.SNAPSHOT.read_bytes())
)
example = pmt.design.review_peptide_product(
    exercise.REAGENT,
    exercise.COPIES,
    peptide=exercise.PEPTIDE,
    assessment=owner,
    readout=exercise.SIGNAL,
)
assert example.whole.issues == ("missing_reading",)
assert example.peptide.resolve(owner)["output"]["value"] == 0
assert example.for_occurrence("copy-2").exact_positions == (3, 4, 5)
```

## Check the measured product

Save the original [ENA record](https://www.ebi.ac.uk/ena/browser/api/embl/AY678269.1)
as `AY678269.embl` and set `PROTEINMT_VALIDATION_DATA` to its directory.
This cell runs the archived example only when the directory is supplied.
The reader verifies the deposited translation and the published peptide.
PeptideMT retains the single transcribed ion observation.

```python
directory = os.environ.get("PROTEINMT_VALIDATION_DATA")
if directory:
    product, reading = f.product_record(Path(directory) / "AY678269.embl")
    assessment, peptide = f.peptide_record(product)
    inputs = dict(
        product=product, peptide=peptide, assessment=assessment, readout=f.READOUT
    )
    a, b = f.PLACEMENTS
    measured = pmt.design.review_peptide_product(
        placements=(a, b), reading=reading, **inputs
    )
    assert measured.whole.value == 0.69
    assert peptide.resolve(assessment)["output"]["value"] == 2225.01
    assert [m.exact_positions for _, m in measured.placements] == [
        a.selection,
        b.selection,
    ]
    reversed_labels = (replace(b, label=a.label), replace(a, label=b.label))
    withdrawn = pmt.design.review_peptide_product(placements=reversed_labels, **inputs)
    assert withdrawn.whole.value is None
    assert withdrawn.for_occurrence(a.occurrence) == measured.for_occurrence(
        a.occurrence
    )
    ambiguous = pmt.design.review_peptide_product(
        placements=[replace(a, selection=None)], reading=reading, **inputs
    )
    assert ambiguous.for_occurrence(a.occurrence).pair_status == ("ambiguous",) * 18
```

The two requested intervals on the deposited sequence are [199, 217)
and [441, 459). They establish two compatible locations. The peptide
observation alone cannot tell which contributed. With both windows
removed, one ambiguous occurrence remains. No independent replicate
appears.

## Change a requirement

```python
if directory:
    d = pmt.design
    candidate = d.DesignCandidate("published product", product, None)
    for limit, expected in [(0.65, "satisfied"), (0.70, "violated")]:
        requirement = d.DesignRequirement(
            "optical", "at_least", f.READOUT, threshold=limit
        )
        brief = d.DesignBrief(
            f"exercise-{limit}", "Read the central value", None, (requirement,)
        )
        for observation, status in [
            (measured.whole, expected),
            (withdrawn.whole, "unevaluated"),
        ]:
            review = pmt.design.assess_design(
                candidate, brief=brief, evidence={"optical": observation}
            )
            assert review.for_requirement("optical").status == status
```

Those limits belong to the exercise. Keep the assay, source records and
reported precision with any conclusion. The deposited sequence does
not establish identical processing or identical laboratory samples.
