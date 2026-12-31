# 31. When does a peptide observation support a product requirement?

[Course index](README.md) · [PeptideMT handoff](../../devguide/evidence/form_review.md#reproduction) · [Design API](../api.md#design)

Use the synthetic archived assessment from [lesson 6](06_evidence.md).
PeptideMT owns the isolated result. MolSysMT supplies the placement
evidence. ProteinMT evaluates an independent reading on the complete
protein under a declared requirement.

```python
from dataclasses import replace
import proteinmt as pmt
from devguide.evidence.reagent_example import (
    COPIES,
    PEPTIDE,
    REAGENT,
    SIGNAL,
    SNAPSHOT,
    WHOLE,
    Placement,
    reopen_peptide,
    review_reagent,
)

saved = SNAPSHOT.read_bytes()
isolated = reopen_peptide(saved, PEPTIDE)
assert isolated["output"]["value"] == 0


def review(placements, reading):
    return review_reagent(
        REAGENT,
        placements,
        saved=saved,
        peptide=PEPTIDE,
        readout=SIGNAL,
        reading=reading,
    )


before = review(COPIES, WHOLE)
assert [mapping.exact_positions for _, mapping in before.placements] == [
    (0, 1, 2),
    (3, 4, 5),
]
assert before.peptide is PEPTIDE and before.whole.value == 7
```

Swap display labels and order. Then withhold the first selection.
The second copy still has an exact position map.

```python
first, second = COPIES
swapped = (replace(second, label=first.label), replace(first, label=second.label))
after = review(swapped, WHOLE)
assert {p.occurrence: e for p, e in after.placements} == {
    p.occurrence: e for p, e in before.placements
}
partial = review((Placement("unplaced", "first", None), second), WHOLE)
assert partial.placements[0][1].exact_positions is None
assert partial.placements[1][1].exact_positions == (3, 4, 5)
```

## Revise the whole-product question

Apply the teaching threshold to the complete reagent. Withdraw its
measurement and then revise the threshold while retaining the same
original evidence.

```python
d = pmt.design
candidate = d.DesignCandidate("reagent", REAGENT, None)
rule = d.DesignRequirement("signal", "at_least", SIGNAL, threshold=7)
brief = d.DesignBrief("product.1", "Assess whole reagent signal", None, (rule,))
revised = replace(
    brief, brief_id="product.2", requirements=(replace(rule, threshold=8),)
)
missing = review(COPIES, None)


def assess(question, report):
    return d.assess_design(candidate, brief=question, evidence={"signal": report.whole})


original = assess(brief, before)
withdrawn = assess(brief, missing)
changed = assess(revised, before)
assert [r.for_requirement("signal").status for r in (original, withdrawn, changed)] == [
    "satisfied",
    "unevaluated",
    "violated",
]
assert withdrawn.for_requirement("signal").checks[0].issues == ("missing_reading",)
assert missing.placements == before.placements and missing.peptide is before.peptide
assert reopen_peptide(saved, missing.peptide)["output"]["value"] == 0
assert changed.for_requirement("signal").checks[0].evidence is before.whole
```

One isolated assessment supports two placements. The original zero
stays available. A change in the brief affects the verdict for the
complete product while keeping the evidence fixed.
