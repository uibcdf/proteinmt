# 13. Which disorder predictions can we compare?

[Course index](README.md) · [Position profiles](11_position_profile.md) · [CAID3 study](../../devguide/evidence/caid_disorder.md)

Two methods return scores for a protein. One ranks its disordered
residues higher. Does it also identify more of them in its binary calls?

Run these cells from the checkout with the [core installation](README.md#setup).
The first two exercises use invented values. The last two read local
aggregates of **published** results. Neither predictor is needed.

## Check the letters before counting

The reference contains U. The file reports C at the same position.
Predict what happens to the first score, even though its letter agrees.

```python
import proteinmt as pmt

profile = pmt.biophysics.PositionProfile(
    method="teaching control 1",
    endpoint="intrinsic disorder",
    scale="0 to 1, higher suggests more disorder",
    effective_sequence="AC",
    values=(0.2, 0.8),
)
review = pmt.biophysics.review_position_profile("AU", profile)
assert review.mismatch_positions == (1,)
assert review.profile.values == (0.2, 0.8)
assert review.values is None
```

A contextual prediction may depend on the entire sequence. Recovering
the submitted values and applying them to this reference are separate
operations. The letter difference alone cannot explain its origin.

## Score one tiny example by hand

In the CAID3 Disorder-PDB reference, `1` marks annotated disorder,
`0` the comparison class supported by resolved coordinates and `-` an
excluded position. The [challenge paper](https://doi.org/10.1002/prot.70045)
describes the evidence behind the labels. A gap in your own structure
supplies no such label.

In the following exercise the two inputs stand in for the study methods.
Each row gives a one-based position, letter, score and submitted binary
state. Before running the cell, find the negative residue. Compare each
positive score to its score. Count a win as one and a tie as half.

```python
from devguide.evidence import caid_disorder as study

reference = ">q\nACDE\n10-1\n"
left = ">q\n1 A 0 1\n2 C 0 0\n3 D 1 1\n4 E 0.9 0\n"
right = ">q\n1 A 1 1\n2 C 0 0\n3 D 0 0\n4 E 1 1\n"
example = study.compare(reference, left, right)
a, b = (example["methods"][name] for name in study.METHODS)
assert example["shared"]["masked"] == 1
assert a["pooled_auc"] == (0.5 + 1) / 2
assert b["pooled_auc"] == 1
assert a["false_negatives"] == 1
```

The zero at A ties the zero at C. E outranks C. D has the highest
score on the left and contributes nothing to this evaluation. Changing
only its score leaves the result intact. Changing its **letter** can
invalidate the entire comparison.

```python
assert study.compare(reference, left.replace("3 D 1", "3 D 0"), right) == example
changed = study.compare(reference, left.replace("3 D", "3 F"), right)
assert changed["shared"]["targets"] == 0
assert changed["methods"][study.METHODS[1]]["pooled_auc"] is None
```

## Find the denominator in CAID3

Now use the saved comparison. In one submission a complete target has
a letter mismatch. The other file lacks that target. Both lose the
same 121 labelled positions for different reasons.

```python
results = study.saved_results()
full, shared = results["reference"], results["shared"]
meta, aiu = (results["methods"][name] for name in study.METHODS)
assert meta["reported_targets"] == 319 and meta["incompatible_targets"] == 1
assert aiu["reported_targets"] == 318 and aiu["absent_targets"] == 1
eligible = full["positions"] - full["masked"]
paired = shared["positives"] + shared["negatives"]
assert (eligible, paired) == (99239, 99118)
assert shared["targets"] - shared["two_class_targets"] == 86
print(f"{paired / eligible:.2%} of labelled positions could be compared")
```

Pooling lets a positive on one protein compete against a negative on
another. To ask how well a method ranks positions **within the same
protein**, average one ROC AUC per protein with both classes. All 86
single-class proteins still contribute to the pooled comparison.

## Separate ranking from a binary decision

```python
for name, scores in results["methods"].items():
    sensitivity = scores["true_positives"] / shared["positives"]
    specificity = scores["true_negatives"] / shared["negatives"]
    print(
        name,
        scores["pooled_auc"],
        scores["mean_target_auc"],
        f"sensitivity {sensitivity:.1%}",
        f"specificity {specificity:.1%}",
    )
assert meta["pooled_auc"] > aiu["pooled_auc"] > results["constant_auc"]
assert meta["true_positives"] < aiu["true_positives"]
assert meta["false_positives"] < aiu["false_positives"]
```

Metapredict-v3 ranks the pooled observations better. AIUPred reports
1,559 more true positives and 9,588 more false positives at the submitted
decisions. Neither score has been calibrated here as a probability. The
results concern these archived submissions. They cannot determine which
installation would work best for a new protein.

## Reproduce the study

To inspect the saved aggregate from the checkout, run

```bash
python -m devguide.evidence.caid_disorder
```

To **recompute** it, obtain both [identified inputs](../../devguide/evidence/caid_disorder.md#inputs)
separately. Supply their local paths from the repository root.

```bash
python -m devguide.evidence.caid_disorder --inputs /path/to/disorder_pdb.fasta /path/to/predictions.zip
```

This command verifies both files, repeats the profile checks and requires
agreement with the saved result. It never contacts a provider.
