# 18. How much does the reference matter?

[Course index](README.md) · [Prediction comparison](../api.md#compare-a-saved-prediction-with-a-measurement) · [Archive and checks](../../devguide/evidence/ddg_benchmark.md)

Suppose a study reports a smaller error after revising its test set.
Did the method improve? Start with a case whose correct answer is known.
Then use the same logic to inspect a published comparison.

## Check one pair first

Use the [checkout with PyUnitWizard](README.md#setup). The three-letter
forms and numbers below are synthetic arithmetic controls. The two
records use opposite physical processes and different units.

```python
import math
import proteinmt as pmt
import pyunitwizard as puw

ref = pmt.variant.ProteinForm("a", "ACD", "example", "intact", "one")
alt = pmt.variant.ProteinForm("b", "AGD", "example", "intact", "one")
context = dict(
    states="F and U", conditions="assay A", order="alternate_minus_reference"
)
measured = pmt.biophysics.review_folding_ddg(
    ref,
    alt,
    source="synthetic observation",
    kind="measurement",
    process="folding",
    value="1 kcal/mol",
    **context,
)
saved = pmt.biophysics.review_folding_ddg(
    ref,
    alt,
    source="synthetic estimate",
    kind="prediction",
    process="unfolding",
    value="-3 kJ/mol",
    **context,
)
```

After conversion the observed folding difference is +4.184 kJ/mol and
the estimate is +3 kJ/mol. The signed error is estimate minus observation.
How large would the absolute error be for an estimate of zero?

```python
comparison = measured.compare_prediction(saved)
assert comparison.issues == ()
assert comparison.prediction is saved and comparison.measurement is measured
for quantity, expected in (
    (comparison.signed_error, -1.184),
    (comparison.absolute_error, 1.184),
    (comparison.zero_change_error, 4.184),
):
    assert math.isclose(puw.get_value(quantity, to_unit="kJ/mol"), expected)
```

Change just the assay. Even a plausible number cannot answer this
comparison. The returned record explains the missing error.

```python
other = pmt.biophysics.review_folding_ddg(
    ref,
    alt,
    source="other example",
    kind="prediction",
    process="unfolding",
    value="-3 kJ/mol",
    **(context | {"conditions": "assay B"}),
)
blocked = measured.compare_prediction(other)
assert blocked.issues == ("different_conditions",)
assert blocked.signed_error is blocked.zero_change_error is None
```

## Freeze the predictions and vary the reference

The [S669 comparison](https://doi.org/10.1093/bib/bbab555) reports
DDGun and DDGun3D. [S461](https://doi.org/10.1093/bioinformatics/btad011)
removes cases and revises labels. Our checkout stores aggregate results
in the papers' unit, kcal/mol. These archive keys do not fully specify
the assayed forms or solution. Keep them separate from the strict
single-pair example and from [lesson 17](17_ww_substitution.md).

```python
from devguide.evidence import ddg_benchmark as study

results = study.saved_results()
original, retained, revised = (results[k] for k in ("original", "retained", "revised"))
seq, structure = study.METHODS
for panel in (original, retained, revised):
    shared = panel["common"]
    print(
        panel["requested"],
        shared[seq]["count"],
        shared[seq]["mae"],
        shared[structure]["mae"],
        shared[seq]["unit"],
    )
assert original["requested"] - retained["requested"] == 208
assert (results["changed"], results["opposite_sign"]) == (57, 12)
```

The first two lines use the same label source on different rows.
The last two use identical rows and predictions. Only the labels
change. Which step accounts for more of the apparent improvement?

## Use the same denominator

```python
for method in study.METHODS:
    available = revised["available"][method]
    shared = revised["common"][method]
    print(method, available["count"], "available,", shared["count"], "paired")
    assert shared["count"] == 434
    assert shared["mae"] < shared["zero_mae"]
assert revised["available"][structure]["count"] == 461
assert revised["available"][seq]["count"] == 434
assert original["reversal"][structure]["inverse_only"] == 2
assert retained["reversal"] == revised["reversal"]
```

Two original rows have an inverse DDGun3D estimate only. A calculated
inverse does not supply a missing direct estimate or an extra experiment.
The reversal check uses the two predictions, so revising an observation
leaves this check unchanged.

## Inspect the uncertainty

```python
gap = revised["paired_mae_3d_minus_sequence"]
print(gap)
assert revised["common_entries"] == 47
assert revised["largest_five_rows"] == 242
assert revised["within_entry"]["usable"] == 25
assert gap["by_row_interval_95"][0] < gap["by_row"] < gap["by_row_interval_95"][1]
```

On the paired rows the difference in mean absolute error is about
−0.14 kcal/mol (DDGun3D minus DDGun). Resampling whole PDB entries
gives an interval of approximately −0.19 to −0.10 kcal/mol. It describes
variation across this archive. It cannot quantify the uncertainty of
one prediction or establish transfer to a new family.

```python
small = revised["at_most_half_kcal_mol"]
assert small[seq]["count"] == 128
for method in study.METHODS:
    assert small[method]["zero_mae"] < small[method]["mae"]
```

Here the simple baseline has smaller error in a group defined by
the **observed** magnitude. Membership is unknown before measurement.
Using that fact to choose a method for an unseen case would leak the
answer. Read the [qualification decision](../../devguide/evidence/ddg_benchmark.md#qualification-decision)
before interpreting these numbers.

To inspect the saved summary, run the following command. The [full
replay](../../devguide/evidence/ddg_benchmark.md#reproduction) verifies
both inputs before recalculating the comparison.

```bash
python -m devguide.evidence.ddg_benchmark
```
