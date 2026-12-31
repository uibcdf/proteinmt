# 41. Do two methods cover the same measurements?

[Course index](README.md) · [API](../api.md#compare-several-folding-predictions) · [S669](29_stability_sources.md)

Start with two invented observations and two sets of saved numbers.
The first observed change is exactly zero. A missing estimate has a
different meaning.

```python
from dataclasses import replace
import proteinmt as pmt
import pyunitwizard as puw

reference = pmt.variant.ProteinForm("R", "ACD", "panel", "whole", "one")
alternate = replace(reference, form_id="A", sequence="AED")


def row(source, kind, value, conditions="buffer 1"):
    return pmt.biophysics.review_folding_ddg(
        reference,
        alternate,
        source=source,
        kind=kind,
        states="F and U",
        conditions=conditions,
        process="folding",
        order="alternate_minus_reference",
        value=value,
    )


observed = [row("M1", "measurement", "0 J/mol"), row("M2", "measurement", "1 kcal/mol")]
saved = {
    "first@1": [
        row("A1", "prediction", "4 kJ/mol"),
        row("A2", "prediction", "4 kJ/mol"),
    ],
    "second@1": [None, row("B2", "prediction", "0 kJ/mol")],
}
result = pmt.biophysics.compare_folding_predictions(observed, saved)
first, second = result.methods
assert second.issues == (("missing_prediction",), ())
assert first.available.indices == (0, 1)
assert result.shared_indices == (1,)
```

Compare mean absolute errors on the common rows, including an estimate
of zero change. Read the signed bias separately.

```python
def kj(quantity):
    return round(float(puw.get_value(quantity, to_unit="kJ/mol")), 3)


assert kj(first.available.mean_absolute_error) == 2.092
assert kj(first.shared.bias) == -0.184
assert kj(first.shared.mean_absolute_error) == 0.184
assert kj(first.shared.zero_change_mae) == kj(second.shared.zero_change_mae) == 4.184
assert kj(second.shared.mean_absolute_error) == 4.184
```

Change the conditions of the second estimate. What still has evidence?

```python
other = row("B3", "prediction", "0 kJ/mol", "buffer 2")
updated = pmt.biophysics.compare_folding_predictions(
    observed, {**saved, "second@1": [None, other]}
)
assert updated.for_method("second@1").issues[1] == ("different_conditions",)
assert updated.shared_indices == ()
assert updated.methods[0].shared.bias is None
assert updated.methods[0].available.indices == (0, 1)
```

Each occurrence has equal weight. Preserve replicate provenance and
check family dependence separately. In [the real archives](29_stability_sources.md),
coverage changes the estimates. They lack some form and condition
fields. The archive reader retains those limits instead of inventing
records for this interface.
