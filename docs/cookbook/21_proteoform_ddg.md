# 21. Which folding measurement belongs to this pair?

[Course index](README.md) · [Python API](../api.md#folding-measurements-for-a-proteoform-pair) · [Benchmark](../../devguide/scientific_benchmarks.md#two-ww-pairs-and-one-structure)

Two WW studies use different experimental forms. We used the same
structural model to inspect both. Given the two energy records together,
which one belongs to each pair? Can either be linked to a single
substitution? Use the [checkout for lesson 17](README.md#setup).

## Match each record to its experimental forms

Read the two archived measurements from [lesson 16](16_pin_ww.md) and
[lesson 17](17_ww_substitution.md). Present them in reverse study order
to check that the pair determines the match.

```python
import math

import proteinmt as pmt
import pyunitwizard as puw
from devguide.evidence import pin_ww, ww_substitution as ww

chemical = pmt.variant.compare_proteoforms(pin_ww.REFERENCE, pin_ww.ALTERNATE)
letters = pmt.variant.compare_proteoforms(ww.REFERENCE, ww.ALTERNATE)
first, second = pin_ww.reported_ddg(), ww.reported_ddg()
panel = (second, first)

a = pmt.biophysics.review_proteoform_ddg(chemical, panel)
b = pmt.biophysics.review_proteoform_ddg(letters, panel)
assert a.form_measurements == (first,)
assert b.form_measurements == (second,)
assert a.entries[0].form_issues == b.entries[1].form_issues == ("different_forms",)
assert a.entries[0].record is second
```

## Read the uncertainty at the correct scope

For Pin WW and 30g the only declared difference is chemical. For 5 and
5-F the mapped substitution has zero-based index 10 on each sequence.
Inspect the matching record's uncertainty before quoting either value.

```python
assert a.substitution_measurements == ()
assert a.entries[1].substitution_issues == ("same_sequence", "different_chemical_state")
assert b.substitution_measurements == (second,)
assert b.entries[0].substitution is letters.changes[0]
assert b.entries[0].substitution.reference_span == (10, 11)


def in_kj(quantity):
    return puw.get_value(quantity, to_unit="kJ/mol")


for entry in (a.entries[1], b.entries[0]):
    record = entry.record
    assert entry.uncertainty_issues == () and record.form_relation == "="
    print(record.source, record.conditions)
    print(
        record.reported_value,
        "±",
        record.reported_uncertainty,
        record.uncertainty_definition,
    )

assert math.isclose(in_kj(first.form_value), -0.50208)
assert math.isclose(in_kj(first.uncertainty), 0.29288)
assert math.isclose(in_kj(second.value), 1.50624)
assert math.isclose(in_kj(second.uncertainty), 0.25104)
```

| Pair, alternate minus reference | Folding ΔΔG in kcal/mol | Meaning of ± |
| --- | --- | --- |
| 30g minus Pin WW at 55 °C | −0.12 ± 0.07 | Standard error of the reported difference |
| 5-F minus 5 at 65 °C | +0.36 ± 0.06 | Standard error of the fitted coefficient |

The second measurement appears in both views of `b`. It is a single
observation. The different constructs and experimental conditions
also rule out treating these two studies as replicates.

## Change one question at a time

First ask for the second pair under the first study's conditions.
Then restore the original question but give MolSysMT too small a cell
budget to establish the correspondence. Which conclusion survives?

```python
other = pmt.biophysics.review_proteoform_ddg(
    letters, second, conditions=first.conditions
)
assert other.entries[0].form_issues == ("different_conditions",)
assert other.form_measurements == ()

limited = pmt.variant.compare_proteoforms(
    ww.REFERENCE, ww.ALTERNATE, max_alignment_cells=1
)
partial = pmt.biophysics.review_proteoform_ddg(limited, second)
assert partial.form_measurements == (second,)
assert partial.substitution_measurements == ()
assert partial.entries[0].substitution_issues == ("alignment_cell_budget",)
assert partial.entries[0].record.uncertainty is second.uncertainty
```

The first request lacks a matched experiment. In the second, the
experiment still describes the requested pair. The map cannot confirm
the site. The original record and its reported precision survive both
reviews.

## Check the converse with TC10b

[Lesson 5](05_folding.md#trace-a-reported-equilibrium-energy) gives a
reported quantity with a known position. Can a complete map establish
which chemical preparations were compared or what the ± term means?

```python
from devguide.evidence import tc10b_ddg

cage = pmt.variant.compare_proteoforms(tc10b_ddg.REFERENCE, tc10b_ddg.ALTERNATE)
excerpt = pmt.biophysics.review_proteoform_ddg(cage, tc10b_ddg.reported_ddg())
assert cage.issues == () and cage.changes[0].reference_span == (13, 14)
assert excerpt.form_measurements == excerpt.substitution_measurements == ()
(item,) = excerpt.entries
assert item.form_issues == ("unknown_processing", "unknown_chemical_state")
assert item.record.reported_uncertainty == "0.4 kJ/mol"
assert item.uncertainty_issues == ("unknown_uncertainty_definition",)
```

Keep the printed uncertainty available. Assigning it the meaning of a
standard error would require information absent from this record.

## Follow the measurement back to a loaded protein

Start from the complete energy records on the molecular review. A
position lookup alone would miss a measurement with no substitution.

```python
loaded = pmt.biophysics.assess_folding_evidence(
    pin_ww.load_2kcf(),
    ww.REFERENCE,
    structure_form=pin_ww.STRUCTURE,
    molecule_type="peptide",
    structure_indices=[0, 1],
    selection=[12, 13, 16, 30],
    folding_ddg=[second],
)
joined = pmt.biophysics.review_proteoform_ddg(letters, loaded.folding_ddg)
(entry,) = joined.entries
position = entry.substitution.reference_span[0]
(copy,) = loaded.for_position(position).placements
assert copy.group_index == 12 and copy.site.environment.requested == 2
assert loaded.for_group(copy.group_index).measured_ddg[0] is entry.record

structural = pmt.variant.compare_proteoforms(ww.REFERENCE, pin_ww.STRUCTURE)
control = pmt.biophysics.review_proteoform_ddg(structural, loaded.folding_ddg)
assert control.entries[0].form_issues == ("different_forms",)
```

MolSysMT group 12 locates the reference site in two models of 2KCF.
Neither model adds an experimental replicate. The deposited structure
also has its own form identity, so it cannot replace 5-F in the assay.
