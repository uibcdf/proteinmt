# 37. Where was a processing event or modification reported?

[Course index](README.md) · [Variant API](../api.md#compare-two-proteoforms)

A source describes a removed segment on a precursor and an independently
observed modification on the mature form. Which positions can we trace
on the other sequence? Use these short invented records with the
[molecular setup](README.md#setup). The source identifiers are local.

## Begin on the reported form

```python
import proteinmt as pmt

v = pmt.variant
precursor = v.ProteinForm("P.1", "MACCDE", "sample", "precursor", "state A")
mature = v.ProteinForm("M.1", "ACDE", "sample", "processed", "state B")
removed = v.ProteoformFeature(
    precursor, "sheet 1", "processing", "removed segment", ((0, 1),)
)
mark = v.ProteoformFeature(
    mature, "sheet 2", "modification", "mark Q", ((1, 2), (2, 3)), occupancy=0.35
)
isoform = v.ProteoformFeature(mature, "sheet 3", "isoform", "reported isoform B")
comparison = pmt.variant.compare_proteoforms(
    precursor, mature, features=[removed, mark, isoform]
)
cut, first, second, whole = comparison.feature_placements
assert cut.other_positions == (None,) and cut.pair_status == ("gap",)
assert whole.interval is None and whole.issues == ("unlocalized",)
assert comparison.forms.differences == ("sequence", "processing", "chemical_state")
```

Each interval uses a zero-based start and an exclusive stop on the
reported form. An entire isoform can have an identifier and no specific
interval. The sequence comparison cannot establish which biological
event caused a gap.

## Separate two sources of ambiguity

The source gives two possible locations for one event. Repeated letters
also make the sequence correspondence ambiguous at the first location.
Would an unambiguous sequence match at the second location settle the
experimental question?

```python
assert first.feature is second.feature is mark
assert first.other_form is second.other_form is precursor
assert first.other_positions == (None,)
assert first.issues == ("alternative_localization", "ambiguous")
assert second.other_positions == (4,)
assert second.issues == ("alternative_localization",)
assert comparison.features[1].occupancy == 0.35
assert comparison.issues == ("ambiguous_correspondence",)
```

The fraction applies to the reported event. No fraction has been
assigned to either alternative or to the precursor. The source still
needs to settle the location.

## Withhold the map

```python
limited = pmt.variant.compare_proteoforms(
    precursor, mature, features=[removed], max_alignment_cells=1
)
(blocked,) = limited.feature_placements
assert blocked.feature is removed
assert blocked.issues == ("alignment_cell_budget",)
assert blocked.pair_status == ("unresolved",)
assert limited.changes == ()
```

The reported segment survives even though this calculation cannot
check its correspondence. Compare the two directions in
[lesson 19](19_proteoforms.md).

## Reuse the map when readings arrive

Compare two invented readings for these forms on a dimensionless
scale. Does uncertainty about a site prevent reading the pair?

```python
question = v.Readout("sheet 4", "ratio", "condition A", "relative")
observation = v.VariantObservation(
    v.Reading("row 1", "P.1", question, 10, None),
    v.Reading("row 2", "M.1", question, 12, None),
)
report = pmt.variant.assess_variant_effects(
    precursor, [comparison], readout=question, observations=[observation]
)
(row,) = report.observed
assert row.comparison is comparison and row.difference == 2
assert row.substitution is None
assert "different_processing" in row.substitution_issues
assert "ambiguous_correspondence" in row.substitution_issues
```

The difference describes the two whole forms. Next,
[review repeated observations and a prior forecast](38_variant_effects.md).
