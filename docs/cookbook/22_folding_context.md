# 22. One measurement, one family column and two copies

[Course index](README.md) · [Family lookup](../api.md#conservation-at-a-reference-position) · [Folding API](../api.md#structural-and-family-context-for-a-measurement)

How many observations do you have when a measured position occurs in
two chains? Can you still read a family column if a residue lies outside
your selection? Run these cells with the [molecular checkout](README.md#setup).

## Follow an existing measurement through two copies

Start with the synthetic [two-copy control](05_folding.md#test-whether-two-records-concern-the-same-change).
The family panel contains five samples. The group selection deliberately
repeats group 5. Pass the complete molecular review to
`review_proteoform_ddg` to reuse the family profile and the two chain maps.

```python
import proteinmt as pmt
from devguide.evidence.folding_example import (
    illustrative_inputs,
    illustrative_sampling,
    load_copies,
)

ref, interval, phi, energy = illustrative_inputs()
sampling = illustrative_sampling()
loaded = pmt.biophysics.assess_folding_evidence(
    load_copies(),
    ref,
    family=sampling.before,
    protection=[interval],
    phi=[phi],
    folding_ddg=[energy],
    molecule_type="peptide",
    selection=[5, 15, 5, 6, 16],
)
pair = pmt.variant.compare_proteoforms(ref, energy.forms.alternate)
result = pmt.biophysics.review_proteoform_ddg(pair, loaded)
context = result.substitution_context
assert result.substitution_measurements == (energy,)
assert context.substitution is pair.changes[0]
assert [site.group_index for site in context.selected_sites] == [5, 15]
```

Each copy has its own structural environment. Both point to the same
reference position. An earlier insertion in the alignment puts it in
column 6. Check which observations contributed to the denominator.

```python
support = context.conservation
assert (support.reference_position, support.family_position, support.column_index) == (
    5,
    5,
    6,
)
assert support.profile is sampling.before
assert support.profile.count_by == "sample"
assert support.column.counts == {"L": 2, "S": 3}
assert support.column.observed == support.column.requested == 5
assert support.reference_frequency == 2 / 5
for site in context.selected_sites:
    assert site is loaded.environment.for_group(site.group_index)
    assert site.column is support.column
    assert site.environment.sasa is not None
    print(site.group_index, site.environment.regions.counts)
```

The Φ observation is also at position 5. Does it concern the same
experimental pair? What changes when each sampling stratum receives
equal weight?

```python
from fractions import Fraction

point = loaded.for_position(5)
assert point.conservation == support
assert point.measured_phi[0].alternate != pair.forms.alternate
weighted = sampling.for_position(support.family_position)
assert weighted.before.reference_frequency == Fraction(2, 5)
assert weighted.after.reference_frequency == Fraction(2, 3)
assert result.substitution_measurements[0] is energy
assert energy.uncertainty_definition == "standard error"
```

Only the sampling rule changed. The experimental uncertainty still
belongs to the original source. The family count cannot establish why
the measured difference occurred.

## Inspect an ambiguous copy and an unselected residue

The two consecutive A residues of the reference have only one A in
the second copy. Neither occurrence can claim an exclusive match there.
At position 4 both group indices are known, but the selection omitted
the two groups.

```python
ambiguous = loaded.for_position(6)
assert [copy.status for copy in ambiguous.placements] == ["identical", "ambiguous"]
assert ambiguous.placements[1].group_index is None
assert ambiguous.conservation.column is sampling.before.columns[7]
assert loaded.for_group(16) is None

hidden = loaded.for_position(4)
assert [copy.group_index for copy in hidden.placements] == [4, 14]
assert all(copy.site is None for copy in hidden.placements)
assert hidden.conservation == loaded.environment.conservation_at(4)
assert hidden.protection[0] is ambiguous.protection[0] is interval
```

The interval spans three reference positions. Its source count stays
one, even across two copies.

## Check the limits of a real family alignment

Now use the [myoglobin data from lesson 15](15_myoglobin.md).
The assay used apomyoglobin. The loaded 1MBO structure contains
oxygen and heme. The family covers only part of the reference.

```python
from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)
from devguide.evidence.myoglobin_family import FAMILY_START, myoglobin_profile

globin = pmt.biophysics.assess_folding_evidence(
    load_1mbo(),
    APO_FORM,
    structure_form=OXY_FORM,
    family=myoglobin_profile(),
    family_start=FAMILY_START,
    protection=pulse_observations(),
    selection=[9, 65, 142],
)
probe = globin.for_group(65)
assert probe.structure_comparison.differences == ("chemical_state",)
assert probe.protection[0].exchange.source_label == "V66"
counts = probe.conservation
assert (counts.reference_position, counts.family_position, counts.column_index) == (
    65,
    40,
    276,
)
assert counts.column.observed == 124 and counts.column.requested == 125
assert counts.reference_frequency == 22 / 124
for position in (9, 142):
    outside = globin.for_position(position)
    assert outside.conservation.issues == ("outside_family_interval",)
    assert outside.conservation.column is None
    assert outside.protection and outside.placements[0].site is not None
```

There are three experimental probes, three structural placements and
one covered probe. The missing columns at the flanks give no evidence
about conservation there.

## Return to the WW measurement

Use the [experimental pair from lesson 21](21_proteoform_ddg.md).
Here the review contains two models of 2KCF and no family alignment.
Check the structure assignments without inventing a family frequency.

```python
from devguide.evidence import pin_ww, ww_substitution as ww

record = ww.reported_ddg()
experiment = pmt.biophysics.assess_folding_evidence(
    pin_ww.load_2kcf(),
    ww.REFERENCE,
    structure_form=pin_ww.STRUCTURE,
    folding_ddg=[record],
    molecule_type="peptide",
    structure_indices=[0, 1],
    selection=[12, 13, 16, 30],
)
forms = pmt.variant.compare_proteoforms(ww.REFERENCE, ww.ALTERNATE)
matched = pmt.biophysics.review_proteoform_ddg(forms, experiment)
ww_context = matched.substitution_context
assert ww_context.conservation is None
assert ww_context.structure_comparison is experiment.structure_comparison
(site,) = ww_context.selected_sites
assert site.group_index == 12 and site.environment.regions.counts == {"C": 1, "E": 1}
assert matched.substitution_measurements == (record,)
assert record.uncertainty_definition == "standard error of the fitted coefficient"
```

The assignment varies across the two structural models. The original
coefficient and its standard error still describe one experiment.

[Next, compare two myoglobin studies on one structure](23_myoglobin_contrasts.md).
