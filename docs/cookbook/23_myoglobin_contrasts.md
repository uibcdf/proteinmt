# 23. What do two myoglobin studies share at Val66?

[Course index](README.md) · [Measurement context](../api.md#structural-and-family-context-for-a-measurement) · [Sources and independent review](../../devguide/evidence/myoglobin_contrasts.md)

One paper reports early protection at Val66. Another reports a thermal
contrast at the same label. Can you recover both observations from
the same loaded residue? Which claims would require the samples to
be identical? Use the [molecular checkout](README.md#setup).

## Start with the structure

Load [1MBO](https://doi.org/10.2210/pdb1MBO/pdb) once with MolSysMT.
It contains heme and oxygen. [Uzawa et al., Figure 1C](https://pmc.ncbi.nlm.nih.gov/articles/PMC2544544/)
studied the apo form. Keep the deposited residue label and the
zero-based MolSysMT group index side by side.

```python
import proteinmt as pmt
from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)
from devguide.evidence.myoglobin_family import FAMILY_START, myoglobin_profile

system = load_1mbo()
panel = myoglobin_profile()
groups = [65, 121, 148]
apo = pmt.biophysics.assess_folding_evidence(
    system,
    APO_FORM,
    structure_form=OXY_FORM,
    family=panel,
    family_start=FAMILY_START,
    protection=pulse_observations(),
    selection=groups,
)
probe = apo.for_group(65)
(pulse,) = probe.protection
assert (pulse.exchange.source_label, pulse.result) == ("V66", "W")
assert probe.structure_comparison.differences == ("chemical_state",)
assert apo.environment.for_group(65).group_id == "66"
```

Here W is the authors' weak protection class. It describes an amide
in the refolding experiment. It has no energy units.

## Read the two thermal contrasts

Take the two curves compared with WT in [Pinker et al., Figure 2](https://doi.org/10.1002/pro.5560020704).
The [fixture](../../devguide/evidence/myoglobin_contrasts.py) reads their
Table 1 values with `pmt.biophysics.review_folding_ddg`. These are
estimates from measured thermal transitions of ligand-bound myoglobin.
First use only the sample information established by this source.

```python
from devguide.evidence.myoglobin_contrasts import thermal_records

reported = thermal_records()
assert [row.reported_value for row in reported] == ["-0.75 kcal/mol", "1.60 kcal/mol"]
for row in reported:
    assert row.form_issues == ("unknown_sequence", "unknown_processing")
    assert row.form_value is row.value is None
    print(row.source, row.reported_value, row.form_issues)
```

The printed values survive. Table 1 notes d and e imply an unfolding
difference in WT minus alternate order. Both signs carry over to
folding in alternate minus WT order. Neither row supplies an individual
uncertainty. The table's own alanine frequencies use a separate panel.

## Make the construct assumption visible

For a second reading, **assume** the forms share the retained Met0
and Asn122 reported for the [recombinant lineage](https://pubmed.ncbi.nlm.nih.gov/2199973/).
This gives a conditional numbering map. The two readings describe the
same two source rows. Keep their identifiers distinct and count them once.

```python
from dataclasses import replace

records = thermal_records(assume_construct=True)
reference = records[0].forms.reference
assert reference.form_id != reported[0].forms.reference.form_id
assert reference.sequence[0] == "M"
assert (OXY_FORM.sequence[121], reference.sequence[122]) == ("D", "N")
start = FAMILY_START + 1
assert not reference.sequence.startswith(panel.reference_sequence, start)
stop = panel.reference_columns[122 - start]
assert stop == 594
prefix = pmt.family.get_conservation_profile(
    [replace(row, aligned=row.aligned[:stop]) for row in panel.rows],
    reference=panel.reference,
    count_by=panel.count_by,
)
assert prefix.reference_sequence == reference.sequence[start:122]
assert prefix.columns[276] == panel.columns[276]
```

The extra Met shifts the start by one. The D/N mismatch prevents
placing the complete Pfam reference on this construct. Keep all 125
samples through the last matching position before the mismatch.
This choice drops the rest of the aligned segment, including matching
letters after residue 122. The original profile stays intact.

```python
thermal = pmt.biophysics.assess_folding_evidence(
    system,
    reference,
    structure_form=OXY_FORM,
    family=prefix,
    family_start=start,
    folding_ddg=records,
    selection=groups,
)
assert thermal.for_position(0).placements[0].status == "gap"
assert thermal.environment.for_group(121).status == "substitution"
assert thermal.for_group(121) is None
assert apo.for_group(121).conservation.column_index == 594
assert (probe.reference_position, thermal.for_group(65).reference_position) == (65, 66)
assert thermal.for_group(65).protection == ()
assert probe.measured_ddg == ()
```

The same group answers two different reference queries. Group 121
still has structural context. Only the apo numbering reference
matches its deposited Asp exactly.

## Ask which row belongs to each pair

```python
import pyunitwizard as puw

contexts = {}
for row in records:
    pair = pmt.variant.compare_proteoforms(reference, row.forms.alternate)
    review = pmt.biophysics.review_proteoform_ddg(pair, thermal)
    assert len(review.entries) == 2
    assert review.substitution_measurements == (row,)
    (entry,) = [item for item in review.entries if item.record is row]
    assert entry.uncertainty_issues == ("missing_uncertainty",)
    context = review.substitution_context
    (site,) = context.selected_sites
    contexts[site.group_index] = context
    value = puw.get_value(row.value, to_unit="kJ/mol")
    print(site.group_id, site.group_index, row.relation, f"{value:g}", "kJ/mol")
```

Under this assumption, the converted values are −3.138 and +6.6944
kJ/mol. The extra digits come from unit conversion. What does the
alignment add at each position?

```python
covered = contexts[65].conservation
assert (covered.reference_position, covered.family_position, covered.column_index) == (
    66,
    40,
    276,
)
assert covered.column == probe.conservation.column
assert covered.column.requested == 125 and covered.column.observed == 124
assert covered.reference_frequency == 22 / 124
uncovered = contexts[148].conservation
assert uncovered.issues == ("outside_family_interval",)
assert uncovered.column is None
assert apo.for_group(148).conservation.column is None
assert thermal.for_group(148).measured_ddg == (records[1],)
```

Val66 has one structural placement, a family count and two distinct
experimental contexts. Leu149 lies beyond even the original alignment.
Its thermal observation survives. Removing the construct assumption
leaves the apo review, the structure, the original family counts and
both published values. The site-specific thermal assignments then
remain unresolved. These observations cannot establish a folding
nucleus or explain the energy differences.

## Inspect the result in a notebook

In IPython, evaluate `review.entries` on its own line. The final
iteration concerns Leu149. Identify which entry belongs to another
pair and check both uncertainty flags. Then inspect the
original row and its placement without repeating the molecular analysis.

```python
other, matched = review.entries
assert other.form_issues == ("different_forms",)
assert matched.form_issues == () and matched.uncertainty_issues == (
    "missing_uncertainty",
)
assert matched.record.reported_value == "1.60 kcal/mol"
(copy,) = contexts[148].placements
assert copy.site is thermal.environment.for_group(148)
copy.site
```

The site summary keeps `group_id='149'` and `group_index=148` visible.
Use `copy.site.environment` for the underlying molecular observations.
See the [notebook review](../../devguide/notebook_review.md) for the
checks across all six namespaces.
