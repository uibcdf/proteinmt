# 39. What evidence belongs to one residue in a helix?

[Course index](README.md) · [Group API](../api.md#inspect-a-group-and-its-region) · [Source review](../../devguide/evidence/myoglobin_contrasts.md)

Does a residue with high reference frequency have an individual
folding observation? Use a loaded [1MBO structure](https://doi.org/10.2210/pdb1MBO/pdb),
a curated Pfam excerpt and the three apomyoglobin observations from
[lesson 15](15_myoglobin.md). Use the [molecular checkout](README.md#setup).

## Ask from the structure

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
apo = pmt.biophysics.assess_folding_evidence(
    system,
    APO_FORM,
    structure_form=OXY_FORM,
    family=myoglobin_profile(),
    family_start=FAMILY_START,
    protection=pulse_observations(),
    selection=[9, 64, 65, 66, 142],
)
left, center, right = [apo.inspect_group(i) for i in (64, 65, 66)]
for view in (left, center, right):
    print(
        view.site.group_id,
        view.position.conservation.reference_frequency,
        len(view.position.early_protection),
        view.region.coverage.individual_groups,
    )
    assert view.region.region.assignment == "H"
    assert view.region.coverage.selected_groups == (64, 65, 66)
    assert view.region.coverage.individual_groups == (65,)
```

The three groups share regional support. Only one has an individual
record in this excerpt. Read the original column and its denominator
before comparing frequencies.

```python
assert (center.site.group_id, center.site.group_index) == ("66", 65)
profile = center.position.conservation
assert (profile.column_index, profile.column.observed, profile.column.requested) == (
    276,
    124,
    125,
)
assert profile.reference_frequency == 22 / 124
assert left.site.reference_frequency == right.site.reference_frequency == 122 / 125
assert left.position.early_protection == right.position.early_protection == ()
(pulse,) = center.position.early_protection
assert (pulse.exchange.source_label, pulse.result) == ("V66", "W")
assert left.region.groups_for(pulse) == (65,)
assert center.exchange[0].status == "missing_atom"
assert center.position.native_protection == center.position.interval_protection == ()
assert center.position.measured_phi == center.position.measured_ddg == ()
assert center.position.structure_comparison.differences == ("chemical_state",)
```

The amide is assigned in the experiment. The structural file lacks the
named hydrogen. W is the authors' weak protection class. A group outside
the family excerpt can still have an individual pulse profile.

```python
outside = apo.inspect_group(9)
assert outside.position.conservation.issues == ("outside_family_interval",)
assert outside.position.early_protection[0].exchange.source_label == "V10"
```

## Keep a second experiment on its own form

Read the two thermal contrasts under the explicit construct assumption
from [lesson 23](23_myoglobin_contrasts.md). Without that assumption
the original table cannot establish the sample sequences. Retain the
complete family profile on the apo form, where it matches.

```python
from devguide.evidence.myoglobin_contrasts import thermal_records

assert all(row.form_value is None for row in thermal_records())
records = thermal_records(assume_construct=True)
thermal = pmt.biophysics.assess_folding_evidence(
    system,
    records[0].forms.reference,
    structure_form=OXY_FORM,
    folding_ddg=records,
    selection=[65, 121, 148],
)
other = thermal.inspect_group(65)
assert other.site.group_id == center.site.group_id
assert (center.position.reference_position, other.position.reference_position) == (
    65,
    66,
)
assert other.position.measured_ddg == (records[0],)
assert other.position.early_protection == ()
assert other.position.conservation is None
assert records[0].uncertainty is None
mismatch = thermal.inspect_group(121)
assert mismatch.site.status == "substitution"
assert mismatch.position is mismatch.exchange is None
```

Both reviews used the same loaded system. The experimental references
differ in numbering and chemical state. A shared group index across
unrelated systems would establish no such correspondence. Neither
reference frequency, early protection nor a thermal contrast alone
establishes that a residue is essential for folding.

For a separate kinetic question, use the synthetic [two-copy control](22_folding_context.md).
Compare `position.measured_phi` and `position.measured_ddg` on group 5
and check the two alternate identifiers before interpreting the pair.
