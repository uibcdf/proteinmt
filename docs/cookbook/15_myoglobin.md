# 15. Does the family alignment cover the measured residue?

[Course index](README.md) · [Family API](../api.md#an-aligned-fragment-on-a-complete-sequence) · [Sources and independent checks](../../devguide/evidence/myoglobin_family.md)

In [lesson 5](05_folding.md#separate-the-pulse-from-the-refolding-time)
you located three NMR observations on a structure. Now add a real family
alignment. How many of those three positions have a column?

Start in the checkout with the [molecular environment](README.md#setup).
The inputs are local. The three measurements concern **apomyoglobin**.
The [1MBO structure](https://www.rcsb.org/structure/1MBO) contains heme
and oxygen. It supplies a residue map and a structural context for
that preparation.

## Establish the interval before looking at the scores

The [UniProt P02185 record](https://rest.uniprot.org/uniprotkb/P02185.txt)
places chain A at residues 2–154. The Pfam reference covers residues
27–143 on the same UniProt sequence. Both ranges include their ends.
Where does Pfam begin on the zero-based 153-position chain?

```python
import proteinmt as pmt
from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)
from devguide.evidence.myoglobin_family import myoglobin_profile

system = load_1mbo()
profile = myoglobin_profile()
start = 27 - 2
stop = 143 - 2 + 1
assert (start, stop) == (25, 142)
assert profile.reference_sequence == APO_FORM.sequence[start:stop]
assert len(profile.rows) == 125
```

An alignment can contain insertions. The position within the ungapped
Pfam row and the original alignment column can differ. Supplying the
start explicitly also distinguishes repeated fragments.

## Read the experiment and the structure together

Supply the full reference and the original alignment. Keep all three
measured groups in the selection, including those outside the family
interval. The extra group 141 is a boundary control.

```python
review = pmt.biophysics.assess_folding_evidence(
    system,
    APO_FORM,
    structure_form=OXY_FORM,
    family=profile,
    family_start=start,
    protection=pulse_observations(),
    selection=[9, 65, 141, 142],
)
assert review.structure_comparison.differences == ("chemical_state",)
for group in (9, 65, 142):
    point = review.for_group(group)
    (probe,) = point.protection
    region = review.region_for_group(group)
    site = region.anchor_site
    print(
        probe.exchange.source_label,
        probe.result,
        region.region.assignment,
        site.reference_position,
        site.family_position,
        site.column_index,
    )
```

| Probe | Reported early protection | 1MBO assignment | Full position | Family position | Alignment column |
| --- | --- | --- | ---: | ---: | ---: |
| V10 | Strong | H | 9 | Outside | Outside |
| V66 | Weak | H | 65 | 40 | 276 |
| A143 | Moderate | H | 142 | Outside | Outside |

The three classes come from [Uzawa et al., Figure 1](https://pubmed.ncbi.nlm.nih.gov/18779573/#figures).
The H assignments describe the loaded crystal. The experiment measured
amide protection at two refolding delays. These observations do not
identify a folding nucleus.

## Audit one family count

```python
site = review.environment.for_group(65)
column = site.column
assert column is profile.columns[276]
assert column.reference_position == site.family_position == 40
assert (column.requested, column.observed) == (125, 124)
assert (column.unresolved_count, column.gap_count) == (1, 0)
assert column.counts["V"] == 22
assert site.reference_frequency == 22 / 124
print(column.counts, column.coverage)
```

One ambiguous letter occupies a position but contributes no resolved
vote. The ratio describes the supplied sample. The agreement of a
letter with a family panel cannot establish the cause of a protection
measurement.

## Change just the sampling rule

Some accessions have identical letters and gaps in the aligned
fragment. Give each distinct aligned string a total weight of one.
Keep the alignment, structural mapping and NMR records fixed.

```python
from fractions import Fraction

strata = {row.sample_id: row.aligned for row in profile.rows}
assert len(set(strata.values())) == 102
sampling = pmt.family.review_family_sampling(
    profile, strata=strata, min_observed=1, min_coverage=0
)
change = sampling.for_group(review.environment, 65)
assert change is sampling.for_position(40)
assert change.before.reference_frequency == Fraction(22, 124)
assert change.after.reference_frequency == Fraction(20, 101)
assert sampling.for_group(review.environment, 142) is None
```

This checks sensitivity to repeated aligned strings. It leaves
relatedness and the representativeness of the sample open.

## Inspect the last covered residue

```python
inside = review.environment.for_group(141)
outside = review.environment.for_group(142)
assert inside.family_position == 116 and inside.column_index == 642
assert inside.column.observed == 27
assert review.for_group(141).protection == ()
assert outside.status == "identical"
assert outside.column is outside.reference_frequency is None
assert review.for_group(142).protection[0].exchange.source_label == "A143"
```

The final Pfam position has only 27 resolved observations. The next
residue has no column at all. Both have coordinates. Pfam's label 143
and the experimental A143 differ by one residue on the common sequence.

If you only have the alignment and coordinates, use the same interval
with the public family operation. Compare the stored placements.

```python
mapped = pmt.family.project_family_environment(
    system,
    profile,
    reference_sequence=APO_FORM.sequence,
    family_start=start,
    selection=[142, 65],
)
assert mapped.placements == review.environment.placements
assert mapped.for_group(65).column is column
assert mapped.for_group(142).family_position is None
```

Run the complete example from the repository root.

```bash
python -m devguide.evidence.myoglobin_family
```
