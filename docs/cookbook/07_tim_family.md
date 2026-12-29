# 7. Trace a family column through two copies of 1TCD

[Course index](README.md) · [Family API](../api.md#family)

**Question.** Two residues share a deposited label and differ in solvent
exposure. How many observations of the family do we have? Can we trust
a column with perfect agreement?

Use the [molecular setup](README.md#setup) from the repository root.
The checkout supplies eight rows of the [Pfam TIM alignment](../../devguide/evidence/tim_family.md#source-and-scope)
and MolSysMT supplies [1TCD](https://www.rcsb.org/structure/1TCD).
All steps run offline. Start with the [review questions](../../devguide/evidence/tim_family.md#before-reading-the-results)
if you want to work out the correspondence yourself.

## Start from the loaded protein

Ask MolSysMT for the deposited labels. Here a group is a residue.
The indices belong to this particular system.

```python
import molsysmt as msm
import proteinmt as pmt
from devguide.evidence.region_example import load_1tcd

system, copies = load_1tcd()
assert tuple(map(len, copies)) == (248, 249)
chains, labels = msm.get(
    system, element="group", selection=[5, 254, 248], chain_id=True, group_id=True
)
assert list(zip(chains, labels)) == [("A", "9"), ("B", "9"), ("B", "3")]
```

## Count the supplied rows

The [fixture reader](../../devguide/evidence/tim_family.py) checks the
file and uses Biopython to read Stockholm. Each row carries a distinct
versioned accession. The reference spans **7–250** on P52270. Alignment
columns and ungapped positions in ProteinMT both start at zero.

```python
from devguide.evidence.tim_family import REFERENCE, panel_rows

rows = panel_rows()
profile = pmt.family.get_conservation_profile(
    rows, reference=REFERENCE, count_by="sample"
)
assert not profile.issues
assert (len(profile.columns), len(profile.reference_sequence)) == (1423, 244)
assert profile.columns[85].observed == 7
assert profile.columns[85].reference_position is None
assert profile.reference_columns[:3] == (86, 87, 88)
print([(row.sample_id, row.aligned[88]) for row in rows])
```

Column 85 has observations and a gap in the reference. Column 86 has
the first reference letter and seven gaps. Keeping both columns lets
another reader recover the exact contributors from the original rows.

## Follow one column to two environments

Predict which group lies outside the supplied interval. Ask for group 5
twice and keep the original selection order.

```python
result = pmt.family.project_family_environment(
    system, profile, selection=[254, 5, 252, 3, 248, 5]
)
b, a, start_b, start_a, outside, again = result.for_structure(0)
assert again is a
assert a.column is b.column is profile.columns[88]
assert a.reference_position == b.reference_position == 2
assert start_a.column is start_b.column is profile.columns[86]
assert outside.status == "unpaired_group" and outside.column is None
frame = result.series.for_structure(0)
for site in (a, b, outside):
    residue = frame.for_group(site.group_index)
    print(site.group_index, site.column_index, residue.region.groups, residue.sasa)
```

| Deposited label | Group indices | Column | Observed | Reference share | Largest share |
| --- | --- | --- | --- | --- | --- |
| A7 and B7 | 3 and 252 | 86 | 1/8 | 1/1 | 1/1 |
| A9 and B9 | 5 and 254 | 88 | 8/8 | 1/8 | 7/8 |
| B3 | 248 | Outside the interval | — | — | — |

In this frame the accessible surface areas at A9 and B9 are about
0.005 and 0 nm². Their common denominator stays at eight. B3 still
has a structural environment. Its absence from the Pfam interval and
the missing coordinates for A3 are separate facts.

## Change the weights once

Give the human and mouse samples half a vote each. Leave the other
six at one vote each. This teaching choice tests sensitivity to
sampling. It supplies no estimate of ancestry.

```python
from fractions import Fraction
from devguide.evidence.tim_family import example_strata

review = pmt.family.review_family_sampling(
    profile, strata=example_strata(rows), min_observed=2, min_coverage=0.75
)
pair = review.for_group(result, 5)
assert pair is review.for_group(result, 254)
assert pair.before.reference_frequency == Fraction(1, 8)
assert pair.after.reference_frequency == Fraction(1, 7)
assert review.changed_occurrences(2) == ()
assert review.for_group(result, 3).status == "incomparable"
assert review.for_group(result, 248) is None
```

At column 88 the total weight falls from eight to seven while the
reference retains one vote. At column 86 a single observation falls
short of both requirements. Group 248 has no comparison at all.
These conclusions describe the chosen eight samples. They cannot
establish a folding role or predict the effect of a substitution.

## Reproduce the study

```bash
python -m devguide.evidence.tim_family
```

For an optional visual check, [inspect the gap fraction in MolSysViewer](../../devguide/evidence/tim_family.md#optional-viewer-check).
Predict which groups take the zero color and which remain outside the layer.

Next, [keep all eight samples and change the alignment](08_domains.md).
