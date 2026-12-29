# 3. Ask how much a family supports your reference

[Course index](README.md) · [Next lesson](04_forms.md)

**Question.** Is the most common residue also the one in my protein?
Could repeated sampling change that answer? The following short
alignment is synthetic. Each row has its own occurrence ID. Two rows
refer to the same sample, `s0`.

## Choose the denominator

```python
from fractions import Fraction

import proteinmt as pmt

row = pmt.family.AlignedRow
rows = [
    row("ref", "AC-GT", "s0"),
    row("b", "AC-GA", "s1"),
    row("c", "AC-GS", "s2"),
    row("d", "ASDGT", "s3"),
    row("e", "AS-G-", "s4"),
    row("copy", "AC-GT", "s0"),
]
occurrences = pmt.family.get_conservation_profile(rows, reference="ref")
samples = pmt.family.get_conservation_profile(rows, reference="ref", count_by="sample")
assert occurrences.columns[1].counts == {"C": 4, "S": 2}
assert samples.columns[1].counts == {"C": 3, "S": 2}
assert samples.reference_columns == (0, 1, 3, 4)
assert samples.columns[2].reference_position is None

counting = pmt.family.compare_conservation_profiles(
    occurrences, samples, min_observed=3, min_coverage=0.75
)
assert counting.for_position(1).delta_reference_frequency == Fraction(-1, 15)
assert counting.changed_occurrences(1) == ()
```

At position 1, counting each sample once changes the reference
frequency from 4/6 to 3/5. The aligned rows are identical.
The inserted D occupies column 2. The reference has a gap there.
Keep that column when comparing alignments. Use `reference_columns`
to find the column for a position in the ungapped reference.

## Change the sampling rule

```python
strata = {"s0": "A", "s1": "A", "s2": "A", "s3": "B", "s4": "C"}
review = pmt.family.review_family_sampling(
    samples, strata=strata, min_observed=3, min_coverage=0.75
)
site = review.for_position(1)
assert site.before.reference_frequency == Fraction(3, 5)
assert site.after.reference_frequency == Fraction(1, 3)
assert site.after.most_frequent == ("S",)
assert review.for_position(3).after.issues == ("insufficient_coverage",)
print(site.before.most_frequent, site.after.most_frequent)
```

All samples with C come from one stratum. Giving each stratum equal
total weight changes the majority to S. At the last position, the gap
in `s4` leaves only two of the three strata represented. The weighted
coverage now falls below the required 75%.

**Try it.** Repeat the profile with `reference="d"`. The counts stay
fixed and the reference letter in column 1 changes. Check the
[alignment comparison](../../devguide/protein_families_and_evolution.md#compare-panels-or-alignment-revisions)
before drawing conclusions across panels. This exercise measures
sampling sensitivity. It cannot establish evolutionary independence.

```bash
python -m devguide.evidence.family_example
python -m devguide.evidence.family_sampling_example
```

## Place a column on a loaded protein

For this extension use a second, synthetic alignment with Trp-Cage as
its reference. The [molecular example](../../devguide/protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein)
shows how to call `pmt.family.project_family_environment` on a loaded
system and a completed profile. Predict which group survives a coverage
threshold of 100% with at least three observations.

```bash
python -m devguide.evidence.family_environment_example
```

Group 15 has agreement in 2/2 observations and fails the minimum count.
Groups 1 and 4 have three observations each. At group 4 the reference
frequency is 1/3 and the most frequent symbol occurs in 2/3. An added
structure changes the placement evidence while leaving these counts
intact. The supplied folded fractions are illustrative.

Try the same reasoning with [eight Pfam rows and two copies of 1TCD](07_tim_family.md).
