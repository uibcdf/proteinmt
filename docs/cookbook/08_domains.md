# 8. Place a domain interval and change the alignment

[Course index](README.md) · [Family API](../api.md#supplied-domain-intervals)

**Question.** Does a reported match cover the whole protein? How much
of the result depends on where an alignment placed the gaps?

Use the [molecular setup](README.md#setup) in a fresh notebook at the
repository root. Both multiple alignments are available locally. You
can run the lesson without FAMSA.

## One observation with two possible locations

Start with a four-letter counting control. The string occurs twice.
Predict the result of inspecting just one optimal alignment.

```python
import proteinmt as pmt

form = pmt.variant.ProteinForm
fragment = form("short", "ACDE", None, None, None)
subject = form("tandem", "ACDEGGACDE", None, None, None)
hit = pmt.family.DomainMatch("observation", "toy.1", fragment, 0, 4)
review = pmt.family.assess_domain_architecture(subject, [hit])
(assessment,) = review.assessments
assert assessment.status == "conflicting" and review.coverage is None
assert {w.subject_positions for w in assessment.witnesses} == {
    (0, 1, 2, 3),
    (6, 7, 8, 9),
}
limited = pmt.family.assess_domain_architecture(subject, [hit], max_alignments=1)
assert limited.assessments[0].status == "unevaluated"
assert limited.coverage is None
```

One match has two possible placements. Neither search establishes a
unique location. MolSysMT can show a witness even when the search stops
early. Check the status before interpreting it.

Now suppose the source explicitly reports two intervals on the complete
form. Give the right-hand one first. Intervals exclude their upper bound.

```python
match = pmt.family.DomainMatch
right = match("right", "toy.1", subject, 6, 10, complete=True)
left = match("left", "toy.1", subject, 0, 4, complete=True)
overlap = match("overlap", "other.1", subject, 2, 8)
domains = pmt.family.assess_domain_architecture(subject, [right, overlap, left])
assert [a.match.match_id for a in domains.ordered] == ["left", "overlap", "right"]
assert [a.match.match_id for a in domains.for_position(6)] == ["overlap", "right"]
assert domains.for_family("toy.1").coverage == 8 / 10
assert domains.coverage == 1
assert all(a.scope == "regional" for a in domains.ordered)
```

The three intervals cover all ten positions. Overlap adds no extra
positions. No individual match spans the form.

## Locate the Pfam interval on 1TCD

The [study inputs](../../devguide/evidence/tim_alignments.py) supply
the represented sequence of copy B and the interval from [lesson 7](07_tim_family.md).
Here the subject starts at deposited label 3. The Pfam row starts at
label 7. Predict the position of label 9 on each axis.

```python
from devguide.evidence.tim_alignments import tim_inputs

system, copy_b, interval = tim_inputs()
architecture = pmt.family.assess_domain_architecture(copy_b, [interval])
(placed,) = architecture.assessments
assert placed.interval_coverage == 1 and placed.scope == "regional"
assert architecture.coverage == 244 / 249
projection = pmt.family.project_family_environment(
    system, None, reference_sequence=copy_b.sequence, selection=[5, 254, 248]
)
for group in (5, 254):
    assert projection.for_group(group).reference_position == 6
    assert architecture.for_group(projection, group) == (placed,)
assert architecture.for_group(projection, 248) == ()
```

Label 9 is at position 6 on copy B and position 2 in the Pfam row.
Group 248 maps to the subject, outside the interval. Both copies refer
to a single reported match. The source leaves domain completeness open.

## Hold the eight samples fixed

Compare the [two archived alignments](../../devguide/evidence/tim_alignments.md#two-multiple-alignments).
Use the same reference, counting rule and support limits on each side.

```python
from collections import Counter
from devguide.evidence.tim_family import REFERENCE, panel_rows
from devguide.evidence.tim_alignments import revised_rows

before, after = (
    pmt.family.get_conservation_profile(rows, reference=REFERENCE, count_by="sample")
    for rows in (panel_rows(), revised_rows())
)
comparison = pmt.family.compare_conservation_profiles(
    before, after, min_observed=2, min_coverage=0.75
)
assert Counter(p.status for p in comparison.positions) == {
    "unchanged": 233,
    "changed": 4,
    "incomparable": 7,
}
same = comparison.for_position(2)
assert (same.before.column_index, same.after.column_index) == (88, 2)
assert comparison.changed_occurrences(2) == ()
assert comparison.for_position(30).status == "changed"
print(comparison.changed_occurrences(30))
```

Moving from column 88 to column 2 preserved the contributors. At
reference position 30 coverage changed from 7/8 to 8/8. Repeat with
`min_observed=8` and `min_coverage=1`. All four changed positions now
lack support for comparison. Can that justify calling them unchanged?

## Trace a repeated letter

For a separate control, restrict **both** sides to the reference and
one companion. Compare their Pfam columns with each optimal MolSysMT
pairwise alignment under BLOSUM62. Look up the source position within
the ungapped companion row.

```python
from devguide.evidence.tim_alignments import pair_reviews

companion = "TPIS_DROME/5-246"
examples = [r for name, index, r in pair_reviews() if name == companion]
assert len(examples) == 2
for example in examples:
    pair = example.for_position(49)
    assert pair.status == "unchanged"
    assert example.changed_occurrences(49) == (companion,)
    assert example.before.source_positions(pair.before.column_index)[companion] == 49
    assert example.after.source_positions(pair.after.column_index)[companion] == 48
```

The counts agree in both comparisons. The companion contributes the same
letter from a different source position. Equal frequencies alone cannot
establish correspondence. These checks describe the supplied records
and leave the choice of a biologically preferred alignment open.

```bash
python -m devguide.evidence.tim_alignments
```

Next, [inspect a partial construct of a protein with two real repeats](09_doublecortin.md).
