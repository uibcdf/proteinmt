# 19. Where did the difference occur?

[Course index](README.md) · [Variant API](../api.md#compare-two-proteoforms) · [Form records](04_forms.md)

The two artificial forms in [the reading study](../../devguide/evidence/form_review.md)
have different lengths. Which position in the shorter form corresponds
to position 2 in the longer one? Run these cells in the [molecular
checkout](README.md#setup). Use the complete declared sequences for
both forms. Missing coordinates alone cannot establish a deletion.

## Follow a position in both directions

```python
from dataclasses import replace

import proteinmt as pmt
from devguide.evidence.form_example import ALTERNATE, REFERENCE

pair = pmt.variant.compare_proteoforms(REFERENCE, ALTERNATE)
assert (REFERENCE.sequence, ALTERNATE.sequence) == ("ACDG", "ADG")
assert pair.forms.differences == ("sequence",)
assert pair.issues == ()
assert pair.reference_to_alternate.reference_indices == (0, None, 1, 2)
assert pair.alternate_to_reference.reference_indices == (0, 2, 3)
assert pair.reference_to_alternate.pair_status[1] == "gap"
```

Indices start at zero. D moves from 2 to 1. The absent C occupies
`[1, 2)` on the reference and an empty interval at 1 on the alternate.
Reversing the comparison exchanges the axes and the name of the change.

```python
(change,) = pair.changes
assert (change.kind, change.reference_letters) == ("deletion", "C")
assert (change.reference_span, change.alternate_span) == ((1, 2), (1, 1))

reverse = pmt.variant.compare_proteoforms(ALTERNATE, REFERENCE)
(insertion,) = reverse.changes
assert insertion.kind == "insertion"
assert insertion.alternate_span == change.reference_span
assert reverse.reference_to_alternate == pair.alternate_to_reference
```

## Decide what a repeat lets you say

Two adjacent copies of C leave the location of one gap undecided.
Can you still locate the difference at the other end?

```python
left = replace(REFERENCE, form_id="repeat.1", sequence="ACCDE")
right = replace(ALTERNATE, form_id="repeat.2", sequence="ACDF")
partial = pmt.variant.compare_proteoforms(left, right)
assert partial.issues == ("ambiguous_correspondence",)
assert partial.reference_to_alternate.pair_status[1:3] == ("ambiguous",) * 2
(known,) = partial.changes
assert (known.reference_letters, known.alternate_letters) == ("E", "F")
assert (known.reference_span, known.alternate_span) == ((4, 5), (3, 4))
```

## Interpret an empty list of changes

The next two reports both have empty `changes`. Check the sequence
comparison and the declared chemical state separately.

```python
limited = pmt.variant.compare_proteoforms(REFERENCE, ALTERNATE, max_alignment_cells=19)
other = replace(REFERENCE, form_id="state.2", chemical_state="state-2")
same_letters = pmt.variant.compare_proteoforms(REFERENCE, other)
assert limited.changes == same_letters.changes == ()
assert limited.issues == ("alignment_cell_budget",)
assert limited.reference_to_alternate.status == "unevaluated"
assert same_letters.issues == ()
assert same_letters.forms.differences == ("chemical_state",)
```

The first comparison would need 20 cells under this MolSysMT policy.
The second confirms matching letters. Its chemical declaration gives
no site for the difference.

## Revisit the two WW studies

The forms in [lesson 16](16_pin_ww.md) have the same letters. The forms
in [lesson 17](17_ww_substitution.md) differ at study label 16. The
constructs start at label 6. Which position is that on each input?

```python
from devguide.evidence import pin_ww, ww_substitution

chemical = pmt.variant.compare_proteoforms(pin_ww.REFERENCE, pin_ww.ALTERNATE)
letters = pmt.variant.compare_proteoforms(
    ww_substitution.REFERENCE, ww_substitution.ALTERNATE
)
assert chemical.issues == letters.issues == ()
assert chemical.forms.differences == ("chemical_state",)
assert chemical.changes == ()
(site,) = letters.changes
assert site.kind == "substitution"
assert site.reference_span == site.alternate_span == (10, 11)
```

The study label and the two position indices refer to the same site.
The maps alone give no change in folding energy. In
[lesson 20](20_design_review.md) a requirement depends on knowing
where a difference lies.
