# 11. Which residues actually received a score?

[Course index](README.md) · [Biophysics API](../api.md#single-sequence-profiles)

A colleague sends a sequence of six residues and five entries from a
position profile. Two residues have the same letter. Which one received
a zero? Could a structure settle the question if the original position
map were lost?

Start with the [core installation](README.md#setup). All scores,
uncertainties and method names in this lesson are **illustrative**.
They exercise the interpretation of supplied dimensionless scores.
The lesson runs no predictor.

## Reconstruct the original axis

The saved input omits one of the two D residues. The method accepted
C but supplied no result for it. Its source positions are zero-based.
Predict both the fraction of positions submitted and the fraction
with scores.

```python
from dataclasses import replace

import proteinmt as pmt

sequence = "ACDDEF"
saved = pmt.biophysics.PositionProfile(
    method="exercise v1",
    endpoint="disorder",
    scale="dimensionless example score",
    effective_sequence="ACDEF",
    source_positions=(0, 1, 3, 4, 5),
    values=(0.2, None, 0.0, 0.5, 0.6),
    uncertainties=(None, None, 0.02, 0.0, None),
    uncertainty_definition="illustrative spread",
)
review = pmt.biophysics.review_position_profile(sequence, saved)
assert review.input_coverage == 5 / 6
assert review.coverage == 4 / 6
assert review.values == (0.2, None, None, 0.0, 0.5, 0.6)
assert review.scored_mask == (True, False, False, True, True, True)
```

`review.values` is ready to plot against the six original positions.
Read the rows to distinguish the two missing entries.

```python
for row in review.rows:
    print(row.position, row.symbol, row.effective_position, row.status, row.value)

assert review.for_position(1).status == "unscored"
assert review.for_position(2).status == "excluded"
zero = review.for_position(3)
assert (zero.effective_position, zero.value, zero.uncertainty) == (2, 0.0, 0.02)
```

| Original position | Letter | Effective position | Status | Value |
| ---: | --- | ---: | --- | ---: |
| 0 | A | 0 | scored | 0.2 |
| 1 | C | 1 | unscored | |
| 2 | D | | excluded | |
| 3 | D | 2 | scored | 0.0 |
| 4 | E | 3 | scored | 0.5 |
| 5 | F | 4 | scored | 0.6 |

The same effective letters could result from dropping the other D.
Only the supplied map distinguishes the two occurrences. A structure
cannot recover which one the method saw.

## Check the effective input before using the values

Change a display label. Then change one letter in the method input,
at a position for which it supplied no result.

```python
renamed = pmt.biophysics.review_position_profile(sequence, replace(saved, label="copy"))
assert renamed.rows == review.rows
altered = replace(saved, effective_sequence="AWDEF")
check = pmt.biophysics.review_position_profile(sequence, altered)
assert check.mismatch_positions == (1,)
assert check.coverage is check.values is None
assert check.for_position(3).status == "incompatible"
assert check.profile.values[2] == 0.0
```

A contextual method may use every input letter when computing a score.
ProteinMT withholds the entire series on a mismatch. The original
record remains available for inspection. A compatible profile with
all entries unscored would instead have coverage zero.

## Add a structure later

For this extension, use the [molecular setup](README.md#setup) and the
[5IP4 inputs from lesson 9](09_doublecortin.md). Prepare a second
illustrative profile on the 91-residue sequence from the local
[UniProt excerpt](../../devguide/evidence/dcx_domains.md#inputs-and-reuse).
Only seven positions were submitted. Position 82 was omitted.

```python
from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4

full, _, _ = dcx_intervals()
letters = full.sequence[169:260]
example = pmt.biophysics.PositionProfile(
    method="exercise v1",
    endpoint="disorder",
    scale="illustrative index",
    effective_sequence="IAGPEKF",
    source_positions=(80, 81, 83, 84, 85, 86, 87),
    values=(0.1, None, 0.0, 0.4, 0.5, 0.6, 0.7),
)
result = pmt.biophysics.review_position_profile(letters, example)
assert result.input_coverage == 7 / 91
assert result.coverage == 6 / 91
assert result.for_position(84).value == 0.4
```

Load the structure. Verify the declared sequence and ask MolSysMT
for correspondence through the existing projection. The original group
indices below refer only to this local system.

```python
system, construct, _ = load_5ip4()
assert construct.sequence == result.sequence
projection = pmt.family.project_family_environment(
    system,
    None,
    reference_sequence=result.sequence,
    selection=[296, 297, 298, 378, 379],
)
assert result.for_group(projection, 296).status == "unscored"
assert result.for_group(projection, 297).status == "excluded"
zero_d = result.for_group(projection, 298)
assert zero_d is result.for_group(projection, 378) is result.for_position(83)
assert zero_d.value == 0.0

d, e = result.placements_for_position(projection, 84)
assert (d.status, d.group_index) == ("gap", None)
assert (e.status, e.group_index) == ("identical", 379)
assert result.for_group(projection, 379).value == 0.4
assert result.coverage == 6 / 91
```

At position 84, chain D has a gap and chain E has a represented
group. At position 83, both copies refer to one score. Neither result
changes the original count of six values. A missing group supplies no
evidence of disorder.

**Exercise.** Inspect `result.placements_for_position(projection, 80)`.
The two groups are outside the selection. Expect group indices 295 and
375 with status `identical`, and `site=None` on both. Compare this
with the gap on D at position 84.
