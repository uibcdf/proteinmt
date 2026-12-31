# 47. How many distinct positions do two copies cover?

[Course index](README.md) · [Molecular profiles](../api.md#put-profiles-on-a-loaded-protein) · [5IP4 sources](../../devguide/evidence/dcx_domains.md)

Use the two copies of the doublecortin construct. Start with the saved
teaching profile from [lesson 11](11_position_profile.md). One score is
zero, one input was unscored and one position was omitted altogether.
The 5IP4 coordinates are real. The scores are illustrative.

```python
import proteinmt as pmt
from devguide.evidence.dcx_domains import load_5ip4

system, construct, _ = load_5ip4()
saved = pmt.biophysics.PositionProfile(
    method="exercise v1",
    endpoint="disorder",
    scale="illustrative index",
    effective_sequence="IAGPEKF",
    source_positions=(80, 81, 83, 84, 85, 86, 87),
    values=(0.1, None, 0.0, 0.4, 0.5, 0.6, 0.7),
)
review = pmt.biophysics.review_position_profile(construct.sequence, saved)
env = pmt.family.project_family_environment(
    system,
    None,
    reference_sequence=construct.sequence,
    selection=[379, 296, 297, 298, 378, 379],
)
view = pmt.biophysics.project_position_profiles(env, review)
assert len(view.for_structure(0)) == 6
assert len(view.rows) == 5
assert view.selected_coverage.positions == (84, 81, 82, 83)
assert view.selected_coverage.scored == (2,)
```

The original request had six entries. Group 379 appeared twice.
Groups 298 and 378 refer to the same source position. Count that score
once, regardless of how many molecular copies show it.

```python
zero = view.for_group(298).support
assert zero is view.for_group(378).support is view.for_position(83)
assert zero.scores[0].value == 0 and zero.shared is None
assert view.for_group(296).support.scores[0].status == "unscored"
assert view.for_group(297).support.scores[0].status == "excluded"
left, right = view.copies
assert [len(c.coverage.positions) for c in view.copies] == [80, 84]
assert left.for_position(84).status == "gap"
assert right.for_position(84).group_index == 379
assert left.for_position(80).group_index == 295
assert left.for_position(80).site is None
```

A gap differs from a match outside the display. Inspect the complete
region containing group 296. The mapped score at position 80 belongs
to that region even though its group was outside the selection.

```python
region = view.region_for_group(296)
assert region.coverage.positions == (78, 79, 80, 81, 82)
assert region.selected_coverage.positions == (81, 82)
assert region.coverage.scored == (1,) and region.selected_coverage.scored == (0,)
assert region.support[2].scores[0] is review.for_position(80)
```

The score assigned to a sequence does not measure structural disorder
in either copy. To assess which domain definition covers these sites,
return to [lesson 9](09_doublecortin.md).
