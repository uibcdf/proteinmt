# 66. How much of the claim has a saved score?

[Course index](README.md) · [Next lesson](67_claim_frames.md)

Reuse the illustrative profile from [lesson 47](47_profile_copies.md).
Ask about positions 81–90 on the construct itself. This exercise uses
a hypothetical question with no functional observations.

```python
import proteinmt as pmt
from devguide.evidence.dcx_domains import load_5ip4

system, form, _ = load_5ip4()
env = pmt.family.project_family_environment(
    system,
    None,
    reference_sequence=form.sequence,
    selection=[379, 296, 297, 298, 378, 379],
)
protein = pmt.biophysics.characterize_protein(env, form=form)
claim = pmt.function.FunctionalHypothesis(
    form, "example:role", "exercise.1", "A", (81, 91)
)
assessment = pmt.function.assess_functional_annotation(form, claim)
score = pmt.biophysics.PositionProfile(
    method="exercise v1",
    endpoint="disorder",
    scale="illustrative index",
    effective_sequence="IAGPEKF",
    source_positions=(80, 81, 83, 84, 85, 86, 87),
    values=(0.1, None, 0.0, 0.4, 0.5, 0.6, 0.7),
)
review = pmt.biophysics.review_position_profile(form.sequence, score)
projection = pmt.biophysics.project_position_profiles(env, review)
context = pmt.function.review_functional_context(
    protein, [assessment], profiles={"saved": projection}
)
assert context.for_claim(claim).profile_coverage("saved").scored == (5,)
assert context.for_claim(claim).profile_coverage("saved", chain_index=2).scored == (1,)
assert context.for_claim(claim).profile_coverage("saved", chain_index=3).scored == (5,)
assert context.for_structure(0).profile_coverage("saved").scored == (2,)
assert context.for_position(83).profiles["saved"].scores[0].value == 0
assert context.for_position(81).profiles["saved"].scores[0].status == "unscored"
assert context.for_position(82).profiles["saved"].scores[0].status == "excluded"
assert assessment.subject_status == "untested"
```

The full claim has five saved scores. D represents one of those
positions and E represents all five. Two distinct scored positions
are visible in the selection. Inspect the structural run containing
group 296 and compare its entire extent with its selected overlap.

```python
region = context.region_for_group(296)
assert region.claim_positions[claim] == (81, 82)
assert region.profile_coverage("saved").scored == (1,)
assert region.profile_coverage("saved", selected_only=True).scored == (0,)
assert region.for_group(295).position.protein.index == 80
assert region.for_group(295).position.claims == ()
```

The score at position 80 belongs to the run and lies outside the
claim. Both covered positions in this run lack scores. The original
question remains untested.
