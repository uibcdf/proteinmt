# 65. Which claims reach the same position?

[Course index](README.md) · [Next lesson](66_claim_profiles.md)

Use the two copies of the doublecortin construct from [lesson 10](10_function.md).
The annotations and structure are from the checkout. The two functional
questions and the observation are illustrative.

```python
from dataclasses import replace

import proteinmt as pmt
from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4

source, uniprot, pfam = dcx_intervals()
system, construct, _ = load_5ip4()
env = pmt.family.project_family_environment(
    system, None, reference_sequence=construct.sequence, selection=[379, 296, 298, 378]
)
domains = [
    pmt.family.assess_domain_architecture(construct, rows) for rows in (uniprot, pfam)
]
protein = pmt.biophysics.characterize_protein(env, form=construct, domains=domains)
claim = pmt.function.FunctionalHypothesis(
    source, "example:role", "exercise.1", "context A", (250, 262)
)
observation = pmt.function.FunctionalEvidence(
    "row.1", claim, "example", "input.1", "supports"
)
first = pmt.function.assess_functional_annotation(construct, claim, [observation])
second = pmt.function.assess_functional_annotation(
    construct, replace(claim, context="context B"), [observation]
)
context = pmt.function.review_functional_context(protein, [first, second])
assert context.evidence_ids == ("row.1",)
assert context.for_evidence("row.1") == (first, second)
assert first.source_status == "supported" and second.source_status == "untested"
assert second.rows[0].issues == ("different_context",)
assert first.subject_status is second.subject_status is None
```

Both questions use the same source interval. Only the first matches
the observation. The subject is the shorter construct. The evidence
balance belongs to the source.

```python
view = context.for_claim(claim)
assert len(view.positions) == 10
assert [copy.represented_count for copy in view.copies] == [3, 7]
assert view.domain_overlap == {
    uniprot[1].match_id: tuple(range(81, 91)),
    pfam[1].match_id: tuple(range(81, 88)),
}
assert view.for_structure(0).claim_positions[claim] == (84, 81, 83)
point = context.for_group(298).position
assert point is context.for_group(378).position is context.for_position(83)
assert point.claims == (first, second)
assert context.for_position(84).protein.placements[0].status == "gap"
```

The selected groups include two copies of position 83. Inspect the
original assessment to distinguish a shared position from a shared
experimental conclusion.
