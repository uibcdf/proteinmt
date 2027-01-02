# 62. How much of each domain is represented?

[Course index](README.md) · [Next lesson](63_moving_context.md)

Use the original inputs from [lesson 9](09_doublecortin.md). Select the
first represented position of the second Pfam interval in both 5IP4
copies. Include a position with a gap in D and a group in E.

```python
import proteinmt as pmt
from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4

_, uniprot, pfam = dcx_intervals()
system, form, _ = load_5ip4()
env = pmt.family.project_family_environment(
    system, None, reference_sequence=form.sequence, selection=[323, 243, 379, 243]
)
annotations = [
    pmt.family.assess_domain_architecture(form, matches) for matches in (uniprot, pfam)
]
report = pmt.biophysics.characterize_protein(env, form=form, domains=annotations)
left = report.for_domain(uniprot[1].match_id)
right = report.for_domain(pfam[1].match_id)
assert len(left.positions) == 81 and len(right.positions) == 60
assert [copy.represented_count for copy in left.copies] == [74, 78]
assert [copy.represented_count for copy in right.copies] == [56, 60]
assert report.for_group(243).position is report.for_group(323).position
assert report.for_group(243).position.domains == (left.assessment, right.assessment)
assert report.for_group(379).position.placements[0].status == "gap"
assert report.for_structure(0).domain_positions == {
    uniprot[1].match_id: (28, 84),
    pfam[1].match_id: (28, 84),
}
assert len(left.for_structure(0).rows) == 3
assert len(left.for_structure(0).positions) == 2
```

The two annotations overlap at both selected positions. They describe
different intervals. For either annotation, the selected groups are
a small subset of the represented residues.

```python
assert report.for_domain(uniprot[0].match_id).positions == ()
limited = pmt.family.assess_domain_architecture(form, uniprot, max_alignment_cells=1)
review = pmt.biophysics.characterize_protein(env, form=form, domains=[limited])
unresolved = review.for_domain(uniprot[1].match_id)
assert (
    unresolved.positions is None and unresolved.for_chain(2).represented_count is None
)
assert unresolved.assessment.status == "unevaluated"
```

The first domain has zero supported positions on the construct. With
a restricted alignment budget the second result is unknown. Inspect
the original assessment to recover the stopping reason.
