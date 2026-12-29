# 10. Does this claim describe the fragment in my structure?

[Course index](README.md) · [Function API](../api.md#function)

You receive a report on a full protein and a structure of a shorter
construct. A colleague has marked the report as contradicted because
one copy lacks part of the region. What would count as a contradiction?

Use the [molecular setup](README.md#setup). The [5IP4 inputs](../../devguide/evidence/dcx_domains.md#inputs-and-reuse)
and the protein sequences are real. The term, context, intervals and
observations below are **invented for this exercise**. They make no
functional assertion about doublecortin. The exercise runs offline.

## Read the source before looking at the structure

Our colleague specified positions 251–262 on the full sequence, counted
from one. Convert them to a zero-based interval with an excluded stop.
The PDB residue labels refer to a different axis.

```python
from dataclasses import replace

import proteinmt as pmt
from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4

full, _, _ = dcx_intervals()
claim = pmt.function.FunctionalHypothesis(
    full, "exercise:role", "lesson-v1", "context-A", interval=(250, 262)
)
positive = pmt.function.FunctionalEvidence(
    "example-1", claim, "illustrative report", "input-1", "supports"
)
negative = pmt.function.FunctionalEvidence(
    "example-2", claim, "illustrative report", "input-2", "contradicts"
)
review = pmt.function.assess_functional_annotation
assert review(full, claim).source_status == "untested"
assert review(full, claim, [positive]).source_status == "supported"
assert review(full, claim, [negative]).source_status == "contradicted"
both = pmt.function.assess_functional_annotation(full, claim, [positive, negative])
assert both.source_status == both.subject_status == "conflicting"
```

Change only the context of the negative record. An explicit negative
about context B can coexist with a positive about context A. An omitted
score below a cutoff cannot establish a negative in either context.

```python
other_context = replace(negative, hypothesis=replace(claim, context="context-B"))
limited = pmt.function.FunctionalEvidence(
    "example-3", claim, "illustrative model", "input-3", "below_cutoff", threshold="0.5"
)
records = (positive, other_context, limited)
original = review(full, claim, records)
assert original.rows[1].issues == ("different_context",)
assert original.source_status == "supported"
assert review(full, claim, [limited]).source_status == "unresolved"
assert original.rows[2].evidence.threshold == "0.5"
```

## Locate the evidence on the deposited construct

[Lesson 9](09_doublecortin.md) established that the deposited sequence
equals `full.sequence[169:260]`. Before running the cell, count how
many of the 12 source positions can be present.

```python
system, construct, (d, e) = load_5ip4()
report = review(construct, claim, records)
assert report.source_status == "supported"
assert report.subject_status is None
assert report.form_comparison.differences == ("sequence",)
assert report.mapping.status == "agreed"
assert report.interval_coverage == 10 / 12
assert report.covered_positions == tuple(range(81, 91))
```

The ten positions describe sequence correspondence. The three original
records still address the full protein. Asking about the fragment as
the original experimental subject would require evidence for that form.

## Check both copies without counting the observations twice

Select a single group from each chain. Each selected residue precedes
the interval. The complete chain maps remain available.

```python
projection = pmt.family.project_family_environment(
    system, None, reference_sequence=construct.sequence, selection=[d[0], e[0]]
)
left = report.for_chain(projection, projection.for_group(d[0]).chain_index)
right = report.for_chain(projection, projection.for_group(e[0]).chain_index)
assert left.assessment is right.assessment is report
assert (left.interval_length, left.subject_count) == (12, 10)
assert left.represented_groups == (296, 297, 298)
assert right.represented_count == 7
assert left.gap_positions == tuple(range(84, 91))
assert right.gap_positions == (88, 89, 90)
```

| Scope | Positions accounted for | Reason for the difference |
| --- | ---: | --- |
| Original claim | 12 | Chosen source interval |
| Deposited construct | 10 | Two positions extend beyond its end |
| Chain D | 3 | Seven additional positions lack groups |
| Chain E | 7 | Three additional positions lack groups |

The [deposited missing-residue record](../../devguide/evidence/dcx_domains.md)
explains these particular chain gaps. A gap alone cannot establish the
cause. The disagreement between chains concerns representation.

## Try to disprove the interpretation

Shorten the interval so that chain E represents every position. Does
that make the original positive record directly applicable?

```python
shorter = replace(claim, interval=(250, 257))
control = review(construct, shorter, [positive])
copy_e = control.for_chain(projection, projection.for_group(e[0]).chain_index)
assert copy_e.represented_count == copy_e.interval_length == 7
assert control.rows[0].issues == ("different_interval",)
assert control.source_status == "untested" and control.subject_status is None

unfinished = review(construct, claim, records, max_alignment_cells=1)
assert unfinished.mapping.status == "unevaluated"
assert unfinished.interval_coverage is None
assert unfinished.source_status == "supported"
```

An explicit contradiction needs the same claim, form, scope, release
and context. The last comparison cannot establish coverage. Neither
case adds evidence against the original report. For conflicting maps
on a repeat, see the [molecular controls](../../devguide/evidence/test_functional_annotation.py).
