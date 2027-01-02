# 61. Which observations belong to the same position?

[Course index](README.md) · [Next lesson](62_domain_context.md)

Start from the two copies of 1TCD in [lesson 53](53_deposit_numbers.md).
The reference is the 249-residue construct. The family panel begins
four positions into it. Use the same projection for the numbering,
coordinate review and exposure.

```python
from fractions import Fraction

import proteinmt as pmt
from devguide.evidence import coordinate_history as study
from devguide.evidence.tim_family import example_strata

system, sequence, family, declaration = study.original()
form = pmt.variant.ProteinForm("1TCD SEQRES", sequence, None, None, None)
env = study.project(system, sequence, family, [254, 5, 248, 0, 249, 5])
deposit = pmt.family.review_deposited_sequence(
    env, declaration, source="1TCD BinaryCIF"
)
history = pmt.family.review_coordinate_evidence(
    env, system_id=study.SYSTEM_ID, records=study.witnesses()
)
exposure = pmt.biophysics.review_exposure(history, observed_only=True)
sampling = pmt.family.review_family_sampling(
    family, strata=example_strata(family.rows), min_observed=2, min_coverage=0.75
)
report = pmt.biophysics.characterize_protein(
    env, form=form, comparison=sampling, deposit=deposit, exposure=exposure
)
a = report.for_group(5)
b = report.for_group(254)
point = report.for_position(6)
assert a.position is b.position is point
assert report.residues_for_position(6, structure_index=0) == (b, a)
assert report.residues_for_position(7, structure_index=0) == ()
assert [r.author_sequence_id for r in point.deposits] == ["9", "9"]
assert point.conservation.column_index == 88
assert point.comparison is sampling.for_position(2)
assert point.comparison.before.reference_frequency == Fraction(1, 8)
assert point.comparison.after.reference_frequency == Fraction(1, 7)
assert a.exposure.area is not None and b.exposure.relative is None
assert report.for_group(249).exposure.area_issue == "unknown_coordinates"
```

The two copies share a single reference position. Their exposure
readings retain separate coordinate records. The sensitivity exercise
groups two samples into one stratum, changing the frequency denominator.

```python
frame = report.for_structure(0)
assert len(frame.rows) == 5 and len(frame.positions) == 3
assert frame.family_positions == (6,)
assert frame.for_chain(0).family_positions == frame.for_chain(1).family_positions
start = report.interval(0, 7)
assert start[0].placements[0].status == "gap"
assert start[0].placements[1].group_index == 248
assert start[0].conservation.issues == ("outside_family_interval",)
assert start[-1] is point
```

The interval includes positions outside the selection. The first
position has a gap in A and an identical group in B. Both copies
share the same limit of the family fragment.
