# 26. Do folding Φ measurements track family conservation?

[Course index](README.md) · [Study inputs and checks](../../devguide/evidence/ww_phi.md) · [Folding evidence](../api.md#find-the-observations-in-a-region)

Use the [molecular checkout](README.md#setup). First check what a
reported Φ supports on TC10b. Then examine whether positions with
larger reported Φ values in a different study tend to retain the
reference letter more often at comparable exposure.

## Interpret the two TC10b observations

[Culik et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3331591/)
report two single-site comparisons at 25 °C. Load two models of 2JOF
and repeat one index. Check the source values independently of their
eligibility for attribution to one substitution.

```python
import proteinmt as pmt
from devguide.evidence.tc10b_phi import (
    REFERENCE,
    STRUCTURE,
    load_2jof,
    tc10b_observations,
)

records = tc10b_observations()
review = pmt.biophysics.assess_folding_evidence(
    load_2jof(),
    REFERENCE,
    structure_form=STRUCTURE,
    molecule_type="peptide",
    selection=[15, 18, 19],
    structure_indices=[0, 1, 0],
    phi=records,
)
for group, row in zip((15, 18), records, strict=True):
    point = review.for_group(group)
    assert point.phi == (row,) and point.measured_phi == ()
    assert row.issues == ("unknown_processing", "unknown_chemical_state")
    print(row.alternate.form_id, row.value, row.uncertainty)
assert [(row.value, row.uncertainty) for row in records] == [
    (0.1, "±0.15"),
    (0.0, "±0.1"),
]
assert review.for_group(19).phi == ()
assert review.environment.family is None
```

The P19A report contains a numerical zero. Residue 20 has no report
in these inputs. The study also discusses isotope labeling. The
deposited sequence leaves the processing and chemical state of the
experimental pairs unresolved. The TC5b comparison concerns a
different sequence background with multiple differences.

```python
for index in (0, 1):
    (region,) = review.regions_for_structure(index)
    assert region.coverage.individual_groups == (15, 18)
    assert region.coverage.family_groups is None
    assert region.phi == records
    assert region.groups_for(records[1]) == (18,)
assert len(review.phi) == 2
```

The region contains two reported positions in both models. Inspect
`point.measured_phi` for the stricter interpretation and `point.phi`
for the original record.

## Establish the population of the WW study

Use the single-site section of [Dave et al., Table 1](https://doi.org/10.1016/j.jmb.2016.02.008)
at 55 °C. The [local summary](../../devguide/evidence/ww_phi_summary.tsv)
groups comparisons by original position. It keeps the number tested,
the number with a reported Φ and the number retained in the authors'
Table 2 for single-site side-chain comparisons. The span extends from
the smallest printed value minus its error to the largest value plus
its error at that site. Use it as a descriptive range.

```python
from devguide.evidence.ww_phi import site_summaries, ww_sampling

study = site_summaries()
assert len(study) == 32
assert sum(row.tested for row in study) == 62
assert sum(row.reported for row in study) == 44
assert sum(row.consensus for row in study) == 33
assert sum(row.reported > 0 for row in study) == 26
assert sum(row.consensus > 0 for row in study) == 21
assert {r.label for r in study if r.span is None} == {
    "K6",
    "P9",
    "R17",
    "S18",
    "R36",
    "S38",
}
```

The six positions without a value differ from positions outside the
single-site section. A second comparison at the same site contributes
to its span and leaves the number of positions unchanged.

## Join the study labels to 2KCF and a family panel

The [2KCF file](../../devguide/evidence/pin_ww.md#structural-correspondence)
has two tag residues. PDB labels 3–36 correspond to Pin1 positions
6–39. Use the full chain for the molecular map and the native segment
for the alignment. The supplied panel uses a local FAMSA alignment of
the Pfam WW seed plus the 2KCF reference segment.

```python
from devguide.evidence.pin_ww import load_2kcf, STRUCTURE

sampling = ww_sampling()
assert len(sampling.before.rows) == 405 and sampling.sampling.n_strata == 359
environment = pmt.family.project_family_environment(
    load_2kcf(),
    sampling.before,
    reference_sequence=STRUCTURE.sequence,
    family_start=2,
    molecule_type="peptide",
    structure_indices=tuple(range(20)),
    selection=list(range(2, 36)),
)
sites = {int(site.group_id) + 3: site for site in environment.rows}
assert set(sites) == set(range(6, 40))
assert set(sites) - {int(row.label[1:]) for row in study} == {37, 39}
assayed = {}
for row in study:
    number = int(row.label[1:])
    site = sites[number]
    assert site.reference_symbol == row.label[0] and site.status == "identical"
    estimate = sampling.for_group(environment, site.group_index)
    if row.span is not None and estimate.status != "incomparable":
        area = site.environment.sasa
        assert area.structure_indices == tuple(range(20))
        assayed[number] = (row, estimate, area)
assert len(assayed) == 25
assert sum(item[0].consensus > 0 for item in assayed.values()) == 20
assert sites[19].column.observed == 2
assert sampling.for_group(environment, sites[19].group_index).status == "incomparable"
```

The coverage rule requires at least 75% observed weight in both
readings. The first gives each domain one vote. The second divides
each protein's vote among its domains. Position 19 has a reported Φ
and only two resolved letters in the alignment. Its measurement stays
in the source summary.

## Compare positions with overlapping exposure

Use the minimum and maximum solvent-accessible surface area across
the 20 models. Keep pairs with overlapping ranges. A stricter check
requires each mean to lie inside the other range. Both rules use the
same structural ensemble. A pair with overlapping Φ spans has no
strict order in this exercise.

```python
from collections import Counter
from itertools import combinations


def compare(rows, *, require_means=False):
    counts = Counter()
    for (a, first, x), (b, second, y) in combinations(rows, 2):
        if x.maximum < y.minimum or y.maximum < x.minimum:
            continue
        if require_means and not (
            x.minimum <= y.mean <= x.maximum and y.minimum <= x.mean <= y.maximum
        ):
            continue
        counts["overlapping areas"] += 1
        if a.span[1] < b.span[0]:
            lower, higher = first, second
        elif b.span[1] < a.span[0]:
            lower, higher = second, first
        else:
            counts["overlapping Φ"] += 1
            continue
        for method in ("before", "after"):
            low = getattr(lower, method).reference_frequency
            high = getattr(higher, method).reference_frequency
            direction = "higher" if high > low else "lower" if high < low else "tie"
            counts[method, direction] += 1
    return counts
```

Check the two exposure rules on all eligible positions and on the
subset represented in Table 2. Keep the original Table 1 spans for
both comparisons. The output gives the frequency direction at the
position with the larger Φ span.

```python
selected = [item for item in assayed.values() if item[0].consensus]
for rows, tight, expected in (
    (assayed.values(), False, (148, 43, 45, 59, 1)),
    (selected, False, (92, 34, 30, 28, 0)),
    (assayed.values(), True, (53, 14, 16, 22, 1)),
    (selected, True, (31, 10, 11, 10, 0)),
):
    counts = compare(rows, require_means=tight)
    for method in ("before", "after"):
        observed = (
            counts["overlapping areas"],
            counts["overlapping Φ"],
            counts[method, "higher"],
            counts[method, "lower"],
            counts[method, "tie"],
        )
        assert observed == expected
    print(len(rows), tight, observed)
assert all(item[1].delta_reference_frequency != 0 for item in assayed.values())
```

Reweighting changes every eligible frequency and preserves the
direction counts. Restricting positions to those represented in the
authors' consensus changes the balance. The pairs share residues,
the structural ranges describe one ensemble and the panel spans
different WW proteins. These descriptive comparisons leave the
folding nucleus unresolved. See the [source discrepancies and limits](../../devguide/evidence/ww_phi.md).
