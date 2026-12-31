# 27. Does the exposure control change the comparison?

[Course index](README.md) · [Source review](../../devguide/evidence/phi_exposure.md)

The [WW comparison](26_phi_conservation.md) used absolute solvent-accessible
area. Repeat it with a residue-specific scale. Then inspect a second
published series with an explicit relative exposure column.

```python
from devguide.evidence import phi_exposure as study
from devguide.evidence.ww_phi import site_summaries

ww = study.relative_ww_observations()
assert len(ww) == 25
selected = {
    r.label: ww[r.label] for r in site_summaries() if r.consensus and r.label in ww
}
assert len(selected) == 20
for positions, expected in (
    (ww, (177, 41, 61, 74, 1)),
    (selected, (109, 34, 36, 39, 0)),
):
    counts = study.paired_counts(positions)
    assert counts["before"] == counts["after"] == expected
    print(len(positions), counts)
```

Each tuple gives the number of pairs with overlapping exposure, the
number with overlapping Φ spans and the higher, lower and tied counts
for the reference frequency at the position with the larger Φ span.
Relative exposure uses the theoretical reference areas from
[Tien et al.](https://doi.org/10.1371/journal.pone.0080635).
Here the larger Φ span coincides more often with the lower reference
frequency in both sets. The selection effect in lesson 26 depends on
the exposure rule.

## Examine the second series

Use the reported percentages and Φ values in [Tables 1 and 2](https://doi.org/10.1016/j.jmb.2007.09.088).
Only comparisons shared by the two tables enter the summary. The
experimental labels agree with the 1K85 sequence when the two leading
cloning residues count toward the labels. The source notes explain the
numbering discrepancy.

```python
rows = study.fn_rows()
assert len(rows) == 21
assert sum(int(r["tested"]) for r in rows) == 23
assert sum(int(r["reported"]) for r in rows) == 22
assert [r["label"] for r in rows if r["lower"] == "-"] == ["S12"]
sampling = study.fn_sampling()
assert len(sampling.before.rows) == 97 and sampling.sampling.n_strata == 36
fn = study.fn_observations(sampling)
assert len(fn) == 17
assert {r["label"] for r in rows} - fn.keys() == {"S12", "L44", "V84", "V86"}
counts = study.paired_counts(fn)
assert counts["before"] == counts["after"] == (37, 6, 20, 11, 0)
```

The second series compares equal printed percentages. S12 lacks a
reported Φ. Three other positions fall below the family coverage
threshold. The two series give different balances. The comparison
uses published summaries with repeated positions and leaves the
mechanistic interpretation open.
