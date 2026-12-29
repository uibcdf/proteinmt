# 9. How much of a repeated domain is present in 5IP4?

[Course index](README.md) · [Family API](../api.md#domain-coverage-on-a-chain)

**Question.** A colleague has a structure of the second doublecortin
domain. Does the construct include the whole annotated interval? Do the
two copies have coordinates for the same positions?

Use the [molecular setup](README.md#setup) from the repository root.
The [source record](../../devguide/evidence/dcx_domains.md) explains
how the annotations and the deposited sequence were obtained. This
lesson runs offline.

## Identify the construct before reading residue labels

[5IP4](https://www.rcsb.org/structure/5IP4) includes two copies of a
human doublecortin fragment, antibody chains and water. The study
selects only the protein groups of D and E. MolSysMT reads both the
deposited sequence and the represented groups.

```python
import molsysmt as msm
import proteinmt as pmt
from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4

full, uniprot, pfam = dcx_intervals()
system, construct, (d, e) = load_5ip4()
assert (len(full.sequence), len(construct.sequence), len(d), len(e)) == (
    365,
    91,
    80,
    84,
)
assert construct.sequence == full.sequence[169:260]
assert construct.sequence != full.sequence[250:341]
labels = msm.get(system, element="group", selection=[d[0], e[0]], group_id=True)
assert list(labels) == ["255", "255"]
```

The local PDB file uses labels 251–341 for the construct. Its 91
letters match positions 170–260 in the [UniProt sequence](https://www.uniprot.org/uniprotkb/O43602/entry).
The first represented residue in either copy has PDB label 255,
UniProt position 174 and zero-based construct position 4.
Keep this correspondence specific to these inputs.

## Count each interval on the deposited sequence

The [UniProt annotations](../../devguide/evidence/dcx_uniprot.json)
place the two domains at 53–139 and 180–263. Predict how many positions
from each remain in the construct. The reader converts the one-based
inclusive intervals to zero-based half-open intervals.

```python
parent = pmt.family.assess_domain_architecture(full, uniprot)
report = pmt.family.assess_domain_architecture(construct, uniprot)
assert len(parent.ordered) == 2
first, second = report.assessments
assert first.status == "agreed" and first.interval_coverage == 0
assert second.scope == "partial" and second.interval_coverage == 81 / 84
assert report.coverage == 81 / 91
```

Both fractions use the same 81 identities. The first denominator is
the length of the second annotation. The second is the length of the
construct. The first annotation has no overlap with this construct.

## Inspect two copies with a small selection

Display one residue from each copy. Both precede the second interval.
Recover each original chain index from the selected group.

```python
projection = pmt.family.project_family_environment(
    system, None, reference_sequence=construct.sequence, selection=[d[0], e[0]]
)
chain_d = projection.for_group(d[0]).chain_index
chain_e = projection.for_group(e[0]).chain_index
assert report.for_group(projection, d[0]) == ()
absent, left = report.for_chain(projection, chain_d)
_, right = report.for_chain(projection, chain_e)
assert absent.represented_count == 0
assert left.assessment is right.assessment is second
assert (left.interval_length, left.subject_count) == (84, 81)
assert (left.represented_count, right.represented_count) == (74, 78)
assert left.gap_positions == tuple(range(84, 91))
assert right.gap_positions == (88, 89, 90)
print(left.represented_groups[0], right.represented_groups[0])
```

The three positions beyond the construct never enter its chain map.
Of the 81 retained positions, seven have no group in D and three have
no group in E. Here the deposited missing-residue record corroborates
the gaps. In general an alignment gap alone cannot explain a missing
coordinate. `gap_positions` uses the subject axis, while
`represented_groups` uses the original molecular indices.

## Change only the annotation

Reuse the projection. [Pfam PF03607](https://www.ebi.ac.uk/interpro/entry/pfam/PF03607/)
reports its second match at 198–257 on the same sequence.

```python
other = pmt.family.assess_domain_architecture(construct, pfam)
_, pf_d = other.for_chain(projection, chain_d)
_, pf_e = other.for_chain(projection, chain_e)
assert (pf_d.interval_length, pf_d.subject_count) == (60, 60)
assert (pf_d.represented_count, pf_e.represented_count) == (56, 60)
assert pf_e.gap_positions == ()
```

| Second interval | Length | In the construct | Represented in D | Represented in E |
| --- | ---: | ---: | ---: | ---: |
| UniProt / PROSITE-ProRule | 84 | 81 | 74 | 78 |
| Pfam | 60 | 60 | 56 | 60 |

Chain E represents the entire second Pfam match. Extending that claim
to the UniProt interval would miss six positions. The two annotations
describe overlapping parts of the same protein. Their agreement or
disagreement cannot establish a unique physical domain boundary.

**Exercise.** Repeat the projection with `max_alignment_cells=1`.
The chain comparison will be unavailable. The 81 subject identities
remain and `represented_count` becomes `None`. Compare that result with
the zero for the first domain.

```bash
python -m devguide.evidence.dcx_domains
```
