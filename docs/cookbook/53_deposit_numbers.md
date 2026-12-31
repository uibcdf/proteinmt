# 53. Which residue does “3” identify?

[Course index](README.md) · [Next lesson](54_coordinate_history.md) · [Input register](../../devguide/evidence/structural_evidence.md)

Follow the two 1TCD copies from the original coordinate document to
the deposited construct. The checkout helper loads the PDB with
MolSysMT and reads the BinaryCIF scheme separately with
`msm.topology.get_deposited_sequence`. Here SEQRES defines the full
reference. The family alignment covers a fragment starting at offset 4.

```python
import proteinmt as pmt
from devguide.evidence import coordinate_history as study

system, sequence, profile, declaration = study.original()
env = study.project(system, sequence, profile, [254, 5, 248, 0, 249, 5])
numbers = pmt.family.review_deposited_sequence(
    env, declaration, source="1TCD BinaryCIF " + study.BCIF
)
a, b = numbers.for_position(0)
assert (a.pdb_sequence_id, b.pdb_sequence_id) == ("3", "3")
assert a.status == "gap" and a.author_sequence_id is None
assert b.group_index == 248 and b.author_sequence_id == "3"
assert numbers.for_chain(0).for_label("3", numbering="author") == ()
assert numbers.for_chain(1).for_label("3", numbering="author") == (b,)
assert numbers.for_chain(0).for_label("1", numbering="label") == (a,)
for group in [5, 254]:
    row = numbers.for_group(group)
    assert row.author_sequence_id == "9" and row.reference_position == 6
    assert env.for_group(group).column is profile.columns[88]
```

At author number 9 the two copies reach the same family column. Their
group indices differ. Lookups return every match within a numbering
system. For an insertion, specify the exact `insertion_code` as well.

## What if the document supplies no author numbers?

```python
from importlib.resources import files

import molsysmt as msm
from devguide.evidence.dcx_domains import PDB_DIGEST, load_5ip4
from devguide.evidence.region_example import verified_path

copies, form, _ = load_5ip4()
path = verified_path(files("molsysmt.data.pdb").joinpath("5ip4.pdb"), PDB_DIGEST)
declared = msm.topology.get_deposited_sequence(path)
mapped = pmt.family.project_family_environment(
    copies, None, reference_sequence=form.sequence, selection=[298, 378, 379]
)
review = pmt.family.review_deposited_sequence(mapped, declared, source="5IP4 SEQRES")
d, e = review.for_position(84)
assert d.status == "gap" and e.group_index == 379
assert d.numbering_status == e.numbering_status == "unavailable"
assert review.for_chain(3).for_label("335", numbering="author") == ()
```

The PDB SEQRES declaration supports the sequence comparison. We still
need a separate source to identify the author number at this position.
A sequence match alone also leaves the origin of the coordinates open.
