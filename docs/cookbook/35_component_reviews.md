# 35. Which claims survive a changed map or a missing product reading?

[Course index](README.md) · [Source checks](../../devguide/evidence/follow_up.md#component-reviews)

Use the molecular checkout and the development versions of ModelMT
and PeptideMT listed in the source checks. Start with the invented
ModelMT example. Keep one proposal, both structure references and a
failed attempt. The failure belongs to this exercise.

```python
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from modelmt.experimental import example_report, open_report

example = example_report("DiffPepBuilder")
document = json.loads(example.raw)
document["attempts"][1] = {
    "attempt_id": "a2",
    "status": "failed",
    "reason": "interrupted",
}
document["outputs"] = [o for o in document["outputs"] if o["subject"] == "p1"]
raw = json.dumps(document, sort_keys=True, separators=(",", ":")).encode()
pin = "cf5b094db0b2ce83b5bca60d7fcd728dee384835295677cb7118aaca42896a43"
assert sha256(raw).hexdigest() == pin
with TemporaryDirectory() as folder:
    path = Path(folder) / "example.json"
    path.write_bytes(raw)
    saved = open_report(path, manifest_sha256=pin)
assert saved.example and saved.summary.failed == 1
assert saved.summary.identities == saved.summary.proposals == 1
first, second = (
    saved.get_output(result_id=saved.result_id, output_id=key) for key in ("o1", "o2")
)
assert first.subject == second.subject == saved.attempts[0].proposal_id
assert first.value != second.value and first.mapping != second.mapping
```

For a local control, associate the two opaque map labels with the two
observed copies in 1TCD. This association is invented. The group indices
come from the real molecular system. Ask for the placement of reference
position 2 on each copy. Then withdraw only the first association.

```python
import proteinmt as pmt
from devguide.evidence.region_example import load_1tcd
from devguide.evidence.tim_family import REFERENCE, panel_rows

system, copies = load_1tcd()
family = pmt.family.get_conservation_profile(panel_rows(), reference=REFERENCE)
environment = pmt.family.project_family_environment(system, family, selection=[5, 254])
maps = {
    output.mapping: placement.positions
    for output, placement in zip((first, second), environment.placements, strict=True)
}
assert maps[first.mapping].selected_reference_indices == copies[0]
assert maps[second.mapping].selected_reference_indices == copies[1]


def placement(output, associations):
    evidence = associations.get(output.mapping)
    if evidence is None or evidence.exact_positions is None:
        return None
    return evidence.exact_positions[2]


before = {o.output_id: placement(o, maps) for o in (first, second)}
assert before == {"o1": 5, "o2": 254}
del maps[first.mapping]
after = {o.output_id: placement(o, maps) for o in (first, second)}
assert after == {"o1": None, "o2": 254}
assert saved.get_output(result_id=saved.result_id, output_id="o1") == first
```

A missing map blocks one interpretation. Both structure references,
the proposal and the failure still belong to the saved report. No
partner is specified, so there is no association to evaluate.

## Read the published peptide observations

Open the owner's annotated assessment through PeptideMT. It contains
two parent names and separate specimens. Inspect the available
evidence before asking for a result on a complete protein.

```python
import runpy
import peptidemt as pm
from devguide.evidence.region_example import verified_path

source = Path(pm.__file__).resolve().parents[2] / "examples" / "mdm2_p53_review.py"
reader = runpy.run_path(
    verified_path(
        source, "99d53c8813abcb6e21a35cf9aa9844c7f736b35a923dec75842691e3c6469451"
    )
)
reading = reader["load_review"]()
reopened = pm.AssessmentSet.from_json(reading.to_json())
report = pm.review_assessments(reopened)
assert (
    report["assessment_sha256"]
    == "da3b010fbd5659d68342da553322fa86d65185b04e03f6e0c2e4fcb7124fdb3a"
)
assert not report["runs"] and len(report["candidates"]) == 2
control = reopened.inputs[1]
notes = reopened.details["parent_notes"][control.token]
assert any(note["endpoint"] == "MDM2 competition Ki" for note in notes)
assert not any(note["endpoint"] == "MDM2 Biacore KD" for note in notes)
assert all(
    row["name"] != control.proposal.header
    for row in reopened.details["separate_specimens"]
)
assert all(row["sequence"] is None for row in report["candidates"])
```

The competition measurement belongs to its parent. There is no
complete protein reading in the assessment. Use an explicitly
hypothetical product question to see how the missing evidence appears.

```python
form = pmt.variant.ProteinForm("exercise:product", None, None, None, None)
endpoint = pmt.variant.Readout("product assay", "response", "paired", "ratio")
result = pmt.variant.review_observation(form, endpoint, None)
assert result.value is None and result.issues == ("missing_reading",)
```

Keep the parent notes attached to their original assessment. A named
specimen without an evaluated sequence cannot establish an exact
placement. The absence of a product reading leaves the requirement open.
