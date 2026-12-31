# 32. What did a folding review actually establish?

[Course index](README.md) · [Recording scope](../../devguide/architecture.md#folding-review-record) · [Myoglobin sources](../../devguide/evidence/apomyoglobin_review.md)

Use the molecular checkout and Recorda with `recorda.call`. Open a local
session around the same three published profiles as in lesson 15. Track
the distinction between the group match and the individual proton.

```python
from pathlib import Path
from tempfile import TemporaryDirectory
import recorda
from devguide.evidence.apomyoglobin import (
    APO_FORM,
    OXY_FORM,
    load_1mbo,
    pulse_observations,
)
from proteinmt.biophysics import assess_folding_evidence

case = dict(
    molecular_system=load_1mbo(),
    reference=APO_FORM,
    structure_form=OXY_FORM,
    selection=[9, 65, 142],
    protection=pulse_observations(),
)

with TemporaryDirectory() as directory:
    path = Path(directory) / "review.jsonl"
    with recorda.session("myoglobin", path=path):
        review, record = assess_folding_evidence(**case, return_recorda=True)
    saved = recorda.inspect_operation(path, record.operation_id)
    assert saved == record
    parent = saved.operations[0]
    facts = parent["outputs"]
    assert facts["placement"]["pair_status"] == {"identical": 3}
    assert facts["placement"]["exchange_placements"] == {"missing_atom": 3}
    assert facts["evidence"]["form_differences"] == ["chemical_state"]
    sources = [parent["inputs"][f"protection_source_{i}"] for i in range(3)]
    assert sources == [p.source for p in review.protection]
    assert any(
        op["name"] == "molsysmt.topology.get_invariant_sequence_pairs"
        and op["parent_id"] == saved.operation_id
        for op in saved.operations
    )
```

The call succeeded. The three reported positions map to the loaded
copy, which lacks the measured hydrogens. The protein in the experiment
was apo. Keep the form distinction when interpreting the coordinates.

Repeat with an excluded profile. The complete review remains usable.

```python
with TemporaryDirectory() as directory:
    policy = recorda.CapturePolicy(profiles=("unrelated",))
    with recorda.session(
        "limited", path=Path(directory) / "limited.jsonl", capture_policy=policy
    ):
        result, excluded = assess_folding_evidence(**case, return_recorda=True)
    assert result.protection == review.protection
    assert excluded.status == "excluded_by_policy"
    assert excluded.operation_id is None and not excluded.operations
```

The temporary directories disappear after each block. For a durable
record, supply a private path under your control. Keep the sources along
with the journal. The summary alone cannot reconstruct the observations.
