# 43. Which position carries the predicted error?

[Course index](README.md) · [ModelMT receipt](../../devguide/evidence/combined_studies.md#model-and-crystal)

Start with the two crystal copies. Check their positions before looking
at confidence in a separate model of the same protein.

```python
import os
import proteinmt as pmt
import pyunitwizard as puw
from devguide.evidence import model_context, tim_family
from devguide.evidence.region_example import load_1tcd

crystal, _ = load_1tcd()
profile = pmt.family.get_conservation_profile(
    tim_family.panel_rows(), reference=tim_family.REFERENCE
)
original = pmt.family.project_family_environment(crystal, profile, selection=[5, 254])
a, b = original.for_group(5), original.for_group(254)
assert a.chain_index != b.chain_index
assert a.column_index == b.column_index == 88
```

For the full check, set `PROTEINMT_AF_CAPTURE` to the directory with the
[three original files](../../devguide/evidence/combined_studies.md#model-and-crystal)
before starting Python. When absent, the next cell skips the deposit.
ModelMT verifies the files and obtains the two confidence axes through
Sabueso. MolSysMT loads the coordinates.

```python
directory = os.environ.get("PROTEINMT_AF_CAPTURE")
if directory:
    result = model_context.read_deposit(directory)
    assert result.axes == ("aligned_on", "predicted_position")
    assert result.entry_scores == (97.31, 97.32)
    model = result.model.for_group(8)
    first, other = (result.crystal.for_group(i) for i in (5, 254))
    assert all(
        (s.reference_position, s.column_index) == (8, 88) for s in (model, first, other)
    )
    forward = result.pae(aligned_on=0, predicted_position=8)
    reverse = result.pae(aligned_on=8, predicted_position=0)
    assert puw.get_value(forward, to_unit="angstrom") == 23
    assert puw.get_value(reverse, to_unit="angstrom") == 7
```

The first projection used a family fragment. The second explicitly
locates the fragment on the full reference. The same column survives
the change of axis. Report the two global pLDDT values separately.
Predicted aligned error (PAE) is directional. Each query here uses the
model's **group indices**. A crystal index alone cannot identify a row
in the PAE matrix. The two crystal copies give no second prediction.
