# 14. Which sequence did the predictor see?

[Course index](README.md) · [5IP4 mapping](09_doublecortin.md) · [Installed control](../../devguide/evidence/metapredict_check.md)

A colleague has a sequence and you have two copies of a protein in a
structure. When should a sequence method give the same answer for all
three? This lesson uses the [molecular setup](README.md#setup) from the
checkout. The Python cells work without a prediction engine. The last
section offers a separate check with an installed provider.

## Establish the common input

In the [doublecortin study](../../devguide/evidence/dcx_domains.md)
the deposited fragment corresponds to a known interval of the reviewed
sequence. MolSysMT reads the deposited sequence of both chains before
loading the coordinates. Compare these letters with the independent
source interval.

```python
from hashlib import sha256

import molsysmt as msm
import proteinmt as pmt
from devguide.evidence import metapredict_check as study
from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4

full, _, _ = dcx_intervals()
system, construct, copies = load_5ip4()
sequence = full.sequence[169:260]
assert sequence == construct.sequence and len(sequence) == 91
assert sha256(sequence.encode("ascii")).hexdigest() == study.INPUT_SHA256
```

Predict the lengths you would get by converting just the represented
groups on each copy. A MolSysMT group here corresponds to a residue.

```python
observed = [
    msm.convert(system, to_form="string:amino_acids_1", group_indices=groups)
    for groups in copies
]
assert [len(letters) for letters in observed] == [80, 84]
assert observed == [sequence[4:84], sequence[4:88]]
```

Using these shorter inputs would change the question. Keep the deposited
91 positions for both copies. Where could you display a result for
zero-based position 84?

```python
mapping = pmt.family.project_family_environment(
    system, None, reference_sequence=sequence, selection=[298, 378, 379]
)
assert mapping.for_group(298).reference_position == 83
assert mapping.for_group(378).reference_position == 83
assert mapping.for_group(379).reference_position == 84
assert observed[0][-1] == sequence[83]
```

Position 83 has a group in both copies. Position 84 has a group only in
E. The [profile lesson](11_position_profile.md#add-a-structure-later)
shows how to follow each placement in the reverse direction.

## Catch a changed input

We observed a U/C difference in [CAID3](13_disorder.md). The local
control found that metapredict 3.1.1 rejects U on direct input while
its default FASTA stream reports C at the same position. Recreate the
input check with six **illustrative** values. Which positions would you
allow on the original sequence?

```python
supplied = pmt.biophysics.PositionProfile(
    method="teaching example",
    endpoint="intrinsic disorder",
    scale="illustrative index from 0 to 1",
    effective_sequence="ACDCEF",
    values=(0.1, 0.3, 0.0, 0.2, 0.4, 0.1),
)
review = pmt.biophysics.review_position_profile("ACDUEF", supplied)
assert review.mismatch_positions == (3,)
assert review.profile.values[2] == 0
assert review.values is None and review.coverage is None
```

A contextual score at another position may depend on the changed
letter. Keep the submitted profile for inspection and withhold its
use across the entire requested sequence.

## Reproduce the provider check

Read the previously recorded checkpoint and profile digests without
loading a model.

```bash
python -m devguide.evidence.metapredict_check
```

For an optional live repetition, use the [reviewed Linux setup](../../devguide/evidence/metapredict_check.md#environment)
with the installed CPU distribution and original local inputs. Run from
the checkout root.

```bash
python -m devguide.evidence.metapredict_check --installed
```

The command checks the actual checkpoint read in each of two fresh
processes, tests both input sources and the U control, then inspects
the scores on the molecular copies. It fails if the provider is missing
or the score bytes change. Read the two SHA-256 values in the live
report alongside the recorded **profile** digest. Timing can vary.
Exact agreement shows reproducibility on this fixture. Judging the
scientific accuracy of a new installation requires separate reference
labels and a review of training overlap.
