# 45. What can a coordinator verify before an independent reading?

[Course index](README.md) · [Blank review sheet](../../devguide/evidence/independent_review.md)

This exercise is for the coordinator. Give the reviewer only the
packet before their first pass. A person who has seen a worked case
should mark their previous exposure.

```python
from pathlib import Path
from tempfile import TemporaryDirectory
from devguide.evidence import review_packet

with TemporaryDirectory() as folder:
    packet = Path(folder) / "reading.zip"
    expected = review_packet.prepare(packet)
    assert review_packet.verify(packet) == expected
    assert len(expected) == 5
    print(expected)
```

To keep a copy, run this command from a checkout with the pinned
MolSysMT fixtures and choose a new destination. An existing file
causes an error.

```bash
python -B -c 'from devguide.evidence.review_packet import prepare; print(prepare("reading.zip"))'
```

Keep the original packet unchanged. The verification checks the exact
blank sheet, four fixtures and manifest. It rejects replacements and
extra files. Save the completed sheet separately. Record the date,
elapsed time, software, first-pass digest, unresolved cases and help
needed. Only then compare each claim to the [worked checks](../../devguide/evidence/follow_up.md#independent-reading).
A passing file check gives no information about reader agreement.
