# 50. Can a benchmark label be placed on a different specimen?

[Course index](README.md) · [Sources, results and checks](../../devguide/evidence/profile_support.md)

Begin with the case where only family annotations are available. The
frozen S461 crosswalk lists 48 structure entries. Inspect its connected
blocks without making assumptions about the authors' development set.

```python
import csv
import os
from pathlib import Path
import proteinmt as pmt
from devguide.evidence import early_archive, family_archives as study

table = study.verified_path(study.ROOT / "s461_pfam.tsv", study.CROSSWALKS["s461"])
with open(table, encoding="ascii", newline="") as stream:
    entries = [r["target"] for r in csv.DictReader(stream, delimiter="\t")]
families = pmt.family.review_family_partition(
    study.assignments("s461", entries), source="S461 frozen Pfam crosswalk"
)
assert len(entries) == 48 and len(families.blocks) == 38
assert families.unassigned == ("4HE7", "5JXB")
assert families.shared_blocks is None
```

The original family roster remains unavailable. Even a complete Pfam
lookup today would answer a different question.

## Compare two archived disorder submissions

For both remaining exercises set `PROTEINMT_PROFILE_DATA` to the
[directory with five verified files](../../devguide/evidence/profile_support.md#run-the-controls)
before starting Python. Without that variable these cells skip the
archive work. No provider weights are needed.

```python
directory = os.getenv("PROTEINMT_PROFILE_DATA")
if directory:
    root = Path(directory)
    panel = study.disorder_panel(root / "disorder_pdb.fasta", root / "predictions.zip")
    assert panel.shared_positions == 99118 and len(panel.excluded) == 86
    assert panel.by_protein.proteins == 232
    assert panel.by_annotated_protein.proteins == 222
    assert len(panel.by_family.units) == 181
    for scope in (panel.by_protein, panel.by_annotated_protein, panel.by_family):
        print(scope.proteins, scope.difference, scope.omission_range)
```

Count the 86 single-class proteins when reporting coverage. They
cannot contribute a within-protein AUROC. Check [lesson 49](49_family_panel.md)
before interpreting a change between the last two means.

## Follow a sequence from Benchmark30 to 1MBO

The archive key `1mbc`, the loaded 1MBO crystal and the apomyoglobin
measurements in [lesson 15](15_myoglobin.md) have different origins.
Check the sequence and keep the original preparations visible.

```python
if directory:
    from devguide.evidence import myoglobin_family as mb

    early = early_archive.panel(directory)
    comparison = early.for_protein("1mbc")
    assert comparison.reference.reference.sequence == mb.OXY_FORM.sequence
    assert comparison.reference.reference != mb.OXY_FORM
    context = pmt.biophysics.assess_folding_evidence(
        mb.load_1mbo(),
        mb.APO_FORM,
        structure_form=mb.OXY_FORM,
        family=mb.myoglobin_profile(),
        family_start=mb.FAMILY_START,
        protection=mb.pulse_observations(),
        selection=[9, 65, 142],
    )
    mapped = pmt.biophysics.project_position_profiles(context.environment, comparison)
    assert len(mapped.copies[0].coverage.positions) == 153
    assert [r.site.column_index for r in mapped.rows] == [None, 276, None]
    region = mapped.region_for_group(65)
    assert len(region.coverage.shared_positions) == 18
    assert region.selected_coverage.shared_positions == (65,)
    assert len(context.protection) == 3
    different = early.for_protein("1ymb")
    assert len(different.reference.labels) == 153
    assert different.reference.reference.sequence != mb.OXY_FORM.sequence
```

The complete region has 18 shared benchmark positions. Only one of
them was selected. The three pulse records retain their original form,
timing and experimental interpretation. Sequence agreement alone cannot
establish that the benchmark labels and the measurements came from the
same experiment. The second 153-position entry fails the sequence check.
