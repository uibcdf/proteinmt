# 33. How much does shared family annotation change the comparison?

[Course index](README.md) · [Source records](../../devguide/evidence/follow_up.md#family-annotations)

Use the two frozen crosswalks and NetworkX in the study checkout.
A protein with two Pfam entries can connect two other proteins that
share no direct annotation. Check that a proposed partition catches
that connection and accounts for an unassigned protein.

```python
from devguide.evidence import family_archives as study

mapping = {"A": {"x"}, "B": {"x", "y"}, "C": {"y"}, "D": set()}
assert study.split_issues(mapping, ["A"], ["B", "C", "D"]) == {
    "unassigned": ["D"],
    "shared_groups": [("A", "B", "C")],
}
```

Use the local files from [lesson 28](28_disorder_panel.md) and
[lesson 29](29_stability_sources.md) for the full replay. Run the
following block with the files in the working directory.

```text
from pathlib import Path
root = Path(".")
disorder = study.disorder(root / "disorder_pdb.fasta", root / "predictions.zip")
assert (disorder["eligible"], disorder["unassigned"], disorder["groups"]) == (318, 29, 228)
for method, result in disorder["methods"].items():
    print(method, result["eligible_mean_auc"], result["assigned_mean_auc"],
          result["group_mean_auc"])

stability = study.stability(root / "Data_s669_with_predictions.csv", root / "S461.csv")
assert stability["unassigned"] == ["4HE7", "5JXB"]
assert (stability["paired_rows"], stability["paired_entries"]) == (429, 45)
print(stability["methods"])
```

For disorder, first compare the two target means to see the effect of
missing annotations. Then compare the second mean with the mean across
groups. Each group contributes once, even if it contains many targets.
A target needs both label classes to contribute an AUC.

For stability, each entry contributes its mean error on the same
paired rows. Compare the mean across entries with the mean across
groups. Both estimates use the revised experimental values. These
groups describe shared annotations on the supplied records. To test
independence, obtain a development inventory for each method and check
it against the evaluation set.

## Can an accession count recover the 44 families?

Read the [pinned S461 crosswalk](../../devguide/evidence/s461_pfam.tsv).
Count entries with one accession, distinct accessions among those entries
and connected groups with a Pfam assignment.

```python
import csv
from pathlib import Path

source = study.verified_path(study.ROOT / "s461_pfam.tsv", study.CROSSWALKS["s461"])
with Path(source).open(encoding="ascii", newline="") as stream:
    rows = list(csv.DictReader(stream, delimiter="\t"))
single = {
    row["target"]: row["accession"]
    for row in rows
    if row["accession"] != "-" and ";" not in row["accession"]
}
targets = {row["target"] for row in rows}
families = study.assignments("s461", targets)
assert targets - single.keys() == {"5JXB"}
assert (len(targets), len(single), len(set(single.values()))) == (48, 47, 44)
assert not families["4HE7"] and "4HE7" in single
assert len(study.groups(families)) == 38
```

The count of 44 is tempting. This calculation leaves out one PDB
entry and identifies proteins by accession. The article describes
families across the entire panel. Neither the identity rule nor the
population has been established as the one used by its authors.
