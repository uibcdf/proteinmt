# One Pfam interval on both copies of 1TCD

**28 December 2026 · F1, M1 and F3.** A descriptive exercise for the
[ProteinMT review](https://git.uibcdf.org/MolI/proteinmt/issues/1).
Use [lesson 7](../../docs/cookbook/07_tim_family.md) to reproduce it.
The package receives an existing alignment and a loaded molecular system.

## Before reading the results

Give a reviewer the [eight Stockholm rows](PF00121.26-panel.sto), the
[deposited reference ranges](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/data/pdb/1tcd.pdb#L312)
and the [1TCD system](region_example.py). Have them record their answers
before opening the lesson or running the [checks](test_tim_family.py).

1. Which reference position and original column correspond to A9 and
   B9? Which rows supply observations? Does selecting one copy change
   the answer?
2. What distinguishes a reference gap, a sparse column, a group outside
   the interval and a position missing from the deposited coordinates?
3. Give the human and mouse samples one shared vote. Which denominator
   changes? Which original observations change?

The checks below use a separate source of residue labels. An independent
scientist has yet to review this case or supply their own answer key.

## Source and scope

The [Pfam TIM family](https://www.ebi.ac.uk/interpro/entry/pfam/PF00121/)
is available under [Pfam's CC0 terms](https://pfam-docs.readthedocs.io/en/latest/pfam.html).
On 28 December 2026 the [seed](https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00121/?annotation=alignment:seed)
for PF00121.26 had 183 rows and lacked P52270. The
[full alignment](https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00121/?annotation=alignment:full)
had 28,094 rows including the reference. Only the latter supplied the
excerpt. The live URLs can change with each release.

| Source occurrence | Versioned sample ID | Source occurrence | Versioned sample ID |
| --- | --- | --- | --- |
| TPIS_CAEEL/5-246 | Q10657.2 | TPIS_TRYCR/7-250 | P52270.1 |
| TPIS_CHICK/6-247 | P00940.2 | TPIS_MOUSE/7-248 | P17751.5 |
| TPIS_HUMAN/7-248 | P60174.4 | TPIS_YEAST/5-247 | P00942.2 |
| TPIS_DROME/5-246 | P29613.3 | TPIS_ARATH/5-248 | P48491.2 |

The reference and seven comparison organisms keep the panel small
enough to inspect each vote. This convenience sample makes no claim
of balanced sampling or verified orthology. To reproduce the excerpt
from the same release, retain these lines in file order with LF endings.

- Keep the Stockholm header, the `#=GF` ID, AC and DE records, and the
  terminating `//`.
- Retain each named row and its `#=GS` AC record verbatim. Omit other
  annotations and rows. Keep all 1,423 columns, including the 1,174
  that are empty in this subset.

| Input | SHA-256 |
| --- | --- |
| Full Stockholm, decompressed | `6ac2a072113d338c1862539d9dc5445bcb54541bdf0feed6dc4ff7dc353399b3` |
| [Excerpt](PF00121.26-panel.sto), 12,154 bytes | `d0a29059ea3fe7f58fb53ddc4c22633d0d8a908d471116c82a2160f5bd2b479c` |
| MolSysMT `1tcd.pdb` | `6a67597ad4d07d36fad72c7059a80b2297dc1218291b06261cae1f072e3c204d` |
| MolSysMT `1tcd.h5msm` | `93117e88e3820099800e8fa3ed74b7916d0c15c923f29d2d7867bae49eef03d4` |

The [checkout reader](tim_family.py) checks the excerpt digest and
uses Biopython `AlignIO`. It treats dots and dashes as gaps and counts
lowercase insertion letters in uppercase. Original case and gap types
remain in the file. There is no realignment, column filtering or
network request during the study.

## Compare the maps to the deposit

The [1TCD entry](https://www.rcsb.org/structure/1TCD) links both
copies to P52270. The pinned PDB `DBREF` records place labels 3–251
on the same accession interval. [REMARK 465](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/data/pdb/1tcd.pdb#L261)
records missing A3. For this uninterrupted Pfam interval only, expect
label `7 + p` at each zero-based reference position `p` on both chains.
This expectation comes from the two sources independently of the sequence
mapping. ProteinMT uses MolSysMT to place each complete chain.

Both maps returned 244 identical pairs. The tests read back every chain
ID and label with MolSysMT. Selecting one copy at a time preserved the
full table and its counts. Labels A251, B251 and B3 were present on the
system and outside the reference interval. This checks label and sequence
correspondence. Coordinate preparation history remains a separate question.

## Read the counts

Five populated columns lack a reference position. The first is column
85 with seven observations. At 86 the sole observation agrees with the
reference. At 88 seven of eight observations favor a different letter.
The two groups at label 9 share this column while retaining their own
regions and accessible areas in frame 0.

Assign P60174.4 and P17751.5 to one stratum and every other sample to a
separate stratum. Require at least two observations and 75% coverage in
each comparison. Across 244 reference positions, 162 changed in letter
distribution or coverage, 77 stayed equal and five lacked support.
Only weights changed. These are descriptive results for one panel.
The controls cannot establish evolutionary constraint, function or stability.

## Optional viewer check

Use the [same molecular environment](family_profile.md#family-and-structure-controls)
with [MolSysViewer](https://git.uibcdf.org/MolI/molsysviewer/src/commit/e3694c24b754840b9172aa1a8dec3b9faabb3d71/molsysviewer/regions.py#L1340).
After lesson 7, display the fraction of gaps among the eight samples.

```python
from devguide.evidence.tim_family import gap_view

view = gap_view(system, result)
view
```

The region uses [ascending distinct group indices](https://git.uibcdf.org/MolI/molsysviewer/src/commit/e3694c24b754840b9172aa1a8dec3b9faabb3d71/molsysviewer/colors.py#L757).
Groups 5 and 254 take the light color for zero gaps. Groups 3 and 252
take the dark color for seven gaps in eight samples. Group 248 has no
column and contributes no atoms to the layer. The Python check compared
all 24 atom colors before and after JSON export and import, then repeated
the check with both the sample and selection orders reversed. Browser
rendering and optional `beartype` checks remain untested.

```bash
python -m pytest --receptor=llm devguide/evidence/test_tim_family.py
```
