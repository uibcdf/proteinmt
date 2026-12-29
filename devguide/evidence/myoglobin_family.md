# A family interval and three apomyoglobin measurements

**28 December 2026 · F1, F3, M1 and B1.**
[Lesson 15](../../docs/cookbook/15_myoglobin.md) uses
[public family projection](../../docs/api.md#an-aligned-fragment-on-a-complete-sequence)
and the original [pulse measurements](apomyoglobin.py). The
[checkout example](myoglobin_family.py) and the
[checks](test_myoglobin_family.py) run without network access.

## Before opening the answers

Use the [independent review questions](apomyoglobin_review.md) for the
experiment. Then give a reader the Stockholm file, the original
[1MBO deposit](https://www.rcsb.org/structure/1MBO) and the
[UniProt cross-reference](https://rest.uniprot.org/uniprotkb/P02185.txt).
Ask them to place all three probe labels on both sources, identify
the last covered residue and tally the reference letter by hand.
Repeat with one vote per distinct aligned string. Record what changes
and which observations remain untouched.

## Inputs and provenance

Use the same crystal, preparation descriptions and source labels as the
[apomyoglobin study](../folding_and_stability.md#inspect-early-protection-in-apomyoglobin).
[Uzawa et al., Figure 1](https://pubmed.ncbi.nlm.nih.gov/18779573/#figures)
describes the three exchange profiles. The assayed form lacked heme.
The structural reference contains heme and oxygen. The correspondence
uses the deposited letters and makes no assumption about identical
processing of the experimental material.

The [Pfam Globin family](https://www.ebi.ac.uk/interpro/entry/pfam/PF00042/)
is available under [Pfam's CC0 terms](https://pfam-docs.readthedocs.io/en/latest/pfam.html).
On the review date the [seed](https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00042/?annotation=alignment:seed)
had 73 rows and lacked P02185. The [full alignment](https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00042/?annotation=alignment:full)
had 32,112 rows, including `MYG_PHYMC/27-143` with accession `P02185.2`.
These URLs can change. Acquisition was separate from the package.
No new database client is needed for a supplied local alignment.

| PF00042.29 data | Bytes | SHA-256 |
| --- | ---: | --- |
| Seed, decompressed | 18,771 | `3697d7ec3acb82a93f5f413290c10ef2a53e209229985720476a691ea99cc27c` |
| Full, decompressed | 35,044,692 | `9f388d9cada55e2d5bf9dfd7f517fd39615d5341500fdefc42e805e8ee88c967` |
| [Myoglobin excerpt](PF00042.29-myoglobin.sto) | 97,949 | `669d28b067fa8200c3fba6804090179017654fd6097e1d04618f80998341a794` |

To reconstruct the excerpt from this release, retain lines in file
order with LF endings. Keep the Stockholm header, the `#=GF` ID, AC
and DE records, and the closing `//`. Include every occurrence whose
identifier starts with `MYG_` and its `#=GS` AC line. Preserve all
698 columns, including 555 empty in this subset. The [existing reader](tim_family.py)
verifies the digest, uses Biopython AlignIO, treats both gap symbols
as gaps and counts insertion letters in uppercase. No realignment or
inferred placement is involved in defining the family interval.

## Independent checks of position and coverage

P02185 sequence version 2 lists 1MBO A at 2–154. The archived PDB
DBREF line uses an earlier numbering convention. The stored 153-letter
sequence used by the experiment reader agrees with the ungapped Pfam
row at `sequence[25:142]`. The interval follows from the declared
start positions (27 minus 2) and the 117 letters. The code checks that
entire slice before asking MolSysMT to map any molecular groups.

| Probe | 1MBO group | Full position | Family position | Column | Observation |
| --- | ---: | ---: | ---: | ---: | --- |
| V10 | 9 | 9 | Outside | Outside | Strong early protection |
| V66 | 65 | 65 | 40 | 276 | Weak early protection |
| A143 | 142 | 142 | Outside | Outside | Moderate early protection |

Group and full position happen to agree here. The tests check them
independently against the structural labels. The first and last covered
groups are 25 and 141. Group 141 maps to column 642, with 27 resolved
observations. A143 has no family column. Both remain in the same helix
in the structural reference. The observation at A143 remains available
on the full sequence.

At column 276 the raw Stockholm rows contain 22 valines, one ambiguous
B (`MYG_ONDZI/27-143`) and no gaps. All 125 versioned accession IDs
are distinct. With one vote per accession, coverage is 124/125 and
reference frequency is 22/124. The 102 distinct normalized aligned
strings give 20/101 after equal weighting by string. This is a sampling
sensitivity check. No orthology, balanced sampling, statistical
independence or predictive accuracy follows from the naming filter.

One overlap among three probes cannot establish an association between
conservation and early protection. The H assignments describe 1MBO.
Keep the original apo observations, their sampling times, the structural
form and the family evidence separate. No rate, folding nucleus or
free energy was inferred.

## Reproduction

Use the [tested molecular environment](family_profile.md#family-and-structure-controls)
and the [provider review](../optional_engine_review.md#family-fragment-on-a-full-protein).
From the repository root run

```bash
python -m devguide.evidence.myoglobin_family
python -m pytest --receptor=llm tests/test_family_fragment.py devguide/evidence/test_myoglobin_family.py devguide/evidence/test_apomyoglobin.py
```

The checks reject an implicit offset, wrong interval, unsupported
indices and a mismatched letter outside the selection. A repeated
reference letter verifies explicit placement even when no grouped
counts are available. Independent scientific review remains open.
