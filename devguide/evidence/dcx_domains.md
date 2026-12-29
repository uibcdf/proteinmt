# Two doublecortin annotations on a partial construct

**28 December 2026 · F2 and M1.** This [ProteinMT study](https://git.uibcdf.org/MolI/proteinmt/issues/1)
uses human doublecortin, two published intervals per annotation source
and the two doublecortin copies in [5IP4](https://www.rcsb.org/structure/5IP4).
[Lesson 9](../../docs/cookbook/09_doublecortin.md) uses local inputs.

## Before opening the lesson

Ask a second reader to inspect the two source excerpts, the
[deposition](https://doi.org/10.2210/pdb5IP4/pdb) and the
[original article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4965577/).
Record expected answers independently of ProteinMT.

1. Which form and numbering system does each interval address?
   Check both ends of the 91-residue construct against the full sequence.
2. Which positions of each interval were omitted from the construct?
   Which additional positions lack coordinates in D or E?
3. Can E represent the full second match under one annotation and only
   part under another? Does restricting the displayed residues to one
   position on each chain change the answer?

## Inputs and reuse

**UniProt.** The [local excerpt](dcx_uniprot.json) adapts
[UniProtKB O43602, DCX_HUMAN](https://www.uniprot.org/uniprotkb/O43602/entry),
entry version 229, sequence version 4, from the UniProt Consortium.
The [UniProt terms](https://www.uniprot.org/api-documentation/) apply
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The excerpt
contains the sequence, two domain features, their shared evidence and the
5IP4 reference. It omits unrelated annotations and uses local field names.
`O43602.4` is a study form ID combining accession and sequence version.

The one-time acquisition used [Sabueso `get_entry`](https://git.uibcdf.org/MolI/sabueso/src/commit/f48774351e7b00616a45d6333f9940f9f7d78e28/sabueso/tools/db/uniprot.py#L910)
with `O43602` on 28 December 2026. The
[offline Card reader](https://git.uibcdf.org/MolI/sabueso/src/commit/f48774351e7b00616a45d6333f9940f9f7d78e28/sabueso/tools/db/uniprot.py#L59)
received the returned record and retrieval time. The sequence came from
`sequence.primary` and the intervals from `features_positional.domains`.
We checked both against the original UniProt record. Its two domain
features cite PROSITE-ProRule PRU00072 with ECO:0000255.

**Pfam.** The [second excerpt](dcx_pfam.json) retains the two
[PF03607 matches on O43602](https://www.ebi.ac.uk/interpro/api/entry/pfam/PF03607/protein/uniprot/O43602/)
from InterPro 111.0, retrieved on the same date. [Pfam uses CC0](https://pfam-docs.readthedocs.io/en/latest/pfam.html).
Sabueso's [InterPro site reader](https://git.uibcdf.org/MolI/sabueso/src/commit/f48774351e7b00616a45d6333f9940f9f7d78e28/sabueso/tools/db/interpro.py#L113)
addresses individual site residues. This study took the intervals from
`entry_protein_locations` in the separate published Pfam record.
The [InterPro protein sequence](https://www.ebi.ac.uk/interpro/api/protein/uniprot/O43602/)
matched all 365 UniProt letters. The stored digest covers the uppercase
ASCII sequence without a header or newline. Each match has one continuous
fragment. The exercise uses the intervals alone and leaves scores uninterpreted.

**Molecular system.** Use the [pinned MolSysMT source and environment](family_profile.md#family-and-structure-controls).
The [study reader](dcx_domains.py) verifies the local PDB file and reads
the two identical SEQRES declarations with
[`get_deposited_sequence`](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/topology/get_deposited_sequence.py#L84).
MolSysMT converts the monomer names, loads frame 0 with missing bond
inference enabled and selects protein groups in chains D and E. The
system retains both antibody chains and water. Chain labels also occur
on water, so use the protein selection and original integer chain indices.

| Local input | SHA-256 |
| --- | --- |
| `dcx_uniprot.json` | `b433176950c45f509cb10813dc0d9a45c478992beaf82c0bd480ea465d5fcbda` |
| `dcx_pfam.json` | `f75612c4ddf1e401ca5ba6c990220299efe54018537e1223e8d5cd2f5ef06f2f` |
| MolSysMT `5ip4.pdb` | `21d3a0e37d097b2dbacf6cf7d9ca0f8e6d2ce9c5896a829a92c15b672349f0b1` |

## Independent numbering check

The [local DBREF records](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/data/pdb/5ip4.pdb#L459)
use 251–341 even in the UniProt fields. The
[article's construct description](https://pmc.ncbi.nlm.nih.gov/articles/PMC4965577/)
also uses 251–341. Entry 229 places the deposited fragment at **170–260**.
The complete SEQRES sequence agrees with that interval. Taking the local
DBREF numbers literally on sequence version 4 returns different letters.
The difference of 81 applies to this interval and these sources only.
The software obtains correspondence from MolSysMT.

The [missing-residue record](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/data/pdb/5ip4.pdb#L348)
lists 251–254 on both copies, 335–341 on D and 339–341 on E.
The represented ranges therefore correspond to UniProt 174–253 on D
and 174–257 on E. Intersect those ranges with each annotation to obtain
expectations independently of the alignment algorithm.

| Source and repeat | UniProt positions | Supplied length | Deposited identities | D | E |
| --- | --- | ---: | ---: | ---: | ---: |
| UniProt 1 | 53–139 | 87 | 0 | 0 | 0 |
| UniProt 2 | 180–263 | 84 | 81 | 74 | 78 |
| Pfam 1 | 72–132 | 61 | 0 | 0 | 0 |
| Pfam 2 | 198–257 | 60 | 60 | 56 | 60 |

## Checks and limits

Run the [local controls](test_dcx_domains.py) from the checkout.

```bash
python -m pytest --receptor=llm tests/test_family_intervals.py devguide/evidence/test_dcx_domains.py
```

The tests compare every represented residue label and letter, every
covered group and every supported gap on the deposited axis. They also
repeat the lookup with a different display selection and restrict each
alignment budget separately. A failed chain map leaves the sequence count
available. A failed interval comparison withholds both counts.

These annotations use different definitions and can share underlying
evidence. Agreement with their reported ranges does not validate either
as the unique physical domain boundary. A mapped group need not have
complete atoms. This example has independent deposit records for the
missing coordinates. The two copies are observations of one construct.
An independent reader assessment remains open.
