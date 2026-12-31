# Folding Φ and family conservation in human Pin1 WW

**30 December 2026 · B1, F1, F3 and M1.** The [lesson](../../docs/cookbook/26_phi_conservation.md)
starts with two [TC10b records](tc10b_review.md) and then takes a
separate retrospective look at human Pin1 WW. The WW comparison asks
whether, at comparable exposure, a larger reported folding Φ tends to
coincide with a higher frequency of the reference letter.

## Before reading the results

Give a second reader [Dave et al. (2016)](https://doi.org/10.1016/j.jmb.2016.02.008),
the [2KCF deposit](https://www.rcsb.org/structure/2KCF) and the
[alignment inputs](#family-inputs). Ask them to count positions in
the single-site section of Table 1, identify which comparisons have
values at 55 °C and reconcile Table 2 with the authors' description.
Ask for the original and molecular numbering at L7, S19 and W34.
Record the answers before opening the [summary](ww_phi_summary.tsv).

## Source population

Read [Tables 1 and 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4835268/)
in the [archived XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC4835268.1/PMC4835268.1.xml).
The reviewed XML has SHA-256
`ef9ae9699d6cdc5ce2f84ada0bcebca577c34c90cc4cd5bc87e9455ccfc4cd7c`.
The full study reports 78 variants. The first section of Table 1
contains the reference and 62 single-site comparisons. The other
sections concern pairs of positions, loop length changes and backbone
probes. The exercise uses only the 62 single-site comparisons. These
are published results from the study and earlier work cited there.

| Population | Comparisons | Distinct positions |
| --- | ---: | ---: |
| Single-site section | 62 | 32 |
| Numeric Φ at 55 °C | 44 | 26 |
| Single-site side-chain entries also in Table 2 | 33 | 21 |

Six positions have only missing results. Six more have a mix of
missing and numeric results. Positions 37 and 39 fall outside this
section. Table 1 note 1 discusses small stability differences and
note 4 gives a separate reason for excluding R21L. Preserve the
distinction between missing entries and a numerical zero.

The authors' full consensus includes 34 side-chain comparisons and
five backbone probes. Table 2 displays H27h twice at two residue
labels. Count that probe once when checking the full total. The
side-chain count includes a two-site comparison, which leaves 33
single-site entries. The study selected the consensus using several
criteria, including agreement across measurements and evidence for
shifts of the transition state.

## Transcription and discrepancies

The [summary](ww_phi_summary.tsv) retains the original residue label,
counts and an outer span for each position. Check the source letter
against the native segment in the [2KCF reader](pin_ww.py). For each
numeric Table 1 entry in the 55 °C column, use the displayed Φ and
its parenthesized error. Take the smallest lower endpoint and largest
upper endpoint across that position using decimal arithmetic. A dash
in the summary marks a position with no numeric result. These endpoints
describe the printed values and errors. They have no assigned confidence
level. The summary has SHA-256
`818ce0125177f0b95e4cae6881ac557e07d9e2ad4fff335ac162764092d8a993`.

The text gives S16T as 1.78 ± 0.02. Table 1 gives 1.90 ± 0.02 at
55 °C and 1.78 ± 0.01 at 60 °C. For T29S, the text gives 0.69 ± 0.02
and the 55 °C column gives 0.70 ± 0.03. Six shared single-site entries
have different printed errors in Tables 1 and 2. These are E12Q, S19G,
T29S, W34A, E35A and E35Q. Use Table 1 throughout for the numerical
spans. Table 2 supplies membership only. The subset retains the entire
Table 1 span at each included position, including comparisons outside
the consensus. This tests selection of positions.

## Family inputs

The [Pfam WW family](https://www.ebi.ac.uk/interpro/entry/pfam/PF00397/)
is distributed under [Pfam's CC0 terms](https://pfam-docs.readthedocs.io/en/latest/pfam.html).
The [seed](https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00397/?annotation=alignment:seed)
and [full alignment](https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00397/?annotation=alignment:full)
from release PF00397.34 lacked an accession beginning with Q13526.
The full file had 75,902 rows and decompressed SHA-256
`f8705b0d302924b7b3eab3d11a1435ebec416314f640994f3e16188414b2977c`.
Use the smaller seed for this exercise.

| Input | Rows | SHA-256 |
| --- | ---: | --- |
| [Pfam seed](PF00397.34-seed.sto) | 404 | `fc863a8ffd49b5004fcecaae02d789b10c64803fcf36fddeb3accc752c9a2509` |
| [Local alignment](ww-famsa.sto) | 405 | `f6d30adf28de3ee10b98982efcf75f0e036da227e6f90b5af743ad0f84c0bdec` |

The seed has 358 versioned protein accessions. Append the native
segment from 2KCF as `PIN1_HUMAN/6-39` with accession `Q13526` from
DBREF. This makes 359 proteins. The reference contributes one vote
in both readings. The panel spans the WW family, including proteins
with multiple WW domains. It is a sample of family variation.

For preparation, follow the [TIM alignment procedure](tim_alignments.md#two-multiple-alignments)
with the same verified PyFAMSA 0.7.0 and scoring-matrices 0.3.5 wheels,
Biopython 1.88 and CPython 3.14.10. Remove original gaps, uppercase
insertion letters and retain seed order. Append the native segment last.
Use `Aligner(threads=1, guide_tree="upgma", keep_duplicates=True)`.
Restore the input order and original accessions when writing the
Stockholm file. Two runs produced identical bytes. The lesson uses
the archived alignment directly.

The [reader](ww_phi.py) uses one unique domain occurrence as each
sample. For sensitivity, group those samples by protein accession and
divide one vote equally among a protein's domains. Require at least
75% observed weight under both rules, following the earlier TIM
exercise. This is a descriptive coverage choice. The reference column
at S19 has only two observed letters out of 405. Its experimental
record remains in the study summary.

## Exposure and interpretation

Use all 20 models of [2KCF](pin_ww.md#structural-correspondence).
The structural axis includes two tag residues. DBREF maps residue
labels 3–36 to native positions 6–39. The structural reference supplies
sequence and exposure. The experiment's preparation remains a separate
question. The [lesson](../../docs/cookbook/26_phi_conservation.md)
uses the original MolSysMT area summaries and ProteinMT's weighted
family comparison. It uses no experimental pair identity beyond the
published location of each comparison.

For each unordered pair of eligible positions, check overlap of
the two solvent-accessible area ranges. Repeat requiring that both
means also fall within the other range. The area is absolute, so
residue size can affect the comparison. For disjoint Φ spans, inspect
the direction of the frequency difference at the position with the
larger span.

| Positions | Exposure rule | Overlap | Φ spans overlap | Higher frequency | Lower frequency | Tie |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 25 | Ranges | 148 | 43 | 45 | 59 | 1 |
| 20 | Ranges | 92 | 34 | 30 | 28 | 0 |
| 25 | Both means | 53 | 14 | 16 | 22 | 1 |
| 20 | Both means | 31 | 10 | 11 | 10 | 0 |

Both sampling rules give these counts. All 25 frequencies change.
Restricting positions to those represented in Table 2 changes the
balance. Each position contributes to several pairs. The models
belong to one deposit. These counts support a sensitivity check,
with independent replication and the folding nucleus still open.

## Reproduction

Use the [molecular checkout](../../docs/cookbook/README.md#setup)
and the [tested providers](../optional_engine_review.md).

```bash
python -m pytest --receptor=llm devguide/evidence/test_ww_phi.py \
    'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[26_phi_conservation.md]'
```
