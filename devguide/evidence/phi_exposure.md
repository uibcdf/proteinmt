# Relative exposure in two published folding studies

**31 December 2026.** [Lesson 27](../../docs/cookbook/27_relative_exposure.md)
repeats the [Pin1 WW study](ww_phi.md) and compares a second domain.
The [input checks](test_milestone_inputs.py) verify domain identities,
missing results and the reported spans.

**Public API replay · 31 December 2026.** The [new exercise](biophysical_review.md)
uses the same table and 20 frames. The [checkout helper](phi_exposure.py)
now passes the named area scale to `biophysics.review_exposure` after
MolSysMT converts the group names. The previous counts below remain
the regression targets. No study-specific reference area table enters
the installed package.

## Independent review material

Before opening the answers, ask a reader to recover the position counts
from the [WW source](ww_phi.md#before-reading-the-results), check the
normalization column in [Tien et al., Table 1](https://doi.org/10.1371/journal.pone.0080635)
and reconcile [CAfn2 Tables 1 and 2](https://doi.org/10.1016/j.jmb.2007.09.088)
with [1K85](https://www.rcsb.org/structure/1K85). Ask which comparisons
have no result, which sites recur and which conclusions depend on the
numbering assumption. The independent reader's answer remains pending.

## Pin1 WW

Use the same 20 models, 25 eligible positions and 20-position subset
as in lesson 26. Divide each minimum and maximum area in Å² by the
theoretical reference area for the corresponding amino acid in Tien's
Table 1. The [study code](phi_exposure.py) reads the existing area
summaries and uses PyUnitWizard for the unit conversion. This is a
descriptive sensitivity check across two area conventions. The
normalization values and the molecular measurements use different
calculation methods.

## CAfn2

The [published study](https://pmc.ncbi.nlm.nih.gov/articles/PMC2291451/)
reports the percentage exposure in Table 1 and folding Φ at zero
denaturant in Table 2. The experiment concerns the isolated domain
at 25 °C and pH 5.0. The reviewed
[XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC2291451.1/PMC2291451.1.xml)
has SHA-256 `8bc94becc22a162b8e692c083bc12b0d8b613126589e77ffef292ebfa04a6da9`.

The text names residues 559–646 of P20533. The [coordinate archive](https://files.rcsb.org/download/1K85.pdb.gz)
has DBREF 559–644 and two cloning residues at labels 557 and 558.
Its SHA-256 is `819ac185191feeda614aca4064fa2475017cb34f22944bac8f50de532774dbcb`.
All 21 source letters match the deposited sequence if the two leading
residues count toward the study numbering. The first native position
then has source label 3. This is a conditional correspondence. The
original description leaves the terminal identities unresolved.

Join by the complete comparison label. Table 1 has 23 rows at 21
positions. Table 2 includes two additional comparisons on different
backgrounds at positions 36 and 64. The [summary](fn3_phi_summary.tsv)
uses the 23 common rows. S12 has no Φ. As in the WW exercise, each
position has one span covering the printed values and their errors.
Y36 and Y64 have two comparisons each. L44, V84 and V86 fall below
75% observed weight in the family comparison.

The [PF00041.29 seed](PF00041.29-seed.sto) contains 96 domains across
35 accession IDs. Its [source](https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00041/?annotation=alignment:seed)
has SHA-256 `b6d5566f79109b23688b5a780552b05ca8acb6eb46c19ee286951d30a6019cd8`.
Follow the [WW preparation](ww_phi.md#family-inputs) with the same
versions and options, appending the deposited native segment as
`CHIA1_BACCI/559-644` with accession `P20533`. Two runs gave the same
[alignment](fn3-famsa.sto), SHA-256
`dfcf794ec60a8063903e2593b01ce44f86b98bb9fd016e826ef0be9c9e398f0d`.
The new panel has 97 domains and 36 accessions. The reference has
one vote under either rule.

## Results

The WW pairs share an exposure range. CAfn2 pairs have the same
printed percentage. For disjoint Φ spans count the higher, lower and
equal reference frequencies at the position with the larger span.

| Study | Positions | Exposure matches | Overlapping Φ spans | Higher | Lower | Tied |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| WW, relative | 25 | 177 | 41 | 61 | 74 | 1 |
| WW, consensus positions | 20 | 109 | 34 | 36 | 39 | 0 |
| CAfn2, reported percentage | 17 | 37 | 6 | 20 | 11 | 0 |

The direction counts agree under both voting rules. The first exploratory
CAfn2 calculation counted the two repeated sites twice. The lesson
assertion caught the discrepancy. The corrected comparison uses one
span per site. The two studies differ in their measurement population,
family panel and exposure definition. Pairs share positions, and the
observed balances leave the folding nucleus unresolved.
