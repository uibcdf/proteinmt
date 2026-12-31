# What survives a change of sample, scale or molecular copy?

**31 December 2026.** These are retrospective controls for
[ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).
The [course register](../../docs/cookbook/README.md#benchmark-register)
includes prerequisites and exercises. The [earlier readings](follow_up.md)
retain their original observations.

## Labelled scores

[Lesson 40](../../docs/cookbook/40_common_positions.md) compares individual
and common coverage. [Benchmark30](follow_up.md#early-folding) exercises
the public operation on every protein. Both deposited label columns
agree. All 3,398 positions in 30 proteins carry scores for both methods,
including 482 positives. The mean within-protein AUROCs were 0.804932
for EFoldMine and 0.830830 for LMEFold. LMEFold ranked higher on 20
proteins and EFoldMine on ten. Leave one protein out **of the summary**
each time and the mean paired difference ranges from 0.020986 to
0.031551. This exercise changes no trained method or reported labels.

The early labels come from a training population. Native protection
and [kinetic Φ](ww_phi.md) have different experimental definitions.
They cannot serve as independent early-folding labels. A future test
needs an independently identified cohort, pulse times, assay conditions,
development inventories and a defensible correspondence for each form.

For disorder, [the archived CAID3 study](caid_disorder.md) and
[the local control](metapredict_check.md) have distinct identities.
The [V3 preprint, original version](https://www.biorxiv.org/content/10.1101/2024.11.05.622168v1)
describes 455,666 sequences from a filtered Swiss-Prot population with
AlphaFold2 structures. The [authors' supplement](https://github.com/holehouse-lab/supportingdata/tree/master/2026/metapredict_2026)
points to separate data. Its [training score example](https://github.com/holehouse-lab/supportingdata/tree/master/2026/metapredict_2026/supplementary_figures/figure_S02)
describes the use of V1 and AlphaFold2 confidence. The checked materials
did not establish the exact training, validation and testing membership
for the installed checkpoint. A match to a current accession or a
[connected Pfam group](follow_up.md#family-annotations) would be
insufficient to reconstruct that partition.

**Decision.** Keep the installed evaluation confined to the original
fixed inputs. The public surface reviews supplied profiles. Revisit
provider adoption with a checkpoint-linked development inventory,
a genuinely independent comparator and owner review of reuse terms.
The full panel command in [lesson 28](../../docs/cookbook/28_disorder_panel.md)
also checks direct score differences across all eligible positions,
including masked positions. Only binary labels enter discrimination.

## S669 metrics

[Table 1 of Pancotti et al.](https://doi.org/10.1093/bib/bbab555)
reports direct Pearson correlation, RMSE and MAE of 0.41, 1.72 and 1.25
for DDGun and 0.43, 1.60 and 1.11 for DDGun3D. The
[reader](s669_sources.py) uses the [pinned CSV](ddg_benchmark.md#archive-identity)
and the checked direct measurements. The two direct prediction columns
were previously [compared with the original deposit](milestones.md#stability-archives).
Errors in this table are in kcal/mol. Each direct row has one vote.

| Coverage rule | Method | n | Pearson r | RMSE | MAE |
| --- | --- | ---: | ---: | ---: | ---: |
| Direct values | DDGun | 642 | 0.4044 | 1.7484 | 1.2665 |
| Both directions for that method | DDGun | 642 | 0.4044 | 1.7484 | 1.2665 |
| Both directions for both methods | DDGun | 640 | 0.4051 | 1.7485 | 1.2653 |
| All direct and inverse fields populated | DDGun | 615 | 0.4018 | 1.7354 | 1.2529 |
| Direct values | DDGun3D | 667 | 0.4324 | 1.5971 | 1.1091 |
| Both directions for that method | DDGun3D | 667 | 0.4324 | 1.5971 | 1.1091 |
| Both directions for both methods | DDGun3D | 640 | 0.4285 | 1.6226 | 1.1322 |
| All direct and inverse fields populated | DDGun3D | 615 | 0.4279 | 1.6055 | 1.1167 |

The 615-row MAE for DDGun agrees at two decimals. Its correlation and
RMSE still disagree. No tested rule reconciles the three statistics
simultaneously for DDGun. The available rows reproduce all three for
DDGun3D at the printed precision. Retain the different denominators.
Do not count constructed reverse changes as new experiments.

[Lesson 41](../../docs/cookbook/41_paired_errors.md) demonstrates the
stricter public comparison using explicitly reviewed forms, states,
conditions, source order and PyUnitWizard quantities. The separate
[family check](follow_up.md#family-annotations) recovers 429 paired
rows across 37 scored groups in S461. The published 44-family roster
and development histories remain unverified. These checks qualify
neither live ΔΔG prediction nor a general variant predictor. Review
earlier supplied directions by exact revision in
[lesson 38](../../docs/cookbook/38_variant_effects.md).

An additional [accession check](../../docs/cookbook/33_family_archives.md#can-an-accession-count-recover-the-44-families)
finds 44 distinct single-accession identities among 47 of 48 PDB entries.
The omitted entry, 5JXB, covers two S461 rows. The three rows of 4HE7
have an accession without a Pfam assignment. The number 44 here
therefore leaves the original family roster unresolved. The
[S461 paper](https://doi.org/10.1093/bioinformatics/btad011) separately
describes a 25% identity exclusion in the training of KORPM. Applying
that statement to the other methods would change its scope.

## Three Pin WW specimens

[Price et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2965790/)
and [supporting Table S1 and Figures S41–S42](https://doi.org/10.1021/ja106896t.s001)
identify the same 34 letters for Pin WW, 26g and 30g. Use the
[original inputs and solution caveat](pin_ww.md) when checking the
transcription. Preserve the absence of the measured value for 26g
(note c) separately from any model estimate. The measured 30g value
relative to Pin WW is −0.12 ± 0.07 kcal/mol (standard error).
[PeptideMT](ww_series.py) reopens three distinct input records. Its
receipt has no scoring run. The measurement comes from the source table.

[Lesson 42](../../docs/cookbook/42_ww_specimens.md) uses two 2KCF frames
and the [WW domain alignment](ww_phi.md#family-inputs) with one vote per
occurrence. The exact common prefix covers positions 0–27. The native
W and experimental F at 28 stop the projection. On the common prefix,
reference positions 20 and 24 map to MolSysMT groups 22 and 26,
respectively. The matching reference letters occur in 272/405 and
37/405 observations at alignment columns 25 and 34. These are domain
counts. Repeated domains and repeated frames supply no independent
experimental replication. The loaded structure lacks the reported glycan.

## TIM display precision

The [original table](follow_up.md#historical-enzyme-table) retains 24
numerical rows, six DNE and five ND. For the sole mismatch, subtracting
the printed midpoints yields 8.1 K and the table reports 8.2 K. Under
nearest-place rounding the first calculation admits 8.00 to 8.20 K
and the second 8.15 to 8.25 K. [Their intersection](../../docs/cookbook/36_enzyme_table.md)
is nonempty. The calculation includes ties at both limits. This leaves
rounding possible and preserves the discrepancy until the underlying
values are supplied. The [historical brief](../../docs/cookbook/30_enzyme_review.md)
also lacks complete construct identities and ionic strength.

## Model and crystal

Use the [ModelMT verification record](https://git.uibcdf.org/MolI/modelmt/src/commit/756d0cb08d33a3b550be9ddc610906971b3739b0/devguide/evidence/README.md)
for the exact three original files and SHA-256 values. Credit Google
DeepMind and EMBL-EBI for [AlphaFold DB P52270](https://alphafold.ebi.ac.uk/entry/P52270).
[Sabueso](https://git.uibcdf.org/MolI/sabueso/src/commit/8cc326d07cc713e67739223aa19ea3027d3b23b0/devguide/evidence/prediction_confidence_receiving_20261211.md)
owns the source receipt. ModelMT verifies the archived v6 entry,
ModelCIF and PAE. MolSysMT reads the model and [1TCD](tim_family.md).
ProteinMT projects the same family fragment onto the complete reference
and each loaded system.

[Lesson 43](../../docs/cookbook/43_model_axes.md) requires agreement on
the 251-letter reference, residue identities, axis order, shape and
length units. Model group 8 and crystal groups 5 and 254 correspond
to full position 8 and alignment column 88. The two reported global
pLDDT values are 97.31 and 97.32. Retain both. With model groups
0 and 8 as alignment and prediction anchors, the PAE is 23 Å.
In reverse it is 7 Å. A changed PAE file fails verification. These
checks concern a single deposit. They establish no partner binding,
experimental structure accuracy or independent replication.

## tdTomato

[Shaner et al., Figure 2 and Table 1](https://doi.org/10.1038/nbt1037)
identify the tandem reporter and its quantum yield. Use the original
[ENA AY678269.1 record](https://www.ebi.ac.uk/ena/browser/api/embl/AY678269.1)
as `AY678269.embl`. The [reader](fluorescence.py) pins both the record
and the 476-letter AAV52169.1 translation. Keep the reported 0.69
attached to the authors' named whole preparation. The sequence
annotation supplies a reference axis. Processing, affinity tags and
the precise state of each experimental molecule remain unresolved.

[Chughtai et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4162311/)
give an experimental m/z of 2225.01 for the singly charged MALDI
peptide in their table. The figure uses one decimal place. The
transcription uses the table. PeptideMT reopens one reported value
and its evaluated peptide, with the study attribution and no model.
The 18 letters match two requested intervals. MolSysMT reports
identical pairs for both windows and ambiguity at every peptide
position without the windows. Reordering the display leaves the
occurrence maps intact.

[Lesson 44](../../docs/cookbook/44_fluorescence.md) withdraws the optical
reading and varies two teaching thresholds. Only the whole reading can
resolve either requirement. The two publications study different
samples. A match to the peptide neither identifies the contributing
copy nor establishes the complete composition of either sample.

## Reproduction

Use the [previous source environment](follow_up.md#validation-scope),
including the pinned PeptideMT and ModelMT sources. The Sabueso
source for the deposit control is `c9b40abf86628f7960737bc3fce085057751261d`.
`PROTEINMT_AF_CAPTURE` points to the original three-file directory.
`PROTEINMT_VALIDATION_DATA` points to the directory with the three
[Benchmark30 sources](follow_up.md#early-folding), [tim.xml](follow_up.md#historical-enzyme-table),
[Data_s669_with_predictions.csv](ddg_benchmark.md#archive-identity)
and [AY678269.embl](#tdtomato). The optional source tests skip when
their directory is unspecified. Supplying a wrong file fails the check.
Use a separate environment for the [CPU control](metapredict_check.md#environment).
No external input files or model weights are included in the package.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_comparisons.py tests/test_design_properties.py \
  tests/test_peptide_product.py tests/test_variant_effects.py \
  devguide/evidence/test_combined_studies.py devguide/evidence/test_reagent_example.py
```

For human evaluation, use the [packet exercise](../../docs/cookbook/45_reader_packet.md)
before reading the worked cases. The packet check passed. No completed
independent first pass was available for this review.
