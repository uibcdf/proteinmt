# Evidence and outstanding decisions

**31 December 2026.** Use the [course register](../../docs/cookbook/README.md#benchmark-register)
and the earlier [five studies](milestones.md). The checks here concern
saved records and a local source checkout. Keep independent assessment,
installation and new experimental evidence as separate decisions.

## Independent reading

The [blank sheet](independent_review.md) covers structures, family
sampling and folding. Supply the sheet with the original inputs below.
The six-file package includes these five files and a SHA-256 manifest.
Keep the worked solutions out of the first pass.

| Input | SHA-256 |
| --- | --- |
| [1TCD deposit](https://git.uibcdf.org/MolI/molsysmt/src/commit/250d8f8296865224a1d1b1e53c5eabb2b782bc01/molsysmt/data/pdb/1tcd.pdb) | `6a67597ad4d07d36fad72c7059a80b2297dc1218291b06261cae1f072e3c204d` |
| [1TCD H5MSM](https://git.uibcdf.org/MolI/molsysmt/src/commit/250d8f8296865224a1d1b1e53c5eabb2b782bc01/molsysmt/data/h5msm/1tcd.h5msm) | `93117e88e3820099800e8fa3ed74b7916d0c15c923f29d2d7867bae49eef03d4` |
| [Pfam panel](PF00121.26-panel.sto) | `d0a29059ea3fe7f58fb53ddc4c22633d0d8a908d471116c82a2160f5bd2b479c` |
| [1MBO](1mbo.pdb.gz) | `e058640a0719939e13560416a5d47a3dac5b88b76ac69e5bade4ce7d3192b58f` |

After the reader saves their first pass, compare it with the
[structure and family checks](tim_family.md#compare-the-maps-to-the-deposit)
and the [folding example](../../docs/cookbook/15_myoglobin.md).
Review each disagreement with the original sources. The package has
been checked locally. The independent reader's results are pending.

## Family annotations

The [reader](family_archives.py) pins the two crosswalks and requires
an exact match of target identifiers before scoring. These are
derived annotations of complete accessions, including domains outside
the observed region. The grouping is a sensitivity check. Neither
absence of shared Pfam entries nor a distinct group establishes
evolutionary independence.

For [CAID3](caid_disorder.md#inputs) read the
[DisProt export](https://disprot.org/api/search?format=tsv&limit=5000)
with SHA-256 `21b940496a35fd795d6c23ea4c98085e4938ea91c2e929e02f58b31c328d22a0`.
Join `disprot_id` to `acc` by exact name. Repeated annotation rows
agreed on the accession for 318 of 319 targets. DP04011 was absent.
The [CAID crosswalk](caid_pfam.tsv) preserves eight isoforms absent
from the exact UniProt lookup. The canonical accessions cannot establish
the isoform annotations. Among the 310 returned entries, 20 lacked Pfam.
DP03745 has a Pfam annotation and leaves the direct V3 panel because
of its input alphabet.

For [S461](ddg_benchmark.md#archive-identity) use the
[entry crosswalk](s461_pfam.tsv). Query [UniProtKB](https://rest.uniprot.org/uniprotkb/search)
release `2026_04` with `format=tsv` and `size=500`. Use sorted batches
of 48 exact `accession:` terms joined by ` OR ` for CAID3, with fields
`accession,xref_pfam,cc_similarity`. For S461 use `xref:pdb-` terms
and add `xref_pdb`. Match exact PDB entries in the returned cross-references.
For multiple accessions, check the deposited chain against the PDBe
UniProt mapping. Use the [1GUA query](https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/1gua)
with the corresponding lowercase code for each entry. The nine checks
were 1GUA, 1IV7, 1IV9, 1NM1, 3D3B, 3DV0, 3MON, 5JXB and 5OAQ.
Both accessions on 5JXB map to chain A. One interval lacks an author
start label. The chain-level assignment stays unresolved. 4HE7 lacks
an annotation. The two original crosswalks are the frozen inputs for
the replay. A dash marks a missing accession or family assignment.
Future database queries can change.

Group targets connected through any shared Pfam accessions, including
indirect links. Unassigned entries remain outside these means. Check
the effects of missing annotations and weights separately in
[lesson 33](../../docs/cookbook/33_family_archives.md).

| Disorder method | All 232 two-class targets | 222 assigned targets | 181 scored groups |
| --- | ---: | ---: | ---: |
| Metapredict-v3 | 0.880369 | 0.881845 | 0.879959 |
| AIUPred | 0.812201 | 0.812907 | 0.810624 |

Of 318 eligible proteins, 289 have annotations. They form 228 groups.
The largest includes 13 proteins. Average the target AUROCs within
each group and then give each scored group equal weight.

| Stability method | Mean of 45 entry MAEs | Mean of 37 group MAEs |
| --- | ---: | ---: |
| DDGun | 1.319887 | 1.293615 |
| DDGun3D | 1.178384 | 1.145780 |

Use 429 paired direct values in folding kcal/mol on the revised labels.
Of 46 annotated entries in 38 groups, one lacks paired estimates.
These groups use a different definition from the 44 families in the
[S461 paper](https://doi.org/10.1093/bioinformatics/btad011).
The archived discrepancy remains open. Obtain the original roster
and date-matched development inventories for both studies before making
a claim about previously unseen families.

## Early folding

[Lesson 34](../../docs/cookbook/34_early_archive.md) uses
[Benchmark30](https://doi.org/10.3390/ijms27198914), Table 2 and
the authors' [archived files](https://github.com/sduhoulab/EFR-pathogenic/tree/65274f1b8a11c0c0ce97c08e94240541079a0419/data).
Use `Benchmark30.fasta`, `efoldmine_predictions.csv` and
`esm2_t30_predictions.csv`. The [reader](early_archive.py) pins
all three. Check identifiers, exact sequence, score range and label
agreement before comparing ranks. Count each tied pair as half.

Both files cover the same 3,398 positions across 30 proteins, including
482 positive labels. Mean within-protein AUROC was 0.804932 for
EFoldMine and 0.830830 for LMEFold. The latter was higher on 20 of
30 proteins. The means reproduce the rounded table values. The binary
labels belong to the original training population. The article reports
leave-one-out evaluation for LMEFold. No training history was recovered
from the score files. Its separate PF-HDX-EvalSet measures native-state
protection, so an independent early-annotation test remains open.

## Historical enzyme table

The [table reader](tim_table.py) checks [Sullivan et al.](https://doi.org/10.1016/j.jmb.2012.04.025)
against the [pinned XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC3578383.1/PMC3578383.1.xml).
Use `tim.xml` for [lesson 36](../../docs/cookbook/36_enzyme_table.md).
Exclude section headings and the mean entropy row. Keep 24 reported
rows including the reference, six DNE rows and five ND rows.
The reported difference agrees with the subtraction of printed
midpoints in 22 of 23 comparisons. For algoTIM, 67.2 minus 59.1
gives 8.1 K and the reported difference is 8.2 K. Retain both and
leave the reason open. The [two-case review](../../docs/cookbook/30_enzyme_review.md)
now identifies the stated buffer composition. The supplement could
not be verified through the publisher or PMC. Complete construct
identity and ionic strength remain unresolved.

## Component reviews

[Lesson 35](../../docs/cookbook/35_component_reviews.md) uses ModelMT
`756d0cb08d33a3b550be9ddc610906971b3739b0` and PeptideMT
`78d23bf627933ef0badee616319d4023610c42e4`. The first case starts
from the owner's invented DiffPepBuilder example. The lesson creates
a separate, pinned teaching copy with an interrupted attempt. Reopening
through `modelmt.experimental.open_report` gives one proposal, two
structure references and one failure. The two local links to 1TCD
are teaching assumptions. Removing the first withdraws only the
placement at group 5. Group 254 and the original report remain available.
A real model review needs verified artifacts, confidence axes and a
partner identity for any association claim.

The [PeptideMT reading](https://git.uibcdf.org/MolI/peptidemt/src/commit/78d23bf627933ef0badee616319d4023610c42e4/examples/mdm2_p53_review.py)
pins the original review sheet. Reopen the annotated snapshot through
the owner and retain the parent notes, labelled specimens and structures
separately. Its two candidate records have no evaluated sequences and
there are no run outputs. A product-level claim still requires an
identified complete product, its placements and an independent reading.

## Validation scope

The source checks used CPython 3.14.10 on Linux with pytest-receptor
1.2.2, ArgDigest `0.17.1+35.g6401c8d`, DepDigest `0.16.0+2.g00703b0`,
PyUnitWizard `0.29.8+1.g0185077`, MDTraj 1.11.2, Biopython 1.88 and
NetworkX 3.7. Use the [Recorda and MolSysMT revisions](../architecture.md#folding-review-record)
and the [component sources](#component-reviews) in a prepared checkout.
The targeted selection passed 124 checks. It includes nine lessons
and the command register.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_public_api.py tests/test_cookbook.py tests/test_family_fragment.py \
  devguide/evidence/test_{apomyoglobin,folding_recorda,caid_disorder,ddg_benchmark,metapredict_check,tim_family,reagent_example}.py \
  devguide/evidence/test_checkout_lessons.py::test_every_study_command_has_a_course_lesson \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[28_disorder_panel.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[29_stability_sources.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[30_enzyme_review.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[31_peptide_product.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[32_folding_record.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[33_family_archives.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[34_early_archive.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[35_component_reviews.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[36_enzyme_table.md]'
```

**Variant and group follow-up · 31 December 2026.** The same Linux source
setup passed a separate selection of 181 checks. Counts overlap the
earlier selection. [Lessons 37–39](../../docs/cookbook/README.md#benchmark-register)
use synthetic observations and the existing myoglobin sources.
The [recording review](../architecture.md#variant-review-records)
identifies the covered operations and input policy. Reproduce this
selection with Bash from the project root.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_{proteoform_ddg,proteoforms,variant_effects,folding_forms,properties,public_api,cookbook}.py \
  devguide/evidence/test_{variant_context,proteoform_maps,proteoform_measurements,form_review,folding_review,apomyoglobin,myoglobin_contrasts,ww_substitution,folding_recorda}.py \
  devguide/evidence/test_checkout_lessons.py::test_every_study_command_has_a_course_lesson \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[19_proteoforms.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[21_proteoform_ddg.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[22_folding_context.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[23_myoglobin_contrasts.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[32_folding_record.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[37_feature_sites.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[39_folding_group.md]'
```

Check the [package workflow](../../.github/workflows/ci.yml) in an
isolated environment during an [operator-confirmed Ixtlilton turn](https://git.uibcdf.org/MolI/MolI-Infraestructura/src/branch/main/operations/ixtlilton-local-ci.md).
Use the operator's transient service and agreed wall time. First check
the actual interpreter, resource limits and package origins. Run the
installed tests from outside the source tree, then run the full
checkout suite with the study inputs available. Record skipped cases
and inspect a journal from the installed provider separately.

```bash
python -m pip install --no-deps --no-build-isolation .
python -P -c 'import proteinmt; print(proteinmt.__file__)'
python -P -m pytest --receptor=llm tests
python -m pytest --receptor=llm
```

The [fixed CPU study](metapredict_check.md#environment) specifies the
separate V3 provider environment. The explicit panel call stopped at
DepDigest because metapredict 3.1.1 was absent. In the coordinated
turn, verify the supplied sources and checkpoint and run the following
in distinct processes from the checkout with local inputs available.

```bash
python -B -m devguide.evidence.metapredict_check
python -B -c 'from devguide.evidence.disorder_panel import replay; print(replay("disorder_pdb.fasta", "predictions.zip", installed=True))'
```

## Suite inventory

The [central graph](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/a358ab04ea8a9d37a8ba3da87a463a090b5315fa/suite.toml)
reported seven findings on both the preceding manifest and this one.
The package policy checker passed. The owner can retire the
missing-only exception and record the following edges with immutable
evidence from the reviewed `pyproject.toml`.

| Provider | Kind | Optional | Extras |
| --- | --- | --- | --- |
| argdigest | runtime | false | |
| depdigest | runtime | false | |
| molsysmt | runtime | true | structure |
| pyunitwizard | runtime | true | quantities, structure |
| pyunitwizard | test-tooling | true | test |
| pytest-receptor | test-tooling | true | test |

Recorda is an optional MolI provider outside the registered member graph.
The [Recorda inventory](https://git.uibcdf.org/MolI/MolSysSuite/src/branch/main/devguide/recorda_reviews.toml)
still says deferred at the checked central revision. Review the folding,
proteoform and paired-observation operations together for source status
once the component revision and central evidence are available.

**Later on 31 December.** The [coordinated run](installed_review.md)
completed the installation and both CPU checks. The earlier first CPU
command without `--installed` only prints the archived hashes. For a
real control use `python -B -m devguide.evidence.metapredict_check --installed`.
The [recording review](../architecture.md#comparison-and-design-records)
now covers seven operations with installed evidence. A local proposal
for the six graph edges, exception removal and updated review inventory
passed dependency and governance checks on an isolated copy. Applying
the proposal remains with the central owner.
