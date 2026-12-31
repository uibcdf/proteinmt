# Which positions contribute to a comparison?

**31 December 2026 · [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).**
[Lessons 46–50](../../docs/cookbook/README.md#benchmark-register) connect
a saved profile, a loaded protein and a comparison across proteins.
Reproduce the controls before using a different source. The package
reads supplied scores. It does not fit or execute the archived methods.

## What to count

A submitted position can have no score. A scored position can lack a
label. A labelled position can fail the method's applicability check.
For AUROC, use only the common positions, and require both classes
within the same protein. A label correction can change the statistic
even when no method value changes. The [revision example](../../docs/cookbook/46_label_revision.md)
withdraws two labels and loses one previously common position. Another
position stays eligible but changes class. The [public tests](../../tests/test_profile_support.py)
restore the first version, check an absent class and reject a different
experimental preparation.

A molecular selection has a separate denominator. Use the ordered
maps from `project_family_environment`. A group means a residue in
the protein. Count distinct reference positions when reading the
same profile on multiple copies. Preserve the selected groups and
the full structural region even if correspondence is unavailable.

| Control | Observation | Limitation |
| --- | --- | --- |
| [5IP4](../../docs/cookbook/47_profile_copies.md) | The two chains have 80 and 84 identical pairs on 91 positions. Six requested entries describe five groups, four positions and two scored positions. | Scores are illustrative. One position has a gap on one copy and an identical pair on the other. |
| [Trp-Cage](../../docs/cookbook/48_profile_frames.md) | Model indices 1 and 0 have six and seven groups in the respective regions around group 4. Both regions have six scores. A moving selection includes that anchor in one of three distinct frames. | A repeated frame and a changing selection add no new sequence data. |
| [Myoglobin](../../docs/cookbook/50_archive_context.md) | Benchmark30 key `1mbc` agrees at all 153 positions with the numbering reference used on loaded 1MBO. Of three selected groups, only one has a column in the supplied Pfam fragment. | The equally long `1ymb` entry fails exact sequence agreement. The [apo pulse records](myoglobin_family.md) keep their original assay and form. |

The [molecular checks](test_structural_profiles.py) also withhold
placements for substitutions, unresolved symbols and a stopped alignment.
The [5IP4 checks](test_profile_placement.py) reject a changed group axis
and preserve the distinction between a gap and an unselected match.

## Sensitivity to the protein inventory

The [CAID3 reader](family_archives.py) applies the direct-input alphabet
from [lesson 28](../../docs/cookbook/28_disorder_panel.md) to the original
reference. It keeps 318 of 319 proteins, with 99,118 common binary
positions. Of these proteins, 86 carry one class only. All 318 have
distinct sequence strings. Of 289 annotated proteins, 222 contribute
to a paired AUROC. The frozen annotations connect the 289 proteins in
228 blocks. Only 181 blocks have evaluable data.

The baseline is the archived AIUPred submission. The difference is
archived Metapredict-v3 minus AIUPred on the same within-protein
positions. Compute the mean for each protein first. For equal block
weight, average within a block before averaging across blocks. Vary
the summary by omitting each contributing unit once. Keep all graph
links fixed, including those from proteins without an AUROC.

| Population and weight | Units | AIUPred | Metapredict-v3 | Difference | Range after one omission |
| --- | ---: | ---: | ---: | ---: | --- |
| All evaluable proteins | 232 | 0.812201 | 0.880369 | 0.068168 | 0.064139 to 0.071275 |
| Annotated evaluable proteins | 222 | 0.812907 | 0.881845 | 0.068938 | 0.064730 to 0.072189 |
| Equal connected blocks | 181 | 0.810624 | 0.879959 | 0.069335 | 0.064171 to 0.073329 |

The change from the first to second row comes from dropping ten
evaluable proteins without family assignments. The next change comes
from reweighting. No single omission reverses the sign here. These
ranges describe sensitivity to the submitted panel. They are neither
confidence intervals nor validation on unseen proteins.

The separate [Benchmark30 reader](early_archive.py) gives AUROC means
0.804932 for EFoldMine and 0.830830 for LMEFold on 30 proteins and
3,398 positions. Of these, 482 have a positive label. Omitting one
protein at a time gives a mean difference from 0.020986 to 0.031551,
reproducing the [earlier archive calculation](combined_studies.md).
The label source overlaps a development population. No independent
test or new biological measurement follows from the replay.

The [S461 crosswalk](s461_pfam.tsv) still has two unassigned entries
and 38 annotated blocks. This run checked membership only. The
[historical discrepancy](combined_studies.md#s669-metrics) and original
44-family roster remain open. The [split lesson](../../docs/cookbook/49_family_panel.md)
checks a declared inventory with a bridge and a repeated sequence.
An unknown development set and an observed empty intersection are
different outcomes. The method also cannot identify distant relatives.

## Run the controls

Use the [development environment](../../devtools/conda-envs/development_env.yaml)
with Recorda for the capture checks. This source review used Linux
x86-64, Python 3.14.10, pytest 9.2.0, pytest-receptor 1.2.2, MDTraj
1.11.2, Biopython 1.88 and NetworkX 3.7. The supporting libraries and
the Praxis, PeptideMT, ModelMT and Recorda revisions followed the
[previous environment](installed_review.md#environment-and-artifacts).
Recorda was loaded from the pinned source. The MolSysMT source was
`7e81962b14c2b3ce6fd454fd4350f61df6afb2ab` with the owner's extension
built from `e8fd6f80155fdb6241a5c09794193b612ad808ff`, SHA-256
`2f910d7d5a0fd1db066c0485a58c9fb8e27285fbc730daed209597ebf2d1e86a`.
Use clean provider sources. Keep native threads at one and supply
private temporary directories for journals, caches and pytest files.

Use the original [CAID3 inputs](caid_disorder.md#inputs) named
`disorder_pdb.fasta` and `predictions.zip`, and the three
[Benchmark30 files](follow_up.md#early-folding) named `Benchmark30.fasta`,
`efoldmine_predictions.csv` and `esm2_t30_predictions.csv`. Set
`PROTEINMT_PROFILE_DATA` to their parent directory. The readers verify
all five hashes and both [family crosswalks](follow_up.md#family-annotations).
Without the variable the two external archive tests skip and lesson
50 runs its local section alone. No data files enter the package.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_import.py \
  tests/test_public_api.py \
  tests/test_profile_support.py \
  tests/test_position_profile.py \
  tests/test_comparisons.py \
  tests/test_cookbook.py \
  tests/test_family_fragment.py \
  tests/test_family_intervals.py \
  tests/test_reporting_protocol.py \
  devguide/evidence/test_caid_disorder.py \
  devguide/evidence/test_combined_studies.py::test_archive_statistics_preserve_zero_and_unlabelled_rows \
  devguide/evidence/test_combined_studies.py::test_early_archive_scale_is_stricter_than_arbitrary_saved_scores \
  devguide/evidence/test_structural_profiles.py \
  devguide/evidence/test_profile_placement.py \
  devguide/evidence/test_family_environment.py \
  devguide/evidence/test_folding_review.py \
  devguide/evidence/test_family_profile.py \
  devguide/evidence/test_checkout_lessons.py::test_every_study_command_has_a_course_lesson \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[11_position_profile.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[33_family_archives.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[34_early_archive.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[47_profile_copies.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[48_profile_frames.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[50_archive_context.md]'
```

Use the package tree digest to identify the exact source tested before
commit. From the checkout run the following with Bash and GNU coreutils.

```bash
find proteinmt -type f -name '*.py' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum | sha256sum
```

The 48 Python files gave
`5afe49768ae2c87f8a731dfb345901f6fd7b0d9ce4d7ec0b46aec657f6456c06`.
The selection above passed all 208 tests in 42.78 seconds, including
all five new lessons with the external inputs available. The checks
reopened Recorda operations with filtering, a nested comparison and
a rejected partition. Separate isolated Python 3.12.12 and 3.14.10
checks resolved annotations for 30 operations, 122 public types and
179 public methods or properties without loading optional providers.
Ruff and the developer guide index check passed. This was a targeted
source run. The earlier 740-test run covered a different revision.
See the [recording review](../architecture.md#position-evidence-records)
for policy boundaries and the outstanding installed checks. A first
pass from another scientist, full package validation and the central
registry review are separate milestones.
