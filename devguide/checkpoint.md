# Development checkpoint · 1 January 2027

Resume from `main` in the ProteinMT Forgejo repository. On 1 January
2027, `main` advanced to `7acfae0c4fa6c77ae61adc73e2c65766049a31b7`
with the 29 commits from `work/proteinmt-1-scientific-api`. That
checkpoint includes the shared input register. The scientific source
tested at this pause was `2df1b03ff5349569b7c92a19caee7e3e4fd46ea5`.
Use the actual checkout SHA for the next validation run. The full
suite, installed checks and distribution review remain open.
[ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1) · [Implementation plan](implementation_plan.md)

## What works

The experimental API exposes 40 functions across six namespaces.
Twenty-three support optional Recorda capture. The course has 67
lessons. Start with a loaded MolSysMT system and a declared form.
For a joint review, build one `FamilyEnvironment`, pass it to
`biophysics.characterize_protein` and reuse it for claims and saved
profiles. A family alignment is optional. Preserve the original
reference, copy, frame and measurement axes. MolSysMT owns molecular
operations. Sabueso owns retrieval. ProteinMT interprets the supplied
protein evidence. [API](../docs/api.md) · [Course](../docs/cookbook/README.md) · [Responsibilities](boundaries.md)

| Source revision | Question and course coverage | Evidence |
| --- | --- | --- |
| `448ab9c` | Earlier package through lesson 45. | [Linux source and installed checks](evidence/installed_review.md) |
| `c717401` | Which positions and family groups support a comparison? Lessons 46–50. | [208 targeted tests](evidence/profile_support.md) |
| `56d3abd` | What is represented in each copy and what is known about coordinate origin? Lessons 51–55. | [220 targeted tests](evidence/structural_evidence.md) |
| `1f29bec` | Which areas and measurements can be compared? Lessons 56–60. | [216 targeted tests](evidence/biophysical_review.md) |
| `f35b129` | Which domains, family columns and experiments reach a position? Lessons 61–64. | [139 targeted tests](evidence/protein_context.md) |
| `2df1b03` | Which functional claims share evidence and what profile support remains? Lessons 65–67. | [97 targeted tests](evidence/functional_context.md) |

The selections overlap. The functional study excluded two external
archive tests. The [separate replay](#checkpoint-verification) covers
both. The earlier 740-test source run and the 199 installed package
checks apply to `448ab9c`. The later operations still need a complete
run and installed checks. The last functional examples use illustrative
claims and scores. [Recording inventory](architecture.md#functional-evidence-records)

## Resume the checks

1. Verify the branch and revision with `git status -sb` and
   `git rev-parse HEAD`. Read the contributor instructions and confirm
   the actual provider origins. The recent studies used CPython 3.14.10,
   pytest-receptor 1.2.2, MolSysMT `7e81962b14c2b3ce6fd454fd4350f61df6afb2ab`
   and Recorda `90017534c0d4019111f143f5b25c0301a901bb5a`. Match the
   native extension and other sources before repeating a study.
   [Provider pins](evidence/profile_support.md#run-the-controls)
2. Verify the shared files below. Keep temporary outputs and journals
   private. Reproduce individual studies with their recorded selections.
   For the next complete run, use a coordinated Ixtlilton turn with a
   confirmed end time, enforced limits and a single native thread per
   library. [Site procedure](https://git.uibcdf.org/MolI/MolI-Infraestructura/src/branch/main/operations/ixtlilton-local-ci.md) · [Turn register](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/1)
3. Run the full source suite in the development profile. Build the
   package in an isolated directory, verify import origins and rerun
   the installed tests. Include the new recording operations, the
   complete course and the external cases. Record the exact SHA,
   environment, commands, outcomes, warnings and skips on ProteinMT #1.
   [Earlier procedure](evidence/installed_review.md#reproduce-the-installed-checks)

## Shared inputs on Ixtlilton

Store external development data under `/fast_data_2/MolI/<repository>/local_data`
using the Forgejo repository name. The checkout contains the small
tracked fixtures. The three P52270 files belong to the Sabueso capture.
Use the existing copy and verify it against the ModelMT record.
[Site layout](https://git.uibcdf.org/MolI/MolI-git/src/commit/626498db889ae961642cfb853cf9c31e0df778bd/devguide/entornos/uibcdf/README.md#datos-de-desarrollo-compartidos) · [Capture](https://git.uibcdf.org/MolI/modelmt/src/commit/756d0cb08d33a3b550be9ddc610906971b3739b0/devguide/evidence/README.md)

From the checkout root, verify the [input register](evidence/checkpoint_inputs.sha256)
before setting the optional directories. The paths are relative to the
shared root. The studies also check their own digests.

```bash
set -eu
manifest="$PWD/devguide/evidence/checkpoint_inputs.sha256"
root=/fast_data_2/MolI
(cd "$root" && sha256sum -c "$manifest")
export PROTEINMT_PROFILE_DATA="$root/proteinmt/local_data/validation/20270101"
export PROTEINMT_VALIDATION_DATA="$PROTEINMT_PROFILE_DATA"
export PROTEINMT_AF_CAPTURE="$root/sabueso/local_data/validation/prediction-confidence-164-20261211"
```

The profile controls use CAID3 and Benchmark30. The combined studies
also use the TIM XML, S669 CSV, ENA record and P52270 capture.
The S461 CSV supports the separate archive exercise. A missing input
requires a documented exclusion or recovery from its pinned source.
[Profile inputs](evidence/profile_support.md#run-the-controls) · [Combined studies](evidence/combined_studies.md#reproduction) · [Stability archives](evidence/ddg_benchmark.md#archive-identity)

The original Git LFS route returned HTTP 404 for both stability tables.
The copies from the successor archive matched the recorded byte lengths
and SHA-256 values. [Successor archive](https://github.com/skalyaanamoorthy/PSLMs/tree/700e1599105fb6157215aefc8ac5681b76769caa/data/external_datasets)

## Checkpoint verification

**1 January 2027.** All twelve files matched the register. Nine are in
the ProteinMT data directory and three remain in the Sabueso capture.
The separate replay used `2df1b03` on Linux x86-64 with CPython 3.14.10
and pytest-receptor 1.2.2. It used the source pins above, including
Sabueso `c9b40abf86628f7960737bc3fce085057751261d`. The five tests
passed without skips. The guide and public API checks passed 31 tests.
Ruff, the reporting indexes and the MolSysSuite repository check passed.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  devguide/evidence/test_structural_profiles.py::test_real_disorder_panel_keeps_one_class_and_missing_annotations \
  devguide/evidence/test_structural_profiles.py::test_replay_benchmark_and_project_onto_a_different_specimen \
  devguide/evidence/test_combined_studies.py::test_local_deposit_axes_and_rejection \
  devguide/evidence/test_combined_studies.py::test_pinned_source_replays \
  devguide/evidence/test_combined_studies.py::test_historical_peptide_ion_and_fluorescence_reading

python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_reporting_protocol.py tests/test_public_api.py tests/test_cookbook.py \
  devguide/evidence/test_checkout_lessons.py::test_every_study_command_has_a_course_lesson
python -B devtools/devguide_index.py --check
ruff check --no-cache .
ruff format --no-cache --check .
```

## Decisions still open

- **Independent reading.** Give a second researcher the blank packet
  before the worked answers. Record disagreements and the steps that
  required manual interpretation. [Lesson 45](../docs/cookbook/45_reader_packet.md)
- **Structural evidence.** Seek a documented reconstruction, a verified
  biological boundary and independent area measurements on the same
  atom inventory. [Structural study](evidence/structural_evidence.md)
- **Experiments and prediction.** Obtain timed folding labels, explicit
  assay conditions and a functional study with known inputs and vocabulary.
  Keep the DDGun discrepancy, the S461 family roster, the TIM midpoint
  and development membership open. [Scientific decisions](implementation_plan.md#current-decisions-on-the-ten-milestones)
- **Suite coordination.** Reconcile the manifest and the 23 recording
  boundaries with MolSysSuite. The seven earlier installed recording
  checks leave sixteen additional boundaries to exercise. Confirm the
  current owner decisions before changing registry status.
  [Admission](https://git.uibcdf.org/MolI/MolSysSuite/issues/149) · [Recorda](https://git.uibcdf.org/MolI/MolSysSuite/issues/139)

The next engineering step is the coordinated source and installed
validation. The independent reading can proceed in parallel.
