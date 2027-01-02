# Integrated protein characterization

**1 January 2027 · [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).**
Use the same molecular projection throughout. The four exercises check
how to move from a loaded group to evidence on a reference sequence and
back to the selected copies. The independent reader should first complete
the original exercise. [Plan](../implementation_plan.md#ten-milestones-for-integrated-protein-characterization) · [Reader packet](../../docs/cookbook/45_reader_packet.md)

## Evidence and scope

| Case | Expected observation | Independent input register |
| --- | --- | --- |
| [1TCD](../../docs/cookbook/61_protein_context.md) | Five distinct groups represent three positions. Groups 254 and 5 share position 6, family position 2 and column 88. The frequency changes from 1/8 to 1/7 under the illustrative grouping. | [PDB and BinaryCIF](structural_evidence.md#reference-deposit-and-group-axes) · [Panel](tim_family.md#source-and-scope) |
| [5IP4](../../docs/cookbook/62_domain_context.md) | The two selected positions fall within both second-domain annotations. The 81 supported UniProt positions have 74 and 78 represented groups. The 60 supported Pfam positions have 56 and 60. | [Domain sources](dcx_domains.md) |
| [Trp-Cage](../../docs/cookbook/63_moving_context.md) | Structures 1, 0 and 2 each appear once. The run at group 4 in structure 0 includes seven positions. Group 4 is outside the selection in structure 1. | [Model loader](series_example.py) |
| [Myoglobin](../../docs/cookbook/64_assay_context.md) | All 18 positions of the Val66 helix have a family frequency. One carries the supplied amide measurement. The oxy structure and apo experiment differ in chemical state. | [Specimen and alignment](myoglobin_family.md#inputs-and-provenance) |

The 1TCD exposure filter uses the five supplied coordinate records.
The region at group 5 has one eligible area among five groups. A
coordinate record gives the stated evidence at its own resolution.
The two 5IP4 annotations have separate boundaries. Both retain the
same subject axis. The first UniProt interval has zero coverage on
the construct. A deliberately limited alignment leaves the second
interval unresolved. [Counterexamples](test_dcx_domains.py)

The synthetic two-copy exercise attaches one interval to positions 4
through 6 and preserves its identity in both copies. Position 5 has
a separate Φ record and a reported energy for another pair. The
complete reference survives even an empty molecular selection. A
substitution, unresolved letter or exhausted mapping budget leaves
the corresponding loaded group without a supported source position.
[Interval checks](test_folding_review.py) · [Mapping checks](test_structural_profiles.py)

## Run the controls

Use the previous source setup on Linux x86-64 with CPython 3.14.10,
pytest-receptor 1.2.2, MolSysMT `7e81962b14c2b3ce6fd454fd4350f61df6afb2ab`
and Recorda `90017534c0d4019111f143f5b25c0301a901bb5a`. The native
extension has SHA-256 `2f910d7d5a0fd1db066c0485a58c9fb8e27285fbc730daed209597ebf2d1e86a`.
Run the selections serially with a single native thread and private
temporary paths for the journal, caches and test files.
[Provider setup](profile_support.md#run-the-controls)

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  devguide/evidence/test_dcx_domains.py \
  devguide/evidence/test_myoglobin_family.py \
  devguide/evidence/test_structural_profiles.py \
  -k \
  'not real_disorder_panel and not replay_benchmark'

python -B -m pytest --receptor=llm -p no:cacheprovider \
  devguide/evidence/test_coordinate_history.py \
  devguide/evidence/test_folding_review.py \
  devguide/evidence/test_family_environment.py \
  tests/test_family_intervals.py \
  tests/test_structure_summary.py \
  tests/test_coordinate_evidence.py

python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_public_api.py \
  tests/test_import.py \
  tests/test_reporting_protocol.py \
  tests/test_cookbook.py \
  devguide/evidence/test_checkout_lessons.py::test_every_study_command_has_a_course_lesson \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[61_protein_context.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[62_domain_context.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[63_moving_context.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[64_assay_context.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[09_doublecortin.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[24_folding_regions.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[27_relative_exposure.md]'
```

The selections passed 19, 81 and 39 tests, for 139 distinct cases.
Two external archive tests were deselected. The recording controls
reopened the integrated result and its nested exposure and structural
summary. Supplying a prepared exposure yielded one operation under
input filtering. Isolated CPython 3.12.12 and 3.14.10 imports resolved
annotations for 39 functions, 150 types and 263 public methods or
properties. The 58 package source files gave SHA-256
`af79cd227c35728dadfaf7859909c31d6a088ebaa94bc5d0ea63e2012c3a6e1b`
with this command.

```bash
find proteinmt -type f -name '*.py' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum | sha256sum
```

These are targeted source checks. Independent scientific review,
the coordinated full suite, installed validation and central recording
review remain open. [Recording inventory](../architecture.md#integrated-characterization-records)
