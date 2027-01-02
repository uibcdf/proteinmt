# Functional claims on a characterized protein

**1 January 2027 · [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).**
The tests use molecular inputs from the earlier studies and illustrative
functional questions, observations, scores and labels. The original
records provide the only directions used by the assessment.
[Plan](../implementation_plan.md#ten-milestones-for-functional-context)

## Two contexts on a fragment

The source interval spans 12 positions, 251–262 in one-based numbering.
The 5IP4 construct retains ten positions, 81–90 in zero-based numbering.
Chain D represents three and chain E represents seven. The second
UniProt annotation overlaps all ten. The second Pfam annotation
overlaps seven. [Original input register](dcx_domains.md#inputs-and-reuse)

The two questions in lesson 65 share the term, release and interval.
Only the first matches the context of the positive record. One original
record appears in two assessments. The first source status is supported
and the second is untested. Both subject statuses are unknown because
the original claim concerns another form. [Worked example](../../docs/cookbook/65_claim_coverage.md)

Check the effect of exhausting the alignment budget. The original
source status survives. The position list, domain overlap and
represented counts become unavailable. An agreed interval with no
identical positions has zero coverage. [Controls](test_functional_annotation.py)

## Saved scores and selected positions

The illustrative profile supplies six scores on the reference, five
inside the claim. Chain D represents one of those five and E represents
all five. The selection contains five distinct groups covering four
positions. Positions 83 and 84 have scores. Position 83 has an explicit
zero. Position 81 was unscored and position 82 was excluded from the
input. The run around group 296 has one score at position 80, outside
the question. Its selected overlap contains no scored position.
[Profile exercise](../../docs/cookbook/66_claim_profiles.md)

Trp-Cage structure 0 includes group 4 in the moving selection.
Structures 1 and 2 omit it. The complete run in structure 0 includes
six positions with both a score and a label. Three carry positive labels.
The hypothetical claim covers only position 4. A repeat of structure 0
adds no observation. [Model exercise](../../docs/cookbook/67_claim_frames.md)

## Run the controls

Use Linux x86-64, CPython 3.14.10, pytest-receptor 1.2.2, MolSysMT
`7e81962b14c2b3ce6fd454fd4350f61df6afb2ab` and Recorda
`90017534c0d4019111f143f5b25c0301a901bb5a`. Run the following
selections serially with one native thread and private temporary
directories for the journal, caches and test outputs.
[Provider setup and native extension](profile_support.md#run-the-controls)

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_function.py \
  devguide/evidence/test_functional_annotation.py \
  devguide/evidence/test_profile_placement.py \
  tests/test_family_intervals.py

python -B -m pytest --receptor=llm -p no:cacheprovider \
  devguide/evidence/test_structural_profiles.py \
  devguide/evidence/test_dcx_domains.py \
  devguide/evidence/test_myoglobin_family.py \
  -k \
  'not real_disorder_panel and not replay_benchmark'

python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_public_api.py \
  tests/test_import.py \
  tests/test_reporting_protocol.py \
  tests/test_cookbook.py \
  devguide/evidence/test_checkout_lessons.py::test_every_study_command_has_a_course_lesson \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[65_claim_coverage.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[66_claim_profiles.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[67_claim_frames.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[10_function.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[47_profile_copies.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[62_domain_context.md]'
```

The selections passed 40, 19 and 38 tests, for 97 distinct cases.
Two external archive tests were deselected. An early run detected
the reuse of one illustrative ID for two different records. Giving
the second record its own ID restored the intended comparison.
The [recording checks](../architecture.md#functional-evidence-records)
cover filtered inputs, one-pass evidence, an unresolved alignment
and rejection of a duplicate hypothesis.

Isolated imports on CPython 3.12.12 and 3.14.10 resolved annotations
for 40 functions, 155 public types and 281 public methods or properties.
The 59 Python files in the package gave SHA-256
`f7c5d4eb4bd16ae55e60727b2cdc8ef1e15ec3149f32c2a03a0cb209123730e4`
using the following command.

```bash
find proteinmt -type f -name '*.py' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum | sha256sum
```

The independent assessment still needs original functional observations
with documented context, vocabulary and effective inputs. The full suite,
installed checks and central review of the recording inventory remain open.
