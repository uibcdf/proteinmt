# What supports an exposure or assay comparison?

**31 December 2026 · [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).**
The [ten milestones](../implementation_plan.md#ten-milestones-for-biophysical-characterization)
start with existing measurements. MolSysMT owns molecular selections,
the chemical and structural assessments, areas and sequence correspondence.
ProteinMT identifies the contributing groups and compares supplied records
on their declared axes. No new molecular operation or database lookup
is required.

## From one residue to a region

Use the [181L and 1L2Y inputs](structural_evidence.md#what-the-structural-summaries-count)
and the pinned loaders in [region_example.py](region_example.py) and
[series_example.py](series_example.py). The reference areas come from
the [previous exposure study](phi_exposure.md#independent-review-material).
The checkout supplies the table in square angstroms and asks MolSysMT
to translate the one-letter codes to group names.

| Input and scope | Observation | Interpretation |
| --- | --- | --- |
| [181L](../../docs/cookbook/56_protein_exposure.md), groups 9, 4, 9 and 301 | Two distinct amino acids have 0 and 0.34993 nm². The complete run totals 1.74821 nm². | Keep water in the molecular context. Count the repeated residue once. |
| Same selection, ASP and GLU reference areas only | The two ratios average 0.078459. All nine groups in the run have measured areas. Only a subset has a matching scale entry. | Inspect the denominator for each statistic. |
| [Trp-Cage](../../docs/cookbook/57_model_exposure.md), Gln5, indices 2, 1 and 2 | Two contributing frames give a relative range of 0.402507 to 0.646038. Area at index 2 minus index 1 is −0.54794 nm². | Helix boundaries agree. Repeating a model leaves the range unchanged. |
| Moving selection at indices 1 and 0 | Group 4 enters only at index 0. | Keep that observation in its profile and exclude it from the paired difference. |

The [synthetic scope tests](../../tests/test_structure_summary.py)
hold out a heavy atom, introduce a 1.25 ratio, change state, and
exercise absent or dimensionally incorrect scale values. The complete
scope total requires every residue. The paired total uses eligible
common positions, whose identities are available with the result.

## Restrict the comparison to documented coordinates

Use the [five 1TCD source records](structural_evidence.md#reference-deposit-and-group-axes)
and the [same original files](coordinate_history.py).
[Lesson 58](../../docs/cookbook/58_copy_exposure.md) pairs A and B
using the original molecular projection. The selected group pairs
are 5 with 254 and 0 with 249. B group 248 has no partner.
Requiring an explicit observation in both copies retains only 5 with
254. The A minus B relative difference there is about 0.003901 using
129 Å² for alanine. Group 254 has a measured zero. Reversing the copies
reverses the difference. A synthetic conflicting record at group 5
removes the last eligible pair. None of these changes remove an atom
from the original calculation.

A supplied record identifies a specific claim about the loaded revision.
An ATOM line for a Cα cannot certify the entire residue. The filter
is meaningful only to the extent that the supplied evidence establishes
the user's question.

## Reproduce an earlier control

[Lesson 27](../../docs/cookbook/27_relative_exposure.md) now obtains
its 20-frame ranges from `ExposureProfile`. The [original counts](phi_exposure.md#results)
remain the expected answers. The 25-position and 20-position WW
comparisons recovered 177 and 109 overlapping relative exposure ranges,
respectively. The independent CAfn2 table still uses the percentages
printed by that study. This is a numerical regression on the same inputs.
A second reference calculation on the same atom inventory and a blinded
reader remain outstanding.

## Keep the assay with its specimen

The [solubility exercise](../../docs/cookbook/59_property_series.md)
uses synthetic measurements. A common reference gives one point, one
upper bound and one withheld difference. The point difference is
0.2 mM, with standard uncertainty 0.05 mM under an explicitly supplied
zero correlation. Changing pH prevents the third subtraction.
[Table checks](../../tests/test_properties.py) also exercise unpaired
readings, limits, original units, a missing observation, unknown conditions
and non-default PyUnitWizard settings.

The [myoglobin exercise](../../docs/cookbook/60_property_context.md)
uses the WT midpoint and specimen declaration in the [existing transcription](myoglobin_contrasts.md#what-was-transcribed).
The reported 82.2 °C converts to 355.35 K. The extra digit comes from the
unit conversion. The table alone leaves the experimental sequence open.
This prevents attaching the thermal reading to the 1MBO projection.
The [reported apo experiment and oxy structure](myoglobin_family.md#inputs-and-provenance)
share their declared sequence but differ in chemical state and leave
processing unresolved. The whole-protein inventory remains empty in
that example. The three pulse records retain their own resolution.

## Run the controls

Use the [source setup](profile_support.md#run-the-controls) on Linux
x86-64 with CPython 3.14.10 and pytest-receptor 1.2.2. This run used
clean source copies of MolSysMT `7e81962b14c2b3ce6fd454fd4350f61df6afb2ab`
and Recorda `90017534c0d4019111f143f5b25c0301a901bb5a` with the
[previous native extension](structural_evidence.md#run-the-controls).
The five new lessons and the earlier WW calculation use local inputs.
Run the selections sequentially with one native thread and private
temporary directories for journals, caches and pytest files.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_properties.py \
  tests/test_design_properties.py \
  tests/test_design.py \
  tests/test_peptide_product.py \
  tests/test_variant_effects.py \
  tests/test_structure_summary.py \
  tests/test_coordinate_evidence.py \
  tests/test_family_fragment.py

python -B -m pytest --receptor=llm -p no:cacheprovider \
  devguide/evidence/test_profile_placement.py \
  devguide/evidence/test_family_environment.py \
  devguide/evidence/test_coordinate_history.py \
  devguide/evidence/test_myoglobin_family.py \
  devguide/evidence/test_myoglobin_contrasts.py \
  devguide/evidence/test_folding_review.py

python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_import.py \
  tests/test_public_api.py \
  tests/test_reporting_protocol.py \
  tests/test_cookbook.py \
  devguide/evidence/test_checkout_lessons.py::test_every_study_command_has_a_course_lesson \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[56_protein_exposure.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[57_model_exposure.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[58_copy_exposure.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[60_property_context.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[27_relative_exposure.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[23_myoglobin_contrasts.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[55_protection_context.md]'
```

The three selections passed 120, 57 and 39 tests, respectively.
The 216 cases include executable lessons, API coverage and journal
reopening. During development a shared condition diagnostic lost an
underscore in a consumer. Its original name was restored. A new
top-level provider import also broke isolated imports. The lazy
boundary is covered by the [public contract](../../tests/test_public_api.py).
CPython 3.12.12 and 3.14.10 resolved annotations for 38 functions, 145
public records and 245 public methods or properties in isolation.

The 56 Python source files in the package produced SHA-256
`9a7856b0253365642324be6eeef7807858d025d3d7733445f2d5418deb37559f`
using the command below.

```bash
find proteinmt -type f -name '*.py' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum | sha256sum
```

The [five additional recording decisions](../architecture.md#biophysical-review-records)
have targeted source evidence. The coordinated full suite, installed
artifacts, central registration of these decisions and independent
scientific review remain open.
