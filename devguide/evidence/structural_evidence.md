# Which residues and coordinates support this interpretation?

**31 December 2026 · [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).**
The [ten milestones](../implementation_plan.md#ten-milestones-for-structural-evidence)
follow one loaded protein from a structural selection through an
experimental interval. [Lessons 51–55](../../docs/cookbook/README.md#benchmark-register)
exercise the public API using local files. Preserve the independence
of the [first reader exercise](../../docs/cookbook/45_reader_packet.md)
by completing it before opening these answers.

## What the structural summaries count

Use the checked [181L files](region_example.py) with the
[chain lesson](../../docs/cookbook/51_structure_summary.md). Of four
requested entries, one is a repeat and one is water. Both distinct
amino acids have H assignments and share the same nine-residue run.
With the PDB read without missing bond inference, both H labels remain
and neither residue has a supported region. Coverage falls from 1 to 0.
The conditional helix fraction becomes undefined. The original reported
area at group 9 in the first file is zero. No missing-value rule should
discard that measurement.

The [Trp-Cage control](../../docs/cookbook/52_frame_changes.md) loads
[1L2Y](series_example.py) with bond inference. Structures 1 and 0 share
chemical state 0. Group 1 changes class. Group 4 changes the boundaries
of its run under the same assignment. Under the moving selection the
second observation of group 4 drops out and groups 2 and 3 have changes
of extent. The [unit controls](../../tests/test_structure_summary.py)
vary boundary certainty, state, amino acid membership and coverage
independently. These comparisons describe the requested frames without
estimating kinetics or populations.

## Reference, deposit and group axes

The [checkout helper](coordinate_history.py) verifies both original
documents supplied in the MolSysMT TcTIM example.

| Input | SHA-256 | Role |
| --- | --- | --- |
| `1tcd.pdb` | `6a67597ad4d07d36fad72c7059a80b2297dc1218291b06261cae1f072e3c204d` | SEQRES defines the 249-residue construct. Load structure 0 with bond inference. Read five explicit records independently of the correspondence. |
| `1tcd.bcif.gz` | `6f15f9412a97e38ffb01e0aec8ffa6016ac5d1ddf50042e0129583caf65be125` | The polymer scheme supplies label, PDB and author numbering. |

These documents describe the same deposit. They do not provide two
independent experiments. MolSysMT reads both, converts the sequence and
computes the correspondence on each complete protein path. The
[existing Pfam panel](tim_family.md#source-and-scope) covers 244
residues starting at construct position 4. The calculation retains its
eight samples regardless of how many copies the selection displays.
The test requests groups 254, 5, 248, 0, 249 and 5, then checks each
copy separately. PDB and author numbers are strings. All indices below
start at zero.

| Loaded chain | Reference position | PDB number | Author number | Group index | Explicit source |
| --- | --- | --- | --- | --- | --- |
| A, 0 | 0 | 3 | Absent | Gap | REMARK 465, SER A 3 |
| A, 0 | 1 | 4 | 4 | 0 | ATOM 2, LYS A 4 Cα |
| A, 0 | 6 | 9 | 9 | 5 | ATOM 42, ALA A 9 Cα |
| B, 1 | 0 | 3 | 3 | 248 | ATOM 1909, SER B 3 Cα |
| B, 1 | 6 | 9 | 9 | 254 | ATOM 1955, ALA B 9 Cα |

Both Ala9 groups reach Pfam column 88, with reference frequency 1/8.
The [numbering lesson](../../docs/cookbook/53_deposit_numbers.md)
also reads [5IP4](dcx_domains.py) without a family panel. At position 84
chain D has a gap and chain E reaches group 379. PDB SEQRES supplies
no author numbering. Synthetic edits to 1TCD exercise repeated numbers,
an insertion code, a fragment, a changed monomer and a code that
MolSysMT cannot project. A problem in one copy leaves the other usable.
The control checks the original molecular system after projection and
the group, atom, chain, coordinates, box, chemical state and unmodified
declaration after review.

## What a coordinate claim establishes

The test fixes five witnesses in the original PDB before consulting
the map. `observed` here means a Cα entry is present in the specified
coordinate document. This is residue-level evidence. It does not
certify all atoms, electron density or the preparation of another model.
A user must identify the actual loaded revision and check source
identity, chain conventions and the meaning of each claim.

The 498 declared positions include 497 identical pairs and one gap.
Without the records all 498 have unknown coordinate origin. With the
records, A has two observed, one unavailable and 246 unknown. B has two
observed and 247 unknown. The region spanning groups 4–8 contributes
one observation in the supplied excerpt. Four origins remain unknown.
The [correction exercise](../../docs/cookbook/54_coordinate_history.md)
introduces a fictional reconstruction at group 5. Removing it resolves
a conflict without affecting group 254. A genuine reconstruction still
needs an independently documented preparation.

[Val66 in myoglobin](../../docs/cookbook/55_protection_context.md)
uses the [original specimen and input register](myoglobin_family.md#inputs-and-provenance).
The one supplied 1MBO coordinate entry maps to the position of one apo
pulse probe. The other 17 positions in the oxy helix retain unknown
origins in the excerpt. The [two-copy interval control](test_folding_review.py)
covers positions 4 through 6 in both copies despite one selected
residue per copy. Neither exercise transfers protection to neighboring
amides or between chemical states.

## Run the controls

Use the [source environment](profile_support.md#run-the-controls)
on Linux x86-64 with CPython 3.14.10, pytest-receptor 1.2.2, MolSysMT
`7e81962b14c2b3ce6fd454fd4350f61df6afb2ab` and Recorda
`90017534c0d4019111f143f5b25c0301a901bb5a`. The native MolSysMT
extension has SHA-256 `2f910d7d5a0fd1db066c0485a58c9fb8e27285fbc730daed209597ebf2d1e86a`.
The declaration examples require the provider's
`topology.get_deposited_sequence`. Keep the journals, caches and
temporary test directories private and use one native thread.
Run the four selections separately. Two unrelated external archive
tests are excluded from the third selection.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  devguide/evidence/test_residue_environment.py \
  devguide/evidence/test_environment_series.py

python -B -m pytest --receptor=llm -p no:cacheprovider \
  devguide/evidence/test_profile_placement.py \
  devguide/evidence/test_family_environment.py \
  devguide/evidence/test_myoglobin_family.py \
  tests/test_family_fragment.py \
  devguide/evidence/test_residue_contacts.py \
  devguide/evidence/test_environment_comparison.py \
  devguide/evidence/test_tim_family.py

python -B -m pytest --receptor=llm -p no:cacheprovider \
  devguide/evidence/test_coordinate_history.py \
  devguide/evidence/test_folding_review.py \
  tests/test_coordinate_evidence.py \
  tests/test_structure_summary.py \
  devguide/evidence/test_structural_profiles.py \
  -k \
  'not real_disorder_panel and not replay_benchmark'

python -B -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_import.py \
  tests/test_public_api.py \
  tests/test_reporting_protocol.py \
  tests/test_position_profile.py \
  tests/test_family_intervals.py \
  tests/test_comparisons.py \
  tests/test_cookbook.py \
  devguide/evidence/test_checkout_lessons.py::test_every_study_command_has_a_course_lesson \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[51_structure_summary.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[52_frame_changes.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[53_deposit_numbers.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[54_coordinate_history.md]' \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[55_protection_context.md]'
```

A first combined regression run hit a 120-second limit after 36 of
59 cases. The smaller serial selections above cover those cases.
The final selections passed 26, 61, 56 and 77 tests respectively,
220 distinct cases including lessons 51–55. The [Recorda controls](../architecture.md#structural-evidence-records)
reopen all four operations and test policy filtering, an invalid
request and omitted iterator inputs. Isolated imports on CPython 3.12.12
and 3.14.10 resolved the annotations on 34 functions, 135 public types
and 215 public methods or properties. Fifteen functions expose optional
`return_recorda`.

For this run the 52 package source files gave
`36f02b6ac322e8f9922a0d90248ff929a7dee25b9e32b29c81ee897e9f426813`
with the following command.

```bash
find proteinmt -type f -name '*.py' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum | sha256sum
```

The checks were targeted source runs. The full suite and installed
artifacts require a separate coordinated turn. The [previous installation](installed_review.md)
predates these functions. Independent review, verification of biological
boundaries and central acceptance are still open.
