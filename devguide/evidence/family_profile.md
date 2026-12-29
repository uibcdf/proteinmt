# How much does a repeated sample change the result?

Run the [example](family_example.py) from the checkout with Python 3.11
or later. It needs only the standard library.

```bash
python -m devguide.evidence.family_example
```

The [five-column alignment](../protein_families_and_evolution.md#first-worked-example)
has two observations in column 1. C and S are tied. Repeat the first row
under a new occurrence ID while keeping its sample ID.

| Counting unit | C | S | Coverage | Most frequent | Fraction among observations |
| --- | --- | --- | --- | --- | --- |
| Each occurrence | 2 | 1 | 3/4 | C | 2/3 |
| Each sample | 1 | 1 | 2/3 | C and S | 1/2 |

The extra vote explains the change. Assigning the repeat a distinct sample
ID would preserve the majority under either rule. Sample IDs come from the
study. Identical letters alone do not establish a shared origin.

## Use a supplied alignment

The [implementation](../../proteinmt/family/_family_profile.py) accepts an iterable of
`AlignedRow(occurrence_id, aligned, sample_id=None)`. This example uses
the experimental [public interface](../../docs/api.md#family).

```python
from proteinmt.family import AlignedRow, get_conservation_profile

rows = [
    AlignedRow("r0", "AC-G-", "s0"),
    AlignedRow("r1", "A-DG-", "s1"),
    AlignedRow("r2", "ASD--", "s2"),
    AlignedRow("copy", "AC-G-", "s0"),
]
profile = get_conservation_profile(rows, reference="r0", count_by="sample")
assert not profile.issues
assert profile.reference_columns == (0, 1, 3)
assert profile.occurrence_columns[1].counts == {"C": 2, "S": 1}
assert profile.columns[1].counts == {"C": 1, "S": 1}
assert profile.reference_row == rows[0]
assert profile.reference_frequencies == (1, 1 / 2, None, 1, None)
assert profile.occurrence_reference_frequencies[1] == 2 / 3

column = profile.columns[1]
for row in profile.rows:
    print(row.occurrence_id, row.sample_id, row.aligned[column.index])
```

- Supply nonempty rows of equal width and unique, nonblank occurrence
  IDs. The reference names an occurrence, even when its sample is repeated.
  Invalid rows, duplicate IDs and missing references raise an error.
- The example accepts uppercase ASCII letters and `-`. It treats B, J, X
  and Z as unresolved and counts other letters literally. A gap occupies
  no reference position. An unresolved reference letter occupies one.
  Lowercase characters, spaces and alternative gap markers are rejected.
- Both axes start at zero. `reference_columns[p]` gives the original
  column of reference position `p`. The reverse is `column.reference_position`,
  which is `None` at a reference gap. All original columns remain available.
- `coverage` is `observed / requested`. Gaps and unresolved symbols
  contribute to the denominator. `most_frequent` includes every tie.
  With no resolved observations, coverage is zero, the tuple is empty
  and `most_frequent_fraction` is `None`.
- `reference_frequencies[i]` gives the share of resolved observations
  matching `reference_row.aligned[i]`. A reference gap or unresolved
  reference symbol leaves the value `None` even at a populated column.
  The named row participates under the same counting rule as every other row.
- The default is `count_by="occurrence"`. In sample mode all occurrences
  of one sample must agree across the full alignment. Missing or blank
  sample IDs and conflicting rows give `columns=None`. Inspect `issues`
  for affected occurrences. `reference_frequencies` is then also `None`.
  `occurrence_columns`, `occurrence_reference_frequencies` and `rows` stay available.
- To [compare conserved positions](../protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein),
  use `ranked_columns` before placement and `ranked_residues` after
  placement. Both require explicit minimum coverage and observation count.

## Using the MolSysMT FASTA reader

For **already aligned** FASTA text, the existing
[MolSysMT reader](../integration_with_molsyssuite.md#existing-routes-to-check-before-implementing)
preserves repeated headers. Assign the original record index within its
source before any reordering. Supply sample identities independently.
The example below additionally requires MolSysMT.

```python
import molsysmt as msm
from proteinmt.family import AlignedRow, get_conservation_profile

text = ">copy\nAC-G-\n>second\nA-DG-\n>third\nASD--\n>copy\nAC-G-\n"
source = msm.form.file_fasta.parse_records(text, source_label="study-1")
sample_ids = ("s0", "s1", "s2", "s0")
rows = []
for record in source["records"]:
    index = record["record_index"]
    rows.append(AlignedRow(f"study-1.{index}", record["sequence"], sample_ids[index]))

profile = get_conservation_profile(rows, reference="study-1.3", count_by="sample")
assert len(profile.rows) == 4
assert profile.reference_columns == (0, 1, 3)
assert profile.occurrence_columns[1].counts == {"C": 2, "S": 1}
assert profile.columns[1].counts == {"C": 1, "S": 1}
```

## Inspect coverage on a structure

This optional example uses the pentalanine demo in MolSysViewer. MolSysMT
maps the ungapped reference to the five selected groups. Column 2 is an
insertion, so group 3 corresponds to column 3. Keep `by_group` alongside
the view to recover counts and source columns when inspecting a group.

```python
import molsysmt as msm
import molsysviewer as msv
from proteinmt.family import AlignedRow, get_conservation_profile

rows = [AlignedRow("ref", "AA-AAA"), AlignedRow("other", "A-AA--")]
profile = get_conservation_profile(rows, reference="ref")
view = msv.demo["pentalanine"]
reference = profile.reference_row
ref = "".join(reference.aligned[i] for i in profile.reference_columns)
match = msm.topology.get_invariant_sequence_pairs(
    ref, view.molsys, reference_selection=[1, 2, 3, 4, 5]
)
assert match["status"] == "evaluated"
by_group = {
    group: profile.columns[profile.reference_columns[pos]]
    for pos, group in match["identical_group_pairs"]
}
groups = sorted(by_group)
assert groups == [1, 2, 3, 4, 5]
assert [by_group[g].index for g in groups] == [0, 1, 3, 4, 5]
region = view.regions.add(selection=f"group_index in {groups}", tag="coverage")
region.set_color_by_values(
    [by_group[g].coverage for g in groups],
    element="group",
    value_range=[0.0, 1.0],
    palette=[0xDAE7F3, 0x5784AA, 0x15385C],
)
assert by_group[3].index == 3 and by_group[3].coverage == 1.0
```

The example checks a known correspondence before assigning colors.
Changing `reference_selection` to `[1, 2, 3, 4]` makes placement ambiguous
for this repeat. There are then no identical pairs certified by MolSysMT.
Leave those groups uncolored and inspect `match["pair_status"]`.

## What was checked

**26 December 2026 · Python 3.14.10.** The 27 [F1 checks](test_family_profile.py)
exercise all six orders of the original rows and 24 orders for each
possible repeated row. They also cover missing data, ambiguous sample
assignments, an empty projection, a shifted column and a fresh process
with site packages disabled and the [offline guards](offline_guard.py)
active. Run them from the checkout with pytest and Pytest Receptor.

```bash
python -m pytest --receptor=llm devguide/evidence/test_family_profile.py
```

The separate FASTA exercise used the local MolSysMT development checkout
at `5be89fb6` and its `molsysmt.fasta_source@1` reader. The repeated
header retained two occurrences and either could serve as the reference.

With that MolSysMT checkout and MolSysViewer `8e7f336a`, the coverage
values were `[1, 0.5, 1, 0.5, 0.5]`. The Python state restored the
same colors on 50 atoms after JSON export and import. The shorter selection
gave five ambiguous positions. The check covered the Python state only.
Browser rendering and the optional `beartype` checks were untested.

These controls establish the arithmetic and row correspondence in the
examples. The profile consumes an existing alignment. MolSysMT owns
molecular mapping. Family membership, evolutionary rate, functional
effects and method qualification remain open, as does a review with
a scientist's own family.

**Follow-up · 27 December 2026.** In a separate panel, repeat row 2
instead of row 0. The [example](family_example.py) prints both views of
column 1. The [checks](test_family_profile.py) verify both references,
including when a sample count is unavailable. The values derive from
the original rows and counts, so the saved study format is unchanged.

| Counting unit | Coverage | Most frequent fraction | Reference r0 (C) | Reference r2 (S) |
| --- | --- | --- | --- | --- |
| Occurrence | 3/4 | 2/3 | 1/3 | 2/3 |
| Sample | 2/3 | 1/2 | 1/2 | 1/2 |

## Family and structure controls

**27 December 2026 · Linux · Python 3.14.10.** The
[receiving study](https://git.uibcdf.org/MolI/proteinmt/issues/1)
used [MolSysMT `5a481668f`](https://git.uibcdf.org/MolI/molsysmt/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a)
with the local native extension from the [structural controls](../protein_characterization.md#accessibility-controls),
MDTraj 1.11.2 and Biopython 1.88. The family calculation alone still uses
only the standard library. Run the combined checks from the checkout root.

```bash
python -m devguide.evidence.family_environment_example
python -m pytest --receptor=llm devguide/evidence/test_family_profile.py devguide/evidence/test_family_environment.py devguide/evidence/test_folding_evidence.py
```

**Two models.** The [example](family_environment_example.py) supplies a
synthetic four-row alignment with three distinct sample IDs. At group 4
(GLN, deposited ID 5), reference position 4 maps to column 5. Its letters
are Q, A, A and A in occurrence order. One A repeats a sample, giving
one Q and two A votes. The [placement checks](test_family_environment.py)
recover the same counts with and without a system. Repeating a group
and a frame kept two distinct structures for this residue. Of the two
models, only model ID 2 showed a contact with group 15 at 4 Å.

**Two copies.** A separate control uses the second loaded 1TCD copy
as the sole row and inserts a gap at column 2. Groups 5 and 254 in
different copies share position 6 and column 7, with one observation.
Position 0 has a gap on the first copy and maps to group 248 on the
second. Requesting only group 5 preserves its full-chain map. This
control checks indices. The input is derived from the same system and
provides no independent evidence of conservation or coordinate origin.

**Folding evidence.** The [paired controls](test_folding_evidence.py)
use synthetic fractions. A change from 0.90 to 0.30 crosses an
illustrative floor of 0.50. An unchanged fraction, a missing value
and a different assay condition give distinguishable results. The
projection retains all supplied comparisons, including those with no
single position. The [interpretation limits](../biophysical_properties.md#review-observed-folding-changes)
apply to the specific forms and conditions. No experimental values or
predicted mutation effects were used.

**Reproduction.** All 279 checkout tests passed with Pytest Receptor
1.2.2 and MolSysMT `5a481668f`. The two existing structure-attribute
warnings remained. All 12 README examples ran with the
[offline guards](offline_guard.py). With [MolSysMT `1749e0149`](https://git.uibcdf.org/MolI/molsysmt/commit/1749e0149031d5d8aca0118d430f69b29f7e5622)
the family placement and environment comparison files passed 19 cases.
Three checks of the [grouped distance report](../protein_characterization.md#grouped-distance-controls)
were skipped because this earlier revision lacks that report.

## Sampling and energy controls

**Follow-up · 27 December 2026.** Run the [sampling example](family_sampling_example.py)
and the [family comparisons](test_family_comparison.py). The example
requires only the standard library. The projection and free-energy
checks use the same MolSysMT source and Python environment as the
[previous study](#family-and-structure-controls) and
[PyUnitWizard](https://git.uibcdf.org/MolI/pyunitwizard/src/commit/e26492d6eace02d64307b99e214d533be41fffe6/pyunitwizard/api/validation.py#L99).

```bash
python -m devguide.evidence.family_sampling_example
python -m pytest --receptor=llm devguide/evidence/test_family_comparison.py devguide/evidence/test_family_environment.py devguide/evidence/test_folding_evidence.py
```

| Control | Result |
| --- | --- |
| [Synthetic sampling strata](../protein_families_and_evolution.md#check-sensitivity-to-sampling) | At reference position 1 the C frequency was 4/6 per occurrence, 3/5 per sample and 1/3 with equal total weight per stratum. At position 3 weighted coverage fell below 75%. |
| Alternative alignment | Inserting an empty column preserved every comparison. Realigning a repeated letter in one row changed its source position even where the symbol and frequency stayed the same. |
| Two molecular copies | The same comparison was recovered from 1TCD groups 5 and 254. A substitution or unresolved reference symbol kept its structural observations but received no frequency comparison. |
| Synthetic energy report | An unfolding difference of −3 kJ/mol appeared at the matching group as a predicted folding difference of +3 kJ/mol. The independent illustrative folded fraction remained on its original scale. |
| [Energy convention](../biophysical_properties.md#review-a-reported-folding-energy-change) | All four sign combinations preserved the original quantity and relation. Switching the form order or physical direction once reversed an inequality. The calculation returned kJ/mol under a kcal/mol session policy without changing it. |

The comparison starts from supplied tables and assignments. The
energy check accepts previously reported values. Neither test measures
prediction accuracy, infers a folding nucleus or establishes that a
method applies to an independent protein family.

The 47 focused checks passed. The complete study passed 304 tests
with the two existing MolSysMT structure-attribute warnings. All 13
README examples ran with the offline guards. The sampling examples
also ran without site packages on Python 3.12.12 and 3.14.10.
