# Protein families and evolution

**Working example.** Run the [offline family profile](evidence/family_profile.md)
to inspect counts and coverage in an existing alignment and project them
onto a reference row. [Inspect the same table on a loaded system](#inspect-conserved-residues-on-a-loaded-protein)
with MolSysMT. Both examples run without a database search or a language model.

**Two molecular copies · 28 December 2026.** [Lesson 7](../docs/cookbook/07_tim_family.md)
uses a fixed excerpt of the full Pfam TIM alignment and both copies of
1TCD. The [study](evidence/tim_family.md) checks the molecular positions
against the deposit independently of the F1 counts. [Lesson 8](../docs/cookbook/08_domains.md)
uses the same eight samples in a second alignment and checks reported
intervals on a repeated sequence. Next, repeat the
[two-copy review](reference_use_cases.md#one-family-two-molecular-copies)
with an independently curated panel.

## Scientific ownership

Sabueso can supply source records and reported relationships. MolSysMT
owns molecular correspondence, sequence projection and the alignment
operations it actually supports. ProteinMT should interpret family
membership, conservation and the effect of sampling choices. Accept an
alignment supplied by a user without claiming that a general multiple
alignment service is already available. Record any missing generic
alignment operation with its owner.

| Question | Evidence required | Limit |
| --- | --- | --- |
| Why are these rows in one family? | Membership rule, source release, sequence or domain scope, exclusions and query coverage | A hit alone does not settle the evolutionary relationship |
| Where is the conserved region? | Alignment revision, column masks, sequence weights and original position map | Only assessed columns support a statement |
| What does a profile match mean? | Profile, release, score definition, span, search space and overlap policy | Partial coverage may reflect a fragment or a repeated domain |
| Is the relationship orthology or paralogy? | Source assertion or explicit inference, duplication context, taxon and supporting tree when available | Pairwise similarity alone leaves this unresolved |
| Is there evidence for coevolution? | Defined statistic, sampling depth, shared ancestry and uncertainty controls | Statistical dependence cannot establish a contact or allosteric mechanism |

## First worked example

Use symbolic aligned strings solely to define coverage and mapping.
The reference is row 0. All three rows have unit weight. Gaps are excluded
from the symbol distribution and included in the coverage denominator.

```text
row 0   A C - G -
row 1   A - D G -
row 2   A S D - -
```

| Column | Reference position | Observed / requested | Most frequent fraction | Interpretation |
| --- | --- | --- | --- | --- |
| 0 | 0 | 3/3 | 1 | Full coverage |
| 1 | 1 | 2/3 | 0.5 | Two equally frequent letters |
| 2 | absent | 2/3 | 1 | Populated insertion column |
| 3 | 2 | 2/3 | 1 | Agreement conditional on observed symbols |
| 4 | absent | 0/3 | unavailable | No observations |

A reference projection returns columns 0, 1 and 3 while the original table
retains all five. A caller requesting column 2 must see that it lacks a
reference position. Retain all tied symbols. This fraction is a descriptive
summary of the supplied sample. It does not estimate evolutionary rate.

## What does a color mean?

Choose a quantity explicitly before displaying it on a protein. Use the
same counting unit throughout a comparison. The family reference is one
of the supplied rows and participates under the declared counting rule.

| Quantity | Numerator | Denominator | When unavailable |
| --- | --- | --- | --- |
| Coverage | Resolved observations | Requested occurrences or validated samples | Requested counting rule cannot be applied |
| Most frequent fraction | Largest resolved symbol count | Resolved observations | No resolved observations |
| Reference frequency | Observations matching the resolved symbol in the reference row | Resolved observations | Reference gap, unresolved reference symbol or no resolved observations |

If sample grouping fails, withhold all three sample-based quantities.
The checkout returns `reference_frequencies` on the original column
axis. Changing the reference can change the projection and the frequency
even when coverage and the majority remain fixed. Choosing a second
molecular copy never changes the sample.

**Reproduction with the checkout calculation.** Repeat row 2 as the same
sample in the [five-column example](#first-worked-example). Column 1 has
one C and two S observations under occurrence counting.

```python
from proteinmt.family import AlignedRow, get_conservation_profile

rows = [
    AlignedRow("r0", "AC-G-", "s0"),
    AlignedRow("r1", "A-DG-", "s1"),
    AlignedRow("r2", "ASD--", "s2"),
    AlignedRow("copy", "ASD--", "s2"),
]
for ref, frequency in (("r0", 1 / 3), ("r2", 2 / 3)):
    profile = get_conservation_profile(rows, reference=ref)
    column = profile.columns[1]
    assert column.coverage == 3 / 4
    assert column.most_frequent_fraction == 2 / 3
    assert profile.reference_frequencies[1] == frequency
    grouped = get_conservation_profile(rows, reference=ref, count_by="sample")
    assert grouped.columns[1].coverage == 2 / 3
    assert grouped.reference_frequencies[1] == 1 / 2
    assert grouped.occurrence_reference_frequencies[1] == frequency
```

With one vote per sample, coverage becomes 2/3 and both symbols have
frequency 1/2. In the empty column coverage is zero, both frequencies
are undefined and there is no reference position to color. Test a genuine
zero on a mapped group with a separate supported quantity, independently
of this example.

## Inspect conserved residues on a loaded protein

For an [existing alignment](evidence/family_profile.md#use-a-supplied-alignment),
call `family.ranked_columns(min_observed=3, min_coverage=1)` to order
resolved reference positions without a structure. Choose both limits for
your study. The default order asks how often **the reference amino acid**
occurs. Use `by="most_frequent_fraction"` to ask how much the observed
members agree with **each other**. Both orders break ties by the number
observed and then original column order. A failed sample grouping returns
`None`. An empty tuple means that no position passed the limits.

This checkout example uses the sequence and coordinates of two bundled
Trp-Cage structures. The other alignment rows and folded fractions are
synthetic controls.

```python
import molsysmt as msm

from proteinmt.family import project_family_environment
from devguide.evidence.family_environment_example import illustrative_inputs
from devguide.evidence.series_example import load_pdb_models

models = load_pdb_models(get_missing_bonds=True)
sequence = msm.convert(models, to_form="string:amino_acids_1")
family, change = illustrative_inputs(sequence)
result = project_family_environment(
    models,
    family,
    selection=[4, 1, 15],
    structure_indices=[1, 2],
    molecule_type="peptide",
    contact_threshold="4 angstroms",
    folding=[change],
)
ranked = result.ranked_residues(min_observed=3, min_coverage=1)
assert [row.group_index for row in ranked] == [1, 4]
site = result.for_group(4)
assert (site.reference_position, site.column_index) == (4, 5)
assert site.reference_frequency == 1 / 3
assert site.column.most_frequent_fraction == 2 / 3
print(site.group_name, site.group_id, site.column.counts)
print(site.environment.sasa.mean, site.environment.conserved_neighbors)
(reading,) = site.folding
assert reading.crosses_below(0.5)
```

| MolSysMT group index | Observed samples | Reference frequency | Most frequent fraction |
| --- | --- | --- | --- |
| 1 | 3/3 | 3/3 | 3/3 |
| 15 | 2/3 | 2/2 | 2/2 |
| 4 | 3/3 | 1/3 | 2/3 |

Groups 1 and 15 both show complete agreement among observed samples.
The three-observation requirement excludes group 15. Group 4 passes
that requirement with a majority symbol that differs from the reference.
Inspect `result.rows` to retain every selected
group, including exclusions. The [structural neighborhood](protein_characterization.md#follow-a-residue-environment-across-structures)
refers to the selected structures. A recurring neighbor counts structures,
whereas a family frequency counts occurrences or samples.

For a protein, supply the loaded system and your own family table, use
the default `molecule_type="protein"` and omit `folding` when there are
no [matched measurements](biophysical_properties.md#review-observed-folding-changes).
MolSysMT maps the ungapped reference to each complete supported chain
before the selection limits the output. Select copies whose relationship
to this family is established independently. An identical sequence pair
alone cannot establish membership. Inspect `result.placements` for
the full maps, including gaps and ambiguity. Only resolved identical
pairs receive column values and linked readings. Each copy uses the
same family table. Repeated frames and copies add no family observations.
Use a single chemical state per call. The current mapping covers the
reference chemical state.

## Check sensitivity to sampling

If one branch of a family contributes most of the rows, how much does
the reported conservation depend on that choice? First identify repeated
observations of the same sample with `count_by="sample"`. Next supply
one stratum label per distinct sample, for example a previously
documented sequence cluster or taxon. These labels define different
questions. Record their source, revision and inclusion rule.

The [sampling example](evidence/family_sampling_example.py) uses five
samples in three synthetic strata. It needs only the standard library.

```python
from proteinmt.family import review_family_sampling
from devguide.evidence.family_sampling_example import example_panel

family, strata = example_panel()
review = review_family_sampling(
    family, strata=strata, min_observed=3, min_coverage=0.75
)
site = review.for_position(1)
assert site.before.most_frequent == ("C",)
assert site.after.most_frequent == ("S",)
print(site.before.reference_frequency, site.after.reference_frequency)
print(review.sampling.strata, review.sampling.weights)
assert review.for_position(3).after.issues == ("insufficient_coverage",)
```

| Reference position | Equal samples | Equal total weight per stratum | Interpretation |
| --- | --- | --- | --- |
| 0 | A in 5/5 | A in 3/3 | Same distribution and full coverage |
| 1 | C in 3/5 | C in 1/3 | All C observations are in stratum A. The other two strata have S. |
| 2 | G in 5/5 | G in 3/3 | Original alignment column 3 follows an insertion |
| 3 | Coverage 4/5 | Coverage 2/3 | The column fails the weighted 75% coverage requirement |

Each stratum has total weight one. Each of its `n` distinct samples
contributes `1/n` at every column. A gap or unresolved letter removes
that share from observed weight. The other samples do not inherit the
missing share. Coverage divides observed weight by total weight.
Reference frequency divides the matching weight by observed weight.
The comparison uses exact fractions, including ties.

Inspect `column` for raw counts, `symbol_weights` for each letter,
`observed_strata` for the number with a resolved observation and
`review.sampling` for membership and weights. The minimum observation
count applies to distinct samples. The coverage requirement applies to
each view on its own scale. Neither stratum count nor weight estimates
the number of independent evolutionary observations. The check does
not infer ancestry, assign clusters or correct every sampling bias.

For an existing [projection](#inspect-conserved-residues-on-a-loaded-protein),
`review.for_group(result, group_index)` reuses the loaded copy's map.
The projection must use the same profile object as the review. An
unresolved or substituted pair has no group comparison. The same
position in two copies points to one family comparison.

## Compare panels or alignment revisions

Use [`compare_conservation_profiles`](../proteinmt/family/_family_comparison.py) with
two existing profiles. Preserve the reference occurrence ID and the
ungapped sequence of every shared occurrence. Change one factor at a
time, such as the included samples, counting rule or alignment. This
control inserts an empty column and reverses the order of the rows.

```python
from dataclasses import replace

from proteinmt.family import compare_conservation_profiles
from proteinmt.family import get_conservation_profile
from devguide.evidence.family_sampling_example import example_panel

family, _ = example_panel()
shifted = get_conservation_profile(
    [replace(row, aligned="-" + row.aligned) for row in reversed(family.rows)],
    reference=family.reference,
    count_by=family.count_by,
)
review = compare_conservation_profiles(family, shifted, min_observed=1, min_coverage=0)
pair = review.for_position(2)
assert (pair.before.column_index, pair.after.column_index) == (3, 4)
assert pair.status == "unchanged" and review.changed_occurrences(2) == ()
```

`status` describes the resolved symbol distribution and coverage at
one reference position. A change in either gives `changed`. Identical
fractions give `unchanged` even if the sample count or individual rows
differ. Check both denominators. `changed_occurrences(position)` returns
added, removed or realigned source rows, including numerically identical
letters from different positions in a repeat. It reports source changes
independently of weighting. Insertions stay in the original family tables.

If the reference letter is unresolved, grouping fails or either side
fails a support limit, `status` is `incomparable` and
`delta_reference_frequency` is `None`. Otherwise the difference is after
minus before. A different reference occurrence or a reused ID with
different sequence content raises an error. The caller establishes
which original IDs are comparable across revisions.

The [two multiple alignments](evidence/tim_alignments.md#two-multiple-alignments)
show sensitivity to coverage cutoffs. At a position of interest, compare
`before.source_positions(pair.before.column_index)` with
`after.source_positions(pair.after.column_index)`. A missing key indicates
an absent occurrence. A present key with value `None` indicates a gap.
The numerical offsets are local to the ungapped source rows.

## Assess reported domain intervals

Use [`assess_domain_architecture`](../docs/api.md#supplied-domain-intervals)
to review supplied matches on a particular form. The whole available
source provides context to MolSysMT, even if the match covers a short
span. For a fragment alone, the only context is that fragment. Conflict
witnesses identify distinct possibilities. A search that stops at its
budget establishes no consensus. Keep both outcomes in `assessments`.

For an agreed map, `interval_coverage` uses the supplied interval length.
The architecture's `coverage` uses the subject length and the union of
the supported positions. Withhold substitutions, unresolved symbols
and gaps. A reported partial domain can have complete coverage of its
supplied fragment. It keeps `partial` scope. Unknown completeness
limits a fully covered interval to `regional` scope. Even a match with
`whole_form` scope describes the named form only.

The [worked study](evidence/tim_alignments.md#one-reported-interval)
shows why the same group has different position numbers on the Pfam
interval and on the sequence of the represented copy.

### How much of the interval is represented on each copy?

In [5IP4](evidence/dcx_domains.md), the source protein has two
doublecortin repeats. Both molecular copies contain parts of the
second repeat. Use [`for_chain`](../docs/api.md#domain-coverage-on-a-chain)
to retain the entire interval, count its exact identities on the
deposited construct and count those represented on each chain.
The input selection determines which chains have a placement.
The number of displayed residues does not enter a denominator.

Run the [same comparison with both annotation sources](../docs/cookbook/09_doublecortin.md#change-only-the-annotation).
Each is a separate boundary hypothesis. Combining them as additional
copies would change the scientific question. Use the original chain
map to review ambiguous positions and substitutions before interpreting
a gap as a missing coordinate.

## Family research plan

The first independent result is a table that helps a researcher explain
why a position looks conserved. Sabueso can describe [positions on one
sequence](integration_with_molsyssuite.md#existing-routes-to-check-before-implementing).
ProteinMT compares the symbols contributed by different members at an
aligned position. The table remains useful without a structure.

| Review | Scientific question | What the researcher can recover |
| --- | --- | --- |
| F1 · Sample | What was observed at this column? | Row and sample IDs, observed symbols, counts, gaps, exclusions, weights, coverage, ties and the reference projection. Reproduce the [change in consensus](reference_use_cases.md#can-a-repeated-observation-change-the-apparent-consensus). |
| F2 · Domain | Does a match support membership for this region or the full protein? | Source intervals, covered fraction of each subject, domain order and alternative placements. A fragment matching two repeats can support a domain claim while its copy remains uncertain. |
| F3 · Robustness | Does the finding survive a change of sample or alignment? | Compare two panels under one alignment, then two alignments on one panel. Report unchanged, changed and incomparable positions with their denominators. Require separate ancestry evidence for an evolutionary claim. |

Match alternative alignments through the **same original reference
occurrence and position**. Column numbers are local to an alignment.
For example, inserting an empty column before column 3 changes the column
number for reference position 2. Its observations should be unchanged.
If a revised alignment moves an observation relative to the reference,
identify the contributing row. Keep insertions without a reference
position in their original tables.

### Connecting the table to a protein

The [pentalanine example](evidence/family_profile.md#inspect-coverage-on-a-structure)
exercises a supplied reference, one insertion and an ambiguous placement.
The [1TCD example](evidence/tim_family.md#optional-viewer-check) exercises
the distinction between zero gaps and a group without a column.

1. Retain the link from each original column to the ungapped reference.
   Use the [MolSysMT correspondence operations](integration_with_molsyssuite.md#existing-routes-to-check-before-implementing)
   for the complete sequence of each relevant copy before restricting
   the [requested output](public_api_design.md#context-and-selection).
   An identical pair from
   `topology.get_invariant_sequence_pairs` supports that pair only.
   Keep substitutions, ambiguous placements and unobserved groups distinct.
2. Offer one value per uniquely mapped group in the receiving order.
   A [MolSysViewer region](https://git.uibcdf.org/MolI/molsysviewer/src/commit/978044ec9e12af22087643fd7469dc77c9828bf7/molsysviewer/regions.py#L1330)
   can use `set_color_by_values` with `element="group"`. Limit the region
   to supported groups. Keep the numeric table, masks and legend with the
   result so a color never has to stand in for a value.
3. Reorder the supplied rows, save and [restore the viewer state](https://git.uibcdf.org/MolI/molsysviewer/src/commit/978044ec9e12af22087643fd7469dc77c9828bf7/molsysviewer/viewer/state.py#L108)
   on the same system. Check group assignments in both orders and trace a
   displayed value back to the original column. Repeat with one missing
   value and one real zero. Only the latter receives a color.

For a [regional redesign](protein_design.md#regional-redesign), a reviewer
can now ask whether a claim about the region depends on including a
fragment or a repeated sample. For a [peptide segment](protein_design.md#collaboration-with-peptidemt),
the same table can describe each occurrence in the protein family. The
effect of a variant and the properties of an isolated peptide each need
their own evidence.

## Beyond the example

For weighted counts record the raw row count, included weight, handling of
unknowns and gaps, identity clustering and effective sample definition.
Declare the alphabet, log base and background for any entropy or relative
information score. If using a phylogenetic estimator, preserve tree
identity, branch conventions, model and assumptions. Distinguish a
precomputed profile from one inferred in the study.

Evaluate domain architectures as ordered, potentially overlapping regions.
Keep alternatives for tandem repeats and record uncertainty in boundaries.
Use a domain-only comparison if full-length architectures differ and the
protocol explicitly permits it. Declare whether a family statistic is
stable under alternate alignments and alternate weighting. If a placement
remains ambiguous, expose the set of possible positions or abstain.

**Reception case.** A future TIMs study could supply already curated
family members and compare a reference projection against selected
MolSysMT structures. Begin with the toy control. Include a duplicate
sequence with a distinct occurrence, an unobserved segment and an ambiguous
map. No project results or adoption are claimed here. See
[benchmark F1](scientific_benchmarks.md#f1-family-projection).
