# Scientific benchmark specifications

These proposals instantiate the [validation framework](validation.md).
Each separates a deterministic contract check from the evidence required
for a scientific claim. Executable controls cover [parts of C1 and M1](protein_characterization.md#inspect-a-region-in-context),
E1, a bounded E2 example, descriptive F1, [sampling and alignment sensitivity](#f3-sampling-and-alignment),
[supplied protection and Φ records](#folding-evidence-on-a-loaded-protein),
[reported folding ΔΔG](biophysical_properties.md#review-a-reported-folding-energy-change)
and [selected V1, V3 and D5 questions](evidence/form_review.md).
No biological performance threshold has been established.

Use the [course register](../docs/cookbook/README.md#benchmark-register)
to find the executable lessons for each current control. Give an
independent reviewer the source material before releasing the worked
answer. Record the expected result, counterexample and limitations in
the corresponding lesson when adding a case.

## C1 structural regions

**Independent review proposed.** Give a reviewer [one selected protein](protein_characterization.md#expected-answer-for-review)
with independently checked sequence continuity and flanking assignments.
Compare the full context with two disjoint output positions in one region.
Require the same supported extent and evidence at each end. The reported
overlap must follow the selection. Reordering or repeating the positions
preserves the region identity. Check the missing information explicitly.

| Change | Expected observation |
| --- | --- |
| Hide an interior group from the output only | The extent remains supported in the original context. |
| Select one residue in a helix, then extract the protein in a separate system | Selection alone preserves the area. The new set of occluding atoms can change it. |
| Withhold a heavy atom or supply a nonfinite coordinate | Report template gaps for the atoms present. A coordinate conflict anywhere in the occluding system prevents a surface result. |
| Remove the assignment for that group in a separate input | Continuity of the assignment is unresolved. Never substitute coil. |
| Insert a chain boundary between equal labels | The regions remain separate. |
| Withhold one flank | The absence of evidence at that end remains distinguishable from a change of class. |
| Compare a second copy with an extra unmapped position | The extra position remains outside the denominator for assignment agreement. |
| Keep the same local labels but remove evidence of chain continuity | Report the unassessed chain and its reason. Retain supported regions on other chains. |
| Select one residue in a helix | Retain contacts with groups outside the selection. Equal labels in separate helices cannot establish shared membership. |
| Keep a helix unchanged across models | Check changes in its neighbors against MolSysMT distances for the same atom sets. |
| Reverse the two models | A gain becomes a loss and the signed area change reverses. An unpaired neighbor stays unresolved. |
| Change the atom inventory of a matched residue | Preserve both individual observations and withhold the comparison for that residue and its affected contacts. |
| Compare free and capped ends in two stored systems | Use the terminal amino acid indices and cap state on each system's own axis. |
| Repeat a loaded index in a series | Preserve its requested positions while counting that structure once per group. |
| Follow a contact across changing region boundaries | Count observations inside and outside the region separately. Both can support the same contact. |
| Move the residue selection or omit the contact threshold | Restrict each denominator to measurements. Preserve a measured empty neighborhood and a sampled zero area. |
| Change the flanks across structures | Count a supported class independently of the recurrence of its exact extent. |
| Move the selection or lose connectivity in one state | Preserve the reason for each missing observation. Separate chemical states and report coverage before class fractions. |
| Compare systems with different group indices | Compare the full ordered regions on their mapped axes. Keep terminal chemistry available even if the regions agree. |
| Extend a reference region by one group | Report the extent difference if the extra group has an assigned identical partner. Withhold the verdict if the partner is missing. |

The [1TCD baseline](protein_characterization.md#run-the-molecular-control)
checks the available assignments and pair counts. The [region tests](evidence/test_structural_regions.py)
exercise these changes using [181L, 1TCD and separate synthetic controls](protein_characterization.md#additional-controls-on-loaded-systems).
The [accessibility tests](evidence/test_residue_environment.py) check
[surface context and coverage](protein_characterization.md#accessibility-controls)
against direct MolSysMT measurements.
The [contact tests](evidence/test_residue_contacts.py) compare
[regional neighborhoods](protein_characterization.md#contact-controls)
with the full MolSysMT map and a separate pair distance calculation.
The [environment comparisons](evidence/test_environment_comparison.py)
exercise [different cutoffs, copies and atom inventories](protein_characterization.md#residue-environment-controls).
The [series tests](evidence/test_region_series.py) cover the
[multi-structure cases](protein_characterization.md#checks-across-structures)
on two small proteins and synthetic controls.
The [environment series tests](evidence/test_environment_series.py)
check [area variation and recurring neighborhoods](protein_characterization.md#residue-environment-series-controls)
against direct MolSysMT calls over the complete loaded series.
The [comparison tests](evidence/test_region_comparison.py) cover
[separate loaded systems](protein_characterization.md#controls-comparing-two-loaded-forms),
two copies and two frames. Count a split query region only once.
A verified biological terminus, the independent region
answer key and the [user review](validation.md#does-the-operation-help-a-scientist)
remain open. Check C1 without a family, database or viewer.

**31 December 2026 · selection and state.** Require the
[chain summary](../docs/cookbook/51_structure_summary.md) to preserve
the two H labels on the incomplete 181L input and leave their
conditional fraction undefined. Repeating the first Trp-Cage model
cannot create a second independent reading. Check assignment and
extent separately in the [fixed and moving selections](../docs/cookbook/52_frame_changes.md).
The [synthetic controls](../tests/test_structure_summary.py) also
withhold comparisons across states and through an uncertain end.

## M1 molecular correspondence

**Proposed.** Use [two copies](reference_use_cases.md#one-protein-and-its-regions)
with a known sequence reference and independently documented group
indices and coordinate origins. Include an unobserved position, an
observed position and, when available, a reconstructed position.
Use a separate repeated segment control for ambiguous placement.
Record input and owner revisions. Never derive the answer key from the
same mapping call under test.

- Select each copy alone, then both. Compare the original system,
  molecule, chain, reference position and group for each certified pair.
  Reordering selections may change display order. It preserves identity.
- Test a substitution, a reference gap and a limit that leaves the
  correspondence unevaluated. Preserve each status. Do not display an
  identical pair for any of them. Never guess the first copy or placement.
- Compare the system before and after the request. Its topology,
  coordinates and state must be unchanged. Remove preparation history
  and require unknown origin wherever that evidence was needed.
- For the phase 2 integration check, join to F1. Compare the full column
  table with and without a system. Require identical statistics.
  Recover the original contributors in reverse from a placed group.
  Test an absent value and a real zero on a separate mapped quantity. A
  reference gap cannot provide a group for that control. Check receiving
  groups separately from any rendering test.
- Repeat the [context and selection control](public_api_design.md#context-and-selection).
  Compare cropping the output with changing the correspondence input.
  The first preserves the original pairs. The second requires a new map.

The [pentalanine example](evidence/family_profile.md#inspect-coverage-on-a-structure)
exercises a small part of this path. It has one molecular projection.
The [1TCD control](protein_characterization.md#inspect-a-region-in-context)
compares two molecular copies. The checkout also checks an ambiguous
repeat, a mapping budget limit and unchanged topology, coordinates and
box. A [single-row control](evidence/family_profile.md#family-and-structure-controls)
maps a gapped reference to both copies. The [Pfam control](evidence/tim_family.md#compare-the-maps-to-the-deposit)
compares all 244 pairs on each copy with expected chain IDs and residue
labels from the deposit. That control left coordinate origins, a wider
state check and independent review outstanding.

**31 December 2026 · five coordinate records.** The [new controls](evidence/structural_evidence.md)
check both 1TCD copies against separate PDB records and a BinaryCIF
scheme. Require 497 identical placements and one gap, but only four
positive coordinate records and one documented absence in the supplied
excerpt. Withhold the five records and require 498 unknown origins.
Test source conflicts and corrections on the same projection. Check
group and chain indices, coordinates, box and structure-associated
chemical state before and after review. Require a documented preparation
history for a real reconstruction. The conflict in the
[exercise](../docs/cookbook/54_coordinate_history.md) is fictional.

## F1 family projection

**1 January 2027 · integrated review.** Check the 1TCD fragment offset
and the family column independently of each chain's group indices.
In 5IP4, recover both second-domain annotations on the same position
and distinguish a missing group from a restricted selection. In
myoglobin, count the aligned positions in the helix and trace the
single amide record. Require the original interval in the two-copy
control and separate the experimental form from the structural form.
[Integrated controls](evidence/protein_context.md)

The [1TCD checks](evidence/test_tim_family.py) use an
[eight-row excerpt](evidence/tim_family.md#source-and-scope). Require
column 85 to keep seven observations without a reference position and
column 86 to keep one observation with a reference position. Both copies
must retain the same 1/8 reference share at column 88. Verify the gap
fraction separately in the [optional viewer](evidence/tim_family.md#optional-viewer-check).

Use the [three-row example](protein_families_and_evolution.md#first-worked-example)
and its [offline checks](evidence/family_profile.md#what-was-checked).
Require exact original column indices, reference projection, tied letters,
coverage and absence of a value for the empty column. Shuffle the rows
without changing the reference identity. Add a duplicate under another
occurrence. Under equal row weights the denominator changes. For a repeat
of the same sample with identical observations the sample count stays
fixed. Give it a different sample ID and require a separate vote. When a
sample ID is missing or the two observations conflict, withhold the
sample-based result and explain why. The row counts remain inspectable.

Repeat row 2 and change the reference from row 0 to row 2. In column 1
require coverage 3/4 and most frequent fraction 2/3 in both cases.
The [reference frequency](protein_families_and_evolution.md#what-does-a-color-mean)
changes from 1/3 to 2/3. Repeat with sample counting and require a tie.
Test a gap and an unresolved reference letter independently. Both leave
reference frequency undefined. Only the latter occupies a reference position.

Use [the selected residues](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein)
to check that requiring three observed samples retains a 3/3 agreement
and excludes a 2/2 agreement. Changing the ordering statistic must
preserve the underlying counts, molecular map and measurements. A copy
of the protein cannot add a family vote or an experimental replicate.

For [F2 and F3](protein_families_and_evolution.md#family-research-plan)
use a fragment with two possible placements and an alternate alignment
with a shifted column. Preserve both possible copies. Report no change
at a reference position whose contributing observations are identical.
Separately change the contributors to that position and recover the
affected rows. Missing correspondence must yield an unresolved comparison.

For a subsequent study, keep whole families out of development. Compare
a family-aware method with unweighted observed frequencies and a
sequence-only baseline. Record sensitivity to family definitions,
redundancy, excluded columns and alternate alignments. A proposed F2
review should include independent region labels and partial domains.
F3 needs controls for ancestry and sampling before interpreting association.

## F2 reported domain intervals

Run the [repeat checks](evidence/test_domain_architecture.py).
Require two conflict witnesses for the isolated repeat and no coverage
from the first map when the budget is one. Preserve both ordered
intervals when the source supplies their full context. Test an overlap,
a substitution, an unresolved symbol and a gap separately. A partial
match cannot acquire whole-form scope by truncating the subject.
On [1TCD](evidence/tim_alignments.md#one-reported-interval) recover
244/244 interval coverage and 244/249 subject coverage.

For [doublecortin](evidence/dcx_domains.md#independent-numbering-check),
establish the sequence origin independently of the PDB labels. Use
the same chain maps for both annotations. Require 81/84 and 60/60
identities on the deposited sequence for the second repeat. On chain E
require 78 and 60 represented groups respectively. Withhold counts
when the corresponding search cannot finish. Preserve an evaluated
zero for the first repeat. Review these limits independently before
using either annotation as a physical boundary.

## F3 sampling and alignment

The [synthetic panel](protein_families_and_evolution.md#check-sensitivity-to-sampling)
has three distinct C samples in one stratum and two S samples in
different strata at reference position 1. Require C frequencies 3/5
and 1/3 and a reversal of the majority. With equal stratum sizes
require equal distributions. Remove a repeat of the same sample and
preserve both sample results. In a partially resolved stratum retain
the weight of its missing observations in the coverage denominator.

The [comparison controls](evidence/test_family_comparison.py) check
shifted alignment columns, changed membership, tied letters and a
change of the contributing residue within a repeat. Equal frequencies
can conceal the latter. The [1TCD exercise](../docs/cookbook/07_tim_family.md#change-the-weights-once)
recovers the same change from 1/8 to 1/7 on both copies with the same
contributors. With [two archived alignments](evidence/tim_alignments.md#two-multiple-alignments)
at fixed sampling, four changes become incomparable under stricter
coverage requirements. In a separate two-row check, require recovery
of different source positions with equal counts. A new panel with
verified membership and independent review remain necessary for
biological interpretation.

## Single sequence profile

**Executed interpretation controls · 28 December 2026.** The [installed
example](../tests/test_position_profile.py) needs no family, coordinates,
source ID, model or network. [Lesson 11](../docs/cookbook/11_position_profile.md)
uses supplied teaching values. The molecular extension reuses the
[verified 5IP4 inputs](evidence/dcx_domains.md#inputs-and-reuse).

**Before opening the answers.** Give a second reader `ACDDEF`, the
effective input `ACDEF` and the five values `(0.2, None, 0, 0.5, 0.6)`.
Ask which D received zero. Then supply the map `(0, 1, 3, 4, 5)` and
ask for the coverage denominator, the omitted residue and the accepted
letter without a score. Separately, ask which groups on each 5IP4 copy
can represent construct positions 80–84. Use zero-based positions.

| Control | Expected observation |
| --- | --- |
| Omit the map, then restore it | The shorter input needs a map. Five of six positions were submitted. Four of six have scores. Position 1 is unscored, 2 excluded and 3 scored zero. |
| Change only the label | The six rows and both coverage fractions are unchanged. |
| Change the effective letter at position 1 | Identify the mismatch even though the method did not score that position. Retain the supplied values and withhold use of the whole series. |
| Supply an exact full input with only missing values | Input coverage is one and score coverage is zero. |
| Add 5IP4 to the separate 91-position example | Groups 298 and 378 refer to the same zero at position 83. At 84 the first copy has a gap and the second has group 379. Six scores remain on the original axis. |

Run the [molecular checks](evidence/test_profile_placement.py) with
the [pinned environment](optional_engine_review.md). These tests
evaluate correspondence and coverage. No reported values in this
exercise were obtained from a disorder method.

```bash
python -m pytest --receptor=llm tests/test_position_profile.py devguide/evidence/test_profile_placement.py
```

**Archived predictions · 28 December 2026.** The [CAID3 study](evidence/caid_disorder.md)
compares two disorder submissions on the same 99,118 labelled residues.
Before reading [lesson 13](../docs/cookbook/13_disorder.md), ask which
profile to withhold if a single effective letter changes. Explain how
an absent record can remove exactly the same labels. Recover the
constant-score baseline, both pooled AUCs and the 232 proteins with
within-protein comparisons. Check the submitted binary calls separately.
The [tests](evidence/test_caid_disorder.py) use synthetic records and
the aggregate. A complete replay requires the pinned files.

**Installed CPU control · 28 December 2026.** [Lesson 14](../docs/cookbook/14_installed_disorder.md)
and the [local experiment](evidence/metapredict_check.md) compare the
91-position deposited construct of 5IP4 with a stored source interval.
Each independent worker read the verified V3 checkpoint and reproduced
the same float32 vector twice. The 80 and 84 represented residues are
shorter inputs. A single U in a synthetic input distinguishes direct
rejection from FASTA conversion. The [offline tests](evidence/test_metapredict_check.py)
cover the failure cases. Execution requires the separate installed check.

**Proposed public prediction benchmark.** For a deterministic sequence method,
compare a [selected protein and its
sequence](public_api_design.md#other-calls-to-review) under identical
settings. Check effective inputs before comparing estimates. A different
construct must remain identifiable. Add a molecular copy with a gap
elsewhere. The missing coordinate and the missing prediction must remain
distinguishable. Test the same case
with no method installed. Inspection of supplied values should remain
possible. A request for new inference must explain the unavailable method.
Qualifying a disorder prediction needs an independent reference and
coverage review in addition to these controls.

## A1 and A2 annotation

**1 January 2027 · integrated controls.** Change only the context
of an illustrative claim and require one original record with two
uses. Check its outcome and exclusion independently. Compare each
overlapping domain with the claim on the subject axis. Count the
saved scores across the full interval, each represented copy and a
selection with duplicates. Repeat with a moving selection and a
separate label mask. [Executed cases](evidence/functional_context.md)

**Executed scope control · 28 December 2026.** The [claim review](functional_annotation.md#review-a-supplied-claim)
uses synthetic assertions and the two copies in 5IP4. [Lesson 10](../docs/cookbook/10_function.md)
checks a truncated interval, a changed context, a shortened question
and an unfinished comparison. These checks establish no prediction
accuracy. The following benchmark remains proposed.

**Reference.** Freeze a vocabulary, evidence rules, data cutoff, training
overlap assessment and eligible term set. Retain terms that are unknown
rather than observed negative. Compare a simple frequency baseline,
retrieval-only evidence and the candidate on the common eligible set.
Use matching structural support when comparing sequence and structure
routes. Preserve failed predictions in the coverage denominator.

**Review.** Report per-protein and per-term metrics, rare-label behavior,
uncertainty by family and the effects of ontology propagation. For local
labels check exact axes, unresolved positions, interval boundaries and
macro-averages by protein. Do not use an experimental feature as both the
answer and an undeclared input. The 1S3P example has no accuracy reference.

## Folding evidence on a loaded protein

**Group and region · 31 December 2026.** [Lesson 39](../docs/cookbook/39_folding_group.md)
uses the [1MBO inputs](evidence/myoglobin_contrasts.md) and
[Pfam excerpt](evidence/myoglobin_family.md). Selected groups 64, 65
and 66 are in one helix. Only 65 has an individual pulse record in
the excerpt. The reference letters have counts 122/125, 22/124 and
122/125 respectively. Neither neighbor inherits a pulse. A missing
hydrogen retains the experimental assignment. The conditional thermal
review maps group 65 to reference position 66 and withholds a position
at group 121. The [two-copy control](evidence/test_folding_review.py)
checks interval resolution and separate alternates for Φ and ΔΔG.
The [two-frame control](evidence/test_ww_substitution.py) keeps the
source measurement when the region assignment changes.

**Acceptance case for [the joint review](implementation_plan.md#folding-and-stability-on-a-loaded-protein).**
Start with a supplied reference, two molecular copies and a protection
measurement covering reference positions 4–6. Positions are zero-based.
The independent map places position 5 on both copies. Position 6 is
ambiguous on the second copy. Add a Φ record at position 5 for one
substitution and a folding ΔΔG at the same position for a different
substitution. These are illustrative inputs for testing interpretation.

| Review step | Expected answer |
| --- | --- |
| Select position 5 on both copies | Recover two placements, one interval measurement and two distinct substitution records. The interval retains its full extent and resolution. |
| Inspect position 6 on both copies | Show the unresolved placement on the second copy. Keep the interval on the reference and the supported placement on the first copy. |
| Add a family and change its sampling weights | Recompute the family comparison only. A changed consensus leaves every experiment and its sample count intact. |
| Remove the Φ record | The barrier question remains open. The protection interval and the other substitution's ΔΔG are still available. |
| Supply only a prediction for the missing record | Identify the method, target and applicability. The measurement remains absent. |
| Add a second energy report for the same substitution under different conditions | Retain both reports and explain why a direct comparison is unsupported even if signs and units agree. |

The reviewer should recover the source and scope of each answer and
explain why this evidence cannot establish that position 5 is essential
for folding. Count an inferred single-residue measurement, a duplicated
experiment or an effect transferred between substitutions as an error.
Repeat with a permitted independent example before assessing practical
utility. Review [prediction accuracy](folding_and_stability.md#proposed-first-reviews)
separately.

**Checkout observations · 27 December 2026.** The [example](folding_and_stability.md#trace-an-experiment-on-two-copies)
uses two MolSysMT peptide chains with a known one-letter difference in
a repeat. The [controls](evidence/test_folding_review.py) exercise each row
above. The independent experiment and scientist's review remain open.

| Control | Observed result |
| --- | --- |
| Repeated selection `[5, 15, 5]` | Two distinct groups mapped to position 5. Each recovered the same 4–6 interval. Position 6 still mapped to group 6 on the first copy, outside the selection. |
| Select groups 6 and 16 | Group 6 recovered the interval. MolSysMT left position 6 ambiguous on the second copy and group 16 unpaired. |
| Reweight five family samples | The reference L frequency changed from 2/5 to 2/3. The most frequent letter changed from S to L. The source records kept their original scope. |
| Withdraw the measured Φ or supply a saved estimate | Both cases returned zero compatible Φ measurements. The other substitution's energy remained available. |
| Compare two synthetic energies | Both normalized to +2 kJ/mol. The pair retained `different_conditions`. The [unit controls](evidence/test_folding_evidence.py) also preserve uncertainty magnitudes on reversing the sign. |
| Load 1TCD without assays | The first copy had a gap at reference position 0. Groups 5 and 254 mapped to position 6. All four experimental collections were empty. |

**Reproduction.** Use the [same pinned inputs and environment](evidence/family_profile.md#sampling-and-energy-controls)
as the preceding energy controls. The full checkout passed 319 tests
with the two existing MolSysMT `StructuralAttributeOffAxisWarning`
warnings. All 14 README examples ran with the offline guards.

```bash
python -m devguide.evidence.folding_example
python -m pytest --receptor=llm devguide/evidence/test_folding_review.py devguide/evidence/test_folding_evidence.py
```

### Family and structure at a measured position

**Executed controls · 29 December 2026.** [Lesson 22](../docs/cookbook/22_folding_context.md)
starts with an existing measurement and keeps the family sampling unit,
structural placements and experimental records separate.

| Input | Expected observation |
| --- | --- |
| [Two-copy panel](evidence/test_folding_review.py) | Groups 5 and 15 share the same column 6 and one ΔΔG. Weighting by stratum changes the reference frequency from 2/5 to 2/3. The Φ record concerns another pair. |
| Limited molecular map | The comparison between experimental forms still resolves the position. Both copy maps report the cell limit. Family counts remain available at the reference. |
| [Myoglobin](evidence/test_myoglobin_family.py) | Position 65 maps to family position 40 and column 276, with 22 matches among 124 resolved samples. Positions 9 and 142 retain the assay and structure outside the fragment. |
| [WW forms 5 and 5-F](evidence/test_ww_substitution.py) | Group 12 has two model assignments. One coefficient and its error survive. No family profile was supplied. |
| [Pin WW and 30g](evidence/test_pin_ww.py) | Retain the whole-form result without a substitution context. |

The joint ΔΔG and family example uses synthetic records. The myoglobin
and WW studies test complementary parts of the interpretation. None
of these checks establishes an effect from conservation alone.

### Two myoglobin studies on 1MBO

**Executed controls · 29 December 2026.** [Lesson 23](../docs/cookbook/23_myoglobin_contrasts.md)
extends the preceding controls to two published thermal contrasts.
The [source review](evidence/myoglobin_contrasts.md) distinguishes
the directly reported values from a conditional construct map.
The [tests](evidence/test_myoglobin_contrasts.py) follow Val66 across
two reference positions and one family column, retain Leu149 outside
the alignment and reject both a mismatching interval and an apo
observation on the thermal reference. Independent sample verification
and row-level uncertainties remain unavailable.

### Regional evidence on one copy

**C1, M1 and B1 control · 28 December 2026.** Start with the
[regional questions](evidence/tc5b_review.md#regional-follow-up).
Use the same [TC5b inputs](#tc5b-exchange-assignments) and
[molecular environment](evidence/family_profile.md#family-and-structure-controls).
The [lesson](../docs/cookbook/05_folding.md#locate-measurements-within-a-region)
distinguishes full context, selected overlap, reference mapping and
original source records.

| Control | Expected result |
| --- | --- |
| [TC5b](evidence/test_tc5b_exchange.py), loaded indices 2, 0 and 2 | The helix containing group 5 covers groups 2–7 and 1–7 in the two distinct models. Selection `[6, 5, 5, 10]` places four original observations on groups 5 and 6. The separate helix through group 10 has no corresponding record in the excerpt. |
| Repeat with group 5 alone | The full helix still contains group 6. The regional view retains three observations. The parent retains four. |
| [Moving selection](evidence/test_tc5b_exchange.py) | A synthetic record at group 4 appears only when the selected overlap includes that group, even though the structural region contains it in both frames. |
| [Incomplete connectivity](evidence/test_residue_environment.py) | In 181L the unassessed protein chain leaves group 4 with its measured area. In the 1L2Y PDB input loaded without missing bonds, group 5 lacks a molecule type. The anchor retains this separate reason for the missing area. |
| [Two synthetic copies](evidence/test_folding_review.py) | One interval overlaps three selected positions on one copy and two on the other. Group 16 stays unpaired. Φ and energy records retain distinct alternate forms. Withdrawing Φ leaves the energy available. |
| [Reuse a profile](evidence/test_environment_series.py) | Reordered and repeated requests return the same stored rows even with MolSysMT selection, contact and area calls blocked after preparation. |

These controls test correspondence and counting. They establish no
folding mechanism, region-wide stability or predictive accuracy.

### Folding observations across regions

**30 December 2026 · C1, M1, F1, B1 and B2.** Give the reader
the [myoglobin inputs](evidence/myoglobin_family.md#inputs-and-provenance)
and the [TC5b sources](evidence/tc5b_review.md). Before opening
[lesson 24](../docs/cookbook/24_folding_regions.md), ask for the
number of selected structural regions, the covered part of each
observed helix and the original records that reach it. Repeat with
the same interval on two copies.

| Control | Observed result |
| --- | --- |
| [1MBO A](evidence/test_myoglobin_family.py) | 153 groups in 17 regions, eight assigned H. Three helices have one probe each. The helices containing V10, V66 and A143 have respectively 10/32, 18/18 and 18/25 aligned positions. Only V66 has a column at the probe itself. |
| [TC5b](evidence/test_tc5b_exchange.py) | Four original readings. With group 6 excluded, three remain in the selected helix. A synthetic interval spanning groups 6–10 reaches two regions when both endpoints are selected. Both hits retain the same source object. |
| [Two copies](evidence/test_folding_review.py) | The two regional overlaps share a family column and the same interval. The second copy has one unpaired group. A region with only that group reports `no_identical_positions`. |

The 1MBO counts use the simplified assignments on the oxygenated
structure and the three supplied apo profiles. These are coverage
checks. The [independent review](implementation_plan.md#folding-and-stability-on-a-loaded-protein)
remains open.

### Coverage by experimental resolution

**30 December 2026.** The [coverage lesson](../docs/cookbook/25_regional_coverage.md)
uses the previous structure and observations. Give a reader the
original positions and selection before showing the summary. Ask which
counts refer to positions, samples and original observations.

| Control | Expected result |
| --- | --- |
| [Val66](evidence/test_myoglobin_family.py) | The helix spans groups 58–75. All 18 have family counts. Group 65 alone has an individual result. Excluding it leaves 17 selected, 17 counted and zero individual results. |
| Fragment with missing sample ID | One aligned position and unavailable sample counts. The next position lies outside the fragment. |
| [TC5b](evidence/test_tc5b_exchange.py) | Three readings at one proton and one reading at another cover two groups. An interval across two regions preserves the single source record. |
| [Two copies](evidence/test_folding_review.py) | The interval reaches three and two groups. Each copy has one position with individual results. A prediction or missing value alone gives no experimental coverage. |
| [TC10b](evidence/test_tc10b_phi.py) | The reported zero at P19 contributes one individual position. Unresolved form metadata still limits attribution. |

The coverage unit is the selected molecular group on a specific copy
and model. Refer to the original record for its experimental unit.

### TC5b exchange assignments

**Follow-up · 28 December 2026.** Use the [review material](evidence/tc5b_review.md)
separately from the [worked result](folding_and_stability.md#inspect-native-exchange-in-tc5b).
The [tests](evidence/test_tc5b_exchange.py) compare the checkout output
with a hand-transcribed table of individual observations, atom names
and PDB serials. We checked the atom names against the BMRB assignment
lists and the serials against the first model of the pinned PDB file.
Both deposits concern the same study. An independent experimental
replicate would require another source.

| Control | Observed result |
| --- | --- |
| Repeat group 5 and model 3 | Four source observations remained. The three Trp25 Hε1 rows mapped to serial 112 and the Leu26 HN row to 125. Trp6 H, serial 107, received none of those rows. |
| Remove HE1 with MolSysMT | The three Trp records stayed on the reference with `missing_atom` and no atom index. The Leu assignment survived. |
| Give two hydrogens in Trp6 the name HE1 | Each Trp record returned `ambiguous_atom`. |
| Place two copies in one test system | Each copy recovered the original Trp observations on its own atom axis. The source table still held four rows. |
| Limit sequence correspondence | The individual rows remained on the reference. Lookup from the unresolved group returned `None`. |
| Change the session time unit | The 8 h exchange half-life retained its value of 28,800 s. The session policy remained unchanged. |

The copies, omitted atom and duplicate name are controlled changes to
test systems. The external scientist's review remains open. This
example supplies no early protection, Φ or substitution energy target.

```bash
python -m devguide.evidence.tc5b_exchange
python -m pytest --receptor=llm devguide/evidence/test_tc5b_exchange.py devguide/evidence/test_folding_review.py
```

**Reproduction.** With the [pinned molecular inputs](evidence/family_profile.md#family-and-structure-controls)
and Pytest Receptor 1.2.2, all 19 focused checks and 325 checkout tests
passed. The two existing MolSysMT `StructuralAttributeOffAxisWarning`
warnings remained. The 15 README examples and the worked TC5b snippet
ran with the offline guards. The shared Python 3.14.10 environment
still reports four missing OpenFF Toolkit requirements in `pip check`.
The exchange example does not require OpenFF.

### Apomyoglobin pulse profiles

**Follow-up · 28 December 2026.** [Uzawa et al., Figure 1](https://pubmed.ncbi.nlm.nih.gov/18779573/#figures)
provide three illustrative amide profiles. The [checkout example](folding_and_stability.md#inspect-early-protection-in-apomyoglobin)
checks the source labels and discrete refolding delays on a separate
structural reference. This control tests correspondence and timing.
It provides no independent estimate of prediction accuracy.

**Structural input.** The [local fixture](evidence/1mbo.pdb.gz) is the
unmodified [1MBO archive file](https://files.rcsb.org/download/1MBO.pdb.gz)
from RCSB PDB, [Phillips, 1MBO](https://doi.org/10.2210/pdb1MBO/pdb),
revision 13 of 12 August 2026. [PDB archive data are available under CC0](https://www.rcsb.org/pages/policies).
The compressed SHA-256 is
`e058640a0719939e13560416a5d47a3dac5b88b76ac69e5bade4ce7d3192b58f`.
The decompressed SHA-256 is
`d7e07c844714def8303adb88ae4ca90d65950bf5b12aacc9dc4de2e3cee6a70c`.
The loader checks the compressed bytes before conversion. It never
downloads a replacement. We selected 1MBO after checking the
[1MBN caveat about Gln8 chirality](https://files.rcsb.org/header/1MBN.pdb).

| Check in [test_apomyoglobin.py](evidence/test_apomyoglobin.py) | Observation |
| --- | --- |
| Reorder groups and repeat V10 | Three source profiles remained. In panel order V10, A143 and V66 matched chain A groups 9, 142 and 65. Their backbone nitrogen serials were 75, 1141 and 533. |
| Check hydrogen coverage | All three amides retained their source classifications. No nitrogen was substituted for a missing proton. |
| Compare forms | HEM and OXY remained in the structure. Each position retained the chemical-state difference. A false structural sequence failed even when the mismatch was outside the displayed selection. |
| Change time units | Queries for 400 µs and 0.4 ms recovered the same profiles. The 6 ms delay also recovered all three. The 3.6 ms pulse duration was never counted as a refolding time. |
| Ask about an intermediate time | No profile sampled 1 ms. A separate synthetic record with a 1 ms observation changed only its own coverage. |
| Withdraw a profile | The source count fell to two. The now uncovered position remained available for structural inspection. |

Use the [same molecular environment](evidence/family_profile.md#family-and-structure-controls)
as for the native exchange checks. Run from the checkout root.

```bash
python -m devguide.evidence.apomyoglobin
python -m pytest --receptor=llm devguide/evidence/test_apomyoglobin.py devguide/evidence/test_folding_review.py devguide/evidence/test_tc5b_exchange.py
```

**Reproduction.** On Linux with Python 3.14.10 and Pytest Receptor
1.2.2, all 25 focused checks and all 331 checkout tests passed. The
two existing MolSysMT warnings and the unrelated OpenFF dependency
gaps described above remained. All 16 README examples and the three
folding guide snippets ran with the offline guards. The [independent
review](evidence/apomyoglobin_review.md) remains open.

### A family interval and three apo measurements

**Executed · 28 December 2026.** The [1MBO example](evidence/myoglobin_family.py)
places the three observations above and the PF00042.29 myoglobin
excerpt on a single copy. The [input record](evidence/myoglobin_family.md)
includes the source digests and the numbering conventions.

Can a reader reproduce the last covered residue from the source records?
Which probe has a family column? How does counting distinct aligned
strings affect the result? Compare the answers with
[lesson 15](../docs/cookbook/15_myoglobin.md) only after the reader has
recorded the positions and counts.

The [molecular checks](evidence/test_myoglobin_family.py) place V66 at
column 276, counting from zero. At that column 22 of 124 resolved
accessions carry valine. The lesson gives each distinct aligned string
one vote and recovers 20 of 101. V10 and A143 retain their observations
outside the interval. The [argument checks](../tests/test_family_fragment.py)
reject inconsistent placements before a molecular calculation. This
single overlap cannot establish an association between conservation
and early protection. Independent scientific review remains open.

### TC10b barrier evidence

**Follow-up · 28 December 2026.** The [published case](folding_and_stability.md#inspect-reported-phi-in-tc10b)
uses the [Culik et al. article](https://doi.org/10.1002/anie.201104085)
and the unmodified [2JOF archive file](https://files.rcsb.org/download/2JOF.pdb.gz)
under the [wwPDB CC0 dedication](https://www.rcsb.org/pages/policies).
The [local file](evidence/2jof.pdb.gz) contains 28 NMR models, revision 6
of 8 May 2024. Its compressed SHA-256 is
`2c0e07c5da1139888ca4d2ea4b5bd6fdf5f2be457dee05cb6e998fbde6de57ad`.

The [controls](evidence/test_tc10b_phi.py) check the complete sequence,
the two substitutions, reported uncertainty, residue names and IDs,
repeat selections, and repeated structures. ARG 16 and PRO 19 map to
groups 15 and 18 on the tested system. The near-zero P19A value remains
present. Withdrawing it yields no entry. SER 20 is outside this excerpt.
Incomplete form metadata prevents a resolved attribution in both
cases. No model fitting, energy estimate or independent scientist's
review has taken place.

```bash
python -m devguide.evidence.tc10b_phi
python -m pytest --receptor=llm devguide/evidence/test_tc10b_phi.py
```

## B2 property and variant comparisons

**31 December 2026 · B1, B2, C1 and M1.** The [biophysical review](evidence/biophysical_review.md)
uses measured areas and supplied assay records on separate axes. Require
an unchanged 181L total when a residue is requested twice. Withhold a
total if any required area is ineligible. Reverse the two 1TCD copies
and check that the supported difference changes sign. Withhold the
source for one partner and check absolute and relative denominators.
Require the 20-frame [WW result](evidence/phi_exposure.md#results) to
survive the move to the public exposure review.

For two assay tables, distinguish the absence of a pair from a rejected
difference, a point value and a bound. An observation reused in two
pairs remains one measurement. Test correlation, unit conversion and a
single changed condition separately. A declared sequence mismatch must
prevent assigning the thermal table to the [loaded myoglobin](../docs/cookbook/60_property_context.md).
An independent experiment with known replicates and uncertainties remains open.

The [folding controls](evidence/test_folding_evidence.py) check four
combinations of folding direction and form order under a non-default
unit policy. One reversal changes the sign and direction of a bound.
Two reversals preserve both. Repeat with a missing convention, a
non-energy and a different chemical state. The [projection](evidence/test_family_environment.py)
keeps reported free energies separate from folded fractions. For the
proposed predictor assessment, follow the [endpoint-specific reviews](folding_and_stability.md#proposed-first-reviews).

**Two measured values · 28 December 2026.** The [signed example](biophysical_properties.md#worked-comparison)
is now an [executable lesson](../docs/cookbook/12_properties.md).
The [installed controls](../tests/test_properties.py) use synthetic
readings and the real PyUnitWizard provider. They check all 25 pairs
of relations in both subtraction orders and vary the seven declared
conditions one at a time. These controls cover interpretation of supplied
records. Independent scientific review is pending.

**Before opening the lesson.** Ask a reader to work out the direction
and limits of each difference from the source readings. Then ask which
changes block the point estimate, which block only its uncertainty and
which are equivalent unit expressions.

| Control | Expected observation |
| --- | --- |
| Reference 10 kJ/mol and alternate 12,000 J/mol | Alternate minus reference gives +2 kJ/mol. Reversing the order gives −2 kJ/mol. |
| Alternate below 12,000 J/mol | The difference is below 2 kJ/mol. The reversed difference is above −2 kJ/mol. |
| Two upper limits | No finite difference bound follows. Both limits survive in the result. |
| Change 298.15 K to 25 °C, then to 300 K | The Celsius quantity agrees. The second change yields `different_temperature`. |
| Change processing while retaining a form ID | The measured form no longer matches the requested form. |
| Two zero concentrations on compatible scales | The molar difference is zero. A missing value remains unavailable. |
| Vary the correlation of the two standard uncertainties | The difference stays fixed. Unknown correlation leaves the combined uncertainty unavailable. |

```bash
python -m pytest --receptor=llm tests/test_properties.py tests/test_cookbook.py
```

For V1 validate a variant
reference against the [edit example](variants_and_proteoforms.md#edit-semantics).
Check that normalization is reversible and that unassessed variants retain
their input positions.

For B1 and V2 choose an independently measured endpoint with declared
conditions. Split at the protein or family level. Report signed bias,
absolute error and uncertainty for compatible quantities. For ranks, use
within-assay evaluation and retain the direction of every source scale.
Compare with a simple matched baseline. Report unassessed variants and
which proteins dominate the sample. Never pool two assays solely on
sequence identity.

### TC10b equilibrium energy

**B2 control · 28 December 2026.** Start with the
[independent questions](evidence/tc10b_review.md#equilibrium-review)
and [Barua et al.](https://doi.org/10.1093/protein/gzm082). Use the
[same 2JOF archive](#tc10b-barrier-evidence) as the kinetic example.
The [worked case](folding_and_stability.md#inspect-an-equilibrium-estimate-in-tc10b)
reads the reported folding convention, uncertainty and temperature.

The [tests](evidence/test_tc10b_ddg.py) check the source value, units
and uncertainty independently from the eligibility of a comparison.
Group 13 maps to SER 14. Group 14 has no observation in this excerpt.
Querying the first group twice and repeating the first model must
preserve a single study record. Substituting the kinetic study's
reference must fail even though the letters match. This is a check
of transcription, attribution and placement. No predictor is scored.

```bash
python -m devguide.evidence.tc10b_ddg
python -m pytest --receptor=llm devguide/evidence/test_tc10b_ddg.py
```

### Folding Phi and conservation in Pin1 WW

**30 December 2026 · B1, F1, F3 and M1.** Use the [source review](evidence/ww_phi.md)
and [lesson 26](../docs/cookbook/26_phi_conservation.md).
The [controls](evidence/test_ww_phi.py) check the raw seed accessions,
the original letters, the structural numbering and the reported spans.
The lesson checks the full comparison on all 20 models.

| Control | Observation |
| --- | --- |
| Count the single-site section | 62 comparisons at 32 positions. Of these, 44 have a reported Φ at 55 °C at 26 positions. |
| Require 75% observed weight under both family rules | S19 has only two observed letters. The comparison retains 25 positions. |
| Require overlapping area ranges | Of 148 pairs, 43 have overlapping Φ spans. The larger span coincides with a higher reference frequency in 45 pairs, a lower frequency in 59 and a tie in one. |
| Restrict to the authors' consensus positions | With 20 eligible positions, 30 pairs have a higher frequency, 28 a lower one and none tie. |
| Require both means to fall within the other area range | The corresponding higher and lower counts are 16 and 22 for the full set, then 11 and 10 for the subset. |
| Divide each protein's vote among its domains | All 25 frequencies change. The direction counts agree under both weighting rules. |

Pairs share positions. The counts describe the selected panel and the
reported Φ spans. Independent review remains open.

### Pin WW and a change in chemical state

**B2 and V3 control · 29 December 2026.** The [archived comparison](evidence/pin_ww.md)
checks a measured folding ΔΔG on a pair with fully described termini
and a single documented difference in chemical state. The
[molecular checks](evidence/test_pin_ww.py) retain one record across two
models of 2KCF. They distinguish the site reported in the supplement
from the separate Trp/Phe mismatch in the structure. The printed
difference survives a check on the rounding of the individual values.
The [source record](evidence/pin_ww.md#evidence-and-interpretation)
explains the choice of solution label and interpretation of the ± term.

The [installed controls](../tests/test_folding_forms.py) also check
all four combinations of process and subtraction order under a
non-default unit policy. Bounds, unknown conditions, indistinguishable
forms and incomplete sequences must preserve the distinction between
the two scopes. Compare with [TC10b](#tc10b-equilibrium-energy), where
the substitution is known but the chemical state is unresolved.
Independent scientific review remains open.

### One reported substitution in WW

**B2, V1, V3 and M1 · 29 December 2026.** The [source record](evidence/ww_substitution.md)
explains the single-substitution contrast in Price et al. (2011).
The [controls](evidence/test_ww_substitution.py) check the sequences
and expected ion masses, the agreement between Tables 1 and 2, the
sign and conversion of the fitted coefficient and its standard error.
The assignment at the reported position changes between two loaded
models. A repeated selection and a repeated model retain a single
record. Two neighboring positions are ambiguous.

[Lesson 17](../docs/cookbook/17_ww_substitution.md) gives the worked
answer. Compare it with the unresolved [TC10b observation](#tc10b-equilibrium-energy)
and the [chemical contrast](#pin-ww-and-a-change-in-chemical-state).
Only the present case permits assignment of a folding ΔΔG to one
substitution. Independent review of the source interpretation remains open.

### Two WW pairs and one structure

**Executed control · 29 December 2026.** [Lesson 21](../docs/cookbook/21_proteoform_ddg.md)
uses the same two records in reverse study order. Select each ordered
pair independently. Recover the Pin WW and 30g whole-form measurement
and the 5-F minus 5 coefficient with their respective standard errors.
Only the second pair supports a single-substitution assignment. Selecting
the structural form as the alternate must leave both measurements out.

The [pair tests](evidence/test_proteoform_measurements.py) withhold the
map, add a processing difference and exercise a partly ambiguous repeat.
With [TC10b](evidence/tc10b_review.md#equilibrium-review), recover the
position and printed uncertainty while withholding both normalized
results and any interpretation of the uncertainty as a standard error.
The [molecular test](evidence/test_ww_substitution.py) follows one source
through two models of 2KCF. The [core tests](../tests/test_proteoform_ddg.py)
preserve input occurrences, bound direction and uncertainty under a
different PyUnitWizard policy. These controls assess attribution and
record handling. Independent validation of the assays remains open.

### Retrospective folding errors

**B2 and V2 · 29 December 2026.** [Lesson 18](../docs/cookbook/18_ddg_benchmark.md)
starts with the [installed API](../docs/api.md#compare-a-saved-prediction-with-a-measurement)
on a controlled pair. The [archive check](evidence/ddg_benchmark.md)
then holds the direct prediction columns fixed through two changes
of reference. Of 461 revised observations, 434 have both estimates.
Five PDB entries supply 242 of those pairs. Compare the zero-change
baseline, signed errors, within-entry rank coverage and paired interval.
The direct DDGun MAE differs from the paper on the initial archive.
[Regression tests](evidence/test_ddg_benchmark.py) cover the join,
reversal, omissions, reference changes and paired resampling. The
archives do not establish method generalization to an unseen family.

## V1 complete forms

**31 December 2026.** The [source-site control](../docs/cookbook/37_feature_sites.md)
places a precursor segment against a gap and retains two candidate
intervals for one modification. Only one of the two has an invariant
partner. Neither inherits a fraction of the occupancy. The
[map tests](evidence/test_variant_context.py) also require a split
counterpart, a budget limit, unresolved letters and reversed lookup.
These invented assertions test correspondence, with no independent
evidence of chemistry or processing.

**Executed control · 29 December 2026.** [Lesson 19](../docs/cookbook/19_proteoforms.md)
locates a deletion on two complete axes and checks its inverse.
An ambiguous repeat leaves one independently supported substitution.
An exhausted cell budget leaves the sequence comparison unevaluated.
Using the existing [Pin WW](evidence/pin_ww.md) and
[5 and 5-F](evidence/ww_substitution.md) inputs, recover a chemical
difference in the first pair and exactly one substitution at position
10 in the second. No structural placement follows from these maps alone.

## V3 observed effects

**31 December 2026.** [Lesson 38](../docs/cookbook/38_variant_effects.md)
preserves four occurrences and two usable differences, +2 and 0.
The paired standard error of 0.4 belongs to the first observation.
The earlier direction disagrees. A same-day forecast leaves the same
measurement and no eligible direction. [Batch checks](../tests/test_variant_effects.py)
retain both readings when context differs and prevent a mismatched
reference map from entering a series. [Molecular controls](evidence/test_variant_context.py)
recover the same form difference for a complete map, an unevaluated map
and no map. Only the first supplies a unique substitution.

**Energy regression.** With PyUnitWizard `0185077ff7654830a2f58be71b4d999e76f034a1`
in a fresh process, first using `puw.context(default_form="pint",
standard_units=["kcal/mol", "nm", "ps"])` and then asking for
`puw.get_dimensionality("1 kJ/mol")` raised `KeyError("string")` after
context exit. Five isolated energy checks failed. Asking PyUnitWizard for
the dimensionality of `puw.quantity(1, unit)` preserves the explicit unit
and the caller's standards. The [fresh-process regression](../tests/test_proteoform_ddg.py)
recovers 4.184 kJ/mol for 1 kcal/mol both inside and after the context.
The underlying string introspection remains a provider issue.

Check [folded fractions](biophysical_properties.md#review-observed-folding-changes)
with a measured zero, missing reading and a change of conditions.
Preserve the form records when a single position cannot be assigned.
The [synthetic controls](evidence/test_folding_evidence.py) check a
comparison rule. Assessing essentiality would require a definition of
the folding outcome, coverage of alternatives, replication and uncertainty
under stated conditions. A frequency ranking cannot validate it.

Use the [matched readings](variants_and_proteoforms.md#observed-and-predicted-effects)
in two reviews. Withhold the alternate measurement in the first. Preserve
the prior prediction and report no observed difference yet. Restore the
measurement in the second. Require a difference of +2 on the stated scale
and an explicit disagreement in direction. Repeat without a forecast.
The difference must be unchanged. Substitute a reading from an assay
with no established equivalence and require a reason to withhold the
difference again. Check that all original records remain readable.

For [candidate Y](protein_design.md#reviewing-an-enzyme-brief), verify
that the whole-form difference of +3 remains reportable despite the
additional change outside the specified region. Attribution to the
region remains unresolved.
Repeat with the [historical enzyme](scientific_vision.md#first-design-review).
Verify when the prediction was recorded and which outcomes its author
could already see. Hiding a record from a reviewer tests interpretation.
It cannot establish independent predictive performance.

## R1 representation coverage

The [token control](protein_representations.md#worked-position-control)
must distinguish 3/5 from 5/5 positions after pooling, despite equal
vector length. Include a missing segment, a multi-token position,
reordered inputs and incompatible layers. Require explicit maps and
provider revisions. For R2 compare with a baseline using the same
downstream estimator, held-out families, coverage and tuning budget.
Reporting only a representation's reconstruction error is insufficient.

## D1 candidate review

**Executed subset · 29 December 2026.** The [two proposals](protein_design.md#executed-review-of-the-supplied-proposals)
and [lesson 20](../docs/cookbook/20_design_review.md) check a withheld
reading, a disagreement with a forecast and an outside change. Two
eligible records on opposite sides of a requirement yield a conflict
even when one is repeated. An incompatible record stays visible on its
own check. These are synthetic controls. The plan and attempt tests
below remain separate work.

Use the [change cases](protein_design.md#reviewing-a-change). Distinguish
a revised problem, a different plan, a repeated execution and a new
assessment. Assess a supplied candidate with unknown generation history.
Confirm that an unexecuted plan supplies no observation.

Reopen the [two supplied candidates](protein_design.md#reviewing-an-enzyme-brief)
and verify each named constraint, independent evidence and unresolved
requirement. A missing assessment must not count as satisfied. A failed
attempt without a candidate contributes to the attempt denominator.
For D2 introduce duplicate identities, aborted searches and truncated
witnesses. Check a parentless brief separately. A missing reference for
a requested redesign is an error. A proposal explicitly made without a
parent can still be assessed against absolute requirements.

For D3 verify that specialist results retain partner identities and
that shared generating evidence is counted once. Exchange one partner
occurrence. Preserve the protein's identity and flag the association
claim for review with BindingMT.

## D4 and D5 product evidence

For [D4](protein_design.md#regional-redesign) supply one proposal that
respects the region but lacks an observation on a retained property.
Give the other a favorable observation and a change outside the region.
Neither satisfies every requirement. Correct the region map in a new
revision and check which finding must be reopened. A directly measured
value on an independently identified sample should survive. Include the
[positive control](protein_design.md#reviewing-an-enzyme-brief) where X
eventually has independent support for every requirement.

For [D5](protein_design.md#collaboration-with-peptidemt) require one
isolated peptide result, two protein placements and a separate observation
on the whole reagent. Swap display labels, then remove the observation.
Both placements still link to one peptide result. The whole-product
property is now unknown. In a separate run supply two candidate placements
for a single occurrence. Report ambiguity, with no extra copy inferred.

In the [three-format review](scientific_vision.md#one-purpose-three-molecular-formats),
add the unfavorable storage result first. The fusion now fails a requirement.
Next remove that requirement in a revised brief for immediate use. The
original brief still fails for the fusion and the observation remains
unchanged. A missing peptide reagent measurement remains missing.

### Five follow-up controls

**31 December 2026.** The [study notes](evidence/milestones.md)
record the source revisions and remaining questions.

| Exercise | Check |
| --- | --- |
| [Relative exposure](../docs/cookbook/27_relative_exposure.md) | Compare the 25 and 20 Pin1 WW positions after rescaling absolute area. Count 17 eligible CAfn2 positions once each. |
| [Disorder panel](../docs/cookbook/28_disorder_panel.md) | Separate the 318 direct-input candidates from the 319 reference proteins. Keep the unknown local checkpoint result explicit. |
| [S669 and S461](../docs/cookbook/29_stability_sources.md) | Check original and archived values, the shared population and the zero-change baseline. |
| [Historical enzyme review](../docs/cookbook/30_enzyme_review.md) | Keep the unknown scope and missing measurement conditions visible. Check physical bounds, missing evidence and attempt identities in the [independent software controls](../tests/test_design_properties.py). |
| [Whole product](../docs/cookbook/31_peptide_product.md) | Change the requirement and withdraw a reading while keeping the isolated reference and both placements. |

## Evidence of design utility

Report separately whether a proposal followed the brief and whether the
complete product met the stated purpose. Use the original brief and an
independent assessment of product outcomes. Compare with the existing
practice for the same question, resources and eligible population.

For example, if only two of ten distinct proposals have complete outcome
data and both meet the brief, report two supported cases, eight unknowns
and coverage of 2/10. The 2/2 among evaluated proposals cannot establish
the success rate for all ten. Report how the evaluated subset was chosen,
and count failures to produce a proposal separately. If only favored
candidates received independent assessment, leave comparative superiority
open. A successful demonstration of record handling settles none of these
performance claims.

## E1 · Occurrence integrity

**Inputs.** The [four-case study](evidence/README.md) and its independent
fixture hash. **Expected.** The same four identities survive a permutation.
A swapped payload, duplicated identifier or changed required field cannot
produce an apparently verified comparison. A disagreement identifies the
occurrence and field when available. Repeat in another process with
provider imports and networking restricted.

## E2 · Scope of a map revision

Change one structural dependency in a new revision.
Identify the affected observations and conclusions and verify that the
unrelated sequence result remains intact. Test missing artifacts, invalid
internal references and relocation of a complete bundle. A positive result
demonstrates traceable interpretation only. The [offline control](evidence/README.md#review-a-map-revision)
covers the fixed study and its position swap. Relocating a production
export with external artifacts remains a separate check.

## Deliverable of a benchmark

Publish a machine-readable case inventory, input and method revisions,
predeclared eligible population, split and baseline, counts by exclusion
reason, uncertainty and limitations. Include an independent replay, cost
and a [qualification record](validation.md#qualification-record). Keep
contract checks, numerical agreement with a provider and experimental
performance as separate outcomes. An inconclusive study is a valid result.
