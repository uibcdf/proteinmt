# ProteinMT Python API

Use `import proteinmt as pmt`. The six namespaces below are public
and experimental. Import the record types from the same namespaces.
Use `help(pmt.biophysics.assess_folding_evidence)` or the corresponding
function for full parameter names and defaults. In IPython and Jupyter,
evaluate a result on its own line for a short summary. For example,
`review.entries` shows why specific comparisons were excluded.
Read `review.entries[0].record` for the energy and its relation.
Use `repr(result)` for the ordinary Python representation. The [cookbook](cookbook/README.md)
includes an executable call to each public function.

## Characterization

Pass a loaded MolSysMT system as the first argument. Selections specify
the groups to show. Calculations use the surrounding system. A protein
group is a residue. `group_index` is zero-based and local to the input.
Keep the deposited `group_id` as a label.

| Function | Input and result |
| --- | --- |
| `pmt.characterization.get_structural_regions` | One system. Inspect `regions`, `requested_positions` and `backbone`. Regions retain their full extent, overlap and boundary evidence. |
| `pmt.characterization.get_residue_environment` | One system. Inspect `rows` for exposure and coverage, and set `contact_threshold="4 angstroms"` to include neighbors. |
| `pmt.characterization.summarize_structure` | An existing environment report or series. Inspect [counts by chain and changes within a state](#summarize-an-existing-environment). |
| `pmt.characterization.compare_structural_regions` | Query and reference systems. Choose one chain per side. `for_group(i)` distinguishes changes of assignment, extent and unresolved correspondence. |
| `pmt.characterization.compare_residue_environments` | Query and reference systems, `selection` and a length threshold. Compare contacts and exposure. Set `with_distances=True` for pair distances. |
| `pmt.characterization.compare_assignments` | An existing region report and a `PositionEvidence` from a MolSysMT correspondence report. Supply `reference_report` for a second system. Inspect matching, differing and unpaired groups. |

For the two getters, `structure_index` selects one frame, defaulting to
0. `structure_indices` requests a series, including for a single item.
Supply only one of these arguments. Regions default to all groups.
Environments default to amino acids of the chosen `molecule_type`.
An explicit selection can retain other groups with their issues.
Use `series.frames` for requested order, `series.for_group(i)` for an
unweighted summary over distinct indices. For either comparison, the
first system is the query. Each system has its own chain and structure
indices. Either single-frame argument set to `None` selects frame 0
on that side, even when both systems are the same object.

### Summarize an existing environment

`summarize_structure(environment, *, return_recorda=False)` reuses the
measurements from `get_residue_environment`. The result preserves
`series.frames` in request order. Its own `frames` count each loaded
structure index once. Duplicate requests with inconsistent chemical
states raise an error. Use `frame = summary.for_structure(i)` and
inspect `frame.report` for all requested rows, `frame.excluded_groups`
for non-amino acids and `frame.residues` for distinct selected amino
acids. `frame.for_chain(k)` restricts the same summary to a loaded
chain index. `None` selects residues with no assigned chain.

| Read on a residue summary | Interpretation |
| --- | --- |
| `assignments` and `supported` | Original labels and the subset supported by chain order. |
| `coverage` and `fraction("H")` | Supported residues over selected amino acids, then helical residues over supported residues. An empty denominator gives `None`. The other classes are `E` and `C`. |
| `regions`, `clipped` and `unbounded` | Each intersected run once, runs extending outside the selection and runs with uncertain limits. A run can belong to both subsets. |
| `region_issues`, `heavy_atom_issues`, `sasa_issues` and `contact_issues` | Reasons keyed by original group index. A contact calculation can be unrequested. A measured zero remains a value. |

Use `summary.for_state(k)` for groups with `selection_changes` or
`incomplete_support` across the selected frames of one chemical state.
Compare `class_changes` with `repeated_support`, the groups supported
in at least two frames. Compare `extent_changes` with `repeated_bounds`,
which requires two bounded runs of the same class at that group.
`summary.for_group(i, chemical_state_index=k)` returns the regional
observations underlying the comparison. See [181L](cookbook/51_structure_summary.md)
and [Trp-Cage](cookbook/52_frame_changes.md). The optional Recorda
profile is `structure_summary`.

### Look up one residue

Pass the original **query group index** to `for_group(i)`. For example,
after `selection=[9, 4, 9]` use `for_group(4)` to inspect the second row.
Repetitions stay in the ordered result. A lookup reuses existing data.

| Result | `for_group(i)` returns | Inspect |
| --- | --- | --- |
| `RegionReport` | `RegionObservation` | `region` with its complete extent, or `issue` such as `unassessed_chain` |
| `EnvironmentReport` | `ResidueEnvironment` | `sasa`, `neighbors`, coverage and issues. Use `report.frame.for_group(i)` for the region observation. |
| `RegionSeries` | `RegionProfile` | `counts`, `coverage` and `extents` for one chemical state |
| `EnvironmentSeries` | `EnvironmentProfile` | `observations`, `sasa` and `contacts`. Use `series.frames[k].for_group(i)` for one requested frame. |
| `RegionComparison` | `RegionMatch` or `None` | `differences` and `issues`. A group on the query chain can lack a region. |
| `EnvironmentComparison` | `ResidueChange` | `query`, `reference`, `delta_sasa`, `contacts` and `issue` |

Boolean and noninteger lookups raise `TypeError`. A group outside
the requested selection or query chain raises `ValueError`, even if
it contributed to the surrounding context. In a series, a group
selected on some frames has `not_selected` entries on the others.
If several chemical states occur, pass `chemical_state_index` to
`series.for_group`. See [regions](cookbook/01_regions.md) and
[models](cookbook/02_models.md).

### Inspect one region in one structure

Call `report.region_for_group(i)` on the result of
`get_residue_environment`. For a series with several distinct structures,
choose the loaded frame explicitly using
`series.region_for_group(i, structure_index=j)`. A series of repeated
requests for a single index needs no further choice.

| `RegionEnvironment` field | Meaning |
| --- | --- |
| `anchor` | The original selected `ResidueEnvironment`, including its area and neighbors when available. |
| `region` | The supported region. Check `groups`, `overlap`, `bounded` and the two boundaries. |
| `rows` | All residues in the supported region in path order, once each. The full context may include residues omitted from the selection. |
| `issue` | If the region is unavailable, this explains why `region` is `None` and `rows` is empty. Check the anchor's own coverage separately. |
| `structure_index`, `structure_id`, `chemical_state_index`, `context`, `contact_threshold` | Original frame, optional label, state, area calculation context and contact cutoff. Physical quantities keep their units. |

On a region or environment series, `for_structure(j)` returns the original
frame report. With `structure_indices=[2, 0, 2]`, `for_structure(0)` is
`frames[1]`. A missing index or a group outside the chosen frame's
selection raises `ValueError`. Boolean and noninteger indices raise
`TypeError`. These methods read the existing reports. See the
[worked profile](cookbook/02_models.md#inspect-the-region-around-one-residue).

## Family

| Function | Input and result |
| --- | --- |
| `pmt.family.get_conservation_profile` | Supply aligned `AlignedRow(occurrence_id, aligned, sample_id)` records and `reference` naming one occurrence. Inspect columns, counts, coverage, `reference_columns` and `reference_frequencies`. |
| `pmt.family.review_family_sampling` | A sample-counted profile and a mapping from sample ID to stratum. Inspect `for_position(i)` before and after giving each stratum equal weight. |
| `pmt.family.review_family_partition` | Check a [supplied inventory](#check-a-family-partition) for shared annotations, indirect links, missing assignments and exact sequence repeats. |
| `pmt.family.compare_conservation_profiles` | Two profiles sharing the ungapped reference. Inspect changed frequencies and contributing source positions. |
| `pmt.family.project_family_environment` | A loaded system and a profile, or `None` with `reference_sequence`. Inspect `placements` and `for_group(i)`. Only identical matches receive column values. |
| `pmt.family.review_deposited_sequence` | Match a MolSysMT declaration to the [existing copies and sequence](#read-the-deposited-numbering). |
| `pmt.family.review_coordinate_evidence` | Read [supplied coordinate records](#inspect-the-origin-of-coordinates) by structure, copy, interval or region. |
| `pmt.family.compare_coordinate_evidence` | Inspect source changes on the same projection and system revision. |
| `pmt.family.assess_domain_architecture` | A `pmt.variant.ProteinForm` and supplied `DomainMatch` records. Inspect `assessments`, `ordered`, `coverage`, `for_family(id)`, `for_position(i)` or `for_group(environment, group_index)`. |

Each column index and ungapped reference position starts at zero.
The last two axes can diverge at an insertion. Use `count_by="sample"`
when the sampling IDs are known. Set explicit `min_observed` and
`min_coverage` for sampling and profile comparisons. See the
[family lesson](cookbook/03_family.md) and [Pfam on two copies of 1TCD](cookbook/07_tim_family.md).

Use `profile.source_positions(column_index)` to recover the zero-based
position within each ungapped occurrence. Gaps return `None` and
unresolved letters retain their place. When comparing alignments,
`review.changed_occurrences(position)` reports changed contributors
even when the letter counts agree.

### Read the deposited numbering

`review_deposited_sequence(environment, declaration, *, source, reference_start=None, return_recorda=False)`
uses a `FamilyEnvironment` with or without family data. Pass the
`molsysmt.deposited_sequence@1` result of
`msm.topology.get_deposited_sequence(original_document)`. Identify the
document in `source`. MolSysMT reads the document, converts the monomers
and supplies the molecular correspondence. The comparison requires the
exact loaded chain ID and the full reference sequence. To check an
explicit contiguous fragment, supply its zero-based `reference_start`.
This offset is independent of `family_start`. Check that both documents
use the same chain identifiers. PDBx may use a label asym ID where a
PDB file uses an author chain ID. An ID match alone cannot establish
which copy a depositor intended. A conversion to one-letter codes also
cannot establish the chemical identity of a modified residue.

Use `for_chain(k).issue` for unavailable IDs, absent declarations,
unresolved monomers and sequence discrepancies. An affected copy retains
any declared rows without assigning them to the reference. Duplicate
loaded IDs are ambiguous and raise an error. `for_position(i)` returns
one row or `None` per copy in placement order. `for_group(g)` follows
a selected identical pair. Each row separates `deposit_index`,
`reference_position`, `group_index` and three file identifiers.
`for_chain(k).for_label("9", numbering="author", insertion_code=None)`
returns all exact matches without an insertion code. Pass the code to
select an insertion. `numbering="pdb"` uses PDB numbering, while
`"label"` addresses the label sequence ID without an insertion code.
See [two different numbering schemes](cookbook/53_deposit_numbers.md).

### Inspect the origin of coordinates

`review_coordinate_evidence(environment, *, system_id, records=(), return_recorda=False)`
uses the same kind of environment. Supply an identifier for the exact
loaded revision, including any preparation. Each `CoordinateRecord`
requires that `system_id`, a `source` identifier, `structure_index`,
`chain_index`, `reference_position`, `group_index` and `origin` as
keywords. All indices start at zero. An `observed` or `reconstructed`
claim requires an identical pair. An `unavailable` claim requires an
explicit gap and `group_index=None`. A source may report a position
only once per structure and chain. Unreported origins stay `unknown`,
including gaps. Disagreements remain `conflicting`. Keep the original
documents to verify the claims and the extent of atom coverage.

Pass `structure_index` for multiple distinct structures. `for_position(i)`
reads one position per copy. `for_group(g)` reads a selected identical
pair or returns `None` for a selected unpaired residue. Use
`for_chain(k, start=i, stop=j)` for a half-open interval of the full
reference, or omit both bounds for the complete copy. The coverage
reports `counts` across all those positions and `selected_counts` for
the selected overlap. `region_for_group(g)` follows the structural run
in path order, lists `unmapped_groups` separately and retains the
original `RegionEnvironment` in `environment`. Use `region` for the
run and `issue` for the reason when it is unresolved.

`compare_coordinate_evidence(before, after, *, return_recorda=False)`
requires the same environment object and system ID. `changes` keeps
additions, revisions and withdrawals in structure, chain and position
order. Reordering the records has no effect. `origin_changes` is the
subset whose reported origin changed. See the [correction exercise](cookbook/54_coordinate_history.md).
The three family operations above support `return_recorda=True` for
`(result, operation_record)` under the profiles `deposited_sequence`,
`coordinate_evidence` and `coordinate_revision` respectively.

### Check a family partition

`review_family_partition(annotations, *, source, development=None, evaluation=None, sequences=None, return_recorda=False)`
uses NetworkX through the `family` extra. Map each unique protein ID
to a collection of distinct family identifiers from the named release.
Use an empty collection when the protein lacks an assignment.
Supply both sets of protein IDs for a disjoint, exhaustive split with
two nonempty parts. Omitting both sets treats all proteins as evaluation
records and leaves development membership unknown. Optional `sequences`
maps the very same IDs to ungapped uppercase letters.

The returned `FamilyPartition` keeps the supplied inventory. Its `blocks`
link proteins through every shared annotation, including multi-domain
bridges. `block_for(id)` gives the complete block, `None` for an unassigned
protein and a `KeyError` for an unknown ID. `repeated_sequences` reports
literal sequence matches separately. `shared_blocks` and `shared_sequences`
report crossings of the declared split. An unavailable check gives `None`.
An empty tuple means the check ran and detected no crossing.

Review `unassigned` and `issues` before drawing a conclusion. Similarity,
ancestry and the completeness of a provider's development inventory cannot
be certified by these checks. See [lesson 49](cookbook/49_family_panel.md).
The Recorda profile is `family_partition`.

### An aligned fragment on a complete sequence

When the family reference covers one contiguous interval, supply
`reference_sequence=letters, family_start=start` to
`pmt.family.project_family_environment`. For
`pmt.biophysics.assess_folding_evidence`, pass the same `family` and
`family_start`. Its complete sequence comes from the reference form.

`family_start` is the zero-based position of the first ungapped
family letter in the complete sequence. The whole ungapped row must
match there. Specify the occurrence explicitly even for a repeated
fragment. Omitting the start keeps the original full-match requirement
when both sequences are provided. Without a separate reference sequence,
the family row itself defines the complete axis.

| Field on `environment.for_group(i)` | Meaning |
| --- | --- |
| `reference_position` | Position in the complete sequence, also used by folding and position profiles |
| `family_position` | Position within the ungapped family reference, used by profile comparisons |
| `column_index` | Original alignment column, including any preceding insertions |

Outside the interval, a mapped residue can still be `identical` and have
structural and experimental evidence. Its two family indices, column and
frequency are `None`. Inside the interval, an unavailable count can
still have both indices. A profile comparison's `for_group` returns
`None` for a residue outside the interval. See the
[worked myoglobin example](cookbook/15_myoglobin.md).

### Conservation at a reference position

`environment.conservation_at(i)` uses the zero-based position on the
complete reference sequence. A `FoldingReview` exposes the same data
through `review.for_position(i).conservation`. This lookup works even
when the selection excludes the residue or a copy has an ambiguous map.
Use `review.for_group(g)` to start at a selected, identically paired
MolSysMT group.

With no profile the result is `None`. Otherwise the returned
`pmt.family.FamilyPosition` retains the original `profile`. Inspect its
`reference_position`, `reference_symbol`, `family_position`, `column_index`,
`column` and `reference_frequency`. Read `column.observed`,
`column.requested` and `column.coverage` alongside the frequency.
The denominator for frequency is the number of resolved observations.
The denominator for coverage is the number of requested units in
`profile.count_by`.

| Reason in `issues` | What remains available |
| --- | --- |
| `outside_family_interval` | Full position and symbol, with no alignment column |
| `sample_counts_unavailable` | Both family indices and the original `profile.issues`. Counts by occurrence remain separate |
| `unresolved_reference` | Alignment indices and any available column counts. Reference frequency is undefined |

### Supplied domain intervals

Create `DomainMatch(match_id, family_id, source, start, stop, complete=None)`.
Use a distinct match ID per observation, a versioned family label and
a source `ProteinForm`. Both forms need exact ungapped uppercase sequences.
The interval is zero-based and excludes `stop`. Record `complete=True`
only if the source explicitly identifies a complete domain.

MolSysMT aligns the complete forms and checks agreement for each source
interval using its default scoring. Optional `max_alignments` and
`max_alignment_cells` apply per match. `DomainAssessment.witnesses` holds
the maps examined as evidence of agreement or conflict. Two conflicting
maps need not exhaust the alternatives. An unfinished search can retain
a witness. Only `agreed` assessments supply `covered_positions` and
`interval_coverage`, using identical, resolved pairs.

`ordered` lists supported matches by their first covered position.
`coverage` measures their union on the subject. It is `None` if no map
was agreed. `scope` describes a single supplied match. Only an explicitly
complete match covering its entire interval and the entire subject can
have `whole_form` scope. This operation makes no family assignment.

Use a projection on the exact subject sequence. With a family profile,
its reference occurrence ID must also match `subject.form_id`.
`for_group` returns `None` if the position is unresolved and an empty
tuple if a mapped position has no supported match. See
[domain and alignment controls](cookbook/08_domains.md).

### Domain coverage on a chain

`architecture.for_chain(environment, chain_index)` returns one
`pmt.family.DomainCoverage` per supplied match, in input order. Use
the original integer chain index from `environment.for_group(i)`.
The projection must include exactly one placement for that chain.
The calculation reads the complete stored map, even if the display
selection contains only one residue.

| Attribute | Meaning |
| --- | --- |
| `interval_length` | Length of the supplied annotation on its source. |
| `subject_count` | Resolved identities on the subject form. |
| `represented_count` and `represented_groups` | Identities also paired identically on this chain, with original molecular group indices in subject order. |
| `gap_positions` | Zero-based positions supported on the subject but always aligned to a gap in this chain. |
| `assessment` and `placement` | Original interval and chain reports, including status, witnesses and reasons for stopping. |

A failed interval comparison leaves both counts unknown. A failed chain
comparison leaves the subject count intact. An evaluated map can give
zero supported identities. Ambiguities and substitutions contribute to
neither the represented groups nor the gap list. These are sequence
correspondences. Coordinate origin requires separate evidence. See the
[5IP4 exercise](cookbook/09_doublecortin.md).

## Function

`pmt.function.assess_functional_annotation` takes a subject `ProteinForm`,
one `FunctionalHypothesis` and an optional iterable of `FunctionalEvidence`.
It returns a `FunctionalAssessment`. [Lesson 10](cookbook/10_function.md)
reviews one original claim on a fragment and two molecular copies.
For the source statements supporting a stored field, use Sabueso's
`Card.annotation_support`. Use the ProteinMT review to ask how a
specified claim and its context apply to the subject form and to
each loaded copy. See the [scope comparison](../devguide/public_api_design.md#functional-claims).

### Inspect multiple functional claims

`pmt.function.review_functional_context` accepts an existing
`ProteinCharacterization` and an ordered iterable of `FunctionalAssessment`
reports. Use `review_functional_context(protein, assessments, *, profiles=None, return_recorda=False)`.
Each assessment must address the exact characterized form. Use a single
assessment per complete hypothesis. For a family projection the reference
occurrence must match the subject ID, as in `FunctionalAssessment.for_chain`.
Supply optional `profiles` as a mapping from names to `ProfileProjection`
reports from the same molecular projection. Labelled comparisons must name
the characterized form. An empty claim list allows profile inspection alone.

| Query | Result |
| --- | --- |
| `for_evidence(id)` | All assessments using the original observation, including excluded uses. `evidence_ids` counts each original once. Conflicting records under one ID raise an error. |
| `for_position(i)` | The reference `protein` position, all overlapping `claims` and named `profiles` with original scores and masks. |
| `for_group(g, structure_index=i)` | A `FunctionalSite` with the molecular `residue` and its `position`. A group without an identical pair has `position=None`. |
| `for_claim(hypothesis)` | The original `assessment`, mapped `positions`, complete chain `copies` and selected frame views. Use the full hypothesis including its original context. |
| `for_structure(i)`, `region_for_group(g, structure_index=i)` and `for_domain(id, structure_index=i)` | A `FunctionalScope` for a frame, complete region or selected part of a domain. A domain with unresolved placement yields `None`. |

For a claim, `domain_overlap` gives shared reference positions by
domain match ID. `profile_coverage(name)` uses its complete mapped
interval. Use `profile_coverage(name, chain_index=k)` to restrict that
count to the complete represented copy. `for_chain(k)` gives the complete representation and
`for_structure(i)` restricts the view to selected groups. Unknown
claim correspondence gives `None` for these position and frame summaries.
Inspect `assessment.source_status` and `assessment.subject_status`
for the evidence balance.

On a scope, use `for_chain(k)`, `for_group(g)`, `rows` and `selected`.
`claim_positions` counts distinct positions per represented hypothesis.
`profile_coverage(name, selected_only=True)` restricts the count to
the selection. The default includes all identical positions in the scope.
`ProfileProjection.coverage_for_positions(indices)` accepts an ordered
iterable of reference positions and counts each once. Scores retain their
original endpoint and eligibility. See the [5IP4 example](cookbook/65_claim_coverage.md).

Both functional operations accept `return_recorda=True` for a result
and operation view under `functional_annotation` or `functional_context`.

### Describe the source

- `FunctionalHypothesis(source, term_id, vocabulary_release, context, interval=None)`
  names the original `ProteinForm`, a term, its versioned label space and
  a context identifier covering relevant conditions and organism. Use
  `None` for unknown release or context. The default scope is the whole
  form. An explicit `(start, stop)` is a nonempty zero-based interval
  excluding `stop`. A region and a whole-form claim remain distinct even
  if their bounds agree. Both forms require ungapped uppercase sequences.
- `FunctionalEvidence(evidence_id, hypothesis, method, input_id, outcome,
  reported_score=None, threshold=None)` describes one original observation.
  Attach its own hypothesis. Use the original occurrence ID, including
  for a local copy, a method with its revision when known and an identifier
  for the effective input. Use `None` when that input is unknown. Keep
  the printed score and cutoff as text. A `score_only` record requires
  the score. ProteinMT applies no numerical cutoff.

Each `EvidenceReview` in `rows` retains the original `evidence` in input
order. Its `issues` name differing fields or missing context, release or
input. Only rows with no issues contribute a direction. The call rejects
duplicate observation IDs and inconsistent descriptions under one form ID.
The caller supplies these identifiers and the evidence direction. The
operation performs no lookup, ontology expansion or score calibration.

### Read the evidence separately from the map

| `source_status` | Meaning within the supplied records |
| --- | --- |
| `supported` or `contradicted` | The only explicit direction for the exact claim is `supports` or `contradicts`, respectively. |
| `conflicting` | Both directions occur. Repeated support cannot outweigh a contradiction. |
| `unresolved` | No comparable direction. The result depends on missing metadata or only `score_only`, `below_cutoff`, `unreported` or `unavailable` records remain. |
| `untested` | No record addresses the question, or the eligible records say `outside_vocabulary`. |

`subject_status` repeats this balance only on the declared source form.
For another form it is `None`, even with complete sequence agreement.
Read `form_comparison` for differences and unresolved facts. To review
evidence for the other form directly, ask a question naming that form.

On the source itself, `mapping` and `form_comparison` are `None`. No
molecular provider is needed. Between forms, `mapping` is an
`AnnotationMapping` with the [same MolSysMT search limits and witnesses](#supplied-domain-intervals)
as a domain review. `mapping.status` concerns alignment agreement.
`covered_positions` lists resolved identities on the subject and
`interval_coverage` divides their count by the source interval length.
An inconclusive map leaves both values unknown.

Use `for_chain(projection, chain_index)` with a `FamilyEnvironment` on
the subject. A family alignment is optional. The returned `FunctionalCoverage`
has the [same fields and axes as domain coverage](#domain-coverage-on-a-chain)
and retains the original assessment. Multiple copies add no observations.

## Variant

| Function | Input and result |
| --- | --- |
| `pmt.variant.compare_forms` | Two `ProteinForm` records. Inspect `differences` and `unresolved` separately for sequence, background, processing and chemical state. |
| `pmt.variant.compare_proteoforms` | Two forms, optional `features` and a `max_alignment_cells` limit. Inspect `forms`, both position maps, `changes`, `issues` and `feature_placements`. |
| `pmt.variant.review_observation` | One form, a `Readout` and a `Reading` or `None`. Inspect the usable value and any issues. |
| `pmt.variant.review_contrast` | Reference and alternate forms, readout, both readings and optionally a saved `Forecast`. Inspect `difference` and `agreement` independently. |
| `pmt.variant.assess_variant_effects` | A reference, ordered alternates or comparisons, a common `Readout` and one `VariantObservation` per occurrence. Inspect `rows`, `observed` and `for_form(id)`. |

Record a distinct identifier for each form. The reported difference
is alternate minus reference for a matched endpoint. The [forms
lesson](cookbook/04_forms.md) illustrates missing and mismatched readings.

### Compare two proteoforms

`compare_proteoforms(reference, alternate, *, features=(), max_alignment_cells=None, return_recorda=False)`
returns a `ProteoformComparison`. With two complete uppercase, ungapped
sequences it uses MolSysMT's default scoring profile with penalized end
gaps. Each direction retains the assignments shared by all optimal
alignments. The optional cell limit applies to each calculation. If a
sequence is unknown, both maps are `None` and `issues` contains
`unknown_sequence`. Use `compare_forms` for declarations alone.

In `reference_to_alternate.reference_indices`, item `i` is the alternate
position paired to reference position `i`. Read `pair_status` to interpret
a missing index. The reverse map gives the view from the alternate.
Each `SequenceChange` records its `kind`, letters and zero-based,
half-open spans on both forms. A deletion has an empty alternate span.
An insertion has an empty reference span.

Check `issues` before treating the changes as complete. An ambiguous
repeat can leave other substitutions fully located. Processing and
chemistry remain on `forms` even when all letters match. See
[lesson 19](cookbook/19_proteoforms.md).

Supply each `ProteoformFeature(form, source, kind, label, intervals=(), occupancy=None)`
on the exact form that the source describes. Use `isoform`, `processing`
or `modification`. Each interval is one alternative, in zero-based
half-open sequence coordinates. Supply separate records for independent
events. A modification can carry a reported fractional occupancy.

Each `FeaturePlacement` identifies the source feature and interval, the
other form and the counterpart position and pair status for each letter.
An unlocalized assertion yields one entry with `interval=None`. A gap
has no counterpart. A correspondence can be discontinuous or contain
substitutions. Inspect `issues` even when indices are present. A unique
sequence match cannot resolve competing experimental sites or transfer
chemistry. [Lesson 37](cookbook/37_feature_sites.md) demonstrates both axes.

### Review a series of variants

`assess_variant_effects(reference, variants, *, readout, observations, return_recorda=False)`
returns `VariantEffects`. Order and repeated occurrences matter. Pair
each `ProteinForm` or previous `ProteoformComparison` with one
`VariantObservation(reference_reading, alternate_reading, forecast=None, uncertainty=None, uncertainty_definition=None)`.
Use `None` for a missing reading. Each comparison must have the exact
requested reference. A reused form ID must have consistent declarations.
An empty batch or unequal lengths are input errors.

`Readout(assay, endpoint, conditions, scale)` specifies the complete
dimensionless question. `rows` retains all occurrences and `observed`
keeps usable differences, including zero. `for_form(form_id)` selects
every occurrence of an alternate. Inspect each `VariantEffect` in order.

- `observation` retains both readings and the original uncertainty of
  the pair. `uncertainty_issues` distinguishes a missing error term from
  an unknown definition. `difference` and `uncertainty` require compatible readings.
  No uncertainty is inferred, propagated or used for a significance test.
- `contrast.reference.issues` and `contrast.alternate.issues` explain missing
  or incompatible values. `contrast.agreement` compares the point direction
  with an archived forecast strictly earlier than the alternate reading.
  `forecast_issues` on that contrast explains an ineligible prediction.
- `substitution` requires a usable difference and a supplied comparison
  with a complete map, one substitution and matching declared background,
  processing and chemistry. Check `substitution_issues` and the independent
  `comparison.features` before interpreting this sequence context. The
  experiment still compares whole forms. No causal effect is estimated.

Use `series.review_forecasts(method_revision)` to review a single
archived revision on the same row axis. `ForecastReview.agreement`
retains `False` for an earlier direction that disagrees and `None` for
a missing or excluded comparison. Inspect `comparable_indices` and
`issues`. A new revision cannot inherit another revision's forecasts.
[Lesson 38](cookbook/38_variant_effects.md) covers replicates and mismatch.
For physical measurements use [property comparisons](#biophysics) or
[folding energies](#folding-measurements-for-a-proteoform-pair).

Both variant operations support keyword-only `return_recorda=True` for
`(complete_result, operation_record)` with the optional `recording` extra.
An active session can capture ordinary calls under `proteoform_comparison`
and `variant_effects`. Use safe form, source and readout identifiers.
The summaries omit raw observations and letters. See the
[recording scope](../devguide/architecture.md#variant-review-records).

## Design

`pmt.design.assess_design` takes `candidate` and keyword arguments
`brief`, `evidence=None`, `attempts=()` and `return_recorda=False`. It reviews one supplied `DesignCandidate`
against a `DesignBrief`. Give the candidate and brief the same parent
`ProteinForm`, or use `None` for both when checking absolute limits
without a parent. Give each revision of the brief its own ID.

An active Recorda session can capture `design_assessment`. Request
`return_recorda=True` for the assessment and its operation record.
The record keeps a bounded description of the criteria, dispositions,
attempt outcomes and any physical comparison orders. Supply safe
identifiers and condition labels. Keep the original observations.

For each `DesignRequirement`, map its unique ID to one reviewed result
or an iterable of results. Omit the key for a missing record.

| Criterion | Required fields | Evidence |
| --- | --- | --- |
| `within_region` | `region=(start, stop)` on the parent sequence | `ProteoformComparison` from parent to candidate |
| `increase`, `decrease`, `unchanged` | `readout` | `Contrast` for the same pair and readout, using the sign of the observed difference |
| `at_least`, `at_most` | `readout` and finite dimensionless `threshold` | `Observation` on the candidate and readout, including equality at the limit |
| `PropertyRequirement` with `at_least` or `at_most` | `endpoint`, `assay`, `definition`, `conditions` and a physical `threshold` | `PropertyComparison` for the same ordered pair, candidate minus parent |

An interval includes its start and excludes its stop. An insertion
exactly at either boundary leaves scope open. A confirmed change outside
the interval establishes a violation even if another position is
ambiguous. Otherwise incomplete correspondence or a difference or
unknown in background, processing or chemistry leaves scope open.

Read `DesignAssessment.requirements` in brief order or call
`for_requirement(requirement_id)`. Each `RequirementAssessment` keeps
its `checks` in input order. Each `RequirementCheck` retains the original
`evidence`, reasons in `issues` and any `outside_changes`.

- Compatible results can establish `satisfied` or `violated`.
- Evidence supporting both outcomes gives `conflicting` regardless of counts.
- Missing or unusable evidence alone gives `unevaluated`.
- An explicit `exclusion_reason` gives `inapplicable`.

Saved forecasts remain on their contrasts. Only observed values decide
measurement requirements. The review produces no overall score and
invokes no generator or predictor. [Lesson 20](cookbook/20_design_review.md)
follows a brief across several disclosures.

### Physical differences and attempt history

`pmt.design.PropertyRequirement` takes keyword arguments
`requirement_id`, `criterion`, `endpoint`, `assay`, `definition`,
`conditions` and `threshold`. Use a [property comparison](#compare-two-measurements)
on the same forms with the matching endpoint, assay, definition and
conditions. The threshold has explicit units. Use K for a difference
in transition temperature. A bound can establish a verdict only when
every value it allows gives the same answer. Otherwise inspect
`inconclusive_bound`. The test concerns the reported difference or
bound. Read measurement uncertainty on the original comparison.

A `DesignAttempt` has keyword fields `attempt_id`, `brief_id`,
`plan_id`, `source` and `outcome`. The outcome `candidate` requires
`candidate_id`. The outcomes `failed`, `interrupted` and `no_candidate`
can carry a `reason`. Use distinct attempt IDs and the same brief ID
throughout. `assessment.attempts` retains the supplied history in
order, including other candidates. The history supplies provenance.
Use `evidence` for observations. See [lesson 30](cookbook/30_enzyme_review.md)
and [lesson 31](cookbook/31_peptide_product.md).

### Peptide evidence in a product

`pmt.design.review_peptide_product` accepts `product` (a `ProteinForm`)
and ordered `placements`, then the keyword arguments `assessment`,
`peptide`, `readout`, `reading=None` and `return_recorda=False`.

- For `assessment` use a fresh `peptidemt.review_assessments` result
  from the original snapshot. PeptideMT owns its interpretation.
  `PeptideReference(assessment_sha256, snapshot_id, run_id, token, output_key, row_index)`
  names one output. Use `row_index=None` for a declared rowless status.
  `peptide.resolve(assessment)` returns the corresponding owner fields.
  The lookup assumes a trusted review. It cannot authenticate edits
  to a dictionary. Keep the snapshot for independent verification.
- Each `PeptidePlacement(occurrence, label, selection)` has a distinct
  occurrence ID, a display label and an increasing tuple of zero-based
  positions on the product sequence or `None` for the entire sequence.
  MolSysMT supplies the correspondence. A repeated segment can make a
  full-sequence correspondence ambiguous. An exact match establishes
  sequence agreement only.
- `PeptideProductReview.for_occurrence(id)` returns `PositionEvidence`
  or `None` for a missing sequence. Inspect `placement_issue` and the
  original `placements`. The product's `whole` observation uses only
  the supplied product `Reading` and `Readout`. Pass `whole` to
  `assess_design` for an absolute requirement. An unavailable peptide
  output and a missing product reading have independent meaning.

See [lesson 44](cookbook/44_fluorescence.md) for the two studies and
the optional `peptide_product` recording boundary in the
[recording review](../devguide/architecture.md#comparison-and-design-records).

## Biophysics

| Function | Input and result |
| --- | --- |
| `pmt.biophysics.characterize_protein` | Use an existing family environment and reference form to [inspect one protein](#characterize-a-protein) across copies, domains, regions and assays. |
| `pmt.biophysics.review_position_profile` | One exact sequence and a supplied `PositionProfile`. Inspect [original positions, coverage and placements](#single-sequence-profiles) with `ProfileReview`. |
| `pmt.biophysics.compare_position_profiles` | Compare one or more saved profiles on [binary labels](#compare-labelled-profiles) for one protein. |
| `pmt.biophysics.review_label_revision` | [Recompute a comparison](#review-a-label-correction) with fixed scores after an annotation correction. |
| `pmt.biophysics.project_position_profiles` | Follow a score review or labelled comparison through [molecular copies, regions and frames](#put-profiles-on-a-loaded-protein). |
| `pmt.biophysics.compare_profile_panel` | Compare two saved methods [by protein and by connected family block](#compare-proteins-and-families). |
| `pmt.biophysics.compare_folding_predictions` | Review [several archived series](#compare-several-folding-predictions) on the same ordered measurements. |
| `pmt.biophysics.compare_properties` | Two forms and their individual `PropertyReading` records. Check [conditions, bounds and uncertainty](#compare-two-measurements) in `PropertyComparison`. |
| `pmt.biophysics.review_exposure` | Inspect [absolute and relative exposure](#review-solvent-exposure) in a measured environment, family projection or coordinate review. |
| `pmt.biophysics.compare_exposure` | Compare [models or copies on shared positions](#compare-exposure-between-models-or-copies) in a single review. |
| `pmt.biophysics.review_property_series` | Review [an assay table for one specimen](#inspect-a-property-series) with optional molecular context. |
| `pmt.biophysics.compare_property_series` | Follow [explicit measurement pairs](#pair-two-property-series), exclusions and reused readings. |
| `pmt.biophysics.review_folded_fraction` | A pair of forms and readings on a folded-fraction scale. Inspect the original contrast, position, `delta` and limits on attribution. |
| `pmt.biophysics.review_folding_ddg` | Two forms and one reported energy difference. Check the [whole-form and single-substitution results](#two-interpretations-of-a-reported-folding-energy) separately. |
| `pmt.biophysics.review_proteoform_ddg` | One `ProteoformComparison` and reviewed `FoldingDDG` records. Inspect [measurements by pair](#folding-measurements-for-a-proteoform-pair), supported substitutions, uncertainties and exclusions. |
| `pmt.biophysics.assess_folding_evidence` | A molecular system and a reference `ProteinForm`. Supply `Protection`, `PhiObservation`, reviewed folded fractions or ΔΔG records independently. Add `structure_form` for a different preparation and `family` for context. |

An active Recorda session observes `assess_folding_evidence` under the
`folding_evidence` profile. The default return is the complete `FoldingReview`.
With `return_recorda=True` the return is `(review, operation_record)`.
Install the optional `recording` extra for this path. The operation
borrows an active session or creates a private journal. An excluded
profile yields a view with status `excluded_by_policy` and no operation ID.
Use nonconfidential form and source identifiers. The
[recording exercise](cookbook/32_folding_record.md) shows how to inspect
the actual scope and distinguish a residue match from a missing atom.

For `assess_folding_evidence`, use `report.for_position(i)` for the reference axis and
`report.for_group(g)` for a selected group. Inspect `report.environment`
for groups without a supported match. `point.phi` retains all supplied
records at that position. `point.measured_phi` requires a resolved
contrast, measurement and kinetic context. `point.predicted_phi`
contains supplied predictions. The [folding lesson](cookbook/05_folding.md)
shows how to distinguish missing observations, reported zeros and
incomplete attribution. A [reported energy](cookbook/05_folding.md#trace-a-reported-equilibrium-energy)
can have a known position and a printed uncertainty even when `value`
is withheld. Check `uncertainty_definition` before interpreting the ± term.

### Characterize a protein

`characterize_protein(environment, *, form, domains=(), comparison=None, exposure=None, deposit=None, folding=None, properties=None, return_recorda=False)`
accepts a `FamilyEnvironment` from `project_family_environment` or
`folding.environment` from `assess_folding_evidence`. The reference
`ProteinForm` must carry the same complete sequence. A family alignment
is optional. The projection covers a single chemical state.

```python
import proteinmt as pmt


def inspect(system, form, selection):
    env = pmt.family.project_family_environment(
        system, None, reference_sequence=form.sequence, selection=selection
    )
    return pmt.biophysics.characterize_protein(env, form=form)
```

Supply an ordered iterable of `DomainArchitecture` reports with unique
match IDs. A `ConservationComparison` must use the projected profile
on at least one side. Pass a `DepositReview`, `FoldingReview` or
`ExposureReview` from the very same projection. The `PropertySeries`
and the domain and folding reports must use the supplied reference form.
When both experimental reviews specify a structural form they must agree.
The characterization uses the exposure attached to the property series
when supplied. Otherwise it uses the given exposure or reviews the
existing areas with `review_exposure`.

| Read on `ProteinCharacterization` | Result |
| --- | --- |
| `for_position(i)` and `interval(start, stop)` | Reference evidence at a zero-based position or half-open interval. Includes gaps and unselected positions. |
| `for_structure(i)` and `for_structure(i).for_chain(k)` | Selected amino acids in the original frame and chain. One entry per distinct group. |
| `for_group(g, structure_index=i)` | One `ProteinResidue` with local exposure and a shared `position` for an identical pair. A nonidentical pair gives `position=None`. Specify the frame for multiple structures. |
| `residues_for_position(i, structure_index=k)` | All selected identical copies in frame `k`, in selection order. An empty tuple means no selected copy. |
| `region_for_group(g, structure_index=i)` | The supported run, including context outside the selection. Check `exposure.environment.issue` when the run is unresolved. |
| `for_domain(match_id)` | Original assessment, supported positions, full chain coverage and selected groups in each frame. |

A `ProteinPosition` keeps `placements`, `conservation`, `comparison`,
`domains`, `folding` and `deposits`. The comparison follows the local
family position, including the offset of an aligned fragment. Deposited
rows follow copy order. Whole-form assays stay in `report.properties`.

On a `ProteinScope` inspect `rows`, `selected`, `unmapped_groups` and
`positions`. The latter counts each reference position once across
copies. `family_positions` lists positions with a reference frequency.
`domain_positions` retains each overlapping match separately. Use
`scope.for_position(i)` for all matching groups within that scope.
`scope.exposure` gives the measurement denominators for those groups.

For a domain, `positions=None` indicates an unresolved assessment.
An empty tuple indicates zero supported positions. Use `for_chain(k)`
for complete molecular representation and `for_structure(i)` for
selected groups only. The optional Recorda profile is
`protein_characterization`. See the [four exercises](cookbook/README.md#benchmark-register).

### Two interpretations of a reported folding energy

Pass the original difference and its convention to `review_folding_ddg`.
Use `process="folding"` or `"unfolding"`, and `order="alternate_minus_reference"`
or `"reference_minus_alternate"`. Keep `source`, `kind`, `states` and
`conditions` specific to the report. Use `None` for an unknown state
definition, conditions, process, order or value. Any of these omissions
blocks both normalized results.

| Question for the returned `FoldingDDG` | Read together | Reasons to withhold the result |
| --- | --- | --- |
| What did the source report? | `reported_value`, `reported_relation`, `reported_uncertainty` and `uncertainty_definition` | Original quantities and limits survive an incomplete comparison |
| What is the difference between the two forms? | `form_value`, `form_relation` and `form_issues` | Incomplete descriptions, unresolved letters or no declared difference beyond the IDs |
| Can the comparison be assigned to one substitution? | `value`, `relation` and `issues` | Also requires exactly one changed residue and the same background, processing and chemical state |

Both normalized results use kJ/mol for folding, alternate minus reference.
A positive point value indicates less favorable folding for the alternate.
Reversing either convention reverses the inequality for a bound. Always
read the relation. The uncertainty is a nonnegative magnitude converted
to kJ/mol once. Its definition is supplied by the caller.

Use `a.form_comparison_issues(b)` for a comparison of two whole-form
points or `a.comparison_issues(b)` for the stricter substitution question.
Both check the ordered forms, state and condition labels, evidence kind
and bounds. An empty tuple leaves study independence and the statistical
interpretation of the uncertainties open.

On a loaded system, `review.folding_ddg` retains the entire input series
once, even for records with no substitution. Position, group and region
lookups use `reference_position`. A known position can have issues.
Identical sequences have no substitution position, even when the
description names a modified site. [Lesson 16](cookbook/16_pin_ww.md)
works through that distinction on two models of Pin WW.

### Folding measurements for a proteoform pair

`review_proteoform_ddg(comparison, folding_ddg, *, states=None, conditions=None)`
returns a `ProteoformDDGReview`. Supply a [comparison of complete
forms](#compare-two-proteoforms) and a single `FoldingDDG` or iterable
from `review_folding_ddg`. Pass a complete `FoldingReview` from
`assess_folding_evidence` to reuse its structural and family context.
Pass `review.folding_ddg` for the records alone. Both include original
measurements without a site.

When a loaded review contains an eligible whole-form measurement,
`feature_contexts` retains a `FeatureContext` for every supplied feature
placement. Its `positions` follow the source interval. Positions on
the reference carry direct context. On the alternate, only identical
resolved correspondences carry context. Other positions retain `None`.
An unlocalized feature has an empty interval axis. Inspect the source
`placement.issues` before interpreting `selected_sites`. Alternatives
can refer to the same event. An empty context supplies no new evidence
about chemical occupancy. [Lesson 42](cookbook/42_ww_specimens.md)
shows how to read an energy for a complete form alongside these sites.

```python
pair = pmt.variant.compare_proteoforms(reference, alternate)
result = pmt.biophysics.review_proteoform_ddg(pair, review.folding_ddg)
for entry in result.entries:
    print(entry.record.source, entry.form_issues, entry.substitution_issues)
```

The ordered forms must match in ID and all declared fields. A reversed
pair stays separate. Optional `states` and `conditions` select exact
study labels. Omitting either filter leaves that label unrestricted.
Each measurement still needs both labels. Records stay separate even
when both meet the same filters.

| Attribute of the review | What it retains |
| --- | --- |
| `comparison` | Original sequence maps, changes, declared context and alignment limitations |
| `entries` | One `ProteoformDDGEntry` per input occurrence in order, including saved predictions and excluded measurements |
| `form_measurements` | Eligible original records for the two forms. Read `form_value` with `form_relation` |
| `substitution_measurements` | Subset also supported by a complete comparison at the same single substitution. Read `value` with `relation` |
| `substitution_context` | One [family and structural context](#structural-and-family-context-for-a-measurement) for that substitution when a loaded review is available |

Read `entry.form_issues` and `entry.substitution_issues` separately.
An exhausted alignment budget can prevent localization while leaving
the measurement available for the whole pair. `entry.substitution` is
the original `SequenceChange` when the assignment succeeds, otherwise
`None`. A bound remains a bound in either view.

`entry.record` retains the source, reported units and normalized
quantities. Check `entry.uncertainty_issues` for `missing_uncertainty`
or `unknown_uncertainty_definition`. These concern the source record
independently of its eligibility. A reported zero is preserved.
The review never combines uncertainties or estimates an energy.
[Lesson 21](cookbook/21_proteoform_ddg.md) follows the same measurement
through a sequence comparison and two structural models.

### Structural and family context for a measurement

```python
result = pmt.biophysics.review_proteoform_ddg(pair, review)
context = result.substitution_context
if context is not None:
    print(context.substitution.reference_span, context.conservation)
    for site in context.selected_sites:
        print(site.group_index, site.environment.regions.counts)
```

The loaded review and the pair must have the same reference form,
including its ID, processing and chemical state. A mismatch raises
`ValueError`. Without a loaded review or an eligible measured
substitution, `substitution_context` is `None`. A chemical difference
alone can still have a measured whole-form result.

`SubstitutionContext` retains one `substitution`, the [family
position](#conservation-at-a-reference-position) in `conservation`
and any declared `structure_comparison`. Read `placements` for every
assessed copy, including gaps and ambiguous assignments. A known group
index with `site=None` falls outside the selection. `selected_sites`
contains only the selected identical matches in copy order.

These sites are the original `FamilySite` records. Their observations
can include other assays or alternate forms at the same position.
Use `result.substitution_measurements` for the requested experimental
pair and filters. Additional copies and frames do not increase the
sample count or the number of experimental records.
[Lesson 22](cookbook/22_folding_context.md) checks all three axes.
[Lesson 23](cookbook/23_myoglobin_contrasts.md) compares two studies
of myoglobin. Each has its own `FoldingReview` on the same loaded
system. The same group can have different `reference_position` values
when the experimental sequences differ.

### Energy records at one position

Use `point = review.for_position(i)` on the complete reference sequence
or `point = review.for_group(g)` on the selected molecular copy. The
second call returns `None` if the selected group lacks an identical
correspondence. For a returned `FoldingPosition`, inspect these tuples.

| Attribute | Contents in source order |
| --- | --- |
| `point.folding_ddg` | Every supplied ΔΔG record assigned to the position, including incomplete comparisons |
| `point.measured_ddg` | Measurements with a normalized single-substitution value and relation |
| `point.predicted_ddg` | Supplied predictions meeting the same requirements |

The filtered tuples retain the original records and include bounds.
Inspect `relation` before using a value as a point. Both exclude
records with substitution issues, even when a whole-form value is
available. An empty tuple leaves the position unassessed for that
question. No prediction is calculated. A position can have several
alternate forms or assays. Check the pair and conditions on each
record before comparing them.

[Lesson 17](cookbook/17_ww_substitution.md) traces a fitted contrast
to a group that has different structural assignments in two models.

### Compare a saved prediction with a measurement

Call `measured.compare_prediction(saved)` with two `FoldingDDG` records
from `review_folding_ddg`. The receiver must be a measurement and the
argument a previously supplied prediction. Choose one specific pair
from the available records. Matching a residue alone leaves the
alternate, assay and conditions undecided.

The result is a `FoldingPredictionComparison`. It preserves the original
`measurement` and `prediction`, including each uncertainty and its
definition. Check `issues` first. Both reports must describe a resolved
single substitution on the same ordered forms with matching state and
condition labels and two point values. An incomplete record, wrong
evidence role, one-sided bound or context mismatch leaves all three
errors at `None`. Passing another type raises `TypeError`.

| Field | Meaning in kJ/mol |
| --- | --- |
| `signed_error` | Predicted minus measured folding ΔΔG after normalizing both reports |
| `absolute_error` | Magnitude of the signed error |
| `zero_change_error` | Absolute error of assuming ΔΔG equals zero on that observation |

An exact zero is a value. A positive signed error means the estimate
is higher on the folding scale. `comparison_issues` still flags
`different_kind` when checking whether two records are of the same
kind. Only `compare_prediction` explicitly asks for the two different
roles. It does not combine uncertainties, establish test independence
or run a predictor. [Lesson 18](cookbook/18_ddg_benchmark.md) exercises
the method and the separate comparison of archived aggregate results.

### Compare several folding predictions

`compare_folding_predictions(measurements, predictions, *, return_recorda=False)`
returns a `FoldingPredictionPanel`. Supply a nonempty ordered series
of reviewed `FoldingDDG` measurements. Each key of `predictions` names
a method revision and maps to an equally long series of reviewed
predictions or `None` entries. Pair by occurrence, including replicates.
The caller supplies the method labels and original order.

`panel.for_method(name)` returns a `FoldingMethodReview` with the
per-occurrence `comparisons`, `issues` and two `FoldingErrors` reports.
`available.indices` identifies this method's usable pairs. `shared.indices`
equals `panel.shared_indices` for every method. Each pair uses
`FoldingDDG.compare_prediction`, including its exclusions for bounds,
different forms and incompatible contexts. `bias` is the mean signed
error (prediction minus measurement). `mean_absolute_error` and
`zero_change_mae` use the same occurrences. These quantities are in
kJ/mol. An empty comparison has no estimate. See
[lesson 41](cookbook/41_paired_errors.md). The optional Recorda profile
is `folding_prediction_panel`.

### Review solvent exposure

`review_exposure(environment, *, reference_areas=None, source=None, observed_only=False, return_recorda=False)`
accepts an `EnvironmentReport` or `EnvironmentSeries` from
`get_residue_environment`. It also accepts a `FamilyEnvironment` or
`CoordinateReview` to retain the existing correspondence. No coordinates,
contacts or areas are recalculated. Read `review.structure` for the
[original selection and missing evidence](#summarize-an-existing-environment).

For relative accessibility, pass a mapping from exact loaded group names
to positive reference areas, for example `{"GLU": "223 angstrom**2"}`,
and name the table and convention in `source`. Each ratio is the measured
solvent-accessible area divided by that group's reference area. Values
above one remain visible. A missing entry prevents a ratio for that group.
Omitting the entire scale keeps the absolute analysis available.

| Read on an `ExposureReview` | Result |
| --- | --- |
| `for_structure(i)` | An `ExposureScope` with the distinct selected amino acids. Use `for_chain(k)` to restrict it to a loaded chain. |
| `for_structure(i).for_group(g)` | A single `ExposureReading`. Inspect `area` in nm², `relative`, `area_issue`, `relative_issue` and the original `residue.sasa`. |
| `for_group(g, chemical_state_index=k)` | An `ExposureProfile` across distinct frames of one state. `observations` uses `None` for selection misses. `relative_indices` identifies the contributors to `relative_range`. Specify the state if several are present. |
| `region_for_group(g, structure_index=i)` | The complete run on that frame. Read `rows` in path order, `selected` for the overlap and `environment.issue` for an unresolved region. Specify the frame if several are present. |

Within a scope `coverage` is the fraction with eligible areas.
`total_area` requires a nonempty scope and a measurement for every
residue. `mean_relative` weights each member of `relative_groups`
equally. It is undefined when that set is empty. Inspect
`above_reference` for ratios above one. A measured zero contributes.
Chemical coverage and area eligibility follow the existing environment
series. See [181L](cookbook/56_protein_exposure.md).

With a coordinate review, `observed_only=True` requires explicit
`observed` evidence for that frame and copy. Unmapped, conflicting and
unknown positions remain in view. The filter changes eligibility alone.
The original set of atoms occluding the surface stays fixed.

### Compare exposure between models or copies

`compare_exposure(review, *, structure_index, reference_structure_index, chain_index=None, reference_chain_index=None, return_recorda=False)`
uses query minus reference within one chemical state. Omit both chain
indices to compare selected groups by loaded index. Different chain
indices require a projection. Only identical pairs at the same reference
position can then be compared. Use `unpaired_query` and
`unpaired_reference` to recover positions outside that common support.

`for_group(g)` takes a selected query index and returns its
`ExposureChange` or `None` for an unpaired group. Each change retains
both readings. Inspect `area_groups` for the contributors to
`total_delta_area`, and `relative_groups` for the contributors to
`mean_delta_relative`. Ratios also require matching group names.
`relative_issues` records exclusions on either side. Empty support
gives `None` for that aggregate. See [two models](cookbook/57_model_exposure.md)
and [two copies](cookbook/58_copy_exposure.md).

### Inspect a property series

`review_property_series(form, readings, *, exposure=None, structure_form=None, return_recorda=False)`
accepts an ordered iterable of `PropertyReading` records with distinct
source IDs. An empty series is valid. Use `for_endpoint(name)` or
`for_source(id)` for individual `PropertyObservation` records. Inspect
the original `reading` alongside `value`, `relation`, `conditions`,
`uncertainty` and both issue lists. Normalized quantities use the
[endpoint units below](#compare-two-measurements). `counts` distinguishes
reported points, limits and missing values before any pair checks.

To supply structural context, provide both a projected `ExposureReview`
and a declared `structure_form`. Both forms must share the projection's
complete reference sequence. For different forms, inspect
`structure_comparison.differences` and `structure_comparison.unresolved`.
An identical declaration needs no separate comparison. The operation
checks the supplied declarations. It cannot certify the actual preparation
or assign a whole-protein value to individual residues. See the
[myoglobin example](cookbook/60_property_context.md).

### Pair two property series

Use `left.compatible_sources(source, right)` to find readings with
matching endpoints, assay definitions and conditions. This check
establishes neither replicate identity nor a finite difference between
two limits. Supply the intended `PropertyPair(reference_source, alternate_source, correlation=None)`
records to `compare_property_series(reference, alternate, *, pairs, order="alternate_minus_reference", return_recorda=False)`.
The operation validates the complete pairing before comparing readings.
Repeated pairs and unknown IDs raise errors.

`rows` preserves one `PropertyComparison` per request, including
withheld differences. `for_pair(a, b)` returns `None` for known IDs
that were never paired. Inspect `unpaired_reference`, `unpaired_alternate`,
`reused_reference` and `reused_alternate` separately. `counts`
summarizes outcomes without pooling measurements. See the
[solubility exercise](cookbook/59_property_series.md).

These four calls and `compare_properties` support `return_recorda=True`
for `(result, operation_record)`. The [operation inventory](../devguide/architecture.md#biophysical-review-records)
describes the nested records and omissions.

### Compare two measurements

`compare_properties(reference, alternate, *, reference_reading,
alternate_reading, order="alternate_minus_reference", correlation=None, return_recorda=False)`
compares one measured scalar on each of two distinct `ProteinForm`
records. Use PyUnitWizard for physical quantities. [Lesson 12](cookbook/12_properties.md)
shows how to interpret an excluded comparison and a censored result.

Build each `PropertyReading` with keyword arguments. Supply its original
`form`, a distinct `source` observation ID, the `assay` protocol ID,
`endpoint`, `definition`, `conditions` and `value`. Use `None` for a
missing reading or missing value. Both observations must name the same
assay and definition. Each measured form must match the corresponding
requested form, including its metadata. The result compares the whole
forms. Inspect `forms` for differences and unresolved attributes.

| `endpoint` | Include in the study definition | Fixed difference and uncertainty unit |
| --- | --- | --- |
| `molar_energy` | Energy type, states and their subtraction convention | kJ/mol |
| `transition_temperature` | Transition and criterion for locating it | K |
| `molar_solubility` | Solubility definition and concentration basis | mol/L |

Supply `AssayConditions` with the following keyword fields. Missing
fields default to `None` and block the comparison even when missing on
both sides. Use `"not_applicable"` on both records for an explicitly
inapplicable condition. Include remaining protocol details in `assay`.

| Fields | Expected input |
| --- | --- |
| `temperature` | Absolute temperature in K or a Celsius quantity such as `puw.quantity(25, "degC")`. The same rule applies to a measured transition. Use K for temperature uncertainty. |
| `ph`, `buffer`, `cofactors` | Finite numeric pH and two study labels. Compare these exactly. |
| `ionic_strength`, `concentration` | Molar ionic strength and protein concentration, convertible to mol/L |
| `observation_time` | Elapsed time convertible to seconds |

PyUnitWizard converts scalar conditions before comparison. The relative
tolerance is `1e-12` with zero absolute tolerance for numerical conversion
roundoff. It confers no experimental equivalence across different protocols.
Bare physical numbers, wrong dimensions and invalid magnitudes raise an
error. The original readings remain in `reference_reading` and
`alternate_reading`, including the units and any uncertainty definition.

Read `difference` with `relation`. Only `"="` denotes a point. Both
strict and inclusive limits survive subtraction. Changing `order` to
`"reference_minus_alternate"` reverses the sign and inequality. Two
upper limits or two lower limits give `unbounded_difference`. Inspect
`issues` for each reason the difference is unavailable, for example
`different_temperature` or `reference_unknown_ph`.

For two point measurements, use `uncertainty` and
`uncertainty_definition="standard_uncertainty"` on each reading, with an
explicit error `correlation` in [−1, 1], to obtain the combined standard
uncertainty. `uncertainty_issues` describes any missing requirement
independently of the central value. ProteinMT never infers a correlation
from the two source IDs.

### Compare labelled profiles

`compare_position_profiles(reference, profiles, *, higher_is_positive, return_recorda=False)`
accepts `PositionLabels(reference=form, source=..., endpoint=..., labels=..., conditions=None)`
and an ordered nonempty series of `PositionProfile` records.
Provide exactly one integer 0, integer 1 or `None` per original position.
Declare a common score direction explicitly. A specified condition must
match each profile. With `conditions=None` the caller leaves that filter
open. Supply a comparable endpoint for every occurrence.

`ProfileComparison.rows` contains one `ProfileEvaluation` per input.
Inspect its `review`, `issues`, labelled `positions` and `auroc`.
The area under the receiver operating characteristic curve (AUROC)
counts positive–negative pairs with half credit for ties. Each
`shared_auroc` uses the intersection `shared_positions`. Incompatible
inputs leave that intersection empty. `shared_issues` distinguishes
missing support from a single class. Neither has a defined AUROC.
[Lesson 40](cookbook/40_common_positions.md) covers tied ranks, gaps
and condition changes. The optional Recorda profile is `position_comparison`.

Look up `comparison.for_position(i)` for the original label, `scores`
in method order, a tuple of individual `eligible` flags and a `shared`
flag. A value can be scored but ineligible because a label is missing
or its endpoint differs. Inspect `comparison.rows[j].issues` for method
exclusions. Use `comparison.for_interval(start, stop)` for a nonempty
zero-based half-open interval. `ProfileCoverage.scored` counts available
scores per method before applying labels. `labelled` counts known labels,
`shared_positions` identifies their common scored support and
`shared_positives` counts 1s among those positions.

### Review a label correction

`review_label_revision(comparison, reference, *, return_recorda=False)`
accepts a `ProfileComparison` and revised `PositionLabels` with the same
protein form, endpoint and conditions. The returned `LabelRevision`
preserves `before` and `after`. Compare `added`, `withdrawn` and
`reclassified` over all labels with `gained`, `lost` and `retained` on
the shared comparison axis. A retained position may have changed class.
The original score inputs and direction stay fixed. See [lesson 46](cookbook/46_label_revision.md).
The Recorda profile is `label_revision`.

### Put profiles on a loaded protein

`project_position_profiles(environment, source, *, return_recorda=False)`
accepts a `FamilyEnvironment` and a `ProfileReview` or `ProfileComparison`
on exactly its complete sequence. Obtain the environment with
`pmt.family.project_family_environment` or reuse a folding review's
`environment`. A family alignment is optional. The result reuses the
existing MolSysMT correspondence and structure reports. It gives no
assurance that a coordinate model and an experimental specimen coincide.

| Reading a `ProfileProjection` | Scope |
| --- | --- |
| `for_position(i)` | Original `ProfileSupport` even if both copies lack a group. Without a label study, `eligible` and `shared` are `None`. |
| `for_group(g)` | A selected `ProfileGroup` with the original `site`. `support` is absent unless the mapped pair is identical. A group outside the selection raises `ValueError`. |
| `selected_coverage` | Each identical source position once, in first selection order across all frames and copies. With scores alone the label counts and shared support are `None`. |
| `copies` | One `ProfileCopy` per original placement. Compare `coverage` over all identical pairs with `selected_coverage`. Its `for_position(i)` returns the correspondence, including gaps and matches outside the selection. |
| `for_structure(i)` | The exact selection order and repetitions at loaded index `i`. |
| `region_for_group(g, structure_index=i)` | One `ProfileRegion`. Each `support` entry follows the complete `environment.rows` axis. Compare `coverage` on all identical pairs in the region with `selected_coverage` on the overlap. For an unassigned anchor inspect `environment.issue`. |
| `regions_for_group(g)` | Entries follow distinct loaded `structure_indices` in first request order. `None` means the group was absent from that frame's selection. |

The original frames retain their IDs and chemical state. For a partial
map, compare the number of molecular rows with the number of placed
positions before using a coverage fraction. See [5IP4](cookbook/47_profile_copies.md)
and [Trp-Cage](cookbook/48_profile_frames.md). The Recorda profile is `profile_projection`.

### Compare proteins and families

`compare_profile_panel(comparisons, *, baseline, partition=None, return_recorda=False)`
accepts an ordered nonempty iterable of `ProfileComparison` objects.
Use unique form IDs, the same endpoint, label conditions and direction,
and the same two distinct method revisions. Each method keeps its
declared scale, endpoint and conditions. Specify the exact `baseline`
method name. Input order can differ across proteins. With an optional
`FamilyPartition`, the evaluation IDs must match the panel exactly.
Supplied sequences must agree.

Inspect `ProfilePanel.for_protein(id)` and `excluded`. Single-class
records contribute to the count of `shared_positions` when applicable.
Only proteins with two classes on shared positions contribute to the
paired mean. `repeated_sequences` flags identical letters under different
IDs. Each ID retains its vote. Assess replicate identity before pooling.

- `by_protein` gives every evaluable protein one vote.
- `by_annotated_protein` restricts that mean to annotated proteins.
- `by_family` first averages evaluable proteins within each connected
  block, then averages the nonempty blocks equally. All declared members
  can connect blocks. Only the evaluation set contributes scores.

The last two summaries are `None` without a partition. Each `ProfileMean`
reports `proteins`, `units`, `baseline_auroc`, `other_auroc` and `difference`
(other minus baseline). Empty means are unavailable. Each `ProfileUnit`
lists its contributing IDs and the `without_difference` after omitting
that unit from the mean. `omission_range` requires at least two units.
The partition and scores stay fixed. This is a sensitivity analysis
of a descriptive summary. Overlap flags do not silently remove data.
See [lessons 49](cookbook/49_family_panel.md) and [50](cookbook/50_archive_context.md).
The Recorda profile is `profile_panel`.

### Single sequence profiles

Use `review_position_profile(sequence, profile)` to inspect one saved
series of dimensionless scores. Supply an ungapped uppercase sequence
and a `PositionProfile` using keyword arguments. [Lesson 11](cookbook/11_position_profile.md)
starts without a structure, family, accession or prediction engine.

| `PositionProfile` field | Meaning |
| --- | --- |
| `method`, `endpoint`, `scale` | State the method and revision, the property and the score definition. No common numerical range is assumed. |
| `effective_sequence`, `values` | Exact letters submitted to the method and one finite score or `None` per input letter. A zero counts as a score. |
| `source_positions` | Optional strictly increasing zero-based indices into `sequence`, one per input letter. Required when the input length differs. Omitting the map declares the full axis in order. |
| `uncertainties`, `uncertainty_definition` | Optional nonnegative magnitudes or `None` in effective order. A reported magnitude needs a score and a definition. |
| `conditions`, `label` | Optional conditions and a display label. Neither selects a sequence. |

The `ProfileReview` preserves the original `profile`. Its `rows`,
`values` and `scored_mask` use the complete original axis.
`input_coverage` is the fraction of original positions submitted.
`coverage` is the fraction with usable scores, using the same denominator.
`for_position(i)` returns a `ProfilePosition` including the original
symbol, the effective index if submitted, the value and its uncertainty.

| Row status | Meaning |
| --- | --- |
| `scored` | The method input agrees with the declared map and this position has a score. |
| `unscored` | The input included this position and reported no value. |
| `excluded` | The supplied map omits this original position. |
| `incompatible` | A saved score is withheld because one or more input letters differ. |

`mismatch_positions` names every disagreement on the original axis.
Any mismatch can affect contextual scores anywhere in the sequence,
so `values`, `coverage` and `scored_mask` become `None` together.
Inspect `profile.values` for the saved data. The operation cannot
detect an incorrect choice between identical letters from sequence
text alone. Supply the original map.

[Lesson 13](cookbook/13_disorder.md) uses this check on two archived
disorder submissions. It distinguishes a missing target from an
incompatible sequence before comparing their scores.
[Lesson 14](cookbook/14_installed_disorder.md) follows the same check
through a separate provider experiment. Live execution belongs to
that fixed checkout study.

To inspect a structure later, call `pmt.family.project_family_environment`
with the loaded system, `family=None` and `reference_sequence=review.sequence`.
Reuse that projection in the following two lookups.

- `review.for_group(projection, group_index)` returns the original row for
  an identical pair, including excluded and unscored positions. It returns
  `None` for an unsupported match. The group must be selected.
- `review.placements_for_position(projection, i)` returns one `CopyPosition`
  per included chain. Read `status` and `group_index` even when `site` is
  `None`. An identical pair outside the displayed selection still has a
  group index. A gap has none.

The molecular lookup checks the original reference sequence. It makes
no claim about the sample identity, chemical state or origin of coordinates.

### Inspect a group and its region

Use `report.inspect_group(group_index, structure_index=...)` on a
`FoldingReview`. Select the original MolSysMT group, which is a residue
in a protein. Specify the original structure index when there are multiple
distinct frames. The `FoldingGroup` reuses the loaded review.

- `site` preserves the selected group and correspondence status.
  `region.coverage` concerns the selected overlap in this copy and frame.
- `position` is the `FoldingPosition` for an identical pair. Its
  `conservation`, `measured_phi` and `measured_ddg` keep distinct evidence.
  `early_protection` and `native_protection` select individual residue or
  atom records, including missing results. `interval_protection` retains
  overlapping intervals in either phase. Check each record's result.
- `exchange` contains the original proton placements on this group.
  For a group without identical correspondence both `position` and
  `exchange` are `None`. An empty exchange tuple means a matched position
  has no supplied named proton. Regional records can belong to neighbors.

Compare [three groups of one helix](cookbook/39_folding_group.md).

### Find the observations in a region

For a protection measurement, create a coordinate review from
`review.environment`. Pass the original protection record to
`review.coordinates_for_protection(record, history, structure_index=i)`.
It returns one coordinate coverage per copy across the inclusive
measurement interval, including unselected positions. The record retains
its experimental resolution and specimen. See the [Val66 example](cookbook/55_protection_context.md).

Use `review.region_for_group(i, structure_index=j)` on the
`FoldingReview` returned by `assess_folding_evidence`. The same frame
rules apply. The result is a `pmt.biophysics.FoldingRegion`.

| Inspect | Meaning |
| --- | --- |
| `environment` and `region` | The single-frame `RegionEnvironment` and its structural region. |
| `anchor_site` | The selected group's correspondence and optional family column. Its `environment` summarizes the series. |
| `sites` | Selected groups in the region in path order, once each, including mapping failures. |
| `reference_positions` | Only identical selected matches on this copy. These zero-based positions can differ from group indices. |
| `protection`, `phi`, `folding`, `folding_ddg` | Original records intersecting those positions, once per record and in source order. Inspect each record's context and limitations. |
| `groups_for(record)` | The original group indices matched by that record here. Pass an object from the four collections. Other inputs raise `ValueError`. |
| `reference` and `structure_comparison` | The assayed reference and any declared comparison against the loaded form. |

Check `issue` first. Missing continuity can preclude a region. A region
with no identical selected match reports `no_identical_positions`.
With `issue is None` an empty collection means no corresponding source
record in the selected overlap. Other groups may have records even when
`anchor_site.status` is unresolved. A partial overlap keeps the original
interval intact. See [two models](cookbook/05_folding.md#locate-measurements-within-a-region)
and [two copies](cookbook/05_folding.md#test-whether-two-records-concern-the-same-change).

### Inspect all regions or follow a source record

Both methods on `FoldingReview` return a tuple of `FoldingRegion` in
the original region order for one loaded structure. Pass its integer
index explicitly. Repeated requests for the same index give one set
of regions. An index outside the loaded series raises `ValueError`.

```python
views = review.regions_for_structure(0)
for view in views:
    print(view.region.assignment, view.region.groups, view.reference_positions)

record = review.protection[0]
for view in review.regions_for_record(record, structure_index=0):
    print(view.region.chain_index, view.groups_for(record))
```

`regions_for_structure` returns every region intersecting the selection,
including those with no records or no identical correspondence. Its anchor
is the first selected group in path order. Check
`review.environment.series.for_structure(0).frame.requested_positions`
for selected groups with no region. An empty tuple can occur when
all selected groups lack a region.

`regions_for_record` takes an original object from `review.protection`,
`review.phi`, `review.environment.folding` or `review.folding_ddg`.
A copied or foreign record raises `ValueError`. The result contains
only regions with a selected identical match to the record's position
or interval. An empty tuple leaves the source record on the review.
The views preserve the other records at each region and the original
issues, including any unresolved experimental context.

Use `view.sites` for the family column and the residue environment
of each selected group. The [regional lesson](cookbook/24_folding_regions.md)
shows how a fully aligned helix can contain a single measured amide.

### Coverage of a folding region

Use `view.coverage` to get a `pmt.biophysics.FoldingCoverage` for one
region on one copy and frame. In IPython, evaluate the object on its
own line for the counts. Each group tuple contains original MolSysMT
indices once in path order. Read `view.family` for the supplied profile.

| Field | Meaning |
| --- | --- |
| `extent` | Number of groups in the full structural region. `None` if the anchor has no region. |
| `selected_groups` | Selected overlap, including unresolved mappings. |
| `identical_groups` | Selected groups with an identical reference match. |
| `family_groups` | Identical matches with an alignment column. `None` if no family was supplied. |
| `counted_groups` | Identical matches with counts in the requested unit. `None` if the profile or its counts are unavailable. |
| `individual_groups` | Identical matches with an individual experimental result. |
| `interval_groups` | Identical matches inside a reported protection interval. |
| `issue` | The region's reason for unavailable correspondence, if any. |

An empty tuple means the corresponding set has no members. Check
`issue` before interpreting an empty set. A group may occur in both
experimental tuples. Use `view.groups_for(record)` for a particular
source, and inspect the original conditions and resolution on that
record. Coverage counts positions across the supplied assays.

Protection coverage requires a result, an individual exchange
measurement or a reported comparison of pulse profiles. A reported
measurement of Φ or ΔΔG counts at its mapped position, including a
zero or an energy limit. Check the record's `issues` separately for
interpretation. Folded fractions require an available `delta`.
Predictions and records with missing results remain in their source
collections. [Lesson 25](cookbook/25_regional_coverage.md) shows how
the counts change when one measured group leaves the selection.

ProteinMT delegates molecular operations to MolSysMT. It performs no
remote retrieval, prediction or molecule generation in these calls.
The [study readers](cookbook/06_evidence.md) are checkout exercises.
