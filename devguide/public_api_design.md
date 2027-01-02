# Public interface design

**Experimental API · 28 December 2026.** A scientist can ask a protein
question in the same notebook that holds a MolSysMT system, inspect
the result and use it in another calculation. The [API reference](../docs/api.md)
lists implemented calls. The [cookbook](../docs/cookbook/README.md)
supplies runnable examples. This document also records future questions.

## Public API audit

**1 January 2027.** The integrated package exposes 40 functions across
six namespaces. Twenty-three accept `return_recorda`. The course
includes a direct call to each public function. Follow the checkpoint
for the later studies, tested revisions and remaining validation.
[Checkpoint](checkpoint.md) · [Recording inventory](architecture.md#functional-evidence-records)

**31 December 2026.** At this stage the package exposed 23 functions across the
same six namespaces. A [series of observations](../docs/cookbook/38_variant_effects.md)
uses ordered pairs. [Source sites](../docs/cookbook/37_feature_sites.md)
and [molecular group inspection](../docs/cookbook/39_folding_group.md)
extend existing operations. Independent usability review remains open.

**Follow-up · 29 December 2026.** The [six-namespace review](notebook_review.md)
tracks 78 calls across all 22 functions and follows one measurement into
its supporting records. Ten additional IPython summaries expose form
identity, exclusions and position mappings. The existing functions and
record attributes remain the route to the complete data.

**Local review · 28 December 2026.** At the time of the audit the
working tree exposed 15 functions and 59 record types across four namespaces.
The audit used
the [installed contracts](../tests/test_public_api.py), the
[course checks](../tests/test_cookbook.py) and the
[molecular lessons](evidence/test_checkout_lessons.py). These checks
address interface behavior. Independent scientific utility still
requires the [second-reader review](implementation_plan.md#first-reviews).

| Question | Finding and decision | Reproduction |
| --- | --- | --- |
| How does a selection work in a notebook? | A lookup by original index was missing on a single frame and an environment comparison. `for_group` now follows the selected query through a frame, a series or a comparison. A selected group can have an unresolved assignment. Context alone cannot make a group selectable. | [Clipped helix](../docs/cookbook/01_regions.md), [moving selection](evidence/test_environment_series.py) and [distinct axes](evidence/test_environment_comparison.py) |
| Does a second input change which frame is used? | Passing the same object twice used a series shortcut. Explicit `None` failed on that route but selected frame 0 on a copy. Both comparisons now resolve each scalar frame request first. Validation precedes molecular work. | [Original and copy](evidence/test_region_comparison.py), [invalid frame types](../tests/test_public_api.py) |
| Can another tool inspect result types? | `typing.get_type_hints` failed for the two series and two observation types. Shared [frame records](../proteinmt/characterization/_reports.py) make dependencies acyclic. A clean interpreter resolves every public export with site packages disabled. | [Import and annotation tests](../tests/test_public_api.py) |
| Does displaying a result expand the entire study? | The IPython text for one Trp-Cage group and three frame requests was 80,166 characters. The summary uses 117 in the tested environment. Counts distinguish requested entries from distinct structures. Ordinary attributes and Python `repr` remain available. | [Models lesson](../docs/cookbook/02_models.md) with the PDB input, `selection=[4]`, `structure_indices=[2, 1, 2]` and a 4 Å cutoff. Compare `IPython.lib.pretty.pretty(series)` with `repr(series)`. Exact lengths depend on the quantity backend. |
| Does each function have a worked example? | Six functions lacked a direct call in the lesson cells. All 15 now have one. The register also checks each runnable study against the README and course. | [Course register](../docs/cookbook/README.md#benchmark-register) |

**Composition at the initial audit.** The initial four namespaces cover
different questions. Use
`get_residue_environment(...).for_group(i)` for a residue together with
its region, coverage, exposure and optional contacts. The associated
`frame` already contains the region report. Adding a generic
`get_residue_profile` would currently duplicate that route. A family
projection adds an explicit reference and a separate column axis. A
folding review adds form identity and source observations. Do not
implicitly request any of those costlier inputs on a group lookup.

**Boundaries.** The [provider audit](optional_engine_review.md#provider-boundaries)
retains MolSysMT's selection, correspondence, segments, SASA, contacts
and distances. ProteinMT chooses how evidence bears on a protein
question. Sabueso owns discovery. PeptideMT retains peptide-specific
interpretation. A MolSysMT `molecule_type="peptide"` filter on a supplied
system selects an existing classification. It carries no new peptide
chemistry. The audit added no provider API, dependency or shared schema.

**Compatibility.** Import result types through the public namespaces.
The internal modules of some records changed. A `RegionObservation`
produced by ProteinMT now carries its original `group_index`, including
selection misses in a series. Older explicit constructors can omit
this trailing field. There is no stable pickle or interchange contract.

### Regional lookup after the audit

The [regional view](../docs/api.md#inspect-one-region-in-one-structure)
adds two result types, `RegionEnvironment` and `FoldingRegion`, to the
original 59. The 15 functions retain their existing signatures.
`region_for_group` is a method on an existing result so a notebook can
go from a residue to its context without another molecular calculation.
A series requires a distinct loaded frame for this question. Use
`for_group` on the series to study recurrence across frames.

`FoldingReview.for_group` follows a supported match to the shared
reference position across copies. `FoldingReview.region_for_group`
stays on one structural copy. A group without a unique reference
position can still identify a region. Keep the [anchor's mapping
status](folding_and_stability.md#regional-scope-of-an-observation)
visible even when a neighbor has a match.

### Domain intervals and source positions

**28 December 2026.** The [domain operation](../docs/api.md#supplied-domain-intervals)
adds `DomainMatch`, `DomainWitness`, `DomainAssessment` and
`DomainArchitecture`. It reuses `ProteinForm`, the MolSysMT regional
alignment report and existing molecular projections. The form is the
subject of the coverage question. An interval addresses the supplied
source, which can have a different length and origin. Inspect each
agreement before interpreting total coverage. Retrieval of family
matches and inference of membership remain separate questions.

`ConservationProfile.source_positions` exposes the occurrence lookup
used by `changed_occurrences`. The [alignment exercise](../docs/cookbook/08_domains.md#trace-a-repeated-letter)
uses this lookup to explain equal letter counts from different positions.
Existing functions keep their signatures.

**Chain coverage follow-up · 28 December 2026.** The
[doublecortin example](../docs/cookbook/09_doublecortin.md) needs a
count on a complete copy even when the reader selects one residue.
`DomainArchitecture.for_chain` returns a `DomainCoverage` for each
input match. It reuses the same subject check as `for_group` and
retains the exact `DomainAssessment` and `ChainPlacement`. The latter
provides the reasons for missing or ambiguous pairs without another
alignment. The [installed control](../tests/test_family_intervals.py)
also checks nonconsecutive indices and a projection without frames.

### A family reference that covers part of the protein

**28 December 2026.** In [myoglobin](../docs/cookbook/15_myoglobin.md)
the experimental positions refer to the entire protein, while a
family comparison uses the ungapped Pfam fragment. Both public
[projection routes](../docs/api.md#an-aligned-fragment-on-a-complete-sequence)
accept `family_start` for this case. The caller identifies an occurrence
and ProteinMT verifies the entire interval. `FamilySite.family_position`
selects a comparison row. `reference_position` still identifies the
observation on the complete form. A residue outside the interval keeps
its molecular context and measurements. Support for discontinuous
intervals or inferred placement is outside this contract.

**Measured position follow-up · 29 December 2026.**
[`FamilyEnvironment.conservation_at`](../docs/api.md#conservation-at-a-reference-position)
and `FoldingPosition.conservation` expose the original family evidence
on the full reference, even outside the molecular selection. Passing a
`FoldingReview` to [`review_proteoform_ddg`](../docs/api.md#structural-and-family-context-for-a-measurement)
links one supported substitution to its family column and all copy
outcomes. Passing the energy records alone keeps the existing behavior.

### Functional claims

**28 December 2026.** The fifth namespace, `pmt.function`, opens with
[one operation](../docs/api.md#function) for one hypothesis and multiple
original records. The question has three distinct answers. Read
`source_status` for the supplied directions, `subject_status` for the
same named form and `for_chain` for molecular coverage. A failure to
place an interval leaves the evidence on its source intact. The
[lesson](../docs/cookbook/10_function.md) reuses a family projection
without requiring an alignment of relatives.

Functional and domain reviews share the [interval interpretation](../proteinmt/family/_intervals.py)
of MolSysMT reports. Both retain the original `DomainWitness` type for
an alignment witness. Its presence makes no domain assignment. The
functional review uses `compare_forms` to name changes between forms.
On its own source axis it needs only the declared form and records.
The [tests](../tests/test_function.py) keep score reporting and explicit
negation separate. The [molecular controls](evidence/test_functional_annotation.py)
check that an identical sequence cannot establish identity of forms.

**Scope check · 30 December 2026.** At Sabueso revision
`c45fce89b81e1ff64d8625ff82267c42fbe64cbc`, `Card.annotation_support`
links stored field values to their source statements, flags gaps and
preserves alternative assertions. `Card.residue_knowledge` reads the
source positions and tracks. `Card.compare_constructs` checks the
deposited construct against the card. Use those operations directly
for those questions. See the [source reader](https://git.uibcdf.org/MolI/sabueso/src/commit/c45fce89b81e1ff64d8625ff82267c42fbe64cbc/sabueso/core/annotation_support.py#L127)
and [card methods](https://git.uibcdf.org/MolI/sabueso/src/commit/c45fce89b81e1ff64d8625ff82267c42fbe64cbc/sabueso/core/card.py).

The [functional control](evidence/test_functional_annotation.py) uses
an illustrative claim on the doublecortin reference interval `[250, 257)`.
All seven positions match the subject sequence. The deposited copies
represent three and seven positions respectively. Both retain the same
source evidence, with `subject_status=None` for the distinct form.
This is the specific question that warrants `assess_functional_annotation`.
Keep the source-only path for supplied hypotheses and explicit directions
when a reader needs a baseline for that comparison.

### Single sequence profiles

**28 December 2026.** [`biophysics.review_position_profile`](../docs/api.md#single-sequence-profiles)
takes the original letters and a `PositionProfile` prepared separately.
The saved input has its own axis. The `ProfileReview` keeps one
`ProfilePosition` per original letter and exposes the values and mask
in the order a scientist would plot. Use the rows to distinguish
unscored input from an excluded residue. [Lesson 11](../docs/cookbook/11_position_profile.md)
starts with two adjacent copies of the same letter.

For molecular context, reuse an existing `FamilyEnvironment` on that
sequence. The family itself is optional. A projection can name a family
reference, but this operation checks only the letters. It makes no
occurrence identity claim. The [shared lookup](../proteinmt/biophysics/_positions.py)
returns the same public `CopyPosition` type used by `FoldingReview`.
Its `site` holds the displayed context where available. Original molecular
group indices and status come from the complete chain map. No operation
here downloads evidence, aligns sequences or runs an inference method.

### Comparing measured properties

**28 December 2026.** [`biophysics.compare_properties`](../docs/api.md#compare-two-measurements)
uses `AssayConditions`, `PropertyReading` and `PropertyComparison`.
The [lesson](../docs/cookbook/12_properties.md) starts from the two
measurements, preserving their units, form descriptions and limits.
The input order and the state convention within each measurement have
separate meanings. Missing measurement context blocks the difference.
Unknown correlation blocks only propagation of standard uncertainty.

Use `variant.review_contrast` for the existing dimensionless assay
question, and `biophysics.review_folding_ddg` for one reported folding
difference. The three operations reuse `variant.compare_forms`. The
[quantity checks](../proteinmt/_measurements.py) also support the
existing time and energy reviews. No operation assumes independence
because two records have different identifiers.

**29 December 2026.** A single [reported ΔΔG](../docs/api.md#two-interpretations-of-a-reported-folding-energy)
has one source, convention and uncertainty. `FoldingDDG.form_issues`
addresses the ordered forms. `FoldingDDG.issues` also checks whether
one resolved substitution is the only difference. The molecular
review exposes the original tuple through `FoldingReview.folding_ddg`,
including records with no locatable substitution. In [Pin WW](evidence/pin_ww.md)
the location of the modification comes from supporting Table S1.
ProteinMT never parses site assignments from chemical state labels.

**Energy records by position · 29 December 2026.** The
[WW substitution study](evidence/ww_substitution.md) gives the first
experimental positive control for the two scopes at a single site.
Use `FoldingPosition.measured_ddg` and `predicted_ddg` to inspect
normalized measurement and prediction records separately. The
[installed control](../tests/test_folding_forms.py) exercises both
views with a mixed source tuple. The [lookup contract](../docs/api.md#energy-records-at-one-position)
preserves the original records, including bounds and reported zeros.
Only `folding_ddg` includes unresolved site comparisons. Each filtered
result is a view of supplied data. Neither evaluates a method.

**A saved estimate against one observation · 29 December 2026.**
The [comparison method](../docs/api.md#compare-a-saved-prediction-with-a-measurement)
requires a measurement followed by a prediction on the same forms and
endpoint. It never pairs records by tuple order. The single-comparison
result holds signed, absolute and zero-change errors or the reasons for
withholding all three. The original same-kind checks remain in force.
The [published tables](evidence/ddg_benchmark.md) provide a separate
retrospective comparison keyed to archive rows. Insufficient construct
metadata precludes presenting those rows as reviewed form pairs.

**Folding measurements by pair · 29 December 2026.**
[`biophysics.review_proteoform_ddg`](../docs/api.md#folding-measurements-for-a-proteoform-pair)
accepts an existing comparison and the complete `folding_ddg` series
from a molecular review or separately reviewed records. Starting from
a particular position would lose the chemical contrast in [lesson 21](../docs/cookbook/21_proteoform_ddg.md).
The input comparison and every record remain accessible. Whole-form and
single-substitution views refer to the same original measurements.

### Comparing forms and reviewing a supplied proposal

**29 December 2026.** [`variant.compare_proteoforms`](../docs/api.md#compare-two-proteoforms)
keeps both directions of MolSysMT correspondence and the original
`FormComparison`. The lighter `variant.compare_forms` still answers
questions about declared fields alone.

The sixth namespace, [`design`](../docs/api.md#design), starts with one
candidate and one version of a brief. Reuse the three reviewed evidence
types directly. Each finding retains its source results and limitations.
Unknown generation history is allowed. A parentless absolute requirement
needs no substitute parent.

```python
pair = pmt.variant.compare_proteoforms(parent, candidate.form)
review = pmt.design.assess_design(
    candidate, brief=brief, evidence={"region": pair, "signal": contrast}
)
scope = review.for_requirement("region")
```

[Lesson 20](../docs/cookbook/20_design_review.md) supplies the inputs
and checks the review before and after an observation is disclosed.

## One protein in context

**Available now.** Start with a local MolSysMT object. No alignment,
accession or predictive model is required. The first sketch uses group
indices from the [1TCD example](protein_characterization.md#expected-answer-for-review).

```python
import proteinmt as pmt

result = pmt.characterization.get_structural_regions(
    molsys, selection=[5, 7], structure_indices=[0]
)
frame = result.frames[0]
frame.for_group(5).region, frame.requested_positions
```

A scientist should be able to locate both positions in one supported
stretch, see the full extent and inspect what supports each end. A gap
that leaves continuity unknown must be visible. A second copy has its
own regions. Domain identity and function need separate evidence.

The [executable study](protein_characterization.md#start-from-a-loaded-protein)
returns a frame directly for a single `structure_index`. It uses MolSysMT's
chain assessment by default. `frame.backbone.unassessed` records the reason for each
chain without a supported order. Explicit `paths` are available to limit
the evidence in a control.

With `structure_indices` the [series study](protein_characterization.md#compare-regions-across-structures)
retains requested order in `result.frames`. Inspect `result.for_group(5)`
to distinguish coverage, class counts and recurrence of the exact region.
Choose a chemical state explicitly if the series spans several. The
public return types remain under review.

## Two loaded forms

The [checkout comparison](protein_characterization.md#compare-two-loaded-forms)
takes two MolSysMT systems with independent chain and structure indices.
`compare_structural_regions(query, reference)` evaluates the complete
chain on each side. In the result, `for_group(4)` follows one query
region to all its reference regions. An unresolved comparison retains
the reasons and any supported local observations. Review whether a
separate operation is useful alongside the single-system view.

## Context and selection

For C1 and the molecular projection of F1, `selection` specifies the
requested output groups. Resolve them with MolSysMT and identify the
relevant copies. Preserve the distinction between three requests.

| Request | Context used for calculation | What may change |
| --- | --- | --- |
| Show positions in a protein | Full context required by the assignment or method, with each copy identified | Only the requested overlap and output order |
| Project the same family on another copy | Same family, counting rule and reference, with the complete sequence of the newly selected copy | The correspondence and coverage on that copy |
| Analyze a fragment as a separate subject | A separately supplied fragment, for example a system obtained explicitly through MolSysMT | Assignments, correspondence and context-dependent predictions may change |

Compute correspondence on the complete relevant sequence of each copy,
then restrict the presentation. Preserve order and repetitions in the
requested positions. Repeated output positions add no new region or
observation. A viewer crop must never silently become a new computational
input. Document context separately for every further operation.

**Control.** In [pentalanine](evidence/family_profile.md#inspect-coverage-on-a-structure),
mapping the five groups and displaying groups 1–4 keeps four supported
pairs. Restricting the mapping input to four groups instead leaves all
five query positions ambiguous. The [MolSysMT assignment contract](https://git.uibcdf.org/MolI/molsysmt/src/commit/fb169fc9a8f5e3cc2cbb0e3827755c1f1c74d772/molsysmt/structure/get_secondary_structure.py#L68)
also distinguishes the full calculation from its output selection.

## One calculation, two views

Suppose `molsys` is already loaded, `rows` is a supplied alignment with
unique occurrence IDs and `ref` names one of those occurrences. For this
example, molecule 0 is a verified protein copy. Construct the profile
first, then use it with the native object.

```python
import proteinmt as pmt

family = pmt.family.get_conservation_profile(rows, reference=ref)
projection = pmt.family.project_family_environment(
    molsys, family, selection="molecule_index==0"
)
family.columns, projection.placements
```

The profile alone needs no molecular structure.

```python
family = pmt.family.get_conservation_profile(alignment=rows, reference=ref)
by_sample = pmt.family.get_conservation_profile(
    alignment=rows, reference=ref, count_by="sample"
)
```

The profile signature is
`get_conservation_profile(alignment, *, reference, count_by="occurrence")`.
`reference` selects a family occurrence. `selection` applies to the
molecular system during projection. The separate
[projection](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein)
reuses the same column objects across selected copies.

**What the user inspects**

| View | Meaning | Invariant |
| --- | --- | --- |
| `columns` | One record per original column, with observed counts, denominator, coverage, tied symbols and most frequent fraction | `projection.family` is the same profile even when a map is incomplete. |
| `reference_frequencies` | Fraction of resolved observations matching the named family reference symbol at each original column | Changing the reference can change this value without changing column counts. A gap or unresolved reference symbol leaves it undefined. |
| `rows`, `reference_columns` and `occurrence_columns` | Original row identities, ungapped reference to column map and counts by occurrence | Reordering rows preserves reference identity. A reference gap leaves the column in the full table. |
| `placements` | Links from reference positions to original group indices, copy, molecular context and mapping status | One position can have a different status on every copy. No system means no requested placement. A failed map retains its reason. |
| `issues` | Specific omissions, ambiguous positions and unavailable results | A sample conflict leaves sample-based `columns` unavailable. Occurrence counts remain inspectable. |

For example, in the [working projection](evidence/family_profile.md#inspect-coverage-on-a-structure)
group 3 refers to original column 3 after an insertion. A reviewer should
be able to start with that group, recover the column, its contributing
rows and its coverage, then follow the same reference position on another
copy. A second copy adds a placement and leaves the denominator unchanged.

Use the [MolSysMT exchange](integration_with_molsyssuite.md#first-exchange-with-a-molecular-system)
for correspondence. Pass eligible values in receiving group order to
MolSysViewer only when requested. A valid coverage of zero and an undefined
most frequent fraction may describe the same column. Filter by the chosen
quantity's mask. State the [quantity, denominator and reference](protein_families_and_evolution.md#what-does-a-color-mean)
in the legend. Never assign a family reference frequency to a different
molecular symbol as though it described that symbol.

## Inputs and axes

- For operations on a system, accept `molecular_system` directly. Follow
  MolSysMT's `selection` and `syntax` conventions. Request `structure_indices`
  only for frame-dependent questions. Retain resolved source indices,
  copy identity, states and frames where applicable. Leave the input intact.
- Process selected copies independently for the profile. When a task
  requires a single reference, ask for an explicit choice on ambiguity.
  Reject an empty or incompatible subject. Record excluded context for
  mixed selections. A partial region must retain its original positions.
- Where the question allows it, accept an exact local sequence or one
  explicitly selected FASTA record. Keep the supplied and effective axes.
  Distinguish sequence text, identifiers, paths and molecular objects.
  Do not infer a remote lookup from a string.
- Use zero-based positions for the sequence and alignment. Keep source
  numbering, insertion codes, original MolSysMT group indices and external
  interval conventions separately. A missing group, an ambiguous pair,
  a group without observed coordinates and an unscored position require
  distinct explanations. See [records](records.md#positions-copies-and-coverage).
- Allow a brief without a molecular system or a parent. A supplied
  candidate has its own identity and may have multiple structural models.
  Never invent a reference or discovery history for it.

## Other calls to review

**Proposals only.** The calls in this section are outside the current
package. Use `pmt.variant.review_contrast` to inspect a supplied pair
of observations and an archived forecast.

**A protein without a family alignment.** An intrinsic property question
should be possible from the selected protein alone. A scientist who has
only its sequence can ask the same question. These calls presuppose a
qualified sequence method.

```python
on_copy = pmt.biophysics.predict_disorder(
    molsys, selection="molecule_index==0", engine=method
)
on_sequence = pmt.biophysics.predict_disorder(sequence=letters, engine=method)
```

For a deterministic sequence-only method with identical settings and
effective sequence, expect the same estimates on the original sequence
axis. Only the molecular call supplies group placements. If the selected
copy covers a fragment, report that scope before comparing the two.
See the [sequence control](scientific_benchmarks.md#single-sequence-profile).

**Two distinct questions about a variant.** Use the same reference, endpoint
and conditions. The observation call is available. A `Readout` groups
assay, endpoint, conditions and scale. Supply one `VariantObservation`
per occurrence, including any archived forecast. A separate prediction
operation remains proposed.

```python
observed = pmt.variant.assess_variant_effects(
    reference, variants, observations=pairs, readout=readout
)
predicted = pmt.variant.predict_variant_effects(
    reference,
    variants,
    endpoint=readout.endpoint,
    conditions=readout.conditions,
    engine=method,
)
```

## Public conventions

- Return one scientific result with inspectable values, axes, limitations
  and relevant provenance. Inputs need no ProteinMT project, evidence
  manifest, agent, viewer, knowledge service or protocol. Standard use
  with local data causes no network access or model download.
- Preserve request order, duplicates and per-item outcomes. A reference
  mismatch names the expected and observed symbols and original position.
  Distinguish invalid arguments, valid scientific abstention, unavailable
  dependencies and provider failure. Never substitute another method,
  checkpoint, form or unit on retry.
- Use PyUnitWizard for physical quantities and named native scales for
  scores. Describe the basis of uncertainty separately from missingness.
  Review ArgDigest, DepDigest, SMonitor and Ackredit where applicable.
- Keep optional operational reports and Recorda capture distinct from
  scientific values. Review `return_report` and `return_recorda` against
  actual suite contracts before fixing any combination. A consumer need
  not enable capture to understand a result. See [architecture](architecture.md#recorda-and-supporting-tools).

## Verification scope

A scientific operation owns the references needed to explain its result.
It can identify which conclusions rely on a changed map in the supplied
inputs. A project owner or Nextia can trace other uses across a project.
The [archived examples](evidence/README.md) are controls for this boundary.

In the [dependency example](conceptual_data_model.md#example-dependency-graph),
checking P2 alone can reveal a changed map. Checking C1 with its inputs
can also identify the affected comparison and verify P1 independently.
If P1 is unavailable, its status remains unknown. Nextia or the project
owner can trace other uses of P2 outside the supplied records.

Distinguish an altered file under the same identity from a declared new
revision. The former fails integrity checks. The latter leaves the original
record intact and raises a question about reuse. A new assessment names
the prior comparison and the changed input.

For the [assayed protein review](reference_use_cases.md#which-claims-apply-to-the-assayed-protein),
compare the effective input and the assayed form separately from checking
file integrity. A verified archive can describe a different construct.
A study protocol determines whether a measurement is an appropriate
validation reference.

Introduce a versioned export only for an identified scientific consumer.
Reuse the owner's reader for external results. Check round trips, changed
references, missing originals and unsafe or unknown formats. Preserve
the earlier result on migration. Leave a general `load_result`,
`verify_result` or `compare_predictions` interface deferred.

## Decisions before exposing a function

Confirm the question, [owner](boundaries.md), units, axes, rejection cases,
attribution and capture with a second user. Compare a successful example
and a justified refusal with the existing tools. Keep new calls
experimental through that review. Include a [worked lesson](../docs/cookbook/README.md)
and a regression check. Leave unused modules and provider names open.
