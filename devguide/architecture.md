# Architecture and provider strategy

**Design.** A scientist supplies a molecular system, sequence, family
or design brief to the relevant [scientific operation](operations.md).
The result is usable in memory. The first delivery runs locally with
MolSysMT for molecular correspondence and no model runtime or network.
Following [admission](reporting_protocol.md#local-reports), the
[package](../proteinmt/__init__.py) owns the scientific implementations.
The checkout supplies study data and examples. The wheel includes only
`proteinmt` and distribution metadata. No existing member needs to depend on
ProteinMT.

## Direct work in a notebook

Keep three routes independently usable. They share the [input and axis
conventions](public_api_design.md#inputs-and-axes). A caller needs no
intermediate ProteinMT molecular object or generic result importer.

| Subject | Work delegated to the owner | ProteinMT contribution |
| --- | --- | --- |
| One protein | MolSysMT supplies the original group and frame axes, assignments and evidence of connectivity where available. | C1 describes the supported extent of a region, the requested overlap and any unresolved boundaries. |
| An aligned family | MolSysMT supplies correspondence for each molecular copy when requested. | F1 calculates the distribution once and projects the chosen quantity without reweighting the rows. |
| Distinct forms | MolSysMT supplies molecular differences and correspondence. Sabueso can supply existing source reports. | V1 and V3 identify which differences affect interpretation and which matched contrast is supported. |

For C1 and F1, resolve the [calculation context and output selection](public_api_design.md#context-and-selection)
separately. Retain the original group indices for each copy. An output
filter can restrict a view but cannot change the underlying protein.
The [first exchange](integration_with_molsyssuite.md#first-exchange-with-a-molecular-system)
illustrates both paths. Rendering and study decisions remain optional.

For design, distinguish the [scientific problem, computational plan and
execution](protein_design.md#anatomy-of-a-brief). Keep a direct assessment
of a supplied candidate possible without invoking a proposal method.

For a method-dependent question, resolve the requested provider and
its effective settings before execution. Explain missing assets,
unsupported inputs and expected resource use. Preserve identity through
reordering, failures and incomplete output. Verify returned axes, units
and coverage. Require explicit authorization for any external activity.

## Suggested internal boundaries

| Area | Responsibility | Reuse or delegate |
| --- | --- | --- |
| Scientific operations | Region interpretation, family statistics, functional and biophysical interpretation, variants, representations and design | Keep the [seven proposed areas](operations.md) independently usable. Share domain results when they answer the next question. |
| Subjects and positions | Interpret molecular correspondence for the particular protein question | MolSysMT owns formats, selections, alignment, chemistry and molecular edits. Sabueso owns source knowledge. |
| Provider adapters | Translate one task and versioned method, with explicit applicability | Use the owner's public tools and load optional providers only on request. |
| Results | Values, axes, scope, exclusions, evidence and relevant method context | Use the owner's reader for supplied results. Add a scoped export only when a consumer needs it. |
| Validation | Controls and scientific evidence for the declared use | Praxis can compare study methods. The project decides how to use a result. |

A scientist can use the component without Sabueso, Praxis, Nextia, Moli,
a viewer, a notebook client, a scheduler or an active recording service.
The [offline examples](evidence/README.md) exercise particular consumers.
Their indexes, snapshots and revision controls define no required runtime
architecture. Leave project-wide dependency tracking with the project
owner. Keep the [component exchanges](integration_with_molsyssuite.md)
independent of private provider implementations.

## Provider evaluation order

Use the [engine and resource inventory](engine_inventory.md) for the
historical candidate list. Follow the [roadmap](roadmap.md) for priorities.
The [integration policy](engine_integration_policy.md)
defines the evidence needed per scientific task. A candidate listing
implies no installation or release decision.

## Engine and data safeguards

- Prefer a local adapter. Use lazy optional dependencies in the active
  environment, with the current interpreter for isolation. Independently
  test missing-engine behavior, installed operation and offline readback.
  A vendored demo or a second undocumented environment cannot qualify a provider.
- Review software, weights, databases, terms of service, redistribution
  and applicable uses separately. Identify revisions and digests. Leave
  ambiguous rights pending. No automatic weight download during import,
  readback, tests or execution.
- If a future service is authorized, require explicit endpoint, permitted
  payload, retention and cost policy. Treat sequences, structures,
  alignments, embeddings and derived data as potentially sensitive. A
  content digest can also reveal identity. Keep secrets out of journals.
- Declare requested and effective seed, precision, device, model inputs,
  batch size, runtime, memory and candidate limits. Record unsupported
  determinism and global state effects. Fail explicitly on an unavailable
  requested provider. Never change the scientific method on retry.
- Respect site admission and storage conventions. Reusable non-Git data
  belongs under the site's shared `proteinmt/local_data/` with an inventory,
  access review and integrity checks. Use private scratch for temporary
  outputs. Clean up after verification. No shared data root is required
  for the bundled offline example.

## Recorda and supporting tools

Assess Recorda at every public boundary, including a scientific decision
to abstain. When enabled, record operation and provider revisions, request
and effective scope, transformations, source references, coverage, status,
limitations, attempts and output references. Preserve the caller's capture
policy. Use bounded summaries for arrays and large artifacts. Internal helpers
supply facts to their owner. Reopening a result creates a distinct read
event if requested and never impersonates the original computation.

The scientific result must stand on its own. A journal ID alone cannot
restore a missing model or recover a position map. A result can be portable
even when execution cannot be reproduced. Verify enabled, disabled and
unavailable capture paths, failure handling and redaction independently.
The initial review predated journal integration. See the [current
recording inventory](#functional-evidence-records) and dated checks below.

The [provider review](optional_engine_review.md) records the applicable
argument, dependency, quantity and diagnostic boundaries. Package import
and simple profile calculation leave optional scientific providers unloaded.
The component currently has no attribution session or model execution.

### Public decisions · 30 December 2026

The [suite procedure](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/a358ab04ea8a9d37a8ba3da87a463a090b5315fa/devguide/recorda_review.md)
applies to the [public API](../docs/api.md) under
[ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).
Review the following decisions when the family, provider or capture
capability changes. The table identifies what a future record would
need to explain under the caller's policy.

| Family | Decision and evidence | Delegation |
| --- | --- | --- |
| Characterization | Region and environment selection, frame identity, boundary support, contact threshold, comparison axes and exclusions | MolSysMT owns molecular inputs, assignments, geometry and correspondence. Retain the actual child identity when available. |
| Family | Counting units, panel membership, coverage, weighting, comparison, fragment placement and domain support | ProteinMT interprets the supplied alignment. MolSysMT owns molecular maps and environments. |
| Function | Evidence for the stated claim, subject scope, conflicts, coverage and unresolved assignments | ProteinMT interprets supplied claims and existing placements. |
| Variant | Form identity, correspondence, compatible readings, comparison order and forecast eligibility | MolSysMT owns sequence correspondence. ProteinMT owns the interpretation of the declared forms and observations. |
| Biophysics | Profile coverage, compatibility of properties, folding contrasts, bounds, uncertainties and attribution to a pair or site | PyUnitWizard handles quantities. MolSysMT supplies the molecular context. ProteinMT decides which supplied records can be placed or compared. |
| Design | Requirement, supplied evidence, scope and reason for each verdict or abstention | ProteinMT evaluates the brief using the supplied results. |

For [regional folding evidence](../docs/api.md#inspect-all-regions-or-follow-a-source-record),
`assess_folding_evidence` owns the molecular review. Its result methods
`inspect_group`, `region_for_group`, `regions_for_structure` and `regions_for_record`
retrieve existing placements by group, frame or source identity. The
selection and original correspondence already determine the overlap.
Treat these as accessors. Revisit this decision if a lookup starts
choosing an evidence threshold, a new map or a scientific interpretation.

**Regional coverage · 30 December 2026.** The `FoldingRegion.coverage`
property selects which reported results contribute to the position counts.
A future recording boundary must identify the resolution rule, original
source scope and exclusions when a consumer uses those counts. The
underlying maps and measurements already belong to the parent review.
See the [coverage contract](../docs/api.md#coverage-of-a-folding-region).

**Design follow-up · 31 December 2026.** The [property requirement](../docs/api.md#physical-differences-and-attempt-history)
adds a decision at `assess_design`. A future record needs the declared
limit, units, actual comparison order, conditions, outcome and exclusion
reason. Link supplied attempt identifiers under the caller's policy.
The underlying property comparison retains its own measurement scope.

**Initial coverage.** The original inspection of the six public namespaces
on CPython 3.14.10 found 22 functions and zero `return_recorda` parameters.
The package then had no Recorda integration. The ordinary paths are exercised
by the [API checks](../tests/test_public_api.py) and [regional controls](evidence/test_tc5b_exchange.py).
The first integration called for checking one real decision with ordinary and
explicit returns, nested child identities, an excluded group, bounded
data and a partial outcome. Reopen each saved operation to verify the
executed scope, sources and reasons. The [central inventory](https://git.uibcdf.org/MolI/MolSysSuite/src/branch/main/devguide/recorda_reviews.toml)
needs a reference to this review once its revision is available to
MolSysSuite.

### Folding review record

**31 December 2026 · source check.** The first public capture boundary
is `biophysics.assess_folding_evidence`. It decides how a supplied
reference, a different structural form and observations fit the loaded
copies. The [exercise](../docs/cookbook/32_folding_record.md) and
[policy checks](evidence/test_folding_recorda.py) use Recorda
`90017534c0d4019111f143f5b25c0301a901bb5a`, version 0.3.3, from
`src/recorda` and MolSysMT `250d8f8296865224a1d1b1e53c5eabb2b782bc01`.
The latter reports `0+unknown` in this checkout. Its local native
extension had SHA-256
`b28804316ade486876b974a310fe9b0466c3cddc826225888bd255934a24cfbe`.

The `recording` extra is optional. A requested record uses DepDigest
before scientific work. A caller session can capture the default path.
Use safe identifiers for the reference form, structural form and sources.
The molecular object is omitted. Capture includes the effective group
and frame counts, correspondence method, region and atom issues, form
differences and observation counts. Above 128 groups or frames the
corresponding list is omitted. Above 32 sources the source list is
omitted. A folded-fraction contrast can contain multiple sources.
The summary flags this omission. Raw measurements, exact selections,
complete inputs and all decisions outside this boundary remain in the
native records. Treat this as a decision summary.

The session test compared ordinary, implicit, explicit and private
returns. Each projected once. The primary operation and seven descendants
were present in the 1MBO example. The MolSysMT alignment ID was shared
with the caller's view. The journal reopened with three identical pairs,
three missing atoms and a chemical-state difference. An excluded
profile, suppressed inputs and outputs, 153 selected groups, an
absent provider and a failure with the original exception were checked.
Temporary journals were removed. See the [source checks](evidence/follow_up.md#validation-scope).

**Source identifier correction · 31 December 2026.** The first summary
put source identifiers in the output. With `folding_evidence@2`, indexed
source identifiers belong to inputs. Suppressing inputs while keeping
counts now omits these identifiers. Lists and tuples of up to 32 records
across protection, Φ and ΔΔG are supported. For other iterables or larger
selections `sources_omitted` prevents a second read of the input.
[Lesson 32](../docs/cookbook/32_folding_record.md) reads the revised fields.

### Variant review records

**31 December 2026 · source check.** Of 23 public functions, three
offer `return_recorda`. In addition to the folding review above,
`variant.compare_proteoforms` records the ordered forms, effective map
method and budget, sequence lengths, change counts and placement issues
under `proteoform_comparison@1`. The two MolSysMT maps keep their own
operation identities. `variant.assess_variant_effects` records the common
dimensionless readout, occurrence counts, available comparisons, paired
uncertainties, disagreements and reasons for exclusions under
`variant_effects@1`. Supplying a comparison reuses the original map.
Reading a saved direction runs no prediction method.

Use safe readout and source identifiers. Inputs can include up to 32
feature sources or 12 paired occurrences with five fields per occurrence
for form, sources and forecast revision. One-shot iterators and larger
inputs use `sources_omitted`. Raw letters, labels, occupancies, readings
and uncertainty magnitudes stay in the native results. The input and
output filters act independently. The [session tests](evidence/test_variant_context.py)
reopened ordinary nested and private calls, checked exact child counts,
partial and failed outcomes, policy exclusions and an iterator consumed once.
Run with the source pins above and Pytest Receptor 1.2.2.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
  devguide/evidence/test_variant_context.py devguide/evidence/test_folding_recorda.py \
  'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[32_folding_record.md]'
```

Fourteen checks passed on Linux with CPython 3.14.10. ArgDigest
normalizes the ordered public requests. DepDigest resolves optional
providers at use, including Recorda 0.3.3 on the uibcdf channel.
These new controls have no new physical units, remote requests,
scientific engines or diagnostic event types. Existing argument
exceptions and per-observation limitations remain inspectable.
PyUnitWizard continues to own the energy conversions. Standalone form
and contrast helpers, other scientific operations and installed
qualification remain outside these three checks. Revisit at the next
independent operation, provider change or installed package review.

### Functional evidence records

**1 January 2027 · source checks.** The experimental API has 40
functions and 23 optional recording boundaries. The two functional
operations retain their original subject and source scope.

| Operation | Profile | Retained evidence |
| --- | --- | --- |
| `function.assess_functional_annotation` | `functional_annotation` | Subject and source IDs, term, release, context, short materialized evidence IDs, interval, limits, outcome and exclusion counts, mapping provider and stop reason. |
| `function.review_functional_context` | `functional_context` | Subject, distinct original records, uses, claim and position counts, unresolved maps, evidence balances, copies, structures and profile count. |

The annotation review omits iterator IDs and long lists. Both operations
omit molecular objects, sequences, original score vectors and complete
records. Capture follows the caller's policy. ArgDigest checks inputs.
DepDigest resolves MolSysMT for cross-form correspondence and Recorda
when requested. The context review uses existing reports. The accessors
read the original position and coverage records. Recheck after changes
to the providers, policies or operations and at installed validation.
[Source checks](evidence/functional_context.md#run-the-controls)

### Integrated characterization records

**1 January 2027 · source checks.** The public API now has 39 functions
and 21 optional recording boundaries. The new `protein_characterization`
profile records the reference ID, supplied family and source identifiers,
fragment start, counting unit, structure scope, support counts, domain
outcomes and experimental inventory sizes. It omits molecular objects,
sequences, full reports and assay values. An existing exposure review
is reused. The default path calls `protein_exposure` with its own
`structure_summary` child. The caller owns the capture policy.

ArgDigest validates the projection, materialized domain reports and
their compatibility. DepDigest and PyUnitWizard retain their roles at
the existing exposure and recording boundaries. The integrated review
uses previously calculated molecular results. It adds no acquisition
or attribution provider. Revisit the inventory after provider, policy
or operation changes and at installed validation.
[Executed controls](evidence/protein_context.md#run-the-controls)

### Biophysical review records

**31 December 2026 · source follow-up.** Four additional public
functions bring the total to 38 across six namespaces. They and the
existing `compare_properties` accept keyword-only `return_recorda`,
bringing the recorded operations to 20. Seven have earlier installed
evidence. The [biophysical study](evidence/biophysical_review.md)
documents the new source checks.

| Public operation | Profile | What the record explains |
| --- | --- | --- |
| `biophysics.review_exposure` | `protein_exposure` | Scale source, optional system ID, coordinate rule, original frame scope, exclusions and eligible ratios. The existing `structure_summary` runs as a child. |
| `biophysics.compare_exposure` | `exposure_comparison` | Ordered frame and chain indices, pairing axis, group support for areas and ratios, and unmatched counts. |
| `biophysics.review_property_series` | `property_series` | Form IDs, source IDs for short materialized tables, endpoints, limits, missing fields and differences from a declared structural specimen. |
| `biophysics.compare_property_series` | `property_series_comparison` | Explicit pairing, subtraction order, unpaired and reused inputs, withheld results and propagated uncertainty counts. |
| `biophysics.compare_properties` | `property_comparison` | Actual sources and endpoints, sign convention, correlation, result unit, bound and exclusion reasons for each comparison. |

The last call retains its identity inside both the series comparison
and the verification of a supplied property comparison. Earlier records
predate that child. Capture policy applies to each operation. Keep
identifiers nonconfidential. Retain the original molecular reports,
scale table and assay records separately. ArgDigest validates inputs,
DepDigest resolves the optional providers and PyUnitWizard handles
physical quantities. These decisions consume the existing measurements.
No new molecular engine, acquisition route, attribution service or
package dependency was introduced. Review this inventory when the
provider, eligibility rule, public operation or capture policy changes.
Installed evidence and MolSysSuite acceptance remain separate.

### Structural evidence records

**31 December 2026 · source follow-up.** The six namespaces now
expose 34 functions. Fifteen have optional `return_recorda`.
The following four extend the [position review](#position-evidence-records).
The [source study](evidence/structural_evidence.md) records their
environment, controls and limitations.

| Public decision | Recorda profile | Evidence retained |
| --- | --- | --- |
| `characterization.summarize_structure` | `structure_summary` | Requested and distinct frames, states, selected amino acids, exclusions, unsupported groups and counts of changed classes and extents. |
| `family.review_deposited_sequence` | `deposited_sequence` | Source ID, schema, declared offset, MolSysMT conversion attempts, numbering, placement and copy issues. |
| `family.review_coordinate_evidence` | `coordinate_evidence` | System revision, supplied source IDs when materialized and short, structure and chain axes, counts of positions, unknown origins and explicit claims. |
| `family.compare_coordinate_evidence` | `coordinate_revision` | System revision, available source IDs, changed positions, changes of origin and transition counts. |

ArgDigest checks the input reports and axes. DepDigest resolves
MolSysMT for sequence conversion and Recorda on explicit request.
The summary and coordinate operations reuse existing molecular reports.
Accessors, including the protection interval lookup, perform no new
measurement. A caller's active session controls capture. Supply
nonconfidential identifiers. Long axes retain counts, and iterator
inputs are consumed once with their source IDs omitted. Keep the
source documents, sequences, records and molecular objects separately.
Reopen the [installed comparison](evidence/installed_review.md) for
all eight additions since that run before claiming installed support.
Central inventory acceptance belongs to MolSysSuite.

### Position evidence records

**31 December 2026 · source follow-up.** Four additions bring the
experimental API to 30 operations. Eleven accept optional
`return_recorda`. Seven have the earlier installed evidence documented
[below](#comparison-and-design-records). The following four have
[source checks](evidence/profile_support.md#run-the-controls).

| Public decision | Recorda profile | Evidence retained |
| --- | --- | --- |
| `biophysics.project_position_profiles` | `profile_projection` | Existing group and frame axes, placement counts, score coverage and common label support. No new alignment is run. |
| `biophysics.review_label_revision` | `label_revision` | Source IDs, additions, withdrawals, reclassifications, common support changes and a nested `position_comparison` under the caller's policy. |
| `family.review_family_partition` | `family_partition` | Annotation source, NetworkX version, inventory and split sizes, missing assignments and overlap findings. |
| `biophysics.compare_profile_panel` | `profile_panel` | Paired AUROC scope, exclusion counts, changes of weighting and sensitivity. Short materialized inputs also supply the ordered source IDs. |

Keep molecular objects, sequences, family membership tables, raw scores,
labels and complete axes with the caller. Supply nonconfidential IDs.
Large axes are summarized by counts. Iterator inputs keep omission flags
and are consumed once. The new accessors read existing evidence and have
no independent capture policy. ArgDigest checks the requests. DepDigest
resolves the optional [graph provider](optional_engine_review.md#family-partition-provider)
and Recorda. The scores are dimensionless. Neither quantities nor
molecular operations are reconstructed here. Reopen this inventory
when a public operation, provider, cutoff or capture policy changes.
The [Linux installation study](evidence/installed_review.md) predates
the additions. Installed evidence and central acceptance remain open.

### Comparison and design records

**31 December 2026 · earlier installation.** The package had 26 public functions. Seven accepted
keyword-only `return_recorda`. The three earlier boundaries above remain.
The four additions retain the full native return by default. With
`return_recorda=True` callers also receive the operation view. No operation
starts a scoring service or fetches a record.

| Operation | Capture profile | Decision and exclusions |
| --- | --- | --- |
| `biophysics.compare_position_profiles` | `position_comparison` | Declared direction, endpoint, condition filter, masked and shared support, ties through the reported AUROCs and reasons for abstention |
| `biophysics.compare_folding_predictions` | `folding_prediction_panel` | Source occurrences for small ordered panels, coverage per method, shared rows and reasons for missing pairs |
| `design.assess_design` | `design_assessment` | Criterion, threshold, comparison unit, condition fields, order counts, outcomes and attempt IDs for bounded inputs |
| `design.review_peptide_product` | `peptide_product` | Detached assessment identity, count of requested placements, MolSysMT child operations, pair status counts and product reading issues |

Use nonconfidential source identifiers, study labels and scalar criteria.
Recorda controls input, parameter and output policy. Identifiers are
input fields. Unbounded iterators are consumed once for the computation.
The recorder omits their individual source fields. A large brief that
exceeds 64 parameter fields retains its decision and an omission flag.
Opaque quantities can be omitted by Recorda. Preserve original readings,
typed thresholds, peptide snapshot and assessment inputs outside the
journal. A summary cannot reconstruct the scientific record.

ArgDigest checks the ordered requests. DepDigest supplies the optional
providers. PyUnitWizard owns physical units and MolSysMT owns every
sequence correspondence. The [peptide lesson](../docs/cookbook/44_fluorescence.md)
uses the owner's public review as a trusted input. The package has no
runtime dependency on PeptideMT, ModelMT or Sabueso. Existing SMonitor
and provider diagnostics continue to propagate. See the
[comparison tests](../tests/test_comparisons.py), [design checks](../tests/test_design_properties.py)
and [combined studies](evidence/test_combined_studies.py). Reopen the
review when an operation, provider, policy or input definition changes.

**Installed follow-up.** The [Linux run](evidence/installed_review.md)
checked these seven public operations with private ProteinMT and
Recorda wheels at the specified revisions. It includes the native
and per-call returns, a caller-owned journal, disabled groups,
exclusions, failed calls and actual MolSysMT child operations.
Other public operations retain their existing scope. The central
inventory requires owner review before it can reflect these findings.
