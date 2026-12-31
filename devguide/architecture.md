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
The current review exercises no ProteinMT journal integration.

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
`region_for_group`, `regions_for_structure` and `regions_for_record`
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

**Initial coverage.** Inspection of the six public namespaces on CPython
3.14.10 found 22 functions and zero `return_recorda` parameters.
The package has no Recorda integration. The ordinary paths are exercised
by the [API checks](../tests/test_public_api.py) and [regional controls](evidence/test_tc5b_exchange.py).
An actual session, journal inspection and policy filtering remain open.
At the first integration, check one real decision with ordinary and
explicit returns, nested child identities, an excluded group, bounded
data and a partial outcome. Reopen the saved operation to verify the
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
The remaining families retain the review decisions above. Revisit when
another operation makes an independent choice or the provider changes.
