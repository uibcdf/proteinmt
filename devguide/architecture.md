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
