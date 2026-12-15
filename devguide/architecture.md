# Architecture and provider strategy

**Proposed.** Keep the smallest useful capability operational with local
files, no model runtime, no GPU and no internet. Introduce a package only
after the [central admission process](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/e0685579f48ba90cfea17d23f1df297fd62957cc/devguide/new_component_starter_kit.md).
Do not add a dependency to another member to make this plan work.

## One request through the component

1. Resolve a supplied object through its owning public API. Accept an
   explicitly selected sequence record. Preserve original bytes or an
   authorized reference and record any transform.
2. Validate the task, subject, conditions, structural mapping and scope.
   Determine which requirements are impossible, unknown or satisfied.
3. Resolve one requested provider and its effective settings. Expose
   missing artifacts, unsupported inputs and expected resource use before
   execution. Make the caller opt into any external activity.
4. Run the scoped operation or return an explained nonexecution. Preserve
   identity for every attempted output, even if the provider reorders them.
5. Validate the returned axes, values, conditions and declared semantics.
   Keep source results, normalizations and assessments separately inspectable.
6. Return the domain result. When requested, write the manifest and bounded
   execution record, then verify that the saved result reopens without
   importing the engine.

## Suggested internal boundaries

| Area | Responsibility | Avoid |
| --- | --- | --- |
| Evidence and I/O | Immutable, versioned scientific results, typed local importers, verification and explicit migrations | A parallel molecular format, new project database or generic record store |
| Subjects and maps | Checked references to exact sequences and MolSysMT molecular axes | Reimplementing conversion, alignment or chemistry |
| Function, properties and variants | Task interpretation, applicability and limitations | A universal scalar called fitness |
| Design | Proposal identity, ancestry and constraint evidence | A study-specific optimization or admission policy |
| Provider adapters | Narrow translation between one task contract and one versioned implementation | Top-level model imports, implicit network calls or installing packages at runtime |
| Validation | Per-operation controls and evidence for intended use | One quality badge covering unrelated tasks |

Public operations live with their scientific owner. Provider wrappers stay
private until an independent use merits a public contract. A shared engine
does not justify a dependency cycle. A consumer may combine results by
reference. Do not depend on Praxis, Nextia, Moli, a notebook client or a
specific scheduler to use a standalone scientific function. Praxis appears
only in the [development study](evidence/README.md).

## Provider evaluation order

Use the [engine and resource inventory](engine_inventory.md) for the
candidate list and order of evaluation. The [integration policy](engine_integration_policy.md)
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

The scientific manifest must stand on its own. A journal ID alone cannot
restore a missing model or recover a position map. A result can be portable
even when execution cannot be reproduced. Verify enabled, disabled and
unavailable capture paths, failure handling and redaction independently.
The current review exercises no ProteinMT journal integration.

At package admission, assess ArgDigest for public validation, DepDigest
for optional dependencies, PyUnitWizard for quantities, SMonitor for
diagnostics, Ackredit for attribution and pytest-receptor for concise
test reporting. Record actual applicability and evidence with the component.
Avoid dependencies without a demonstrated boundary.
