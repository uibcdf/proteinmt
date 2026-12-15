# Proposed engine integration policy

The [suite guide](../MOLSYSSUITE_GUIDE.md#optional-engines-and-external-methods)
owns the common requirements. This document translates them into questions
for a ProteinMT method review. The [inventory](engine_inventory.md) is a
queue of candidates for study. It creates no installation obligation.

## Provider review record

Keep one dated record per scientific task and provider revision. An unknown
value must identify the evidence still needed.

| Field group | Required decision |
| --- | --- |
| Scientific use | Name the consumer, question, intended population, output definition, exclusions, simpler baseline and existing provider overlap. |
| Availability | Identify code revision, actual distribution and import owner, maintained release, upstream support signals, executable or service identity and installation route. |
| Terms | Review code, weights, reference data, outputs, intended use, redistribution and attribution independently. Record who resolved uncertainty. |
| Compatibility | Check Python and native libraries, frameworks, ABI, accelerator requirements and conflicts with existing optional engines. Record tested combinations and unknowns. |
| Assets | Record file identities, byte lengths, SHA-256, provenance, local discovery, cache scope and what happens if assets are missing. |
| Privacy | List data leaving the process or machine, telemetry, retention, credentials, access decisions and a verified local path where applicable. |
| Resources | Record input sizes, wall time, peak RAM, accelerator memory, storage, temporary files, concurrency, precision and site limits. Separate measured figures from estimates. |
| Reproducibility | Record effective settings, seed behavior, version drift, tolerances, retries, determinism limits and the independently readable artifacts. |
| Scientific evidence | Link independent references, evaluation design, uncertainty, failure modes, conflict checks, domain and exclusions. |
| Disposition | Read-only source, feasibility pending, experimental adapter, qualified within stated scope, deferred or retired. Include owner, next evidence and reconsideration trigger. |

## Local execution review

A genuine optional provider should be absent from ordinary imports and
offline readback. Keep Python adapters in the active environment and use
its interpreter for a bounded worker. For an external executable, identify
the resolved binary independently. Do not silently change environments,
install dependencies or fetch assets. If no supported combination exists,
record the blocker and keep the offline reader available.

Before a live run, check the scientific request, authorization, relevant
institutional review, data access, assets, cost and site allocation. Separate
acquisition from execution. Test missing and corrupt assets with network
access disabled. Treat a provider attempting an implicit download as a
failed local route. Recheck workers and subprocesses in addition to the
parent process. An import test cannot qualify runtime behavior.

## Failure and recovery

- Preserve the request, effective choices, status and bounded cause for
  every attempt. A timeout or missing dependency must never appear as a
  negative prediction.
- Publish a result only after verifying the intended files. Record partial
  outputs explicitly. Never resume by directory name alone. Compare input,
  provider, checkpoint and configuration identities before reusing work.
- Budget retries separately. Preserve any prior failed attempts. Use
  owner-specific temporary directories and remove disposable caches after
  checking job completion and retaining the required receipts.
- Test reordering, incomplete records, duplicated labels, changed units,
  missing arrays, external paths and an independent process with the model
  unavailable. Record numerical tolerances with scientific justification.

Remote access would need separate explicit consent for the service,
payload, storage, jurisdiction, costs and failure behavior. No such
service is authorized by a method selection or this guide. When collecting
Recorda or Ackredit evidence follow the owning
[architecture contract](architecture.md#recorda-and-supporting-tools).
Reopen the review on changes to model, data, environment, method or use.
