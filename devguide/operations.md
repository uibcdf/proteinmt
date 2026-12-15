# Proposed public operations

**Design surface only.** The following names illustrate a possible Python
interface. Nothing here can be imported today. Settle names after the first
consumer review. Require an independent use and a tested scientific contract
before exposing each operation.

Use `proteinmt` as the proposed import name. Accept an exact sequence,
a single selected FASTA entry or an explicitly mapped molecular system
when appropriate. A string with ambiguous meaning must be disambiguated
by the caller. Never resolve a database identifier or send a sequence
to a service implicitly.

## First delivery · read, inspect and compare evidence

| Proposed operation | Required inputs | Scientific result or refusal |
| --- | --- | --- |
| `load_result(path, *, verify=True)` | A local result manifest with a supported schema | A typed result with checked references. Reading never schedules a job. A descriptive inspection of unverified data retains that status. |
| `verify_result(result, *, subject=None, artifacts=None)` | A saved result and available originals | Per-item matches, changed evidence, missing evidence and checks that remain impossible. Distinguish byte identity from applicability. |
| `compare_predictions(left, right, *, question)` | Two named occurrences and an explicit comparison question | Comparable fields, permitted interpretations, conflicts and absent evidence. A descriptive comparison can succeed when pooling is forbidden. |

A first call should answer *which record depends on this structure?* even
with model imports disabled. The [study](evidence/README.md) tests the
underlying requirement. A named format reader would be added only after
a documented, versioned source contract is available. A printed example
with unknown checkpoint remains useful for inspection.

## Family interpretation under review

Before naming a new function, exercise the [family projection](protein_families_and_evolution.md)
on a supplied alignment with a stable reference. Preserve the original
column statistic and its molecular projection separately. The
[interface design](public_api_design.md) describes how these candidate
contracts interact and which questions still need consumer review.

## Inference on a supplied protein

| Proposed operation | Scope and inputs | Output and principal failure case |
| --- | --- | --- |
| `assess_applicability(subject, *, task, engine)` | Selected endpoint, representation and requested provider | Supported scope, required context, coverage, incompatible symbols, unavailable prerequisites and unknown limits. Leave the method decision to the consumer. |
| `predict_function(subject, *, vocabulary, engine, structure=None)` | Exact protein and vocabulary revision, optionally mapped structural evidence | Per-term values and evidence route, tested label universe and abstentions. A label missing from a top list may never have been scored. |
| `predict_property(subject, *, property_name, engine, conditions)` | One named protein property with a declared measurement definition | Result, scale or unit, range, context, uncertainty and applicability. Separate a class, a model index and an absolute measurement. |
| `predict_residue_properties(subject, *, property_name, engine)` | One position-resolved task such as disorder or secondary structure | Ordered position table, local labels or distributions, coverage and per-position reasons. Preserve unscored termini. |
| `get_representation(subject, *, engine, layer, pooling)` | An independently requested representation | Token-to-position map, layer, mask, pooling, array reference and digest. Internal features stay private. |
| `predict_variant_effects(reference, variants, *, endpoint, engine, conditions)` | Explicit reference, edit sets, question and relevant conditions | One row per requested occurrence. Preserve invalid reference, unsupported combinations, unknown sign and insufficient context as distinct outcomes. |

The first live capability should be a narrow function or position task with
an independent reference set. Only expose a general property selector if
the available endpoints share enough behavior. Specialized physical results
may warrant their own functions. Sequence plausibility, cellular expression
and thermodynamic stability require different interpretation.

## Protein proposals and design

| Proposed operation | Required input | Expected result |
| --- | --- | --- |
| `propose_sequences(backbone, *, constraints, engine, budget)` | A mapped backbone and permission to propose protein identities | A bounded set of sequence proposals, each linked to the backbone and verified constraints. |
| `redesign_protein(parent, *, brief, engine, budget)` | An exact parent, permitted changes and desired properties | A parent control, independent candidates, ancestry, edits, failed attempts and unresolved constraints. |
| `design_protein(brief, *, engine, budget)` | An explicit general protein design question and resource bounds | New candidate identities, any associated structures and evidence for fulfilled, violated and unevaluated requirements. Permit a genuinely parentless proposal. |
| `assess_design(candidate, *, brief, evidence)` | An existing protein candidate and stated requirements | A per-requirement assessment with a witness, method reference and limitations. Preserve both generator and independent evaluations. |

A target, when relevant, has its own immutable identity, occurrence and
allowed use. A supplied complex with no new identity request routes to
BindingMT. Do not add a second public entry point for every provider or
an all-purpose function that silently changes the task.

## Three user journeys

The following sketches express scientific intent. They are **not runnable**.

```python
first = proteinmt.load_result("sequence-result/manifest.json")
second = proteinmt.load_result("structure-result/manifest.json")
comparison = proteinmt.compare_predictions(
    first, second, question="evidence_for_same_term"
)
```

Return both occurrences, show the common term and reference digest, name
the result that depends on the structural map and explain missing checkpoint
evidence. A changed structure affects the structural result independently.

```python
effects = proteinmt.predict_variant_effects(
    reference,
    supplied_variants,
    endpoint=defined_endpoint,
    engine=selected_provider,
    conditions=measurement_context,
)
```

Preserve the input order, including repeats. A reference mismatch must
identify the exact position and expected and observed symbols. A combined
variant is one occurrence. Additivity requires separate justification.

```python
review = proteinmt.assess_design(
    supplied_candidate, brief=original_brief, evidence=independent_results
)
```

A verified identity constraint may coexist with an unassessed functional
requirement. Return both findings and any unresolved checks. The study
owner chooses what to advance.

## Common behavior under review

- One scientific result is the primary return value. Use optional
  `return_report=True` for operational detail and `return_recorda=True`
  for the owning operation's journal reference, following the reviewed
  suite convention. Keep report fields and scientific payload distinct.
- Validate units, requested positions and required context before execution.
  Reject malformed requests with actionable argument errors. Preserve
  independent per-item failures within a valid batch.
- Declare deterministic ordering and explicit occurrence keys. A partial
  batch is useful even if every candidate is unevaluated. Preserve the reason
  for each outcome and any unused budget.
- Separate inspection, local execution and explicit remote access. No
  fallback may silently change evidence route, checkpoint, participant,
  input length, unit or score definition.

See [records](records.md) for the semantics and [roadmap](roadmap.md)
for which operations to prototype first.
