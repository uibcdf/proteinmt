# Public interface design

**Proposed behavior.** [Operations](operations.md) owns the list of
candidate names and signatures. This document specifies how callers could
use them together. Confirm the shape with an independent consumer before
publishing names or a format. No Python package is available.

## First bounded delivery

| Operation | Success | Incomplete evidence | Refusal |
| --- | --- | --- | --- |
| `load_result` | Typed local result, original occurrence order, explicit evidence references | Inspection can expose declared unavailable optional data and its limitations | Unknown required schema, conflicting IDs, duplicate keys, malformed axes or a changed required artifact |
| `verify_result` | Per-reference observations and dependency impact, including what was checked | Missing original or untrusted identity remains explicit | Invalid arguments or inconsistent verification policy |
| `compare_predictions` | A question-specific decision with its witnesses, exclusions and applicable scope | Unknown calibration or coverage can leave a numeric question indeterminate | An unsupported question or ambiguous occurrence selection |

Reading an unverified record for diagnostics must retain its unverified
status. The reader always validates shape, identity and reference safety.
A future `verify=False` may skip expensive artifact reads only. A caller
must not bypass integrity requirements by requesting a comparison of an
unverified result. Separate a malformed request from a valid scientific
answer of *incompatible* or *indeterminate*.

**Persistence decision.** Begin with a versioned import from an agreed
local source and a documented, independently readable manifest. Define
the writer together with the reader. Prefer an explicit result export
operation if needed by a second workflow. Keep creation distinct from
inspection. Never make overwriting a previous result the default.

## Example response for discussion

A descriptive comparison between the two published examples might return
the following projection of the scientific result.

```json
{
  "question": "evidence_for_same_term",
  "occurrences": ["example-1", "example-2"],
  "common_printed_term": "GO:0005509",
  "structural_evidence": ["example-1"],
  "permitted": ["inspect_evidence_routes"],
  "numeric_order_as_accuracy": "indeterminate",
  "limitations": ["checkpoint_unknown", "calibration_unknown", "coverage_unknown"]
}
```

The reported scores remain attached to the original observations. The
projection cannot replace them. A changed map must produce a named
integrity finding before the reader reports a comparison.

## Public conventions

- Make the subject kind explicit for ambiguous strings. A bare sequence,
  FASTA entry, molecular object, archived prediction and database identifier
  are different inputs. A remote identifier is never an instruction to
  submit data to a service. Keep molecular selections and axes consistent
  with MolSysMT.
- Preserve requested order and return an occurrence ledger even when
  all items fail. Use nullable output indices for failures. For multiple
  outputs per request, explicitly define the child occurrences.
- Return a single typed scientific result. When requested, attach the
  operation report separately from the primary evidence. Follow the
  suite pattern of returning the scientific value and the Recorda reference
  when capture is requested. Review exact flag combinations against a
  consumer before freezing them.
- Use validated quantities in memory and explicit values and units in
  exports. Preserve native score definitions. A normalized model index
  has no physical unit. Store uncertainty type and basis explicitly.
- Reject invalid options early with an actionable field and reason.
  Distinguish unsupported method, missing dependency, missing local asset,
  denied remote access, deadline, incomplete input and provider failure.
  Keep scientific abstention distinct from runtime failure.

## New questions raised by the expanded scope

A family profile needs a supplied alignment, reference, membership and
weighting policy. A regional annotation needs a vocabulary and interval
convention. A proteoform comparison needs an explicit chemical context.
Keep these separate from the generic property operation until the
[reference cases](reference_use_cases.md) settle what should be public.

Propose a new operation only after checking the owning public tool, a
positive and negative example, the documented units and axes, a Recorda
boundary, applicable attribution and a reproducible consumer. Avoid
reserving empty modules for future providers.
