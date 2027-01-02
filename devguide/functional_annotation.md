# Functional annotation and local predictions

**Experimental operation · 28 December 2026.** A scientist with a
structure of a fragment can [review a supplied functional hypothesis](../docs/api.md#function)
and inspect the corresponding positions on each copy. Use
[Sabueso directly](boundaries.md#the-boundary-with-sabueso-and-molsysmt)
for existing annotations and published support. A missing source record
leaves the prediction question open. New predictions require separate
method qualification.

## Review a supplied claim

**Question for an independent reader.** A report describes a role for
positions 251–262 of the full sequence, counted from one. A structure
contains a shorter construct. Which evidence can a colleague cite for
the original claim, which facts concern its coverage and what would
justify a statement about the construct?

Use the [5IP4 sources](evidence/dcx_domains.md#inputs-and-reuse) and
the [lesson](../docs/cookbook/10_function.md). The interval, label,
contexts and reported outcomes are illustrative. No annotation in the
source excerpts assigns this role. Before viewing the answers, record
the expected position counts from the sequences and deposited missing
residue information. Keep the two chain maps separate.

| Change one input | Expected interpretation |
| --- | --- |
| Add an explicit negative in the same context | Both directions survive. Reordering the records leaves the conflict intact. |
| Move the negative to another context | The record remains visible with `different_context`. It cannot contradict the positive about the original context. |
| Supply only a score below a reporting cutoff | Direction is unresolved. A label outside the vocabulary instead leaves the question untested by that route. |
| Change the subject to a different named form with identical letters | The review can recover full sequence coverage. Direct reuse of the original evidence balance remains blocked. |
| Compare the original claim with 5IP4 | Ten of twelve positions belong to the deposited construct. Three are represented in D and seven in E. The chain views share the same original records. |
| Shorten the question to 251–257 and retain the original record | E represents every position. The old record describes a different interval. |
| Exhaust the regional search budget or obtain competing placements | Coverage remains unknown. The original evidence balance survives. |

**Reproduction.** Use the [review environment](optional_engine_review.md)
from the repository root. The [installed tests](../tests/test_function.py)
exercise the source form without MolSysMT. The [molecular tests](evidence/test_functional_annotation.py)
also check a whole-form question, an omitted interval, an ambiguous
repeat and an unavailable chain map.

```bash
python -m pytest --receptor=llm tests/test_function.py devguide/evidence/test_functional_annotation.py devguide/evidence/test_checkout_lessons.py
```

**Limit.** These checks test the interpretation of caller-supplied
directions and identities. An input ID points to the effective input
declared by the caller. ProteinMT cannot verify its origin from the ID.
Two records can share evidence. The operation assigns no votes, weights
or probabilities. An independent reader and an independently annotated
reference remain necessary to evaluate utility and prediction accuracy,
respectively.

## Inspect overlapping claims on a characterized protein

Use the complete hypothesis as the lookup key. Two questions can
share a term and interval while differing in context. Check the
original evidence ID, the reason for each exclusion and the positions
supported on each molecular copy. For a saved profile, compare the
full mapped interval with the represented chain, the selection and
the surrounding structural run. Keep the score endpoint and the
functional claim explicit. [API](../docs/api.md#inspect-multiple-functional-claims) · [Study](evidence/functional_context.md)

## Types of assertions

| Claim | Required context | Important distinction |
| --- | --- | --- |
| Molecular function, biological process or cellular component | Vocabulary, release, term, taxon when applicable, evidence basis | Keep the three questions distinct even if one model reports all three |
| Enzyme or family classification | Classification revision, level, exact sequence or domain scope | A family assignment can coexist with unresolved specificity |
| Domain, motif or local role | Interval or set of positions, source axis, score, overlap and alternatives | A pattern match alone cannot prove a functional role |
| Localization or signal region | Organism scope, precursor or mature form, label space and multiple assignments | A predicted region does not establish observed localization |
| Disorder and secondary structure | Effective input, label scheme, position probabilities or labels, coverage | Predicted secondary structure differs from coordinate-based DSSP assignment |
| Transmembrane region or topology | Reference orientation, span, alternatives and uncertainty | Physical membrane context belongs to the relevant specialist |

Sabueso retains source annotations. ProteinMT may infer a claim from
supplied inputs or interpret a saved prediction. A source reporting
another system's prediction retains that origin. An externally retrieved
result and a local copy of the same result count as one line of evidence.

The [biophysics operations](operations.md#biophysical-properties) own
sequence predictions of disorder and secondary structure. A functional
interpretation can cite their outputs. Keep a coordinate assignment in
MolSysMT and membrane-specific interpretation with MembraneMT.

## Evidence policy

- Preserve the asserted term, model output, source method, sign or explicit
  negation, vocabulary release, supported label universe, threshold and
  reporting policy. Record whether a score was emitted, hidden by a cutoff,
  outside the supported vocabulary or simply unavailable.
- When deriving a parent term, retain the relation types, graph release,
  rule and path back to direct evidence. Avoid counting parents as
  independent predictions. A renamed or split term requires an explicit
  crosswalk. An unresolved split blocks an exact term comparison.
- Keep source contradictions visible. Different species, constructs,
  cellular contexts or methods may explain disagreement. Missing annotation
  and explicit negative evidence have distinct meanings.
- If a contributor proposes a consensus method, require its own validation,
  treatment of shared training data and justification of score compatibility.
  Without this, show aligned evidence side by side.

## Minimal output to review

For each occurrence and claim, display the original identifier, evidence
route, source position or span, native value and definition, coverage and
limitations. Retain stable links to the model input and map. Mark explanations
such as residue attributions separately from experimentally localized sites.
A structural correction invalidates the affected route only after its
dependencies have been checked.

The [1S3P example](evidence/README.md) has two printed scores for a common
term. It permits a comparison of routes. Unknown calibration and checkpoint
identity block a claim of improved accuracy. Extend that test with a term
absent from one release, a truncated top list, a conflicting assertion
and a prediction outside the assessed domain. Use a time-separated,
independently annotated reference before interpreting performance.
