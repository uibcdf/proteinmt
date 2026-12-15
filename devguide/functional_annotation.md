# Functional annotation and local predictions

**Proposed product.** A scientist asks which statements about one protein
or region are supported, what supplied the support and what remains unknown.
Answer with individual assertions before any consensus.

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
