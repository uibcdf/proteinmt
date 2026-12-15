# Scientific scope

**Proposed remit.** A researcher brings a sequence, structure, family or
previous result. ProteinMT should help them describe the protein, examine
evidence for a claim, assess variation and review proposals for new identities.
All four activities deserve useful results when no neural model is available.
For example, a family profile derived from a supplied alignment is a scientific
result in its own right.

The [charter](charter.md) records why the project exists. The
[capability map](scientific_capabilities.md) specifies which questions are
worth solving. [Boundaries](boundaries.md) assigns the owners. These are
proposals for central review.

## What is the unit of analysis?

| Subject supplied by the user | First decision | Preserve throughout |
| --- | --- | --- |
| One sequence or a selected FASTA record | Which exact letters and construct are in scope? | Raw source, chosen record, original positions and any normalization |
| A structure or predicted monomer | Which chain occurrence and sequence does the evidence describe? | Maps, structure and state, observed versus reconstructed coverage, uncertainty |
| A family or aligned domain | Which membership, reference and alignment hypotheses are in use? | One row per occurrence, inclusions, gaps, column maps and weights |
| Variants or distinct molecular forms | Which biological and experimental reference makes a comparison meaningful? | Edits, processing, modification evidence, conditions and axis direction |
| A property claim or a candidate | What evidence would establish or challenge it? | Claim, applicable domain, source, independent checks and unresolved requirements |

None requires an accession. A source ID, an exact sequence, a physical
sample and a position in an array must remain separately addressable.
A prediction on an isolated domain must not silently become a statement
about every full-length protein containing that domain.

## Scientific commitments

- **Independent of method.** A source assertion, an empirical statistic,
  a conventional predictor, a learned estimate and an experiment can
  coexist. Label the basis and keep their evidence chains distinct.
- **Position aware.** A plotted value must point back to a specific
  occurrence, original position and mapped molecular context. If several
  maps remain plausible, expose the ambiguity.
- **Condition aware.** Measurements and estimates have scope. Retain
  sample state, conditions, tested population, scale and uncertainty.
- **Open to correction.** A corrected annotation or structure should
  identify affected conclusions without rewriting earlier observations.
- **Consumer independent.** Scientists can use the tool directly. A
  received result should remain readable without the originating predictor.
  Reference retrieval, study decisions and molecular editing keep their
  own owners.

## Inclusion test for a proposed feature

Write one user question and one failure that matters scientifically.
Check the [integration contracts](integration_with_molsyssuite.md) and
the provider's current public interface. If the remaining work concerns
protein evidence, name the output, interpretation and independent control.
If only a particular protocol needs the combination, leave the composition
in Praxis. If the unmet need is a generic molecular primitive, report it
to its owner. Admit an operation only when a second person can reproduce
its limits from the saved record.

**Revisit** general design infrastructure only after independent projects
demonstrate the same scientific operation across molecular classes. A
shared input format or compute requirement alone is insufficient. The
present decision is one proposed component, ProteinMT.
