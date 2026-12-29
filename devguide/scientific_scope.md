# Scientific scope

The [proposed definition](charter.md#proposed-definition) connects protein
characterization, variation and design. A scientist with
a molecular system in a notebook should be able to select a protein,
ask a scientific question and follow the answer back to particular copies
and positions. A scientist with only a sequence or a parentless brief
should be able to ask the questions that input supports.

The [scientific vision](scientific_vision.md) describes applications. The
[capability map](scientific_capabilities.md) specifies which questions are
worth solving. [Boundaries](boundaries.md) assigns the owners. These are
proposals for central review.

## What is the unit of analysis?

| Subject supplied by the user | First decision | Preserve throughout |
| --- | --- | --- |
| A MolSysMT molecular system and selection | Which protein occurrences, molecular forms and positions does the question cover? | Native group indices, copy identity, selection, state and origin of coordinates when relevant |
| One sequence or a selected FASTA record | Which exact letters and construct are in scope? | Raw source, chosen record, original positions and any normalization |
| A structure or predicted monomer | Which chain occurrence and sequence does the evidence describe? | Maps, structure and state, observed versus reconstructed coverage, uncertainty |
| A family or aligned domain | Which membership, reference and alignment hypotheses are in use? | One row per occurrence, inclusions, gaps, column maps and weights |
| Variants or distinct molecular forms | Which biological and experimental reference makes a comparison meaningful? | Edits, processing, modification evidence, conditions and axis direction |
| A property claim or a candidate | What evidence would establish or challenge it? | Claim, applicable domain, source, independent checks and unresolved requirements |
| A protein design brief | Is the requested product a new protein, a redesign or a defined form of a larger product? | Intended purpose, allowed changes, retained properties and evidence for each subject, including any [peptide components](protein_design.md#collaboration-with-peptidemt) |

None requires an accession. A source ID, an exact sequence, a physical
sample and a position in an array must remain separately addressable.
A prediction on an isolated domain must not silently become a statement
about every full-length protein containing that domain.

## What is the scientific contribution?

The [seven proposed areas](operations.md) share the same subjects.
[Characterization](protein_characterization.md) describes the organization
of regions in a particular protein and the evidence for their boundaries.
The family area evaluates membership, homology and domain support.
A functional assignment, a secondary structure element and a domain
are distinct claims, even when their intervals overlap.

A family profile
can describe a region on a protein. A functional or biophysical assessment
can concern that region or the whole form. A variant comparison can explain
a difference between forms. A design review can ask whether those results
address a requirement. A representation is useful independently when its
values, position coverage and intended comparison have a consumer.

Test each area without a knowledge base, a project and a running agent.
A method may need specific data or a model. Name those requirements locally
and preserve the other analyses when they are absent. A source lookup,
a molecular edit and a project-wide revision report go to their owners
even if every record in the request describes a protein.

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
protein analysis or design, name the output, interpretation and independent control.
If only a particular protocol needs the combination, leave the composition
in Praxis. If the unmet need is a generic molecular primitive, report it
to its owner. Admit an operation only when a second person can reproduce
its limits from the saved record.

**Revisit** general design infrastructure only after independent projects
demonstrate the same scientific operation across molecular classes. A
shared input format or compute requirement alone is insufficient. The
present scope belongs to one [registered component](reporting_protocol.md#local-reports), ProteinMT.
