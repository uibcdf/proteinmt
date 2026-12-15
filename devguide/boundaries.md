# Responsibilities and handoffs

**Proposed division of work.** Assign the scientific question before
choosing an engine. A single engine may support several tasks. A single
study may call several components without transferring ownership.

| Question | Owner | What ProteinMT exchanges |
| --- | --- | --- |
| Which assertions or externally computed predictions exist for a protein? | Sabueso | A source reference, accession version, sequence, assertion and retrieval evidence. Preserve the distinction between retrieved and newly inferred. |
| Which sequence, coordinates, chemical state and positions are involved? | MolSysMT | The exact molecular input and ordered maps through public forms and operations. Keep the original axes. |
| Predict a structure for a supplied monomer, reconstruct a loop or apply specified mutations | MolSysMT | A checked request and returned structure, mapping and confidence. [Full-chain prediction #755](https://git.uibcdf.org/MolI/molsysmt/issues/755) remains a proposal. |
| Interpret a supplied family alignment, profile or evolutionary assertion | ProteinMT | Member scope, original rows, positional coverage and limits. Keep the underlying correspondence and source evidence. |
| Calculate a structural assignment or a stored physicochemical descriptor | MolSysMT | Reference the original molecular measurement separately from predictions inferred from sequence. |
| Infer a protein function, property, local label or change relative to a reference | ProteinMT | A typed prediction with evidence, task, scope and uncertainty. |
| Propose a new protein identity, possibly conditioned on a target | ProteinMT | Parent, design brief, proposed identities and constraint reports. Delegate independent structural and association checks. |
| Predict a peptide function or propose a target-directed peptide | PeptideMT | Retain its peptide-specific models and criteria. A peptide binder may have no further functional requirement. A later functional filter is a separate result. |
| Model a complex of specified partners, compare poses or estimate partner-specific affinity | BindingMT | Exact identities, participant occurrences, partner roles and geometry. Return references to association results without reinterpreting them as folding stability. |
| Study ensembles and population changes | LandscapeMT | References to the selected structures and their conditioning. A static prediction alone conveys no equilibrium weights. |
| Interpret allosteric modulation | AlloMT | Aligned context and the delegated response result. |
| Evaluate membrane context, cavities or other geometric features | MembraneMT, TopoMT or the relevant specialist | Store the context and specialist reference. Route general measurements through MolSysMT. |
| Evaluate developability | ViableMT within its verified domain | Request an assessment only if its scope includes the molecule and endpoint. Current small-molecule evidence cannot qualify a protein. |
| Implement a project protocol or compare methods | Praxis | A readable result, limitations and reasons to abstain. The methodology owner defines cutoffs, sampling and admission. |
| Maintain a project and its decisions | Nextia or the project owner | Evidence references and revision links. Consumers may retain their own records while a service is unavailable. |
| Record execution, attribute tools or display a structure | Recorda, Ackredit, MolSysViewer | Journal facts, attribution and mapped values respectively. Each result remains intelligible without the interface. |

See [integration with MolSysSuite](integration_with_molsyssuite.md)
for concrete receiving checks and public operations to reuse.

## Edge cases worth settling early

**A calcium-binding annotation.** A predicted ontology term describes a
possible function. A request for the association of a particular ion with
a particular structure is an interaction question. Neither task determines
the answer to the other.

**A small protein that could be described as a peptide.** Ask which product
and evidence the caller requests. A length cutoff cannot identify the
scientific task. Delegate a peptide campaign to PeptideMT. For an ambiguous
request return the alternatives before selecting a provider. If both are
explicitly requested, preserve two assessments with separate scopes.

**A protein binder.** ProteinMT can propose a new protein identity under
a stated brief. BindingMT assesses specified participants including any
partner pose emitted by a joint model. Retain the common generation event
so a joint model's confidence cannot be counted as independent confirmation.
A peptide binder stays with PeptideMT even when its only objective is binding.

**A specified substitution.** Interpreting its possible effect belongs here.
Applying it to coordinates belongs to MolSysMT. Effects on binding or
allostery follow those specific questions. A single observation might require
several linked results with different evidence.

**A fixed-sequence structure.** A FASTA record identifies an input. A
prediction archive names a previous execution. A database identifier can
select a deposited model. Routing these three forms to their owners avoids
regeneration on read and avoids converting retrieval into a prediction claim.

## Minimal integration agreements

- Consumers supply explicit evidence or references they are authorized to
  read. Preserve distinct copies and original indices through every handoff.
- Each result identifies the provider, operation, schema revision, effective
  inputs, status and independently inspectable artifact references.
- Call the owning component's supported API. Record absent capabilities
  with the provider and preserve a blocked or unevaluated result.
- A consumer may disagree with a prediction or decline a candidate. Keep
  its decision, rationale and revision separate from the producer record.
- No existing owner needs to import ProteinMT to preserve current behavior.
  The dependency direction and proposed checks are described in
  [architecture](architecture.md) and [validation](validation.md).
