# Responsibilities and handoffs

**Proposed division of work.** Assign the scientific question before
choosing an engine. A single engine may support several tasks. A single
study may call several components without transferring ownership.

## The boundary with Sabueso and MolSysMT

The deciding factor is **what the scientist needs computed**. Sabueso can
answer a question about published knowledge entirely offline and can
place source observations on a loaded molecular system. MolSysMT can
analyze that system without a database. ProteinMT earns a function when
there is a further protein-specific question.

| Starting question | Use the existing result directly | Additional question for ProteinMT |
| --- | --- | --- |
| Which protein is this copy and how does it differ from the deposited construct? | Sabueso for reference and construct reports, MolSysMT for sequence correspondence | Which columns of this supplied family support a conclusion about this copy? |
| What is known about this position? | Sabueso for stored annotations, reported mutations, published comparisons and precomputed scores | Does a new region prediction cover the position on this form? How does family sampling affect its interpretation? |
| Did a supplied change affect a property? | Sabueso for the original statements and curated comparisons | What contrast do these independently supplied measurements support under the specified conditions? Can a method estimate the same endpoint for another form? |
| Which structural elements intersect my selection? | MolSysMT for assignments and correspondence, Sabueso for previously reported segments | What extent and boundaries does the molecular context support on each copy, including incomplete coverage? |
| Which residues have a given structural assignment or surface exposure? | MolSysMT for coordinate measurements and existing descriptors | What does a sequence method predict for a position with no coordinates, and where can the answers be compared? |

If the middle column answers the whole question, use that operation
directly. Do not add a ProteinMT synonym. A user can supply the inputs
to the last column without first creating a Sabueso Card.

## Responsibility map

| Question | Owner | What ProteinMT exchanges |
| --- | --- | --- |
| Which assertions or externally computed predictions exist for a protein? | Sabueso | A source reference, accession version, sequence, assertion and retrieval evidence. Preserve the distinction between retrieved and newly inferred. |
| Which sequence, coordinates, chemical state and positions are involved? | MolSysMT | The exact molecular input and ordered maps through public forms and operations. Keep the original axes. |
| Apply specified edits, reconstruct a local region or read a supported structural archive | MolSysMT | Original and resulting molecular axes, chemical state, covered positions and operations performed. |
| Propose a structure for a supplied identity or assess a structural model | ModelMT under [scope review #146](https://git.uibcdf.org/MolI/MolSysSuite/issues/146) | Candidate references, maps, region coverage, confidence and assessment limits. Preserve the existing MolSysMT archive reader. |
| Group structural assignments on a molecular path | MolSysMT, [segment operation](https://git.uibcdf.org/MolI/molsysmt/issues/786) | [Consume supported segments](protein_characterization.md#receiving-molsysmt-segments) and preserve the source of each extent. |
| Which groups are within a specified distance? | MolSysMT | Use its group pairs to [locate neighbors](protein_characterization.md#inspect-spatial-neighbors) relative to each supported protein region and copy. |
| Compare a protein region across copies, structures or forms | ProteinMT, proposed [C1 review](protein_characterization.md) | Distinguish a change of class, a change of extent and missing support. An assignment alone establishes no domain or functional role. |
| Interpret a supplied family alignment, profile or evolutionary assertion | ProteinMT | Member scope, original rows, positional coverage and limits. Keep the underlying correspondence and source evidence. |
| Calculate a structural assignment or a stored physicochemical descriptor | MolSysMT | Reference the original molecular measurement separately from predictions inferred from sequence. |
| Infer a protein function, property, local label or change relative to a reference | ProteinMT | A typed prediction with evidence, task, scope and uncertainty. |
| Interpret supplied observations for a defined variant contrast | ProteinMT | The original readings, matched context, uncertainty and limits on attribution. Reuse any existing curated comparison from Sabueso. |
| Propose a new protein identity, possibly conditioned on a target | ProteinMT | Parent, design brief, proposed identities and constraint reports. Delegate independent structural and association checks. |
| Predict a peptide function or propose a target-directed peptide | PeptideMT | Retain its peptide-specific models and criteria. A peptide binder may have no further functional requirement. A later functional filter is a separate result. |
| Model a complex of specified partners, compare poses or estimate partner-specific affinity | BindingMT | Exact identities, participant occurrences, partner roles and geometry. Return references to association results without reinterpreting them as folding stability. |
| Study ensembles and population changes | LandscapeMT | References to the selected structures and their conditioning. A static prediction alone conveys no equilibrium weights. |
| Interpret allosteric modulation, including its change under mutation | AlloMT | Aligned context and the delegated response result. |
| Assess elastic network responses or pharmacophore features | ElastNetMT or PharmacophoreMT | Shared occurrence and position maps, with method-specific results retained by their owner. |
| Evaluate membrane context, cavities or other geometric features | MembraneMT, TopoMT or the relevant specialist | Store the context and specialist reference. Route general measurements through MolSysMT. |
| Evaluate developability | ViableMT within its verified domain | Request an assessment only if its scope includes the molecule and endpoint. Current small-molecule evidence cannot qualify a protein. |
| Implement a project protocol or compare methods | Praxis | A readable result, limitations and reasons to abstain. The methodology owner defines cutoffs, sampling and admission. |
| Maintain a project and its decisions | Nextia or the project owner | Evidence references and revision links. Consumers may retain their own records while a service is unavailable. |
| Record execution, attribute tools or display a structure | Recorda, Ackredit, MolSysViewer or MolSysSketcher | Journal facts, attribution and mapped values for 3D or 2D presentation. Each result remains intelligible without the interface. |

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

**A region selected in a viewer.** A selection can intersect a longer
element. Preserve the element's extent on the original protein. A request
to analyze an isolated fragment describes a different subject and requires
an explicit input. MolSysMT owns extraction. MolSysViewer owns the display.

**A specified substitution.** The requested endpoint determines the owner.
Applying it to coordinates belongs to MolSysMT. Protein-specific property
estimates belong here. Effects on binding or
allostery follow those specific questions. A single observation might require
several linked results with different evidence.

**A fixed-sequence structure.** A FASTA record identifies an input. A
prediction archive names a previous execution. A database identifier can
select a deposited model. Routing these three forms to their owners avoids
regeneration on read and avoids converting retrieval into a prediction claim.

**A product assembled from parts.** A free peptide and the same segment
in a fusion have distinct subjects. Follow the [PeptideMT collaboration
cases](protein_design.md#collaboration-with-peptidemt) for processing,
multiple copies and specified partners. Retain each component's result
when a complete product lacks an assessment.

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
