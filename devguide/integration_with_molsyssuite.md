# Integration with MolSysSuite and MolI

[Boundaries](boundaries.md) assigns scientific questions. This document
proposes concrete exchanges and failure behavior. A named integration
remains provisional unless linked to executed evidence.

## First exchange with a molecular system

**Direct characterization.** Begin with a local MolSysMT system.
The [1TCD control](protein_characterization.md#run-the-molecular-control)
uses the public `select`, `get`, `structure.get_secondary_structure` and
`topology.get_invariant_sequence_pairs` operations. The first review asks
which regions intersect an output selection on one copy. Compare a second
copy only when the added context is available. Check full assignments
before presenting the requested subset. Preserve unavailable assignments,
per-copy axes and evidence for continuity. Fetching reported regions from
Sabueso remains a separate question.

The [region study](protein_characterization.md#start-from-a-loaded-protein)
uses [`chemical_states.get_peptide_termini`](https://git.uibcdf.org/MolI/molsysmt/src/commit/145e7d3e897d9f5e010e5c10b468cbcda6c8a39a/molsysmt/chemical_states/get_peptide_termini.py#L10)
with `chemical_state="structure"` and `on_ambiguous="report"`. Request
complete protein chains independently of the output selection. That
operation accepts atom selections, while the region view takes group
indices. Only assessed chain rows supply order. An unassessed row
supplies membership and a reason. Never turn it into a path by sorting.
The [position record](../proteinmt/characterization/_position_evidence.py)
retains the same MolSysMT axes and outcomes for copy comparisons, supplied
forms and peptide placements.

For [a series on one loaded system](protein_characterization.md#compare-regions-across-structures),
request `structure_index`, `structure_id` and `structure_chemical_state_index`
together through `msm.get`. The [receiving check](protein_characterization.md#trace-the-contributing-structures)
preserves repeated and missing labels. Count by loaded position within
one state. Group frames by state for chain assessment and
secondary structure assignment. Resolve the selection on each frame
through `msm.select` and restore requested order. Report the loaded
indices contributing to each extent. A loaded index alone carries
no source time, statistical weight or conformational state assignment.

For [linear paths](protein_characterization.md#receiving-molsysmt-segments)
use MolSysMT's `structure.get_secondary_structure_segments` when
available. Request the complete group axis for each distinct structure
so other positions remain available for correspondence. Use the same
result for individual labels and segment boundaries. Preserve the
protein copy, requested overlap and repeat counts in ProteinMT.

The [residue view](protein_characterization.md#inspect-residue-accessibility)
joins that result to `build.get_residue_chemical_coverage` and
`physchem.get_sasa` on the same system. MolSysMT supplies the entire
occluding context, group areas and chemical checks. Keep the units
returned by MolSysMT and use PyUnitWizard with an explicit target for
numerical comparisons. The study has no persisted area format, engine
registry or new public argument and diagnostic layer.

For [spatial neighbors](protein_characterization.md#inspect-spatial-neighbors)
use `structure.get_contacts` with explicit atom selections on both
sides and `output_indices="group"`. MolSysMT applies the distance
threshold and projects atom contacts onto distinct group pairs. ProteinMT
relates each neighbor to the observed region and copy. Leave interaction
and affinity assessment to BindingMT.

For [two structural occurrences](protein_characterization.md#compare-two-loaded-forms),
obtain one assessed linear chain per side. Pass their ordered group
indices to `topology.get_invariant_sequence_pairs`. Verify both returned
axes against the selected paths. Compare a complete run only when
identical pairs and assignments cover its groups and the full reference
runs reached by those pairs. Keep both terminal assessments available.

When [comparing environments](protein_characterization.md#compare-residue-environments)
reuse that correspondence. Check heavy atoms and ask MolSysMT's
`topology.get_atom_name_correspondence` about equal-sized residue atom
sets. For distances use
[`structure.get_group_contacts`](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/structure/get_group_contacts.py#L107)
to obtain the minima, source atom pairs and counts for all contacting
group pairs in a structure. A contact lost or gained requires one more
`structure.get_minimum_distances` call for the side outside the cutoff.
The [receiving control](protein_characterization.md#grouped-distance-controls)
also covers earlier MolSysMT revisions with individual pair queries.

For [residue profiles over a series](protein_characterization.md#follow-a-residue-environment-across-structures),
use the same loaded group axis within each chemical state. Retain the
indices for every area and intrachain contact count. Use PyUnitWizard
for unit-bearing means and standard deviations. Report recurrence
in the measured structures, leaving time weighting and interpretation
of conformational populations to LandscapeMT.

**Optional family projection.** The [checkout study](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein)
joins a precomputed table to the residue profiles. The [proposed interface](public_api_design.md#one-calculation-two-views)
also accepts the system when computing the profile.

1. Use MolSysMT's public `select` and `get` operations to identify the
   selected protein groups and their original indices. Use `convert` or
   `extract` only where necessary, retaining correspondence to the original
   system. Respect molecule and chain boundaries. Never concatenate copies.
2. Use the ungapped family reference as the query and a single selected
   molecular copy as the reference system for
   [`topology.get_invariant_sequence_pairs`](https://git.uibcdf.org/MolI/molsysmt/src/commit/fb169fc9a8f5e3cc2cbb0e3827755c1f1c74d772/molsysmt/topology/get_invariant_sequence_pairs.py#L92).
   Its `reference_selection` covers the full relevant sequence of that
   copy, independently of the requested [output selection](public_api_design.md#context-and-selection).
   An evaluated result distinguishes identical pairs, substitutions,
   gaps and ambiguities.
   Keep an unevaluated or unsupported map explicit. For the initial
   display, use only certified identical pairs.
3. ProteinMT associates each query position with its original column,
   counts and [named quantity](protein_families_and_evolution.md#what-does-a-color-mean).
   Keep the molecular group index, copy and system
   revision together. A sequence pair establishes no coordinate provenance.
   Use the supplied deposition or preparation history for that distinction.
4. Inspect the table alone. Optionally use a MolSysViewer region for
   supported groups as in the [small working control](evidence/family_profile.md#inspect-coverage-on-a-structure).
   Verify the displayed value against the group and original column.
   Preserve a real zero. Omit a group with no value from that layer.

**Why two copies?** The [Sabueso example](https://git.uibcdf.org/MolI/sabueso/src/commit/c17c91ca8f6e7f08681ed6e0981226236c361b29/docs/content/user/quickstart.md#L7)
links two 1TCD copies to P52270. The [Praxis example](https://git.uibcdf.org/MolI/praxis/src/commit/34f6c23ef485d294a06fc2aaba0aa5e8609cad85/README.md#L104)
distinguishes observed coordinates, modeled positions and a transfer
from the other copy of 1TCD.
Sabueso owns identification and Praxis owns any preparation protocol.
The [1TCD lesson](../docs/cookbook/07_tim_family.md) starts with a local
system and a separate [Pfam excerpt](evidence/tim_family.md#source-and-scope).
Biopython reads the Stockholm fixture. MolSysMT supplies correspondence
and molecular measurements. ProteinMT relates the family counts to the
selected residues. MolSysViewer optionally displays the gap fraction.
The calculation runs offline with no lookup or preparation protocol.

**Domain evidence.** For a supplied source interval, the
[domain review](evidence/tim_alignments.md#one-reported-interval)
uses MolSysMT's `assess_sequence_alignment_region` on both complete
sequences. The regional agreement applies to the requested source span.
Only a resolved identity on an agreed map contributes to subject
coverage. A loaded copy can reuse its existing projection onto that
subject. The separate [pairwise controls](evidence/tim_alignments.md#equal-counts-with-a-different-source-position)
use `get_sequence_alignment` for each optimal alignment in the bounded
study. A pair of disagreement witnesses need not list all alternatives.

**Reading coverage in a construct.** The [5IP4 study](evidence/dcx_domains.md)
uses a Sabueso Card for the UniProt sequence and domain features and
an excerpt of the published Pfam intervals for a separate comparison.
Both records are study inputs. MolSysMT reads the deposited sequence,
selects the represented protein groups and supplies both chain maps.
ProteinMT relates each interval to those maps through
[`DomainArchitecture.for_chain`](../docs/api.md#domain-coverage-on-a-chain).
The lookup operates on existing results. Changing the annotation
requires a new interval review and leaves the molecular map reusable.

## Dependency direction

Prefer an ordinary local result with references and explicit context.
A protocol may call ProteinMT and several specialists without making
those components depend on each other. Never import a sibling's private
implementation or register a reverse dependency simply to read a saved
result. Runtime dependencies must be justified independently of test
and documentation dependencies.

| Exchange | Data crossing the boundary | Receiving control |
| --- | --- | --- |
| Sabueso to ProteinMT | Source assertions, exact accession versions, reference sequence, evidence basis and retrieval history | Preserve retrieved versus new claims and recognize duplicate sources |
| MolSysMT to ProteinMT | Selected native objects, original axes, state, sequence, covered intervals and explicit maps | Reorder indices, repeat chain labels, swap two equal residues and check which result changes |
| ProteinMT to MolSysMT | Proposal identity and supplied sequence or a requested edit with a reference | Verify returned positions and distinguish deposited, reconstructed and predicted data |
| ProteinMT and ModelMT (proposed) | A specified identity in one direction, structural candidates and assessments in the other | Keep one identity linked to multiple models and distinguish shared generation from independent evidence |
| ProteinMT to BindingMT | Exact partners, roles, occurrences and optional joint model reference | Retain both identities through a permutation, keep association evidence independently identifiable |
| PeptideMT and ProteinMT | Explicit question, product class and an opaque cross-reference when both assessments are requested | A peptide binder stays with PeptideMT even without a further function |
| LandscapeMT, MembraneMT, AlloMT, TopoMT and ViableMT | Scoped evidence with context, units, method and validity limits | A missing or unsupported specialist leaves an unresolved requirement |
| ProteinMT to MolSysViewer | Values plus position-to-group or atom mapping, legend and missingness | An unmapped site receives no synthetic zero. Reordering must preserve labels. |
| ProteinMT to Praxis | Scoped results, limitations and relevant attempt records | Reopen without predictor, compare eligible evidence and refuse incompatible endpoints |
| ProteinMT to Nextia or project owner | Result reference, input revisions and limits on reuse within the supplied question | An older project decision remains readable after correction |
| ProteinMT to Recorda and Ackredit | Bounded execution facts and actual method or data attribution | No raw sequences or matrices in default summaries. Attribution reflects what actually ran. |

## Existing routes to check before implementing

The [MolI responsibility map](https://git.uibcdf.org/MolI/MolI/src/commit/1d3ec1a73bf51049647c4ce92e60e5219e0cb40d/devguide/governance/component_responsibilities.md)
separates knowledge, methodology and project decisions. Apply the
[MolSysSuite reuse policy](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/c4ce9c80bb595d95607e7716bab35c0b53cdfd41/devguide/modular_reusable_tools.md)
before adding a public entry point. In particular, check these potential
overlaps against the development revisions below.

| Question | Existing public operation | Remaining ProteinMT question |
| --- | --- | --- |
| What supports a stored declaration? | [Sabueso `Card.annotation_support`](https://git.uibcdf.org/MolI/sabueso/src/commit/cfcbbd42feae2902e5b3861351acaa0f7953d77e/sabueso/core/card.py#L795) | Does a supplied prediction cover the same protein form, region and term as that assertion? |
| Which observations and symbols are present on one sequence? | [Sabueso `Card.residue_knowledge` and `Card.residue_composition`](https://git.uibcdf.org/MolI/sabueso/src/commit/cfcbbd42feae2902e5b3861351acaa0f7953d77e/sabueso/core/card.py#L196) | What is observed across family members at one aligned position and how does the sample affect the answer? |
| How does a deposited construct correspond to the reference? | [Sabueso `Card.compare_constructs`](https://git.uibcdf.org/MolI/sabueso/src/commit/cfcbbd42feae2902e5b3861351acaa0f7953d77e/sabueso/core/card.py#L1220) and MolSysMT molecular maps | Which conclusions depend on the differing or unobserved region? |
| What evidence links related samples? | Sabueso [UniRef cluster identifiers](https://git.uibcdf.org/MolI/sabueso/src/commit/6cd87dfc0d550e6f51f0a7170d6cc3d263b4f63e/sabueso/mappings/uniref.py#L8) and MolSysMT [pairwise identity](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/topology/get_sequence_identity.py#L54) | How do declared [sampling strata](protein_families_and_evolution.md#check-sensitivity-to-sampling) affect the frequencies? Cluster membership alone cannot identify repeated samples. Query-normalized identity can depend on direction. |
| Can a protocol be applied? | [Praxis `assess_applicability`](https://git.uibcdf.org/MolI/praxis/src/commit/34f6c23ef485d294a06fc2aaba0aa5e8609cad85/src/praxis/applicability.py#L169) | Which parts of the supplied input can the named predictor assess, and why are others excluded? |

The [Sabueso molecular search](https://git.uibcdf.org/MolI/sabueso/src/commit/c17c91ca8f6e7f08681ed6e0981226236c361b29/sabueso/core/card.py#L295)
and [functional effects](https://git.uibcdf.org/MolI/sabueso/src/commit/c17c91ca8f6e7f08681ed6e0981226236c361b29/sabueso/core/card.py#L1348)
also operate on local knowledge. Reuse its [reported changes and site overlaps](https://git.uibcdf.org/MolI/sabueso/src/commit/c17c91ca8f6e7f08681ed6e0981226236c361b29/docs/content/user/bioactivities.md#L372)
and [curated catalytic comparisons](https://git.uibcdf.org/MolI/sabueso/src/commit/c17c91ca8f6e7f08681ed6e0981226236c361b29/docs/content/user/bioactivities.md#L1146).
A ProteinMT variant review needs a specified contrast beyond that report.
For an allosteric endpoint, first inspect [AlloMT's modulation comparison](https://git.uibcdf.org/MolI/allomt/src/commit/b6039b89dcfa38846233c579bd9a4508dc9aaeae/src/allomt/functional_mutation.py#L271).
These references establish ownership and possible reuse. They confer no
scientific qualification on a method.

Keep the original position conventions on receipt. For example, Sabueso's
construct report uses one-based inclusive ranges. The ProteinMT proposal
uses zero-based positions. Check both ends and an unobserved position
against the original reference before interpreting coverage.

At [MolSysMT 24c21895b](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/molsysmt),
inspect the public conversion, extraction and selection interfaces,
`topology.get_deposited_sequence`, `topology.get_sequence_alignment`,
`topology.assess_sequence_alignment_region` and
`topology.get_invariant_sequence_pairs`. These serve different questions.
A pairwise mapping does not construct or qualify a family alignment.
Use `structure.get_secondary_structure` for coordinate-based assignments.
The `physchem` propensity and surface operations remain separate from
a learned prediction on a sequence.

For the [first reviews](implementation_plan.md#first-reviews), check
two further public interfaces in the MolSysMT development source at
`a30c5c907`. These are candidates for reuse. The original study retains
its pinned revision.

- [`form.file_fasta.parse_records` and `read_records`](https://git.uibcdf.org/MolI/molsysmt/src/commit/a30c5c907a887de4ebbe59fee50792884c4af07a/molsysmt/form/file_fasta/__init__.py)
  preserve source text and repeated records. Keep the selected occurrence
  explicit. Family membership and the alignment still come from the caller.
- [`build.load_structure_prediction`](https://git.uibcdf.org/MolI/molsysmt/src/commit/a30c5c907a887de4ebbe59fee50792884c4af07a/molsysmt/build/load_structure_prediction.py)
  is an experimental reader for archived single-chain Boltz-2 predictions.
  If a functional claim depends on such a structure, retain the verified
  structural reference. The function prediction needs its own export.

## Working with ModelMT

The [ModelMT proposal](https://git.uibcdf.org/MolI/modelmt/src/commit/015ea4a9242e400b73d633b535f29cb1e19b6dde/devguide/boundaries.md)
would give ModelMT responsibility for generating structures of supplied
identities and assessing models from any source. [MolSysSuite #146](https://git.uibcdf.org/MolI/MolSysSuite/issues/146)
is reviewing this boundary with [MolSysMT #755](https://git.uibcdf.org/MolI/molsysmt/issues/755).
Keep the existing MolSysMT archive reader and molecular editing routes.
The proposed ModelMT exchange has no installed API requirement.

**Receiving exercise.** ProteinMT supplies one proposed protein identity
and references to the exact form and occurrences. Ask for a saved assessment
with two structural candidates and one failed attempt. Keep the candidate
IDs, copy maps, units, coverage, model confidence axes and missing observations.
One candidate may have a global score and lack evidence for the region in
question. Changing its local map should flag just the interpretations
that consumed that map. The protein proposal remains the same.

If a joint provider emitted identity and coordinates together, preserve
one generating event. A second reader of the same score adds no independent
confirmation. BindingMT interprets the association of specified partners.
Reopen saved evidence without the model runtime. An inaccessible required
artifact limits verification. An unavailable engine limits new execution.

**31 December 2026.** [Lesson 35](../docs/cookbook/35_component_reviews.md)
uses an actual ModelMT report reader on a teaching copy. The two
local map links are illustrative. It also reopens PeptideMT's published
specimen notes. The [source checks](evidence/follow_up.md#component-reviews)
state what can be concluded from each record.

## Peptide assessments

Use [PeptideMT's conceptual separation](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/devguide/architecture_alternatives.md#L46)
of scientific problem, computational plan and execution. In the
[design review](protein_design.md#anatomy-of-a-brief), the complete
product and the isolated peptide can serve one purpose while retaining
different subjects, method choices and assessments. No common schema or
joint execution service is assumed.

The development version of [PeptideMT `AssessmentSet`](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/src/peptidemt/assessments.py#L379)
provides `to_json` and `from_json` for `peptidemt.assessments@1`. A study
can call [`peptidemt.review_assessments`](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/src/peptidemt/design_round.py#L212)
to inspect the saved evidence without invoking a provider or selecting
candidates. Supply ProteinMT with a detached reference to that evidence.
Keep interpretation of PeptideMT's format in PeptideMT.

- Anchor a reported value to the canonical assessment digest, snapshot,
  run, input token, provider row and output key. Keep its profile, evaluated
  form, native meaning, availability and issues. A field can have an
  explicit status without a provider row. A run-local token alone cannot
  identify a molecule across snapshots.
- Keep the protein occurrence, mapped interval, copy and molecular state
  on the ProteinMT side. The [joint review](protein_design.md#collaboration-with-peptidemt)
  tests repeated segments and a missing whole-product observation.
- On return, a PeptideMT study can cite a protein form or family result
  without inheriting its scientific interpretation. Where a generic
  operation is missing, propose it to the owner with both use cases.

[`peptidemt.compose_assessments`](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/src/peptidemt/assessments.py#L639)
combines selected runs on identical ordered inputs, including chemistry,
context and ancestry. For the [three proposed formats](scientific_vision.md#one-purpose-three-molecular-formats)
keep separate subjects and link each to the study. Test readback with a
real zero, an abstention without a row and a changed context. Only the
first supplies a measured or computed value.

## Reuse by other specialists

These are proposed uses of the same position table and scoped claims.
Each receiving component decides which question it can support.

| Consumer | What ProteinMT can share | What remains with the consumer |
| --- | --- | --- |
| TopoMT and PharmacophoreMT | Covered and unplaced positions for one protein occurrence | Geometric features and pharmacophore interpretation |
| ElastNetMT, LandscapeMT and AlloMT | A versioned reference and family coverage for the positions under study | Network analyses, ensemble populations and allosteric interpretations respectively |
| MembraneMT and ViableMT | Exact protein form, intended context and missing property evidence | Membrane-specific analysis and developability within independently supported domains |
| MolSysViewer and MolSysSketcher | Mapped values, labels, units, missingness and links to the original observations | Rendering, picking and interaction in their respective views |
| Praxis and Nextia | An immutable assessment with alternatives, limitations and revision links | Reproducible study methods in Praxis and project history and decisions in Nextia |
| Moli and MolSys-AI | The same documented questions, results and failure reasons available to a scientist | Optional assistance with the platform and suite respectively |

Exercise one consumer at a time with the provider's public interface.
Record the result of the exchange separately from scientific qualification.
The table makes no claim that these consumers already accept ProteinMT data.

## Public interface checks on 26 December 2026

**Observed in Python 3.14.10.** These checks used existing tools and
synthetic values. They tested data handling only. No ProteinMT package,
prediction, biological assessment or graphical display was involved.

- At PeptideMT `f2a0d160`, a local exercise with two incomplete inputs,
  a recorded zero on the first and a declared abstention without a row on
  the second preserved both outcomes and the canonical digest through
  `AssessmentSet` JSON readback and `review_assessments`. Changing just
  the input context made the candidate pools incompatible for composition.
  The owner's [saved data](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/tests/test_assessment_receiving.py#L515)
  and [changed context](https://git.uibcdf.org/MolI/peptidemt/src/commit/f2a0d160b8c7d7b42e03df7ce2535a23f46eab28/tests/test_assessment_composition.py#L96)
  tests also passed. This initial exercise left the protein occurrence open.
- In a [follow-up with a saved synthetic assessment](evidence/form_review.md#locate-positions-and-reopen-peptide-evidence),
  PeptideMT `f2a0d160` reopened one isolated reading. MolSysMT `4519a89f`
  checked two supplied positions in the same protein. Removing the
  whole-reagent reading left the placements and the isolated zero intact.
  Withholding a selection made that placement ambiguous. The review used
  one assessed peptide view and no live provider.
- With MolSysViewer source `978044ec` and local MolSysMT `8f4f1b314`,
  the `pentalanine` demo mapped groups 1, 3 and 5 to themselves. Assigning
  values 1, 0 and 0.5 by group, then repeating with reversed source rows
  restored to group order, gave the same three colors across 30 of 62 atoms.
  Exporting and importing the state on the same system preserved the
  assignments. A fresh region omitting group 1 retained the zero for
  group 3 and omitted group 1 from the color layer. The optional `beartype`
  checks were unavailable. Family correspondence across different systems
  and the link from a displayed site back to its observations remain open.

## Cross-component acceptance

Record the consumer and provider revisions, actual import origins,
environment, example, requested and effective scope, negative control,
outcome and unresolved limits. Keep independent checks at the receiving
side. A shared checkpoint or source cannot serve as independent support
for a scientific claim made with the same evidence.

The [Praxis exercise](evidence/README.md) establishes transport through
public development interfaces for a small study. No production adapter
or enduring runtime dependency is implied. Report a missing primitive
to its owner with a minimal reproduction before adding an implementation
here. Formal membership and shared environment decisions remain with
the registered owners.
