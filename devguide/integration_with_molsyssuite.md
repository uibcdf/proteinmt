# Integration with MolSysSuite and MolI

[Boundaries](boundaries.md) assigns scientific questions. This document
proposes concrete exchanges and failure behavior. A named integration
remains provisional unless linked to executed evidence.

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
| ProteinMT to BindingMT | Exact partners, roles, occurrences and optional joint model reference | Retain both identities through a permutation, keep association evidence independently identifiable |
| PeptideMT and ProteinMT | Explicit question, product class and an opaque cross-reference when both assessments are requested | A peptide binder stays with PeptideMT even without a further function |
| LandscapeMT, MembraneMT, AlloMT, TopoMT and ViableMT | Scoped evidence with context, units, method and validity limits | A missing or unsupported specialist leaves an unresolved requirement |
| ProteinMT to MolSysViewer | Values plus position-to-group or atom mapping, legend and missingness | An unmapped site receives no synthetic zero. Reordering must preserve labels. |
| ProteinMT to Praxis | Reopenable observations, limitations and attempt ledger | Reopen without predictor, compare eligible evidence and refuse incompatible endpoints |
| ProteinMT to Nextia or project owner | Immutable result reference, superseded evidence, reason and dependency impact | An older project decision remains readable after correction |
| ProteinMT to Recorda and Ackredit | Bounded execution facts and actual method or data attribution | No raw sequences or matrices in default summaries. Attribution reflects what actually ran. |

## Existing routes to check before implementing

At [MolSysMT 24c21895b](https://git.uibcdf.org/MolI/molsysmt/src/commit/24c21895b39a86292441ef82caf1cbd0524093d4/molsysmt),
inspect the public conversion, extraction and selection interfaces,
`topology.get_deposited_sequence`, `topology.get_sequence_alignment`,
`topology.assess_sequence_alignment_region` and
`topology.get_invariant_sequence_pairs`. These serve different questions.
A pairwise mapping does not construct or qualify a family alignment.
Use `structure.get_secondary_structure` for coordinate-based assignments.
The `physchem` propensity and surface operations remain separate from
a learned prediction on a sequence.

[MolSysMT #755](https://git.uibcdf.org/MolI/molsysmt/issues/755) owns the
proposed whole-chain prediction route. Any future handoff should retain
candidate IDs, input sequence identity, model confidence axes and the
ordered map. A read must preserve a prior prediction without resubmitting
its input. ProteinMT must be usable when #755 is unavailable.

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
