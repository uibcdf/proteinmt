# Understanding and designing proteins for biotechnology

The [proposed definition](charter.md#proposed-definition) connects the
organization, evolution, properties and function of proteins to design.
A scientist opens a notebook with a protein in MolSysMT. Which regions
contain the selected positions? What does this copy share with its family?
What might its regions do? Which differences between forms have a measured
effect? Can the same analysis help evaluate a new design? ProteinMT should
make the answer usable as a table, a position profile or a set of protein
proposals, with the limits of each conclusion visible.

A second scientist starts with a purpose and no parent protein. They should
be able to describe the desired product, consider genuinely new identities
and assess each against the same requirements as an existing candidate.
Both scientists should be able to work directly in Python. A Praxis study
or a project in Nextia could reuse the resulting work.

## Three independent starting points

| Start with | Show the scientist | What could change the interpretation? |
| --- | --- | --- |
| [One protein in MolSysMT](protein_characterization.md) | Where a selected structural region extends beyond the chosen positions and how well its boundaries are supported | An unassigned position interrupts support. Hiding that position in a view leaves the original calculation intact. |
| A supplied family alignment, optionally with a molecular system | How the selected protein compares with its [family](operations.md#families-and-evolution) at a position | Changing the reference can change its frequency without changing the column majority. A second molecular copy adds no family observation. |
| Two [forms](variants_and_proteoforms.md#observed-and-predicted-effects) with optional measurements | Which differences matter to a comparison, what was measured and what a method predicted | A change in measurement context can invalidate a contrast. A missing measurement leaves an open question. |

A [new sequence](reference_use_cases.md#a-protein-without-a-database-entry)
without known relatives or coordinates deserves an independent review.
Compare it with a [selected protein](public_api_design.md#other-calls-to-review)
under a qualified sequence method. A team can also bring a [design
problem without a parent](protein_design.md#anatomy-of-a-brief). The
problem should remain useful across different plans and executions.
These are goals. The checkout exercises selected controls only.

## Start with the product

| Researcher's question | What ProteinMT should deliver | A distinction worth preserving |
| --- | --- | --- |
| Could we design an enzyme for a new industrial use? | Alternative enzyme proposals, their relationship to known forms, and a comparison with the intended use and any supplied parent. | An enzyme class, a reported activity and a measurement under the intended conditions answer different questions. |
| Could we redesign one region of an existing protein for a specified effect? | A regional proposal with a parent, the requested scope, a record of other changes, and separate assessments of the intended effect and retained properties. | Staying within the requested region leaves the effect to be tested. |
| Could a protein itself be a therapeutic product? | A comparison of biologic formats, including supplied antibody, protein replacement and fusion concepts, with component identities and evidence for the complete product. | Results on isolated components have limited scope. A structural model alone cannot establish safety or efficacy. |
| Could we build a protein reporter or a diagnostic reagent? | A record of the recognition and reporting functions and observations for each form of the assembled reagent. | Evidence of recognition alone leaves the readout unresolved. |
| Could a protein serve as a material or an immobilized biocatalyst? | Linked observations for the soluble protein and the material-associated form, with the scope of each property. | A property measured in solution may be unknown in the intended use environment. |
| Which protein evidence matters to a small-molecule project? | The [assayed target comparison](reference_use_cases.md#which-claims-apply-to-the-assayed-protein) for the constructs actually studied, with specialist results linked to the right copies. | The target, the reagent used to study it and the molecule under review have distinct roles. |

These cases share a small set of scientific operations. A product category
earns a separate interface when its inputs, outputs and validation differ
in a way that matters to a user. The [essential functions plan](operations.md)
keeps the proposed names in one place.

## One purpose, three molecular formats

Imagine a team that needs a reporter for an industrial process. Could a
peptide reagent, a protein reporter or a fusion serve the same purpose?
The team cares about two things. It needs a readable signal and it needs
that signal to persist after storage. A useful collaboration starts when
the team still has a choice of product.

PeptideMT could propose peptide alternatives. ProteinMT could propose
new proteins, redesign an existing reporter or propose a fusion that
includes a specified peptide. The same collaboration could compare a
protein precursor with its separately identified mature products.
Praxis would define which measurements can be compared across formats.

**Illustrative review of existing records.** Suppose the study supplies
the following observations and acceptance criteria.

| Format | Signal on the complete reagent | After storage | What the team can conclude |
| --- | --- | --- | --- |
| Peptide reagent | Only the isolated peptide has been assessed | Unknown | The peptide result has a source. Both reagent requirements remain open. |
| Protein reporter | Meets the criterion | Meets the criterion | Both requirements have support under the tested conditions. |
| Fusion with two copies of the peptide | Meets the criterion with the strongest measured initial signal | Unknown | The initial result supports one requirement. Both copies refer to one original peptide assessment. |

Now disclose a stored sample of the fusion whose signal falls below the
criterion. The result changes the assessment of the fusion. It leaves the
isolated peptide result intact. If the project later considers immediate
use on site with no storage requirement, it can review the same candidates
under a revised brief. Preserve both assessments and the reason for each
conclusion. Nextia or the project owner records the choice.

This [joint review](protein_design.md#collaboration-with-peptidemt) would
let researchers compare complete products on common observations even
when the design methods, internal scores and scientific owners differ.

## What a design team should be able to do

### Explain a difference

A colleague brings measurements for a parent and two variants. They need
to distinguish an observed change from an expectation about a variant
without measurements. Show the original values and uncertainty, the exact
form tested and the comparison each record supports. Retain disagreement
between studies. Make it possible to inspect an earlier prediction before
revealing the new observations. See [observed and predicted effects](variants_and_proteoforms.md#observed-and-predicted-effects).

### Explore alternatives

Support work with a known parent, a region of that parent, a supplied
backbone or a brief with no parent. A scientist should be able to compare
alternative identities for one purpose, including proposals from other
laboratories. Keep the original requirements, uncertain properties and
reasons for rejecting an interpretation visible for every alternative.
An unresolved trade-off is a useful result. The project chooses which
trade-offs it accepts.

### Inspect a protein in context

Connect a family column to a specific occurrence, a region of a proposed
identity and an observation or prediction about that form. A scientist
should be able to follow the link in either direction. Show where the
reference has no corresponding position, where the structure lacks an
observation and where family sampling changes the conclusion. A reviewer
can inspect the same facts in a table and in MolSysViewer.

### Understand a conserved residue

A scientist selects a residue that stays buried across several models
and is common in its family. Does it participate in the folding nucleus?
Does a particular substitution change equilibrium stability? ProteinMT
should let the scientist inspect the family sample, the residue's
surroundings and the experiments that bear on each question.

The answer might include early protection of a region, a kinetic
measurement for one substitution and a predicted folding ΔΔG for
another. The scientist should see which claim each record supports
and where a measurement is still missing. The [folding and stability
plan](roadmap.md#folding-and-stability) follows these questions from a
loaded protein through an independent review of a proposed design.

### Learn from a later result

Reopen a design review after a new measurement, a revised family or a
corrected model. Identify which prior conclusions require review and
which still have independent support. A new model need not invalidate a
measurement on the same physical sample. A changed sample identity may
change the interpretation of that measurement even when its value is
unchanged. Keep the old conclusion available to the project.

## First design review

**An enzyme with a history.** In parallel with the molecular work, start with the [illustrative review](protein_design.md#reviewing-an-enzyme-brief).
Then invite a scientist to bring a permitted
historical comparison of a parent and two alternatives, one existing
design brief, the family alignment if available, and a record withheld
from the initial review. A useful example includes a measurement under a
different condition or a result for a fragment. Use existing records so
that the exercise can run before a generation provider is available.

1. Give a second researcher the brief and the original records. Ask which
   effects were observed, which were predicted and which remain unknown.
2. Have them recover the exact form and source for one conclusion, explain
   one incompatible comparison and inspect an unmet requirement.
3. Reveal the withheld record. Ask what changed and why. Preserve the
   earlier review and any disagreement with a prediction.
4. Transfer the same review to a protein reagent or a biologic with more
   than one component. Check that a result for one component stays with it.

The [utility review](validation.md#does-the-operation-help-a-scientist)
compares this experience with the tools the researchers already use.
Measure false conclusions, missing context, time and manual reconciliation.
An independent reviewer should be able to reproduce both a supported
finding and a refusal from the saved records. This demonstration tests
interpretation. Each prediction or design method needs its own
[scientific qualification](validation.md#qualification-record).

## Where the work belongs

The [family plan](protein_families_and_evolution.md) and
[design plan](protein_design.md) describe ProteinMT's scientific work.
The [component agreements](integration_with_molsyssuite.md) specify how
others can supply evidence and reuse the result. A scientist should be
able to start with local records, leave any unavailable assessment open
and return later without losing the original question.
