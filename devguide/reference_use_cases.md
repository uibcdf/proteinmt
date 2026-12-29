# Reference use cases

Use these cases to review behavior with a scientist before settling a
public interface. Local demonstrations cover [archived evidence](evidence/README.md),
[family statistics](evidence/family_profile.md) and selected questions about
[forms, forecasts and peptide placements](evidence/form_review.md).
The [molecular baseline](protein_characterization.md#run-the-molecular-control)
uses MolSysMT directly. The complete research scenarios remain open for review.

## One protein and its regions

A scientist selects two positions in a structure already open in MolSysMT.
Are they part of one continuous structural region? What supports each end?
Run the [1TCD control](protein_characterization.md#run-the-molecular-control)
and review the answer first on a single copy. A selection can hide an
intervening group while the original molecular context still provides
its assignment. Withhold that assignment in a second case. The reviewer
should explain why uninterrupted coverage is now uncertain.

Add the other copy. Ask which differences concern comparable positions
and which reflect missing correspondence. Recover the underlying groups
and assignment source. The [region checks](scientific_benchmarks.md#c1-structural-regions)
need no family alignment. A separate family case follows.

## One family, two molecular copies

**Proposed family review.** A researcher already has two copies
of a protein in a MolSysMT system and an alignment from their laboratory.
They select one copy, then the other. Does a difference on the structure
reflect the family, the correspondence or the coordinate history?

**Working control · 28 December 2026.** Start with the
[1TCD exercise](../docs/cookbook/07_tim_family.md) and the
[deposited labels](evidence/tim_family.md#compare-the-maps-to-the-deposit).
Repeat on a system with a separate preparation record to test coordinate
origins. The table describes possible outcomes across controls.

| What the researcher sees | What should remain visible in the result |
| --- | --- |
| The same reference position is present in both copies | Two sets of original group indices and one family statistic with the same denominator. |
| A position is observed in one copy and reconstructed in another | Each placement keeps its own origin. Reconstructing coordinates adds no family observation. |
| A column has observations but the chosen reference has a gap | A valid column with no reference position. It cannot be placed through that reference. |
| A repeated region permits two placements | The contribution to the family table survives. A unique group assignment is withheld. |
| A column lacks resolved observations | Coverage is zero. The most frequent fraction is undefined. |

Have a second researcher choose one displayed group and recover the
contributors without opening a project or querying a service. Repeat
with the viewer closed. Compare their answer with the independent
[correspondence check](scientific_benchmarks.md#m1-molecular-correspondence).

## Compare conservation across an aligned family

A researcher supplies a family alignment and several structures with
different residue numbering. They want conservation displayed on one
copy of a selected structure.

1. Use a named reference occurrence and an explicit alignment revision.
2. Produce a table for all columns, including those missing in the reference.
3. Obtain the molecular correspondence from MolSysMT. Preserve gaps,
   uncertainty and distinct copies of repeated chains.
4. Offer MolSysViewer a projection with a mask. Select any displayed site
   and recover its original column, eligible count and exclusions.

A future TIMs study could review this case. An undefined mapping must be
shown as such. Do not fill a gap in the structure to make a figure appear
complete. See [F1](scientific_benchmarks.md#f1-family-projection).

### Can a repeated observation change the apparent consensus?

In the [five-column example](protein_families_and_evolution.md#first-worked-example),
column 1 has two observations among three rows. C and S each account for
half of the observations. With equal row weights, repeating row 0 gives C
a fraction of 2/3. Repeating row 2 instead gives S the same majority.
Coverage rises to 3/4 in both cases.

Keep all four occurrences. If the caller documents a repeated observation
of the same sample, also review the result with one vote per supplied
sample ID. The tie returns. As a control, assign the new row to a distinct
sample. The majority should persist under that rule even when the letters
are identical. A colleague should be able to explain this difference from the
saved counts, row IDs and weighting rule without a viewer or predictor.

## A protein without a database entry

A scientist supplies the exact sequence of a new protein. There is no
accession, parent, family alignment or structure. What can a declared
sequence method say about disorder at each position, and where does it
decline to answer?

Start by [reviewing a supplied profile](../docs/cookbook/11_position_profile.md)
with a known exclusion. Then, only
for a qualified method, compare the result of a new local calculation.
Recover the effective sequence, position axis, scores, applicability and
missing estimates. Add a structure with an unobserved interval. A
coordinate gap changes the available structural comparison. It supplies
no disorder label and cannot overwrite the sequence result. See the
[single-sequence control](scientific_benchmarks.md#single-sequence-profile).

**A distinct starting point for design.** A scientist with a purpose but
no sequence can describe a parentless brief. When a candidate arrives,
assess its absolute requirements. A comparison with a parent is inapplicable.
A missing observation about the candidate is still an open question.

## Interpret a property change in a construct

A scientist compares two supplied forms under a named assay. The reference
contains a processed region and one structure lacks coordinates.
Gather the proper sequence axes, identify the edit on the original
reference, verify units and direction and preserve missing evidence.
A coordinate gap alone creates no variant. A corrected reference requires
a new comparison linked to the old one. Display which measurement would
be needed to resolve an indeterminate conclusion.

## Assess a representation supplied by another laboratory

A collaborator supplies whole-protein vectors for two revisions of a
model. Reopen the array references and recover the source position masks,
layer, pooling and provider identity. A missing mask leaves coverage
unknown. Do not rank unrelated vectors because their dimensions coincide.
A downstream study compares compatible representations under a fixed
split and baseline. See [R1](scientific_benchmarks.md#r1-representation-coverage).

## Review proposals without regenerating them

The caller supplies a brief, an original parent and two existing protein
candidates. Reconstruct the [candidate ledger](protein_design.md#candidate-ledger)
and explain one violation and one missing check. In the [enzyme review](protein_design.md#reviewing-an-enzyme-brief)
a later measurement resolves one question while a second stays open.
A revised assessment keeps the original candidate.
A separate BindingMT result can be linked for a specified partner.
If the requested product is a peptide, route the design question to
PeptideMT, including when binding is its only objective. Revisit the
[complete product](protein_design.md#collaboration-with-peptidemt) independently.
For a supplied identity, follow the [structural assessment proposal](integration_with_molsyssuite.md#working-with-modelmt).

## Revisit a functional claim

An investigator receives two archived predictions and learns that the
structural mapping may have changed. They need to identify which claim
depends on the map and what they can still report.

- Supply two occurrences for the same term and two assay records.
- Read the original cases in a different order. Recover both values and
  distinguish the structural route. Reject an altered or exchanged payload.
- Explain why different measurement contexts cannot be pooled. Record
  the unknown model revision. Preserve the original inputs or their
  authorized references.
- [Review a declared map change](evidence/README.md#review-a-map-revision)
  on the structural record alone and on the comparison. Only the second
  check can identify the affected comparison. Removing the sequence
  record should leave its status unresolved.

### Which claims apply to the assayed protein?

**Proposed drug discovery review.** A team is comparing two reports about
the same named target. One cites the reference protein. The other used
a shorter construct. A colleague wants to reuse a prediction in the
comparison. Which statements describe the material actually studied?

Give the reviewer the two construct descriptions, a saved prediction with
its effective input, an assay record and the available correspondence.
Use supplied records with independent references. Vary one fact at a time.

| Evidence supplied | What the reviewer should recover |
| --- | --- |
| The prediction input matches the assayed construct and the measurement definition and conditions agree | Report the exact match and display the estimate alongside the measurement. Keep both origins explicit. |
| The prediction used the full reference and the assay used a fragment | Preserve the original prediction. Identify the difference in scope that prevents direct reuse of the whole-protein result. |
| A region occurs in the construct but lacks coordinates in one copy | Preserve any supported sequence correspondence. Leave coordinate-based claims about that copy unresolved. |
| The report names the target but omits the assayed form | Ask for the construct identity. An accession alone cannot establish agreement. |
| Both reports use the same construct but one concerns expression and the other binding | Identify the different readouts and block pooling even if the numerical scales match. |

Return a table a colleague can inspect or reuse in a notebook. Each row
names the claim, source and revision, protein form if known, assessed scope,
permitted comparison, reason for any restriction and missing information
that could resolve it. Preserve linked results from other components.
BindingMT assesses association with a specified partner. The project
decides what to advance. ProteinMT makes no compound ranking or selectivity
claim from protein annotations alone.

When the protein itself is a candidate, use the [candidate review](protein_design.md#candidate-ledger)
to check its identity and assessment history. The target and candidate
can have different roles even when both are proteins.

## Recover after interruption

A study ended after two of four requested slots were processed. The
third slot failed during writing and the fourth never started. Retain
completed results, a failure reason and the untouched request. On
readback do not silently retry. A separately authorized retry records
new attempt IDs, cost and dependencies. A report can then count four
requests, multiple attempts and the actual number of valid results
without confusing repeated work with new evidence.
