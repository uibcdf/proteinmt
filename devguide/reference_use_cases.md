# Reference use cases

Use these cases to review behavior with a scientist before settling a
public interface. Case 1 has a bounded demonstration. The other cases
are proposed acceptance scenarios.

## 1 · Revisit a functional claim

An investigator receives two archived predictions and learns that the
structural mapping may have changed. They need to identify which claim
depends on the map and what they can still report.

- Supply two occurrences for the same term and two assay records.
- Read the original cases in a different order. Recover both values and
  distinguish the structural route. Reject an altered or exchanged payload.
- Explain why different measurement contexts cannot be pooled. Record
  the unknown model revision. Preserve the original inputs or their
  authorized references.
- A later revision should mark only dependent evidence for review. The
  [current control](evidence/README.md) detects corruption of this fixed
  exchange. Selective revision handling remains future work.

## 2 · Compare conservation across an aligned family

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

## 3 · Interpret a property change in a construct

A scientist compares two supplied forms under a named assay. The reference
contains a processed region and one structure lacks coordinates.
Gather the proper sequence axes, identify the edit on the original
reference, verify units and direction and preserve missing evidence.
A coordinate gap alone creates no variant. A corrected reference requires
a new comparison linked to the old one. Display which measurement would
be needed to resolve an indeterminate conclusion.

## 4 · Assess a representation supplied by another laboratory

A collaborator supplies whole-protein vectors for two revisions of a
model. Reopen the array references and recover the source position masks,
layer, pooling and provider identity. A missing mask leaves coverage
unknown. Do not rank unrelated vectors because their dimensions coincide.
A downstream study compares compatible representations under a fixed
split and baseline. See [R1](scientific_benchmarks.md#r1-representation-coverage).

## 5 · Review proposals without regenerating them

The caller supplies a brief, an original parent and two existing protein
candidates. Reconstruct the candidate ledger and explain one violation
and one missing check. A revised assessment keeps the original candidate.
A separate BindingMT result can be linked for a specified partner.
If the requested product is a peptide, route the design question to
PeptideMT, including when binding is its only objective. A request for
coordinates of a supplied monomer stays with MolSysMT.

## 6 · Recover after interruption

A study ended after two of four requested slots were processed. The
third slot failed during writing and the fourth never started. Retain
completed results, a failure reason and the untouched request. On
readback do not silently retry. A separately authorized retry records
new attempt IDs, cost and dependencies. A report can then count four
requests, multiple attempts and the actual number of valid results
without confusing repeated work with new evidence.
