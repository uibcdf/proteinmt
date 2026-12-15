# Protein families and evolution

**Proposed starting point.** A scientist supplies a small alignment with
a reference and asks how much evidence exists for conservation at each
position. This first case needs neither a database search nor a language
model. Later work may compare alignments and profile annotations.

## Scientific ownership

Sabueso can supply source records and reported relationships. MolSysMT
owns molecular correspondence, sequence projection and the alignment
operations it actually supports. ProteinMT should interpret family
membership, conservation and the effect of sampling choices. Accept an
alignment supplied by a user without claiming that a general multiple
alignment service is already available. Record any missing generic
alignment operation with its owner.

| Question | Evidence required | Limit |
| --- | --- | --- |
| Why are these rows in one family? | Membership rule, source release, sequence or domain scope, exclusions and query coverage | A hit alone does not settle the evolutionary relationship |
| Where is the conserved region? | Alignment revision, column masks, sequence weights and original position map | Only assessed columns support a statement |
| What does a profile match mean? | Profile, release, score definition, span, search space and overlap policy | Partial coverage may reflect a fragment or a repeated domain |
| Is the relationship orthology or paralogy? | Source assertion or explicit inference, duplication context, taxon and supporting tree when available | Pairwise similarity alone leaves this unresolved |
| Is there evidence for coevolution? | Defined statistic, sampling depth, shared ancestry and uncertainty controls | Statistical dependence cannot establish a contact or allosteric mechanism |

## First worked example

Use symbolic aligned strings solely to define coverage and mapping.
The reference is row 0. All three rows have unit weight. Gaps are excluded
from the symbol distribution and included in the coverage denominator.

```text
row 0   A C - G -
row 1   A - D G -
row 2   A S D - -
```

| Column | Reference position | Observed / requested | Most frequent fraction | Interpretation |
| --- | --- | --- | --- | --- |
| 0 | 0 | 3/3 | 1 | Full coverage |
| 1 | 1 | 2/3 | 0.5 | Two equally frequent letters |
| 2 | absent | 2/3 | 1 | Populated insertion column |
| 3 | 2 | 2/3 | 1 | Agreement conditional on observed symbols |
| 4 | absent | 0/3 | unavailable | No observations |

A reference projection returns columns 0, 1 and 3 while the original table
retains all five. A caller requesting column 2 must see that it lacks a
reference position. Retain all tied symbols. This fraction is a descriptive
summary of the supplied sample. It does not estimate evolutionary rate.

## Beyond the example

For weighted counts record the raw row count, included weight, handling of
unknowns and gaps, identity clustering and effective sample definition.
Declare the alphabet, log base and background for any entropy or relative
information score. If using a phylogenetic estimator, preserve tree
identity, branch conventions, model and assumptions. Distinguish a
precomputed profile from one inferred in the study.

Evaluate domain architectures as ordered, potentially overlapping regions.
Keep alternatives for tandem repeats and record uncertainty in boundaries.
Use a domain-only comparison if full-length architectures differ and the
protocol explicitly permits it. Declare whether a family statistic is
stable under alternate alignments and alternate weighting. If a placement
remains ambiguous, expose the set of possible positions or abstain.

**Reception case.** A future TIMs study could supply already curated
family members and compare a reference projection against selected
MolSysMT structures. Begin with the toy control. Include a duplicate
sequence with a distinct occurrence, an unobserved segment and an ambiguous
map. No project results or adoption are claimed here. See
[benchmark F1](scientific_benchmarks.md#f1-family-projection).
