# Scientific capability map

All rows describe **proposed** work. The verbs identify scientific
deliverables. They do not reserve public functions. A phase refers to the
[implementation plan](implementation_plan.md). An earlier phase can reject
a method or keep it under study.

| ID | Question | Primary deliverable | First check | Phase |
| --- | --- | --- | --- | --- |
| E1 | Which evidence produced each reported result? | Verified occurrence inventory with limitations | Reorder rows, exchange contents, change a map | 1 |
| E2 | What survives a revision? | Affected and unaffected observations | Replace one structural dependency | 1 |
| F1 | Which positions are conserved in a supplied family? | Column statistics and effective coverage mapped to the reference | Gap, duplicate and missing column | 2 |
| F2 | Does a domain explain a family match? | Domain intervals, support and alternatives | Repeated domains and incomplete constructs | 2 |
| F3 | Are evolutionary conclusions robust? | Sensitivity to sampling, alignment and ancestry | Remove redundant samples and compare eligible positions | 3 |
| A1 | Which functions have support? | Evidence-stratified term table | Distinguish direct, propagated and untested terms | 2 |
| A2 | Which local regions have support? | Position and interval claims | Unmapped termini and overlapping regions | 2 |
| B1 | Does a measured property apply under these conditions? | Quantity, uncertainty and missing context | Different conditions and censored value | 3 |
| B2 | Can two stability claims be compared? | Reference, convention and compatibility decision | Reverse the declared direction | 3 |
| V1 | What exactly differs between two forms? | Verified edit and processing map | Reference mismatch, insertion or modification | 3 |
| V2 | What does a supplied variant score mean? | Endpoint-scoped effect evidence | Same sequence, different readouts | 3 |
| R1 | Which positions does a representation describe? | Array reference, map and mask | Truncation and special tokens | 2 |
| R2 | Is a representation useful across studies? | Comparable downstream evaluations | Hold out whole families | 3 |
| D1 | Does a supplied proposal respect its brief? | Per-requirement evidence and ancestry | Missing check or unauthorised change | 4 |
| D2 | What proposals were actually reviewed? | Bounded candidate ledger and dispositions | Duplicates, interruption and no usable candidates | 4 |
| D3 | Which partner-specific claims were independently evaluated? | Linked specialist assessments | Shared generator evidence or absent partner | 5 |

## Scope by scientific area

1. [Families and evolution](protein_families_and_evolution.md) covers
   sampling, domains, positional conservation and interpretation.
2. [Functional annotation](functional_annotation.md) covers vocabularies,
   local claims and contextual evidence.
3. [Biophysical properties](biophysical_properties.md) covers defined
   observables and the permissible comparison of measurements.
4. [Variants and proteoforms](variants_and_proteoforms.md) covers
   reference changes, processing and chemical context.
5. [Protein representations](protein_representations.md) covers position
   axes, compatibility and independent downstream utility.
6. [Protein design](protein_design.md) covers the brief, candidate
   identity and assessment.

For each row retain a documented reason to decline the request. A valid
study can conclude that there was insufficient evidence. Count such
outcomes when reporting coverage. Do not turn these IDs into a capability
registry in code until a consumer needs discovery.
