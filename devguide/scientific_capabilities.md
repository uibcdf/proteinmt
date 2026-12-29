# Scientific capability map

**Proposed work.** These IDs connect each [scientific question](operations.md)
to its checks and [implementation phases](implementation_plan.md).
Several rows can share one result. M1 is an integration check for
protein operations. The seven proposed scientific areas are listed below.

| ID | Question | Primary deliverable | First check | Phase |
| --- | --- | --- | --- | --- |
| M1 | Where is this position on each selected protein? | Copy-specific correspondence in a scientific result using MolSysMT | [Two copies](scientific_benchmarks.md#m1-molecular-correspondence), incomplete coverage and ambiguous placement | 1 |
| C1 | Which structural regions intersect my selection and how well are their boundaries supported? | Per-copy regions, requested positions and limits on comparison | [Full context and clipped output](scientific_benchmarks.md#c1-structural-regions), a missing assignment and a second copy | 1 |
| F1 | What do the family and the selected reference show at this position? | Counts, coverage, consensus and reference frequency, with optional placements | Change reference on the same panel, then change copy without reweighting observations | 2 |
| F2 | Does a domain explain a family match? | Domain intervals, support and alternatives | Repeated domains and incomplete constructs | 2 |
| F3 | Are evolutionary conclusions robust? | Sensitivity to sampling, alignment and ancestry | Remove redundant samples and compare eligible positions | 2 |
| A1 | Which functions have support? | Evidence-stratified term table | Distinguish direct, propagated and untested terms | 3, 5 |
| A2 | Which local regions have support? | Position and interval claims | Unmapped termini and overlapping regions | 3, 5 |
| B1 | What does a measurement or estimate say under these conditions? | Quantity, uncertainty and missing context | Different conditions and censored value | 3, 5 |
| B2 | Can two stability claims be compared? | Reference, convention and compatibility decision | Reverse the declared direction | 3 |
| V1 | What exactly differs between two forms? | Verified edit and processing map | Reference mismatch, insertion or modification | 4 |
| V2 | What effect does a method predict for this variant? | A new or saved estimate for a named endpoint, with uncertainty and applicability limits | Same sequence, different readouts | 5 |
| V3 | What changed between measured forms and what can be attributed to a variant? | Matched observations, uncertainty, limits on attribution and comparison with a forecast if supplied | Withhold one observation, then restore it without rewriting the prediction | 4 |
| R1 | Which positions does a representation describe? | Array reference, map and mask | Truncation and special tokens | 5 |
| R2 | Is a representation useful across studies? | Comparable downstream evaluations | Hold out whole families | 5 |
| D1 | Does a supplied proposal respect its brief? | Per-requirement evidence and ancestry | Missing check or unauthorised change | 6 |
| D2 | What new proteins or enzymes could meet a brief? | Proposed identities, parent or explicit parentless origin, assessments and a record of all attempts | Duplicates, interruption and no usable candidates | 7 |
| D3 | Which partner-specific claims were independently evaluated? | Linked specialist assessments | Shared generator evidence or absent partner | 8 |
| D4 | Does a regional redesign meet the requested purpose while preserving the rest of the brief? | Parent and region references, proposed identity, scope findings and separate evidence for each intended or retained property | A change outside scope, a retained property with no measurement, or an ambiguous occurrence | 6, 7 |
| D5 | What evidence supports a complete protein product? | Form-specific comparison across components, assemblies and product revisions | Isolated peptide evidence, two identical modules and an untested whole product | 8 |

## Checks within each delivery

| ID | Question | Check |
| --- | --- | --- |
| E1 | Which inputs produced this result? | Reorder rows, exchange payloads and verify the affected occurrences and maps. |
| E2 | What survives a revision in the supplied evidence? | Replace one structural dependency and recover affected and unaffected claims. |

Apply these [controls](scientific_benchmarks.md#e1--occurrence-integrity)
where relevant. They create no standalone delivery or dependency on a
central evidence store.

The [biotechnology examples](scientific_vision.md#start-with-the-product)
combine these questions. A product role belongs to a study. The same
protein can be a reference in one study and a proposal in another.

## Folding and stability across capabilities

The [folding plan](implementation_plan.md#folding-and-stability-on-a-loaded-protein)
combines existing capabilities around a selected protein. Each question
can have a different answer at the same position.

| Question | Capabilities | Evidence to keep separate |
| --- | --- | --- |
| Is this residue conserved and where is it in each copy? | M1, C1, F1, F3 | Family votes, molecular placements and structural observations across frames |
| What supports a role in folding? | B1, B2 | Early protection, native protection and kinetic evidence for a folding nucleus, each at the reported resolution |
| How did a specified substitution affect stability? | V1, B2, V3 | Observed folded fractions and signed folding ΔΔG with the exact form, states and conditions |
| What can be estimated for an unmeasured case? | B1, V2 | A position prediction and a substitution-specific ΔΔG, with separate qualification decisions |
| Does the evidence address a design requirement? | D1, D4, D5 | Evidence about the tested form, its parent and the complete product |

Use the [acceptance case](scientific_benchmarks.md#folding-evidence-on-a-loaded-protein)
to check that the evidence stays distinct when one record is withdrawn.

## Scope by scientific area

1. [Characterization](protein_characterization.md) covers the organization
   of regions and the extent supported on a selected protein.
2. [Families and evolution](protein_families_and_evolution.md) covers
   sampling, domains, positional conservation and interpretation.
3. [Functional annotation](functional_annotation.md) covers vocabularies,
   local claims and contextual evidence.
4. [Biophysical properties](biophysical_properties.md) covers defined
   observables and the permissible comparison of measurements.
5. [Variants and proteoforms](variants_and_proteoforms.md) covers
   reference changes, processing and chemical context.
6. [Protein representations](protein_representations.md) covers position
   axes, compatibility and independent downstream utility.
7. [Protein design](protein_design.md) covers the brief, candidate
   identity and assessment.

For each row retain a documented reason to decline the request. A valid
study can conclude that there was insufficient evidence. Count such
outcomes when reporting coverage. Do not turn these IDs into a capability
registry in code until a consumer needs discovery.
