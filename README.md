# ProteinMT

[![MolSysSuite: Scientific Component](https://img.shields.io/badge/MolSysSuite-scientific%20component-0b7285?labelColor=24292f)](https://github.com/uibcdf/molsyssuite/blob/main/devguide/repository_badges.md#scientific-component)
[![MolSysSuite policy](https://github.com/uibcdf/proteinmt/actions/workflows/molsyssuite-policy.yml/badge.svg?branch=main)](https://github.com/uibcdf/proteinmt/actions/workflows/molsyssuite-policy.yml)
[![Python 3.11 | 3.12 | 3.13](https://img.shields.io/badge/Python-3.11%20%7C%203.12%20%7C%203.13-3776AB?logo=python&logoColor=white)](https://github.com/uibcdf/molsyssuite/blob/main/devguide/python_policy.md)
[![License](https://img.shields.io/github/license/uibcdf/proteinmt)](https://github.com/uibcdf/proteinmt/blob/main/LICENSE)

**Understand existing proteins, interpret variation and design new proteins.**

ProteinMT is an [incubating scientific component](https://git.uibcdf.org/MolI/MolSysSuite/src/commit/934d3b2ef2c6f9b91b2a41e992d417c671a1f390/devguide/rollouts/component_admissions_20261227.md#proteinmt)
of MolSysSuite within MolI. Its [scientific remit](devguide/charter.md#proposed-definition) connects
protein sequence, structure, evolution and molecular context to properties
and function. Scientists should be able to work directly in Python on
biological, biotechnological and pharmaceutical questions.

**Start with the [cookbook](docs/cookbook/README.md) or the [Python API](docs/api.md).**
The first public Python interface is experimental. You can install the
package locally. Public distribution, independent evaluation and the
[prediction and generation methods](devguide/roadmap.md) are pending.

## First calculation

Use an isolated Python 3.11–3.14 environment with the [build and runtime
dependencies](devtools/conda-envs/test_env.yaml). From the repository root,
install the local package. The [molecular lessons](docs/cookbook/README.md#setup)
also need MolSysMT and its scientific dependencies.

```bash
python -m pip install --no-deps --no-build-isolation .
```

Try a synthetic alignment. The gap in the reference leaves the second
column in the table and moves its next residue to column 2.

```python
import proteinmt as pmt

row = pmt.family.AlignedRow
profile = pmt.family.get_conservation_profile(
    [row("reference", "A-C"), row("other", "AGS")], reference="reference"
)
assert profile.reference_columns == (0, 2)
assert profile.columns[2].most_frequent == ("C", "S")
```

For a system already loaded with MolSysMT, start with
`pmt.characterization.get_structural_regions(molsys, selection=[4, 9])`.
The [first lesson](docs/cookbook/01_regions.md) shows how to read the answer
and what to check when the chain has missing bonds. The commands below
replay the full studies from the checkout.

## Start with the data you have

| You have | Ask | Try today |
| --- | --- | --- |
| A sequence and saved scores | Which residues were submitted and which received a value? | [Read a position profile](docs/cookbook/11_position_profile.md) and inspect it later on two molecular copies |
| Two saved disorder predictions | Which comparisons survive sequence and coverage checks? | [Compare archived predictions](docs/cookbook/13_disorder.md) against the CAID3 Disorder-PDB reference |
| One protein in MolSysMT | Which structural regions contain these positions? Where does a comparison between copies lose support? | [Inspect a loaded protein](devguide/protein_characterization.md#start-from-a-loaded-protein) or [compare two copies of 1TCD](devguide/protein_characterization.md#inspect-a-region-in-context) |
| Several models or trajectory frames | Does a group keep its structural class while the region around it changes? | [Compare regions across structures](devguide/protein_characterization.md#compare-regions-across-structures) |
| Two structures in MolSysMT | Which regions have the same class and extent after mapping the two chains? | [Compare two loaded forms](devguide/protein_characterization.md#compare-two-loaded-forms) |
| A family alignment | How common is the residue in my protein, and how does it compare with the majority? | [Change the reference](devguide/protein_families_and_evolution.md#what-does-a-color-mean) or repeat a sample below |
| An unevenly sampled family | Does the most frequent amino acid depend on how the samples are counted? | [Compare sampling rules](#check-for-sampling-bias) |
| A family and a loaded protein | Which residues are conserved, where are they and which have comparable folding measurements? | [Inspect conservation and folding evidence](#inspect-conservation-and-folding-evidence) |
| A saved profile and a loaded structure | How many original positions have scores in this region, in each copy and over time? | [Inspect 5IP4](docs/cookbook/47_profile_copies.md) and [follow a moving selection](docs/cookbook/48_profile_frames.md) |
| Two archived methods | How do corrected labels and family sampling affect their comparison? | [Check a correction](docs/cookbook/46_label_revision.md), [compare family weights](docs/cookbook/49_family_panel.md) and [reopen the archives](docs/cookbook/50_archive_context.md) |
| A loaded protein or NMR ensemble | Which residues support a region and where do the boundaries change? | [Summarize a chain](docs/cookbook/51_structure_summary.md) and [compare models](docs/cookbook/52_frame_changes.md) |
| A coordinate file and supplied records | Which copy does a number refer to and which coordinates have a source? | [Check the numbering](docs/cookbook/53_deposit_numbers.md), [correct a record](docs/cookbook/54_coordinate_history.md) and [trace an amide probe](docs/cookbook/55_protection_context.md) |
| A folding measurement and a family profile | Which alignment column and which copies describe this position? | [Follow a measurement across copies](docs/cookbook/22_folding_context.md) |
| Two studies with the same residue label | Which observations can I locate on one structure, and what depends on the experimental form? | [Inspect Val66 in myoglobin](docs/cookbook/23_myoglobin_contrasts.md) |
| A reported modification or processing event | Which sites have an unambiguous counterpart on the other sequence? | [Trace an event between forms](docs/cookbook/37_feature_sites.md) |
| Paired variant readings and archived forecasts | Which comparisons have a difference, uncertainty and an eligible forecast? | [Review a series of variants](docs/cookbook/38_variant_effects.md) |
| A residue in a loaded helix | Which observations belong to that residue and which refer to its neighbors? | [Inspect a group and its region](docs/cookbook/39_folding_group.md) |
| A loaded protein and folding experiments | Which regions contain the observed residues and how much of each region is aligned? | [Inspect regional evidence](docs/cookbook/24_folding_regions.md) |
| A region with partial measurements | Which positions have individual results, interval coverage or family counts? | [Check coverage at Val66](docs/cookbook/25_regional_coverage.md) |
| Reported folding Φ and an aligned family | How does the comparison change with exposure, sampling and the positions examined? | [Inspect TC10b and Pin1 WW](docs/cookbook/26_phi_conservation.md) |
| Published measurements or a saved product assessment | Which observations support the stated requirement? | [Review yeast TIM](docs/cookbook/30_enzyme_review.md) and [a peptide-bearing reagent](docs/cookbook/31_peptide_product.md) |
| Folding evidence with Recorda | Which molecular decisions and unresolved placements can I inspect? | [Reopen a folding review](docs/cookbook/32_folding_record.md) |
| Archived predictions and shared annotations | How do the comparisons change with group weighting? | [Check family coverage](docs/cookbook/33_family_archives.md) and [early folding labels](docs/cookbook/34_early_archive.md) |
| Labelled positions and saved scores | Which positions can both methods score? | [Compare the masks](docs/cookbook/40_common_positions.md) |
| Measured and reported folding energies | How much does the error depend on missing estimates? | [Review matched measurements](docs/cookbook/41_paired_errors.md) |
| Modified specimens with identical letters | Which measurement belongs to this preparation? | [Trace three Pin WW specimens](docs/cookbook/42_ww_specimens.md) |
| An existing model and a crystal | How do I read directional confidence at the same reference position? | [Check the ModelMT axes](docs/cookbook/43_model_axes.md) |
| A peptide observed in a protein product | Which placement is supported and what was measured on the full product? | [Read tdTomato with PeptideMT](docs/cookbook/44_fluorescence.md) |
| A protection interval or a reported Φ | Which copies contain the position, and which substitution was measured? | [Trace an experiment on two copies](devguide/folding_and_stability.md#trace-an-experiment-on-two-copies) |
| An NMR exchange measurement | Which proton in the loaded structure does the measurement describe? | [Inspect the published TC5b example](devguide/folding_and_stability.md#inspect-native-exchange-in-tc5b) |
| A measurement and several models | Which observations fall in the selected part of a particular helix in each model? | [Trace a region across models](docs/cookbook/05_folding.md#locate-measurements-within-a-region) |
| Time-resolved protection data | Which refolding times were sampled and how does the assayed form differ from the structure? | [Follow apomyoglobin refolding](devguide/folding_and_stability.md#inspect-early-protection-in-apomyoglobin) |
| Two protein forms | Which difference was measured, which was predicted and what remains uncertain? | [Compare supplied forms and readings](devguide/evidence/form_review.md) |
| Two complete sequences | Where can I place a change if a repeat obscures part of the comparison? | [Follow both axes](docs/cookbook/19_proteoforms.md) |
| Two forms and reported folding energies | Which measurements and uncertainties belong to this pair, and which can I trace to one substitution? | [Review two WW studies](docs/cookbook/21_proteoform_ddg.md) |
| A supplied design and a brief | Which requirements have supporting, contradictory or missing evidence? | [Review a proposal](docs/cookbook/20_design_review.md) |
| Two measurements with units | Are the assay and conditions compatible? Does a reporting limit change the conclusion? | [Compare two measurements](docs/cookbook/12_properties.md) |
| A loaded protein and a reference area table | How much of a region is exposed and which differences have comparable coverage? | [Check absolute and relative areas](docs/cookbook/56_protein_exposure.md), [compare models](docs/cookbook/57_model_exposure.md) and [inspect coordinate evidence](docs/cookbook/58_copy_exposure.md) |
| Assay tables and a molecular structure | Which observations can I pair and which specimen was measured? | [Compare series](docs/cookbook/59_property_series.md) and [check the specimen](docs/cookbook/60_property_context.md) |
| A protein with several sources of evidence | Which copies, domains and measurements share a reference position? | [Inspect the protein](docs/api.md#characterize-a-protein), [compare annotations](docs/cookbook/62_domain_context.md) and [trace protection](docs/cookbook/64_assay_context.md) |
| A reported role and a structure of a fragment | Which records address the same claim and how much of the region does each copy represent? | [Check a claim on two copies of 5IP4](docs/cookbook/10_function.md) |
| Several claims and saved position profiles | Which records are shared and which positions have scores? | [Compare contexts](docs/cookbook/65_claim_coverage.md) and [inspect score coverage](docs/cookbook/66_claim_profiles.md) |

For [design](devguide/protein_design.md), the starting point can be a
purpose without a parent protein. Review an existing proposal independently
of the method that generated it. The [seven proposed areas](devguide/operations.md)
describe which questions belong in ProteinMT.

## Inspect a protein in MolSysMT

Run the local example with MolSysMT, MDTraj and Biopython. It opens
181L and 1TCD from the MolSysMT collection. MolSysMT supplies the
ordered chains and chemical ends from the stored bonds.

```bash
python -m devguide.evidence.region_example
```

In 181L, groups 4 and 9 share one helical stretch from 2 to 10.
The [notebook example](devguide/protein_characterization.md#start-from-a-loaded-protein)
shows why the same assignments in a file with incomplete connectivity
can leave that extent uncertain. In 1TCD, a group without a partner
in the other copy stays outside the assignment agreement count.

## Inspect residue accessibility

Can a residue change its neighbors and solvent exposure while its
entire helix keeps the same assignment? Use MolSysMT with its native
extension, MDTraj and Biopython to inspect 181L and compare two Trp-Cage models
from the local collection.

```bash
python -m devguide.evidence.environment_example
```

The [residue view](devguide/protein_characterization.md#inspect-residue-accessibility)
shows the selected positions and their complete supported regions.
All supplied atoms, including waters, can occlude the surface. Check
the reported atom coverage before interpreting an area of zero.
Use [`report.region_for_group(i)`](docs/api.md#inspect-one-region-in-one-structure)
to inspect the entire supported profile around one selected residue.
The lookup reuses the areas and contacts already stored in the report.

In Trp-Cage the helix stays at groups 2–7. At 4 Å, group 4 keeps seven
contacts and loses one with group 15 in model 3 compared with model 2.
[Compare the two neighborhoods](devguide/protein_characterization.md#compare-residue-environments)
and see how that answer changes with the cutoff.

## Compare models and trajectory frames

Follow regions, solvent exposure and contacts through the bundled
Trp-Cage models and villin HP35 trajectory.

```bash
python -m devguide.evidence.series_example
```

Group 4 in Trp-Cage has a helical assignment in all 38 models. At
4 Å it has seven neighbors in common across the models, three distinct
neighbor sets and five different helix extents. [Follow the residue
environment](devguide/protein_characterization.md#follow-a-residue-environment-across-structures)
or [inspect the contributing
structures](devguide/protein_characterization.md#compare-regions-across-structures)
and see how missing observations affect the counts. [Trace model
IDs](devguide/protein_characterization.md#trace-the-contributing-structures)
back to the loaded system, including repeated requests and missing labels.

## Compare two loaded forms

```bash
python -m devguide.evidence.comparison_example
```

The 181L structure and a separately stored capped model have 29 matching
regions on different group axes. In the two copies of 1TCD, a helix
extends by one group even though all six groups in the original helix
keep their assignments. [Inspect the matched groups and the limits of
the comparison](devguide/protein_characterization.md#compare-two-loaded-forms).

## Try the family profile

From the checkout, use Python 3.11 or later to see how a repeated sample
changes the apparent consensus. Switch the reference to see how often
its symbol occurs in the same sample. This needs only the standard library.

```bash
python -m devguide.evidence.family_example
```

Try [your own alignment](devguide/evidence/family_profile.md#use-a-supplied-alignment)
or [inspect coverage on a structure](devguide/evidence/family_profile.md#inspect-coverage-on-a-structure)
with MolSysMT and MolSysViewer.

Use [eight aligned Pfam rows and both copies of 1TCD](docs/cookbook/07_tim_family.md)
to distinguish sparse agreement from a shared family count. The study
uses the local alignment and the molecular dependencies. The viewer is
optional.

```bash
python -m devguide.evidence.tim_family
```

[Review domain intervals and change the alignment](docs/cookbook/08_domains.md)
with the same eight samples. Recover two conflicting placements of a
repeat, inspect the extent of a reported match on 1TCD and compare
Pfam with an archived FAMSA alignment.

```bash
python -m devguide.evidence.tim_alignments
```

For [human doublecortin](docs/cookbook/09_doublecortin.md), compare
the annotated domain, the deposited construct and the groups represented
in each copy of 5IP4. Change the annotation while keeping the structure
and its position map fixed.

```bash
python -m devguide.evidence.dcx_domains
```

## Read a saved property profile

With just an exact sequence and a supplied `PositionProfile`, use
`pmt.biophysics.review_position_profile`. [Lesson 11](docs/cookbook/11_position_profile.md)
shows why a reported zero, a missing score and an omitted input require
different answers. Later, add the two copies of 5IP4 without losing
the original residue numbering. The example uses illustrative values.

[Lesson 13](docs/cookbook/13_disorder.md) compares published disorder
scores and binary calls on the same 99,118 labelled positions. From
the checkout, inspect the saved summary with the command below. The
[study](devguide/evidence/caid_disorder.md) explains how to repeat the
comparison from local files. No predictor runs in either exercise.

```bash
python -m devguide.evidence.caid_disorder
```

[Lesson 14](docs/cookbook/14_installed_disorder.md) checks the deposited
sequence against both copies of 5IP4. Read the recorded model and score
digests below. The [optional installed check](devguide/evidence/metapredict_check.md)
ran on one fixed control. ProteinMT has no public prediction operation yet.

```bash
python -m devguide.evidence.metapredict_check
```

## Check a functional claim on a fragment

Use `pmt.function.assess_functional_annotation` with a form, a hypothesis
and supplied records. [Lesson 10](docs/cookbook/10_function.md) uses an
illustrative claim on the 5IP4 inputs. Check why two chains give different
coverage, why a missing score leaves a question open and when a negative
record actually contradicts the claim. ProteinMT reads the supplied
records locally. Use Sabueso to find existing annotations.

## Check for sampling bias

```bash
python -m devguide.evidence.family_sampling_example
```

In this synthetic family, three of five samples carry the reference
letter, but all three belong to the same sampling stratum. Giving
each stratum equal total weight changes the most frequent letter.
[Inspect the votes and missing observations](devguide/protein_families_and_evolution.md#check-sensitivity-to-sampling)
or compare two supplied alignments. This example uses only the
standard library.

## Inspect conservation and folding evidence

With MolSysMT, MDTraj and Biopython,
run the comparison on two bundled Trp-Cage models.

```bash
python -m devguide.evidence.family_environment_example
```

[Order residues by family frequency](devguide/protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein)
and inspect their solvent exposure and recurring neighbors. The alignment
and [paired folded fractions](devguide/biophysical_properties.md#review-observed-folding-changes)
are synthetic. The example shows how to trace a change to a particular
comparison. Conservation alone cannot establish that a residue is essential
for folding.

The [literature review](devguide/folding_and_stability.md) distinguishes
early protection, evidence for a folding nucleus and equilibrium stability.
With PyUnitWizard you can [review a reported ΔΔG](devguide/biophysical_properties.md#review-a-reported-folding-energy-change)
and check its sign, units and bounds before placing it on a structure.

To follow one interval and two distinct substitutions through a
MolSysMT alignment, run the [two-copy example](devguide/folding_and_stability.md#trace-an-experiment-on-two-copies)
with the same dependencies and PyUnitWizard.

```bash
python -m devguide.evidence.folding_example
```

Both copies have a match for position 5. At position 6 the second
copy has an ambiguous match. The synthetic protection measurement
still covers positions 4–6 exactly once. You can also run this review
on a loaded protein without a family alignment.

For a published example, trace four individual protection factors from
[Neidigh et al.](https://doi.org/10.1038/nsb798) on the bundled 1L2Y
structure. The [TC5b study](devguide/folding_and_stability.md#inspect-native-exchange-in-tc5b)
keeps the paper's residue labels, distinguishes protons within a residue
and retains each observation if the named hydrogen is missing.

```bash
python -m devguide.evidence.tc5b_exchange
```

The [apomyoglobin example](devguide/folding_and_stability.md#inspect-early-protection-in-apomyoglobin)
uses three published exchange profiles measured at two refolding delays.
MolSysMT loads the bundled 1MBO coordinates as a residue map. The
experiment used the heme-free protein. The crystal contains heme and
oxygen. The report keeps that difference visible at each position.

```bash
python -m devguide.evidence.apomyoglobin
```

[Lesson 15](docs/cookbook/15_myoglobin.md) adds 125 myoglobin rows
from Pfam. Only one of the three measured residues lies inside the
aligned interval. Use `family_start` to keep all three observations
on the complete sequence and inspect the original family column.

```bash
python -m devguide.evidence.myoglobin_family
```

In [TC10b](docs/cookbook/05_folding.md#read-a-reported-phi), follow
two reported Φ values to [2JOF](https://www.rcsb.org/structure/2JOF).
One value is approximately zero. A third residue has no observation
in the excerpt from [Culik et al.](https://doi.org/10.1002/anie.201104085).

```bash
python -m devguide.evidence.tc10b_phi
```

Use the [same structure for a second study](docs/cookbook/05_folding.md#trace-a-reported-equilibrium-energy).
Locate the folding ΔΔG reported by [Barua et al.](https://doi.org/10.1093/protein/gzm082)
and inspect the uncertainty and limits on comparing preparations.

```bash
python -m devguide.evidence.tc10b_ddg
```

The [Pin WW lesson](docs/cookbook/16_pin_ww.md) compares two
chemically distinct forms with identical amino acid sequences.
Follow the reported folding ΔΔG and its standard error into a review
of two models of [2KCF](https://www.rcsb.org/structure/2KCF).

```bash
python -m devguide.evidence.pin_ww
```

[Lesson 17](docs/cookbook/17_ww_substitution.md) follows a reported
folding energy difference for a single substitution in a separate
WW study. Inspect `point.measured_ddg` at the matched group and check
why two NMR models contribute only one experimental record.

```bash
python -m devguide.evidence.ww_substitution
```

[Lesson 18](docs/cookbook/18_ddg_benchmark.md) compares a saved prediction
with a measurement using `measurement.compare_prediction(prediction)`.
Then explore how missing predictions and revised measurements change the
errors in two published tables. This command reads the saved aggregates.

```bash
python -m devguide.evidence.ddg_benchmark
```

## Explore the plan

- Read the [scientific vision](devguide/scientific_vision.md), including
  [collaboration with PeptideMT](devguide/protein_design.md#collaboration-with-peptidemt)
  and the [proposed ModelMT exchange](devguide/integration_with_molsyssuite.md#working-with-modelmt).
- Review the [notebook examples](devguide/public_api_design.md),
  [reference cases](devguide/reference_use_cases.md) and
  [division of responsibilities](devguide/boundaries.md).
- Start contributing with the [developer guide](devguide/README.md) and
  [first reviews](devguide/implementation_plan.md#first-reviews).
- Track [MolSysSuite registration](https://git.uibcdf.org/MolI/MolSysSuite/issues/149),
  [MolI responsibilities](https://git.uibcdf.org/MolI/MolI/issues/110)
  and [local receiving](https://git.uibcdf.org/MolI/proteinmt/issues/1).

## Other checkout studies

**Compare forms and measurements.** [Follow a saved forecast](devguide/evidence/form_review.md)
as a new reading arrives. Then follow one peptide result into two
placements in a protein reagent. The second example requires MolSysMT
and PeptideMT.

```bash
python -m devguide.evidence.form_example
python -m devguide.evidence.reagent_example
```

**Revisit two saved predictions.** See [which findings need review](devguide/evidence/README.md#review-a-map-revision)
when a position map changes. Both original scores remain available.

```bash
python -m devguide.evidence.revision_review
```

**Trace evidence across reviews.** [Inspect a shared reading](devguide/evidence/evidence_index.md)
and see which results used it before and after a second measurement arrived.
[Save and reopen both reviews](devguide/evidence/snapshot.md) in a
different directory. Then [trace a corrected reading](devguide/evidence/impact_review.md)
to see which conclusions need another look. These examples use only the
standard library.

```bash
python -m devguide.evidence.index_example
python -m devguide.evidence.snapshot_example
python -m devguide.evidence.impact_example
```
